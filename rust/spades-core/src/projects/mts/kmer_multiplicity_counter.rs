// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use bytemuck::{cast_slice, cast_slice_mut};
use memmap2::MmapOptions;

use crate::common::io::{append_suffix, kmers::kmer_iterator::make_raw_kmer_iterator};
use crate::common::kmer_index::{
    kmer_mph::{
        boophf::Boophf,
        kmer_index::KmerIndex,
        kmer_index_builder::{KmerDiskCounter, KmerIndexBuilder},
        kmer_splitter::sort_packed_records,
        kmer_splitters::DeBruijnKmerKmerSplitter,
    },
    ph_map::{
        kmer_maps::KeyStoringMap,
        storing_traits::{InvertableStoring, StoringTypeFilter},
    },
};
use crate::common::sequence::{
    rtseq::RtSeq,
    seq_common::{MAX_TS, SeqElementType},
};
use crate::common::utils::filesystem::temporary::{TmpDir, TmpFile, make_temp_dir};

use super::contig_abundance::Mpl;
use super::kmc_api::kmc_file::KmcFile;
use super::{invalid_option, option_number, option_path};

pub const USAGE: &str = "Usage: kmer_multiplicity_counter -k KMER -n SAMPLES -s MIN_SAMPLES -o OUTPUT_PREFIX -f FILES_DIR [-m MIN_MULT] [-t THREADS]
Read sample1, sample2, and subsequent KMC databases from FILES_DIR.
Write k-mer profiles to OUTPUT_PREFIX.bpr and their index to OUTPUT_PREFIX.kmm.
  -m, --min-mult COUNT   Single-sample multiplicity threshold (default: 5)
  -t, --threads COUNT    Number of threads (default: 1)";

pub struct Args {
    pub k: usize,
    pub sample_count: usize,
    pub min_samples: usize,
    pub min_mult: u64,
    pub nthreads: usize,
    pub output_prefix: PathBuf,
    pub work_dir: PathBuf,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Args>> {
    let mut k = None;
    let mut sample_count = None;
    let mut min_samples = None;
    let mut min_mult = 5;
    let mut nthreads = 1;
    let mut output_prefix = None;
    let mut work_dir = None;
    while let Some(option) = args.next() {
        match option.to_str() {
            Some("-k") => k = Some(option_number(&mut args, "-k", 1..=RtSeq::MAX_SIZE)?),
            Some("-n") => sample_count = Some(option_number(&mut args, "-n", 1..)?),
            Some("-s") => min_samples = Some(option_number(&mut args, "-s", ..)?),
            Some("-m" | "--min-mult") => min_mult = option_number(&mut args, "--min-mult", ..)?,
            Some("-t" | "--threads") => nthreads = option_number(&mut args, "--threads", 1..)?,
            Some("-o") => output_prefix = Some(option_path(&mut args, "-o")?),
            Some("-f") => work_dir = Some(option_path(&mut args, "-f")?),
            Some("-h" | "--help") => return Ok(None),
            _ => {
                return Err(invalid_option(format!(
                    "unknown option {}",
                    option.to_string_lossy()
                )));
            }
        }
    }
    Ok(Some(Args {
        k: k.ok_or_else(|| invalid_option("-k is required"))?,
        sample_count: sample_count.ok_or_else(|| invalid_option("-n is required"))?,
        min_samples: min_samples.ok_or_else(|| invalid_option("-s is required"))?,
        min_mult,
        nthreads,
        output_prefix: output_prefix.ok_or_else(|| invalid_option("-o is required"))?,
        work_dir: work_dir.ok_or_else(|| invalid_option("-f is required"))?,
    }))
}

#[derive(Clone, Copy)]
struct Record {
    kmer: RtSeq,
    count: u32,
}

pub struct KmerMultiplicityCounter {
    k: usize,
    file_prefix: PathBuf,
}

impl KmerMultiplicityCounter {
    pub fn new(k: usize, file_prefix: PathBuf) -> Self {
        Self { k, file_prefix }
    }

    fn parse_kmc(&self, workdir: &TmpDir, path: &Path) -> io::Result<TmpFile> {
        let mut kmc = KmcFile::open_for_listing(path)?;
        if kmc.k() != self.k {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "KMC database {} uses k-mer length {}, expected {}",
                    path.display(),
                    kmc.k(),
                    self.k
                ),
            ));
        }
        let file = workdir.tmp_file("sample")?;
        let mut output = BufWriter::new(file.try_clone_file()?);
        let width = RtSeq::get_data_size(self.k);
        while let Some((kmer, count)) = kmc.read_next_kmer()? {
            output.write_all(cast_slice(&kmer.data()[..width]))?;
            output.write_all(&SeqElementType::from(count).to_ne_bytes())?;
        }
        output.flush()?;
        Ok(file)
    }

    fn sort_kmers_count_file(&self, file: TmpFile) -> io::Result<TmpFile> {
        let backing = file.try_clone_file()?;
        if backing.metadata()?.len() > 0 {
            // SAFETY: Parsing finished before the map was opened. This private
            // temporary file has no other readers or writers until sorting ends.
            let mut mapped = unsafe { MmapOptions::new().map_mut(&backing)? };
            let width = RtSeq::get_data_size(self.k) + 1;
            sort_packed_records(cast_slice_mut::<u8, SeqElementType>(&mut mapped), width);
            mapped.flush()?;
        }
        Ok(file)
    }

    fn read_kmer(&self, input: &mut impl BufRead) -> io::Result<Option<RtSeq>> {
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let mut words = [0; MAX_TS];
        let width = RtSeq::get_data_size(self.k);
        input.read_exact(cast_slice_mut(&mut words[..width]))?;
        Ok(Some(RtSeq::from_const_data(self.k, &words[..width])))
    }

    fn read_kmer_with_count(&self, input: &mut impl BufRead) -> io::Result<Option<Record>> {
        let Some(kmer) = self.read_kmer(input)? else {
            return Ok(None);
        };
        let mut count = [0; size_of::<SeqElementType>()];
        input.read_exact(&mut count)?;
        Ok(Some(Record {
            kmer,
            count: SeqElementType::from_ne_bytes(count) as u32,
        }))
    }

    fn filter_combined_kmers(
        &self,
        workdir: &TmpDir,
        paths: &[PathBuf],
        min_samples: usize,
        min_mult: u64,
    ) -> io::Result<(TmpFile, usize)> {
        let mut sorted = Vec::with_capacity(paths.len());
        for path in paths {
            eprintln!("Processing {}", path.display());
            sorted.push(self.sort_kmers_count_file(self.parse_kmc(workdir, path)?)?);
        }
        let mut inputs = sorted
            .iter()
            .map(|file| File::open(file.path()).map(BufReader::new))
            .collect::<io::Result<Vec<_>>>()?;
        let mut top = inputs
            .iter_mut()
            .map(|input| self.read_kmer_with_count(input))
            .collect::<io::Result<Vec<_>>>()?;
        let kmer_file = workdir.tmp_file("kmer")?;
        let mut kmers = BufWriter::new(kmer_file.try_clone_file()?);
        let mut profiles = BufWriter::new(File::create(append_suffix(&self.file_prefix, ".bpr"))?);
        let width = RtSeq::get_data_size(self.k);
        let mut num_kmers = 0;
        let mut counts = vec![0_u32; inputs.len()];
        while let Some(min_kmer) = top
            .iter()
            .flatten()
            .map(|record| record.kmer)
            .min_by(|a, b| a.data()[..width].cmp(&b.data()[..width]))
        {
            let mut sample_count = 0;
            let mut total_count = 0_u64;
            counts.fill(0);
            for ((head, input), count) in top.iter_mut().zip(&mut inputs).zip(&mut counts) {
                if let Some(record) = head.filter(|record| record.kmer == min_kmer) {
                    *count = record.count;
                    sample_count += 1;
                    total_count += u64::from(record.count);
                    *head = self.read_kmer_with_count(input)?;
                }
            }
            if sample_count >= min_samples && (sample_count > 1 || total_count > min_mult) {
                kmers.write_all(cast_slice(&min_kmer.data()[..width]))?;
                for &count in &counts {
                    profiles.write_all(&(count as Mpl).to_ne_bytes())?;
                }
                num_kmers += 1;
            }
        }
        profiles.flush()?;
        kmers.flush()?;
        Ok((kmer_file, num_kmers))
    }

    fn build_kmer_index(
        &self,
        workdir: TmpDir,
        kmer_file: TmpFile,
        num_kmers: usize,
        sample_count: usize,
        nthreads: usize,
    ) -> io::Result<()> {
        let mut splitter = DeBruijnKmerKmerSplitter::<StoringTypeFilter<InvertableStoring>, _>::new(
            workdir.clone(),
            self.k,
            self.k,
            true,
            0,
        );
        if num_kmers != 0 {
            // SAFETY: The filtered k-mer file is private to this operation and is
            // complete. No writes occur while the splitter reads the mapping.
            let reader = unsafe { make_raw_kmer_iterator::<RtSeq>(kmer_file.path(), self.k)? };
            splitter.add_kmers(reader);
        }
        let mut counter = KmerDiskCounter::new(workdir, splitter)?;
        let mut index = KmerIndex::new();
        let storage = KmerIndexBuilder::with_buckets(16, nthreads).build_index_from_counter(
            &mut index,
            &mut counter,
            true,
        )?;
        let mut profile_index =
            KeyStoringMap::<RtSeq, usize, Boophf, InvertableStoring>::new(self.k as u32);
        profile_index.install_index(index);
        profile_index.install_from_storage(&storage)?;
        if profile_index.size() != num_kmers {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "multiple profiles map to the same canonical k-mer",
            ));
        }
        let mut kmers = BufReader::new(File::open(kmer_file.path())?);
        let mut offset = 0_usize;
        while let Some(kmer) = self.read_kmer(&mut kmers)? {
            let key = profile_index.construct_kwh(kmer);
            if !profile_index.valid(&key) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "filtered k-mer missing from profile index",
                ));
            }
            let slot = key.idx();
            profile_index.values_mut()[slot] = offset;
            offset = offset
                .checked_add(sample_count)
                .ok_or_else(|| io::Error::other("profile offset overflow"))?;
        }
        let mut output = BufWriter::new(File::create(append_suffix(&self.file_prefix, ".kmm"))?);
        profile_index.bin_write(&mut output)?;
        output.flush()
    }

    pub fn combine_multiplicities(
        &self,
        paths: &[PathBuf],
        min_samples: usize,
        min_mult: u64,
        tmpdir: &Path,
        nthreads: usize,
    ) -> io::Result<()> {
        if !(1..=RtSeq::MAX_SIZE).contains(&self.k) || paths.is_empty() || nthreads == 0 {
            return Err(invalid_option(
                "expected valid k-mer length, sample count, and worker count",
            ));
        }
        let workdir = make_temp_dir(tmpdir, "kmidx")?;
        let (kmers, num_kmers) =
            self.filter_combined_kmers(&workdir, paths, min_samples, min_mult)?;
        self.build_kmer_index(workdir, kmers, num_kmers, paths.len(), nthreads)
    }
}

pub fn run(args: Args) -> io::Result<()> {
    let input_files: Vec<_> = (1..=args.sample_count)
        .map(|i| args.work_dir.join(format!("sample{i}")))
        .collect();
    KmerMultiplicityCounter::new(args.k, args.output_prefix).combine_multiplicities(
        &input_files,
        args.min_samples,
        args.min_mult,
        &args.work_dir,
        args.nthreads,
    )
}
