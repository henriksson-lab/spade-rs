// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{File, OpenOptions, create_dir_all};
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use crate::common::io::reads::{
    file_read_flags::FileReadFlags, file_reader::FileReadStream, osequencestream::FastaWriter,
    read_stream::ReadStream, single_read::SingleRead,
};
use crate::common::library::library_fwd::LibraryType;
use crate::common::utils::filesystem::temporary::make_temp_dir;
use crate::common::utils::logger::workflow::{eprintln, inherit};

use super::config_struct::{CorrectorConfig, PolishingAligner};
use super::contig_processor::{ContigProcessor, SamFilesType};
use super::polishing_index::{PolishingIndex, ReadFiles};

pub struct OneContigDescription {
    pub input_contig_filename: PathBuf,
    pub output_contig_filename: PathBuf,
    pub contig_length: usize,
    pub sam_filenames: SamFilesType,
    pub id: usize,
}

pub type ContigInfoMap = BTreeMap<Vec<u8>, OneContigDescription>;

pub struct DatasetProcessor<'c> {
    config: &'c CorrectorConfig,
    genome_file: PathBuf,
    output_contig_file: PathBuf,
    all_contigs: ContigInfoMap,
    unsplit_sam_files: SamFilesType,
    buffered_reads: BTreeMap<Vec<u8>, Vec<Vec<u8>>>,
    buffered_count: usize,
    lib_dirs: BTreeMap<usize, PathBuf>,
}

impl<'c> DatasetProcessor<'c> {
    const BUFFER_SIZE: usize = 100_000;
    const MIN_CONTIG_LENGTH_FOR_INFO: usize = 20_000;

    pub fn new(genome_file: impl AsRef<Path>, config: &'c CorrectorConfig) -> Self {
        Self {
            config,
            genome_file: genome_file.as_ref().to_owned(),
            output_contig_file: config.output_dir.join("corrected_contigs.fasta"),
            all_contigs: ContigInfoMap::new(),
            unsplit_sam_files: Vec::new(),
            buffered_reads: BTreeMap::new(),
            buffered_count: 0,
            lib_dirs: BTreeMap::new(),
        }
    }

    pub fn output_contig_file(&self) -> &Path {
        &self.output_contig_file
    }

    fn get_lib_dir(&mut self, lib_index: usize) -> io::Result<PathBuf> {
        match self.lib_dirs.entry(lib_index) {
            std::collections::btree_map::Entry::Occupied(entry) => Ok(entry.get().clone()),
            std::collections::btree_map::Entry::Vacant(entry) => {
                let directory = make_temp_dir(&self.config.work_dir, &format!("lib{lib_index}"))?;
                Ok(entry.insert(directory.release()?.to_owned()).clone())
            }
        }
    }

    fn split_genome(&mut self) -> io::Result<()> {
        let mut reader = ReadStream::new(FileReadStream::new(
            &self.genome_file,
            FileReadFlags::default(),
        )?);
        let mut record = SingleRead::default();
        while !reader.eof() {
            reader.read(&mut record)?;
            let name = record.name();
            let sequence = record.get_sequence_string();
            if self.all_contigs.contains_key(name) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("duplicate contig name {}", String::from_utf8_lossy(name)),
                ));
            }
            let id = self.all_contigs.len();
            let basename = contig_file_basename(name, id);
            let input = self.config.work_dir.join(format!("{basename}.fasta"));
            let output = self.config.work_dir.join(format!("{basename}.ref.fasta"));
            let mut stream = BufWriter::new(File::create(&input)?);
            FastaWriter::write_named(&mut stream, name, sequence)?;
            stream.flush()?;
            self.all_contigs.insert(
                name.to_vec(),
                OneContigDescription {
                    input_contig_filename: input,
                    output_contig_filename: output,
                    contig_length: sequence.len(),
                    sam_filenames: Vec::new(),
                    id,
                },
            );
        }
        reader.close()
    }

    fn get_aligned_contigs<'r>(read: &'r [u8], contigs: &mut BTreeSet<&'r [u8]>) -> io::Result<()> {
        let mut fields = read.split(|&byte| byte == b'\t');
        let Some(reference) = fields.nth(2) else {
            return Ok(());
        };
        let Some(quality) = fields.nth(1) else {
            return Ok(());
        };
        if reference == b"*" || fields.next().is_none() {
            return Ok(());
        }
        let quality = std::str::from_utf8(quality)
            .ok()
            .and_then(|value| value.parse::<i32>().ok())
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid SAM mapping quality")
            })?;
        if quality > 0 {
            contigs.insert(reference);
        }
        Ok(())
    }

    fn split_library(
        &mut self,
        filename: &Path,
        lib_index: usize,
        is_paired: bool,
    ) -> io::Result<()> {
        let mut file = BufReader::new(File::open(filename)?);
        let mut first = Vec::new();
        let mut second = Vec::new();
        let primary_only = self.config.polishing_aligner != PolishingAligner::Bwa;
        let next_line: fn(&mut BufReader<File>, &mut Vec<u8>) -> io::Result<bool> = if primary_only
        {
            read_primary_sam_line
        } else {
            read_sam_line
        };
        while next_line(&mut file, &mut first)? {
            if first.first() == Some(&b'@') {
                continue;
            }
            let has_second = is_paired && next_line(&mut file, &mut second)?;
            if primary_only && is_paired && (!has_second || sam_name(&first) != sam_name(&second)) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "missing or mismatched SAM mate for {}",
                        String::from_utf8_lossy(sam_name(&first))
                    ),
                ));
            }
            let mut contigs = BTreeSet::new();
            Self::get_aligned_contigs(&first, &mut contigs)?;
            if has_second {
                Self::get_aligned_contigs(&second, &mut contigs)?;
            }
            for contig in contigs {
                if !self.all_contigs.contains_key(contig) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "unrecognized contig {} in SAM",
                            String::from_utf8_lossy(contig)
                        ),
                    ));
                }
                self.buffered_output_read(&first, contig, lib_index)?;
                if has_second && !second.is_empty() {
                    self.buffered_output_read(&second, contig, lib_index)?;
                }
            }
        }
        self.flush_all(lib_index)
    }

    fn flush_all(&mut self, lib_index: usize) -> io::Result<()> {
        for (name, reads) in &mut self.buffered_reads {
            if reads.is_empty() {
                continue;
            }
            let filename = &self.all_contigs[name].sam_filenames[lib_index].0;
            let file = OpenOptions::new()
                .create(true)
                .append(true)
                .open(filename)?;
            let mut stream = BufWriter::new(file);
            for read in &*reads {
                stream.write_all(read)?;
                stream.write_all(b"\n")?;
            }
            stream.flush()?;
            reads.clear();
        }
        Ok(())
    }

    fn buffered_output_read(
        &mut self,
        read: &[u8],
        contig: &[u8],
        lib_index: usize,
    ) -> io::Result<()> {
        if let Some(buffer) = self.buffered_reads.get_mut(contig) {
            buffer.push(read.to_vec());
        } else {
            self.buffered_reads
                .insert(contig.to_vec(), vec![read.to_vec()]);
        }
        self.buffered_count += 1;
        if self.buffered_count.is_multiple_of(Self::BUFFER_SIZE) {
            if self.buffered_count.is_multiple_of(10 * Self::BUFFER_SIZE) {
                eprintln!("Processed {} alignment records", self.buffered_count);
            }
            self.flush_all(lib_index)?;
        }
        Ok(())
    }

    fn prepare_contig_dirs(&mut self, lib_index: usize) -> io::Result<()> {
        let directory = self.get_lib_dir(lib_index)?;
        let kind = self.unsplit_sam_files[lib_index].1;
        let names: Vec<_> = self.all_contigs.keys().cloned().collect();
        for name in names {
            let contig = self
                .all_contigs
                .get_mut(&name)
                .expect("contig is registered");
            let basename = contig_file_basename(&name, contig.id);
            let filename = directory.join(format!("{basename}.sam"));
            contig.sam_filenames.push((filename, kind));
            let length = contig.contig_length;
            let mut header = b"@SQ\tSN:".to_vec();
            header.extend_from_slice(&name);
            header.extend_from_slice(b"\tLN:");
            header.extend_from_slice(length.to_string().as_bytes());
            self.buffered_output_read(&header, &name, lib_index)?;
        }
        self.flush_all(lib_index)
    }

    fn handle_one_library(
        &mut self,
        index: &mut PolishingIndex,
        reads: ReadFiles<'_>,
        kind: LibraryType,
    ) -> io::Result<()> {
        let lib_index = self.unsplit_sam_files.len();
        let sam = self.get_lib_dir(lib_index)?.join("tmp.sam");
        index.map(reads, self.config.max_nthreads, &sam)?;
        let kind = if self.config.polishing_aligner != PolishingAligner::Bwa
            && matches!(reads, ReadFiles::Single(_))
        {
            LibraryType::SingleReads
        } else {
            kind
        };
        self.unsplit_sam_files.push((sam.clone(), kind));
        self.prepare_contig_dirs(lib_index)?;
        self.split_library(&sam, lib_index, kind != LibraryType::SingleReads)
    }

    fn process_contigs(&self) -> io::Result<()> {
        let mut contigs: Vec<_> = self.all_contigs.iter().collect();
        contigs.sort_unstable_by_key(|&(name, contig)| Reverse((contig.contig_length, name)));
        let next = AtomicUsize::new(0);
        let workers = self.config.max_nthreads.max(1).min(contigs.len());
        thread::scope(|scope| {
            let mut tasks = Vec::with_capacity(workers);
            for _ in 0..workers {
                let next = &next;
                let contigs = &contigs;
                tasks.push(thread::Builder::new().spawn_scoped(
                    scope,
                    inherit(move || {
                        while let Some(&(name, contig)) =
                            contigs.get(next.fetch_add(1, Ordering::Relaxed))
                        {
                            let mut processor = ContigProcessor::new(
                                &contig.sam_filenames,
                                &contig.input_contig_filename,
                                self.config.strat,
                            )?;
                            let changes = processor.process_multiple_sam_files()?;
                            if contig.contig_length > Self::MIN_CONTIG_LENGTH_FOR_INFO {
                                eprintln!(
                                    "Contig {} processed with {changes} changes",
                                    String::from_utf8_lossy(name)
                                );
                            }
                        }
                        Ok::<_, io::Error>(())
                    }),
                )?);
            }
            let mut result = Ok(());
            for task in tasks {
                let completed = task
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
                result = result.and(completed);
            }
            result
        })
    }

    fn glue_split_contigs(&self) -> io::Result<()> {
        let mut output = tempfile::NamedTempFile::new_in(&self.config.output_dir)?;
        let mut ordered: Vec<_> = self.all_contigs.values().collect();
        ordered.sort_unstable_by_key(|contig| contig.id);
        {
            let mut stream = BufWriter::new(output.as_file_mut());
            for contig in ordered {
                let mut input = BufReader::new(File::open(&contig.output_contig_filename)?);
                io::copy(&mut input, &mut stream)?;
            }
            stream.flush()?;
        }
        output
            .persist(&self.output_contig_file)
            .map_err(|error| error.error)?;
        Ok(())
    }

    pub fn process_dataset(&mut self) -> io::Result<()> {
        self.all_contigs.clear();
        self.unsplit_sam_files.clear();
        self.buffered_reads.clear();
        self.buffered_count = 0;
        self.lib_dirs.clear();
        create_dir_all(&self.config.work_dir)?;
        create_dir_all(&self.config.output_dir)?;
        self.split_genome()?;
        let mut index = PolishingIndex::build(
            self.config.polishing_aligner,
            &self.genome_file,
            self.config.max_nthreads,
        )?;
        let config = self.config;
        for library in config.dataset.libraries() {
            let kind = library.library_type();
            if !matches!(
                kind,
                LibraryType::PairedEnd | LibraryType::HqMatePairs | LibraryType::SingleReads
            ) {
                continue;
            }
            for (left, right) in library.paired_reads() {
                self.handle_one_library(&mut index, ReadFiles::Paired { left, right }, kind)?;
            }
            for interlaced in library.interlaced_reads() {
                self.handle_one_library(&mut index, ReadFiles::Interlaced(interlaced), kind)?;
            }
            for single in library.single_reads() {
                self.handle_one_library(&mut index, ReadFiles::Single(single), kind)?;
            }
        }
        drop(index);
        self.process_contigs()?;
        self.glue_split_contigs()
    }
}

fn contig_file_basename(name: &[u8], id: usize) -> String {
    const RESERVED: &str = ".spades-contig-";
    if let Ok(name) = std::str::from_utf8(name) {
        let mut parts = Path::new(name).components();
        if name.len() <= 200
            && name != "tmp"
            && !name.starts_with(RESERVED)
            && !name.ends_with(".ref")
            && matches!(parts.next(), Some(Component::Normal(component)) if component == name)
            && parts.next().is_none()
        {
            return name.to_owned();
        }
    }
    format!("{RESERVED}{id}")
}

fn read_sam_line(input: &mut impl BufRead, line: &mut Vec<u8>) -> io::Result<bool> {
    line.clear();
    if input.read_until(b'\n', line)? == 0 {
        return Ok(false);
    }
    if line.last() == Some(&b'\n') {
        line.pop();
    }
    Ok(true)
}

fn sam_name(line: &[u8]) -> &[u8] {
    line.split(|&byte| byte == b'\t').next().unwrap_or_default()
}

fn read_primary_sam_line(input: &mut impl BufRead, line: &mut Vec<u8>) -> io::Result<bool> {
    const NON_PRIMARY: u16 = 0x100 | 0x800;
    while read_sam_line(input, line)? {
        if line.first() == Some(&b'@') {
            continue;
        }
        let flags: u16 = line
            .split(|&byte| byte == b'\t')
            .nth(1)
            .and_then(|field| std::str::from_utf8(field).ok())
            .and_then(|field| field.parse().ok())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid SAM flags"))?;
        if flags & NON_PRIMARY == 0 {
            return Ok(true);
        }
    }
    Ok(false)
}
