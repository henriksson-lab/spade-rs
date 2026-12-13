// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    cmp::Ordering,
    ffi::{OsStr, OsString},
    fs::{self, File},
    io::{self, BufReader, BufWriter, Read, Write},
    path::{self, Path, PathBuf},
};

use bytemuck::{cast_slice, cast_slice_mut};

use crate::common::io::{
    binary::NativeValue,
    reads::{
        file_reader::FileReadStream,
        osequencestream::{OFastaPairedStream, OFastaReadStream},
        paired_readers::SeparatePairedReadStream,
        read_processor::ReadProcessor,
    },
    sam::bam_reader::{BamRead, UnmappedBamStream},
};
use crate::common::kmer_index::kmer_mph::kmer_index::INVALID_IDX;
use crate::common::library::{library::DataSet, library_fwd::LibraryOrientation};

use super::config_struct::{HammerConfig, HammerStage};
use super::hamcluster_1::OneErrorClustering;
use super::io_read_corrector::{NoDebug, PairedReadCorrector, SelectAll, SingleReadCorrector};
use super::kmer_data::{CountCmp, KmerData, KmerDataCounter, ion_read_flags};
use super::normal_quality_model::{ModelEstimator, NormalClusterModel};
use super::penalty_estimator::Factory;
use super::quality_metrics::ClusteringQuality;
use super::reference::GenomReferenceOracle;
use super::subcluster::GenomicHKmersEstimator;

pub struct UfCmp;

impl UfCmp {
    fn compare(lhs: &[usize], rhs: &[usize]) -> Ordering {
        rhs.len().cmp(&lhs.len())
    }
}

pub struct KmerDataEstimator<'a> {
    data: &'a mut KmerData,
    num_files: usize,
    config: &'a HammerConfig,
    classes: Vec<Vec<usize>>,
    cluster_model: NormalClusterModel,
}

impl<'a> KmerDataEstimator<'a> {
    pub fn new(kmer_data: &'a mut KmerData, config: &'a HammerConfig, num_files: usize) -> Self {
        Self {
            data: kmer_data,
            num_files,
            config,
            classes: Vec::new(),
            cluster_model: NormalClusterModel::default(),
        }
    }

    fn stage(start: HammerStage, current: HammerStage) -> bool {
        current as u8 >= start as u8
    }

    fn save_kmer_data(&self, filename: &str) -> io::Result<()> {
        eprintln!("Debug mode on. Saving K-mer index.");
        let mut output = BufWriter::new(File::create(self.config.working_dir.join(filename))?);
        self.data.binary_write(&mut output)?;
        output.flush()
    }

    fn save_clusters(&self) -> io::Result<()> {
        eprintln!("Debug mode on. Writing down clusters.");
        let mut output = BufWriter::new(File::create(self.config.working_dir.join("hamming.cls"))?);
        self.classes.len().write_raw(&mut output)?;
        for class in &self.classes {
            class.len().write_raw(&mut output)?;
            output.write_all(cast_slice(class))?;
        }
        output.flush()
    }

    fn load_kmer_data(&mut self, filename: &str) -> io::Result<()> {
        eprintln!("Loading K-mer index.");
        let mut input = BufReader::new(File::open(self.config.working_dir.join(filename))?);
        self.data.binary_read(&mut input)?;
        eprintln!("Total {} entries were loaded", self.data.size());
        Ok(())
    }

    fn count_kmers(&mut self) -> io::Result<()> {
        KmerDataCounter::new(self.num_files).fill_kmer_data(self.data, self.config)
    }

    fn cluster_hamming_graph(&mut self) {
        eprintln!("Clustering Hamming graph.");
        OneErrorClustering::new(self.data, self.config.max_nthreads as usize)
            .fill_classes(&mut self.classes);
        eprintln!("Clustering done. Total clusters: {}", self.classes.len());
    }

    fn load_clusters(&mut self) -> io::Result<()> {
        eprintln!("Loading clusters.");
        let mut input = BufReader::new(File::open(self.config.working_dir.join("hamming.cls"))?);
        let num_classes = usize::read_raw(&mut input)?;
        let mut classes = Vec::new();
        classes
            .try_reserve_exact(num_classes)
            .map_err(io::Error::other)?;
        for _ in 0..num_classes {
            let count = usize::read_raw(&mut input)?;
            if count == 0 || count > self.data.size() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid IonHammer cluster length",
                ));
            }
            let mut members = Vec::new();
            members.try_reserve_exact(count).map_err(io::Error::other)?;
            members.resize(count, 0_usize);
            input.read_exact(cast_slice_mut(&mut members))?;
            if members.iter().any(|&member| member >= self.data.size()) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "IonHammer cluster member is outside the k-mer index",
                ));
            }
            classes.push(members);
        }
        self.classes = classes;
        Ok(())
    }

    fn estimate_genomic_centers(&mut self) {
        let num_threads = self.config.max_nthreads as usize;
        let prior = ModelEstimator::new(self.data, self.config, num_threads, 50, false);
        self.cluster_model = prior.estimate(&self.classes);

        eprintln!("Subclustering.");
        GenomicHKmersEstimator::new(&self.cluster_model, self.config, self.config.center_type)
            .proceed_clusters(self.data, &mut self.classes, num_threads);
    }

    fn calc_genomic_estimation_quality(&self, quality: &mut ClusteringQuality<'_>) {
        for idx in 0..self.data.size() {
            if self.data[idx].count > 3 {
                quality.add_kmer(self.data, idx);
            }
        }
    }

    pub fn estimate(&mut self) -> io::Result<()> {
        if Self::stage(self.config.start_stage, HammerStage::KmerCounting) {
            self.count_kmers()?;
            if self.config.debug_mode {
                self.save_kmer_data("count.kmdata")?;
            }
        } else {
            self.load_kmer_data("count.kmdata")?;
        }

        if Self::stage(self.config.start_stage, HammerStage::HammingClustering) {
            self.cluster_hamming_graph();
            if self.config.debug_mode {
                self.save_clusters()?;
            }
        } else {
            self.load_clusters()?;
        }

        let oracle = if self.config.oracle_path.is_empty() {
            None
        } else {
            Some(GenomReferenceOracle::new(Path::new(
                &self.config.oracle_path,
            ))?)
        };
        let mut clustering_quality = oracle.as_ref().map(|oracle| {
            let mut quality = ClusteringQuality::new(oracle, self.config);
            for class in &self.classes {
                quality.add_cluster(self.data, class);
            }
            quality
        });

        if Self::stage(self.config.start_stage, HammerStage::SubClustering) {
            self.estimate_genomic_centers();
            if let Some(quality) = &mut clustering_quality {
                self.calc_genomic_estimation_quality(quality);
                quality.info(self.data)?;
            }
            if self.config.debug_mode {
                self.save_kmer_data("cluster.kmdata")?;
            }
        } else {
            self.load_kmer_data("cluster.kmdata")?;
        }
        Ok(())
    }

    pub fn get_cluster_model(&self) -> &NormalClusterModel {
        &self.cluster_model
    }

    pub fn save_centers(&mut self) -> io::Result<()> {
        let mut output = BufWriter::new(File::create("centers.fasta")?);
        self.classes
            .sort_unstable_by(|lhs, rhs| UfCmp::compare(lhs, rhs));
        let cmp = CountCmp::new(self.data);
        for (i, cluster) in self.classes.iter_mut().enumerate() {
            cluster.sort_unstable_by(|&lhs, &rhs| cmp.compare(lhs, rhs));
            let center = GenomicHKmersEstimator::center(self.data, cluster);
            let idx = self.data.checking_seq_idx(&center);
            if idx != INVALID_IDX {
                let stat = &self.data[idx];
                write!(
                    output,
                    ">{i:06}-cov_{}-qual_{:014.6}",
                    stat.count,
                    1.0 - f64::from(stat.qual)
                )?;
                if cluster.len() == 1 {
                    write!(output, "_singleton")?;
                }
                writeln!(output, "\n{center}")?;
            }
        }
        output.flush()
    }
}

pub fn run(config: &mut HammerConfig) -> io::Result<()> {
    fs::create_dir_all(&config.working_dir)?;
    fs::create_dir_all(&config.output_dir)?;

    let mut kmer_data = KmerData::new();
    KmerDataEstimator::new(&mut kmer_data, config, 32).estimate()?;

    eprintln!("Correcting reads.");
    let output_dir = path::absolute(&config.output_dir)?;
    let dataset = correct_dataset(config, &kmer_data, &output_dir)?;
    let filename = output_dir.join("corrected.yaml");
    eprintln!(
        "Saving corrected dataset description to {}",
        filename.display()
    );
    dataset.save(&filename)?;
    config.dataset = dataset;
    Ok(())
}

fn correct_dataset(
    config: &HammerConfig,
    data: &KmerData,
    output_dir: &Path,
) -> io::Result<DataSet> {
    let factory = Factory::new(data, config);
    let num_threads = config.max_nthreads as usize;
    let mut dataset = DataSet::default();
    for (lib_idx, library) in config.dataset.libraries().iter().enumerate() {
        let mut corrected_library = library.clone();
        corrected_library.clear();
        let mut read_idx = 0;

        for (left, right) in library.paired_reads() {
            if !is_bam(left) && !is_bam(right) {
                eprintln!(
                    "Correcting pair of reads: {} and {}",
                    left.display(),
                    right.display()
                );
                let out_left = corrected_file(output_dir, left, lib_idx, read_idx);
                let out_right = corrected_file(output_dir, right, lib_idx, read_idx);
                let mut output =
                    OFastaPairedStream::new(&out_left, &out_right, LibraryOrientation::Undefined)?;
                let mut input = SeparatePairedReadStream::new(left, right, 0, ion_read_flags())?;
                let corrector =
                    PairedReadCorrector::new(data, config, &factory, &NoDebug, &SelectAll);
                ReadProcessor::new(num_threads).run_with_writer(
                    &mut input,
                    |read| corrector.correct(&read),
                    |read| output.write(&read),
                )?;
                output.close()?;
                corrected_library.push_back_paired(out_left, out_right);
            }
            read_idx += 1;
        }

        for path in library.single_reads() {
            if !is_bam(path) {
                eprintln!("Correcting {}", path.display());
                let out = corrected_file(output_dir, path, lib_idx, read_idx);
                let mut output = OFastaReadStream::new(&out)?;
                let mut input = FileReadStream::new(path, ion_read_flags())?;
                let corrector =
                    SingleReadCorrector::new(data, config, &factory, &NoDebug, &SelectAll);
                ReadProcessor::new(num_threads).run_with_writer(
                    &mut input,
                    |read| corrector.correct(&read),
                    |read| output.write(&read),
                )?;
                output.close()?;
                corrected_library.push_back_single(out);
            }
            read_idx += 1;
        }

        for path in library.reads() {
            if is_bam(path) {
                eprintln!("Correcting {}", path.display());
                let out = corrected_file(output_dir, path, lib_idx, read_idx);
                let mut output = OFastaReadStream::new(&out)?;
                let mut input = UnmappedBamStream::new(path)?;
                let header = input.header().clone();
                let corrector = SingleReadCorrector::with_header(
                    data,
                    config,
                    &factory,
                    Some(&header),
                    &NoDebug,
                    &SelectAll,
                );
                ReadProcessor::new(num_threads).run_with_writer(
                    &mut input,
                    |read: BamRead| {
                        corrector
                            .correct_bam(read.into_record())
                            .map(BamRead::from_record)
                    },
                    |read| output.write(&read),
                )?;
                output.close()?;
                corrected_library.push_back_single(out);
            }
            read_idx += 1;
        }

        dataset.push_back(corrected_library);
    }
    Ok(dataset)
}

fn corrected_file(output_dir: &Path, path: &Path, lib_idx: usize, read_idx: usize) -> PathBuf {
    let mut filename = path
        .file_stem()
        .map_or_else(OsString::new, OsStr::to_os_string);
    filename.push(format!("{lib_idx}_{read_idx}.cor.fasta"));
    output_dir.join(filename)
}

fn is_bam(path: &Path) -> bool {
    path.extension().is_some_and(|ext| ext == "bam")
}
