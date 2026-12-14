// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.
// Launch and dataset-loading functions from common/configs/config_struct.cpp.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use super::config_common::InfoTree;
use crate::common::alignment::bwa_index::GraphAligner;
use crate::common::io::reads::{
    file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStream,
    single_read::SingleRead,
};
use crate::common::io::{append_suffix, binary::Serializer, serialize_yaml_float};
use crate::common::library::{library::DataSet, library_data::LibraryData};
use crate::common::pipeline::stage::{Checkpoints, SavesPolicy};
use crate::common::utils::logger::logger_impl::Properties;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PipelineType {
    #[default]
    Base,
    Isolate,
    Mda,
    Meta,
    Moleculo,
    Rna,
    Plasmid,
    LargeGenome,
    Metaextrachromosomal,
    Rnaviral,
}

impl PipelineType {
    fn from_name(name: &str) -> io::Result<Self> {
        Ok(match name {
            "base" => Self::Base,
            "isolate" => Self::Isolate,
            "mda" => Self::Mda,
            "meta" => Self::Meta,
            "moleculo" => Self::Moleculo,
            "rna" => Self::Rna,
            "plasmid" => Self::Plasmid,
            "large_genome" => Self::LargeGenome,
            "metaextrachromosomal" => Self::Metaextrachromosomal,
            "rnaviral" => Self::Rnaviral,
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown pipeline mode: {name}"),
                ));
            }
        })
    }

    pub fn uneven_depth(self) -> bool {
        matches!(
            self,
            Self::Mda | Self::Rna | Self::Meta | Self::Metaextrachromosomal | Self::Rnaviral
        )
    }

    pub fn is_metagenomic_pipeline(self) -> bool {
        matches!(
            self,
            Self::Meta | Self::Metaextrachromosomal | Self::Rnaviral
        )
    }
}

#[derive(Default, serde::Deserialize, serde::Serialize)]
pub struct Dataset {
    #[serde(rename = "max read length")]
    pub read_length: usize,
    #[serde(rename = "nomerge max read length")]
    pub unmerged_read_length: usize,
    #[serde(
        rename = "average read length",
        serialize_with = "serialize_yaml_float"
    )]
    pub average_read_length: f64,
    #[serde(rename = "average coverage", serialize_with = "serialize_yaml_float")]
    pub average_coverage: f64,
    #[serde(rename = "libraries")]
    pub reads: DataSet<LibraryData>,
    #[serde(skip)]
    pub reference_genome: Vec<Vec<u8>>,
}

impl Dataset {
    pub fn load(tree: &InfoTree, input_dir: &Path) -> io::Result<Self> {
        let reads = DataSet::from_path(input_dir.join(tree.get::<PathBuf>("reads")?))?;
        let mut reference_genome = Vec::new();
        if let Some(filename) = tree
            .get_optional::<String>("reference_genome")?
            .filter(|filename| filename != "N/A" && !filename.is_empty())
        {
            let mut reader = ReadStream::new(FileReadStream::new(
                &input_dir.join(filename),
                FileReadFlags::default(),
            )?);
            let mut record = SingleRead::default();
            while !reader.eof() {
                reader.read(&mut record)?;
                reference_genome.push(record.get_sequence_string().to_vec());
            }
        }
        Ok(Self {
            reads,
            reference_genome,
            ..Self::default()
        })
    }

    pub fn bin_read(&mut self, stream: &mut impl Read) -> io::Result<()> {
        let payload = String::read(stream)?;
        let mut loaded: Self = serde_yaml::from_str(&payload).map_err(invalid_yaml)?;
        loaded.reference_genome = std::mem::take(&mut self.reference_genome);
        *self = loaded;
        Ok(())
    }

    pub fn bin_write(&self, stream: &mut impl Write) -> io::Result<()> {
        serde_yaml::to_string(self)
            .map_err(invalid_yaml)?
            .write(stream)
    }

    pub fn load_lib_data(&mut self, prefix: &Path) -> io::Result<()> {
        self.bin_read(&mut BufReader::new(File::open(append_suffix(
            prefix,
            ".lib_data",
        ))?))
    }

    pub fn write_lib_data(&self, prefix: &Path) -> io::Result<()> {
        let path = append_suffix(prefix, ".lib_data");
        let parent = path
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let mut file = tempfile::NamedTempFile::new_in(parent)?;
        {
            let mut writer = BufWriter::new(file.as_file_mut());
            self.bin_write(&mut writer)?;
            writer.flush()?;
        }
        file.persist(path).map_err(|error| error.error)?;
        Ok(())
    }
}

fn invalid_yaml(error: serde_yaml::Error) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}

pub struct LaunchInfo {
    pub k: u32,
    pub dataset_file: PathBuf,
    pub input_dir: PathBuf,
    pub output_base: PathBuf,
    pub output_dir: PathBuf,
    pub output_saves: PathBuf,
    pub log_filename: PathBuf,
    pub log_properties: Properties,
    pub mode: PipelineType,
    pub developer_mode: bool,
    pub stage_diagnostics: bool,
    pub graph_aligner: GraphAligner,
    pub output_pictures: bool,
    pub output_nonfinal_contigs: bool,
    pub compute_paths_number: bool,
    pub load_from: PathBuf,
    pub tmp_dir: PathBuf,
    pub temp_bin_reads_path: PathBuf,
    pub main_iteration: bool,
    pub entry_point: String,
    pub use_additional_contigs: bool,
    pub additional_contigs: PathBuf,
    pub rr_enable: bool,
    pub use_single_reads: bool,
    pub gfa11: bool,
    pub frugal: bool,
    pub max_threads: usize,
    pub max_memory: usize,
    pub checkpoints: Checkpoints,
    pub dataset: Dataset,
}

impl LaunchInfo {
    /// Read the graph backend from the last setting, allowing generated INFO to
    /// override a value supplied by an included template.
    pub fn configured_graph_aligner(base: &InfoTree) -> io::Result<Option<GraphAligner>> {
        base.children()
            .iter()
            .rfind(|(key, _)| key == "graph_aligner")
            .map(|(_, setting)| setting.data().parse())
            .transpose()
    }

    pub fn load_launch_info(base: &InfoTree) -> io::Result<Self> {
        Self::load_with_dataset(base, |dataset_file, input_dir| {
            Dataset::load(&InfoTree::from_path(dataset_file)?, input_dir)
        })
    }

    pub(crate) fn load_with_dataset(
        base: &InfoTree,
        load_dataset: impl FnOnce(&Path, &Path) -> io::Result<Dataset>,
    ) -> io::Result<Self> {
        let k = base.get("K")?;
        let graph_aligner = Self::configured_graph_aligner(base)?.unwrap_or_default();
        graph_aligner.ensure_available()?;
        let dataset_file = base.get::<PathBuf>("dataset")?;
        let input_dir = dataset_file
            .parent()
            .unwrap_or_else(|| Path::new(""))
            .to_owned();
        let output_base = base.get::<PathBuf>("output_base")?;
        let output_dir = output_base.join(format!("K{k}"));
        let temp_bin_reads_path = output_base.join(base.get::<PathBuf>("temp_bin_reads_dir")?);
        let developer_mode = base.get::<bool>("developer_mode")?;
        let max_threads = base
            .get::<usize>("max_threads")?
            .min(std::thread::available_parallelism().map_or(1, usize::from));
        if max_threads == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "max_threads must be positive",
            ));
        }
        let checkpoints = match base
            .get_optional::<String>("checkpoints")?
            .as_deref()
            .unwrap_or("none")
        {
            "none" => Checkpoints::None,
            "all" => Checkpoints::All,
            "last" => Checkpoints::Last,
            id => Checkpoints::Stage(id.to_owned()),
        };
        let mut dataset = load_dataset(&dataset_file, &input_dir)?;
        init_libs(&mut dataset.reads, max_threads, &temp_bin_reads_path)?;
        Ok(Self {
            k,
            dataset_file,
            input_dir,
            output_base,
            output_saves: output_dir.join("saves"),
            tmp_dir: output_dir.join(base.get::<PathBuf>("tmp_dir")?),
            output_dir,
            temp_bin_reads_path,
            log_filename: base.get("log_filename")?,
            log_properties: Properties::default(),
            mode: Self::load_mode(base)?.unwrap_or_default(),
            developer_mode,
            stage_diagnostics: base.get_optional("stage_diagnostics")?.unwrap_or(false),
            graph_aligner,
            output_pictures: developer_mode && base.get("output_pictures")?,
            output_nonfinal_contigs: developer_mode && base.get("output_nonfinal_contigs")?,
            compute_paths_number: developer_mode && base.get("compute_paths_number")?,
            load_from: base.get("load_from")?,
            main_iteration: base.get("main_iteration")?,
            entry_point: base.get("entry_point")?,
            use_additional_contigs: base.get("use_additional_contigs")?,
            additional_contigs: base.get("additional_contigs")?,
            rr_enable: base.get("rr_enable")?,
            use_single_reads: false,
            gfa11: base.get("gfa11")?,
            frugal: base.get("frugal")?,
            max_threads,
            max_memory: base.get("max_memory")?,
            checkpoints,
            dataset,
        })
    }

    pub fn apply_mode_overlay(&mut self, overlay: &InfoTree) -> io::Result<()> {
        if let Some(mode) = Self::load_mode(overlay)? {
            self.mode = mode;
        }
        Ok(())
    }

    fn load_mode(tree: &InfoTree) -> io::Result<Option<PipelineType>> {
        tree.get_optional::<String>("mode")?
            .filter(|name| !name.is_empty())
            .map(|name| PipelineType::from_name(&name))
            .transpose()
    }

    pub fn saves_policy(&self) -> SavesPolicy {
        SavesPolicy::new(
            self.checkpoints.clone(),
            self.output_saves.clone(),
            Some(self.load_from.clone()),
        )
    }
}

pub fn init_libs(
    dataset: &mut DataSet<LibraryData>,
    max_threads: usize,
    binary_path: &Path,
) -> io::Result<()> {
    for (i, library) in dataset.libraries_mut().iter_mut().enumerate() {
        let data = library.data_mut();
        data.lib_index = i;
        let info = &mut data.binary_reads_info;
        info.chunk_num = max_threads;
        info.bin_reads_info_file = binary_path.join(format!("INFO_{i}"));
        info.paired_read_prefix = binary_prefix(binary_path, format!("paired_{i}"))?;
        info.merged_read_prefix = binary_prefix(binary_path, format!("merged_{i}"))?;
        info.single_read_prefix = binary_prefix(binary_path, format!("single_{i}"))?;
    }
    Ok(())
}

fn binary_prefix(base: &Path, name: String) -> io::Result<String> {
    base.join(name).into_os_string().into_string().map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "binary read prefix is not valid UTF-8",
        )
    })
}
