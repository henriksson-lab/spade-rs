// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::ops::{Deref, DerefMut, Index, IndexMut};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Deserializer, Serialize, de::DeserializeOwned};

use super::library_fwd::{LibraryOrientation, LibraryType, NoData};

const ARTIFICIAL_NUMBER: u32 = u32::MAX;

fn artificial_number() -> u32 {
    ARTIFICIAL_NUMBER
}

fn is_artificial_number(number: &u32) -> bool {
    *number == ARTIFICIAL_NUMBER
}

fn deserialize_number<'de, D: Deserializer<'de>>(deserializer: D) -> Result<u32, D::Error> {
    let number = i64::deserialize(deserializer)?;
    if number == -1 {
        return Ok(ARTIFICIAL_NUMBER);
    }
    u32::try_from(number).map_err(serde::de::Error::custom)
}

fn is_undefined(orientation: &LibraryOrientation) -> bool {
    *orientation == LibraryOrientation::Undefined
}

#[derive(Clone, Debug, Deserialize, Serialize)]
pub struct SequencingLibraryBase {
    #[serde(rename = "type")]
    library_type: LibraryType,
    #[serde(default, skip_serializing_if = "is_undefined")]
    orientation: LibraryOrientation,
    #[serde(
        default = "artificial_number",
        deserialize_with = "deserialize_number",
        skip_serializing_if = "is_artificial_number"
    )]
    number: u32,
    #[serde(rename = "left reads", default, skip_serializing_if = "Vec::is_empty")]
    left_paired_reads: Vec<PathBuf>,
    #[serde(rename = "right reads", default, skip_serializing_if = "Vec::is_empty")]
    right_paired_reads: Vec<PathBuf>,
    #[serde(
        rename = "interlaced reads",
        default,
        skip_serializing_if = "Vec::is_empty"
    )]
    interlaced_reads: Vec<PathBuf>,
    #[serde(
        rename = "merged reads",
        default,
        skip_serializing_if = "Vec::is_empty"
    )]
    merged_reads: Vec<PathBuf>,
    #[serde(
        rename = "single reads",
        default,
        skip_serializing_if = "Vec::is_empty"
    )]
    single_reads: Vec<PathBuf>,
    #[serde(rename = "aux", default, skip_serializing_if = "Vec::is_empty")]
    aux_reads: Vec<PathBuf>,
}

impl Default for SequencingLibraryBase {
    fn default() -> Self {
        Self {
            library_type: LibraryType::PairedEnd,
            orientation: LibraryOrientation::Fr,
            number: ARTIFICIAL_NUMBER,
            left_paired_reads: Vec::new(),
            right_paired_reads: Vec::new(),
            interlaced_reads: Vec::new(),
            merged_reads: Vec::new(),
            single_reads: Vec::new(),
            aux_reads: Vec::new(),
        }
    }
}

impl SequencingLibraryBase {
    pub fn library_type(&self) -> LibraryType {
        self.library_type
    }
    pub fn set_type(&mut self, kind: LibraryType) {
        self.library_type = kind;
    }
    pub fn orientation(&self) -> LibraryOrientation {
        self.orientation
    }
    pub fn set_orientation(&mut self, orientation: LibraryOrientation) {
        self.orientation = orientation;
    }
    pub fn number(&self) -> u32 {
        self.number
    }
    pub fn set_number(&mut self, number: u32) {
        self.number = number;
    }
    pub fn artificial(&self) -> bool {
        is_artificial_number(&self.number)
    }

    pub fn clear(&mut self) {
        self.left_paired_reads.clear();
        self.right_paired_reads.clear();
        self.interlaced_reads.clear();
        self.merged_reads.clear();
        self.single_reads.clear();
        self.aux_reads.clear();
    }

    pub fn update_relative_reads_filenames(&mut self, input_dir: &Path) {
        let reads = self
            .left_paired_reads
            .iter_mut()
            .chain(&mut self.right_paired_reads)
            .chain(&mut self.interlaced_reads)
            .chain(&mut self.merged_reads)
            .chain(&mut self.aux_reads)
            .chain(&mut self.single_reads);
        for path in reads {
            *path = input_dir.join(&*path);
        }
    }

    pub fn push_back_single(&mut self, reads: impl Into<PathBuf>) {
        self.single_reads.push(reads.into());
    }
    pub fn push_back_merged(&mut self, reads: impl Into<PathBuf>) {
        self.merged_reads.push(reads.into());
    }
    pub fn push_back_aux(&mut self, reads: impl Into<PathBuf>) {
        self.aux_reads.push(reads.into());
    }
    pub fn push_back_paired(&mut self, left: impl Into<PathBuf>, right: impl Into<PathBuf>) {
        self.left_paired_reads.push(left.into());
        self.right_paired_reads.push(right.into());
    }

    pub fn paired_reads(&self) -> impl ExactSizeIterator<Item = (&Path, &Path)> {
        self.left_paired_reads
            .iter()
            .zip(&self.right_paired_reads)
            .map(|(left, right)| (left.as_path(), right.as_path()))
    }

    pub fn interlaced_reads(&self) -> impl ExactSizeIterator<Item = &Path> {
        self.interlaced_reads.iter().map(PathBuf::as_path)
    }
    pub fn merged_reads(&self) -> impl ExactSizeIterator<Item = &Path> {
        self.merged_reads.iter().map(PathBuf::as_path)
    }
    pub fn aux_reads(&self) -> impl ExactSizeIterator<Item = &Path> {
        self.aux_reads.iter().map(PathBuf::as_path)
    }
    pub fn single_reads(&self) -> impl ExactSizeIterator<Item = &Path> {
        self.single_reads.iter().map(PathBuf::as_path)
    }

    pub fn reads(&self) -> impl Iterator<Item = &Path> {
        self.left_paired_reads
            .iter()
            .chain(&self.right_paired_reads)
            .chain(&self.interlaced_reads)
            .chain(&self.merged_reads)
            .chain(&self.single_reads)
            .map(PathBuf::as_path)
    }

    pub fn has_paired(&self) -> bool {
        debug_assert_eq!(self.left_paired_reads.len(), self.right_paired_reads.len());
        !self.left_paired_reads.is_empty() || !self.interlaced_reads.is_empty()
    }
    pub fn has_single(&self) -> bool {
        !self.single_reads.is_empty()
    }
    pub fn has_merged(&self) -> bool {
        !self.merged_reads.is_empty()
    }
    pub fn has_aux(&self) -> bool {
        !self.aux_reads.is_empty()
    }

    pub fn is_graph_constructable(&self) -> bool {
        matches!(
            self.library_type,
            LibraryType::PairedEnd
                | LibraryType::SingleReads
                | LibraryType::HqMatePairs
                | LibraryType::Clouds10x
        )
    }
    pub fn is_bwa_alignable(&self) -> bool {
        self.library_type == LibraryType::MatePairs
    }
    pub fn is_mismatch_correctable(&self) -> bool {
        self.is_graph_constructable()
    }
    pub fn is_paired(&self) -> bool {
        matches!(
            self.library_type,
            LibraryType::PairedEnd
                | LibraryType::MatePairs
                | LibraryType::HqMatePairs
                | LibraryType::Clouds10x
        )
    }
    pub fn is_single(&self) -> bool {
        self.library_type == LibraryType::SingleReads
    }
    pub fn is_mate_pair(&self) -> bool {
        matches!(
            self.library_type,
            LibraryType::MatePairs | LibraryType::HqMatePairs
        )
    }
    pub fn is_contig_type(kind: LibraryType) -> bool {
        matches!(
            kind,
            LibraryType::TrustedContigs
                | LibraryType::UntrustedContigs
                | LibraryType::PathExtendContigs
        )
    }
    pub fn is_long_read_type(kind: LibraryType) -> bool {
        matches!(
            kind,
            LibraryType::PacBioReads
                | LibraryType::SangerReads
                | LibraryType::NanoporeReads
                | LibraryType::TslReads
                | LibraryType::FlRnaReads
        )
    }
    pub fn is_full_length_rna_type(kind: LibraryType) -> bool {
        kind == LibraryType::FlRnaReads
    }
    pub fn is_contig_lib(&self) -> bool {
        Self::is_contig_type(self.library_type)
    }
    pub fn is_long_read_lib(&self) -> bool {
        Self::is_long_read_type(self.library_type)
    }
    pub fn is_full_length_rna_lib(&self) -> bool {
        Self::is_full_length_rna_type(self.library_type)
    }
    pub fn is_repeat_resolvable(&self) -> bool {
        self.is_paired() || self.is_long_read_lib() || self.is_contig_lib()
    }
    pub fn is_hybrid_lib(&self) -> bool {
        self.is_long_read_lib()
            || matches!(
                self.library_type,
                LibraryType::TrustedContigs | LibraryType::UntrustedContigs
            )
    }
    pub fn is_fl_lib(&self) -> bool {
        self.library_type == LibraryType::FlRnaReads
    }
    pub fn is_assembly_graph(&self) -> bool {
        self.library_type == LibraryType::AssemblyGraph
    }

    pub fn validate(&self) -> Result<(), &'static str> {
        use LibraryType::*;
        match self.library_type {
            PairedEnd | MatePairs | HqMatePairs | TellSeqReads | Clouds10x => {
                if self.left_paired_reads.len() != self.right_paired_reads.len() {
                    return Err("Left and right reads lists should have equal length");
                }
                if is_undefined(&self.orientation) {
                    return Err("Orientation for paired reads should be specified");
                }
            }
            SingleReads | PacBioReads | SangerReads | NanoporeReads | TslReads | TrustedContigs
            | UntrustedContigs | PathExtendContigs | FlRnaReads | AssemblyGraph => {
                if !self.left_paired_reads.is_empty()
                    || !self.right_paired_reads.is_empty()
                    || !self.interlaced_reads.is_empty()
                {
                    return Err("Paired reads should not be set for this library type");
                }
                if self.is_assembly_graph()
                    && (!self.merged_reads.is_empty() || self.single_reads.len() > 1)
                {
                    return Err("Only single assembly graph must be specified");
                }
            }
        }
        if self.library_type == TellSeqReads && self.aux_reads.len() != self.left_paired_reads.len()
        {
            return Err("Aux stream (with barcodes) must be specified for TellSeq reads");
        }
        Ok(())
    }
}

/// Describes whether the optional per-library YAML data is written.
pub trait LibraryMetadata: Default + DeserializeOwned + Serialize {
    fn omit_from_yaml(&self) -> bool {
        false
    }
}

impl LibraryMetadata for NoData {
    fn omit_from_yaml(&self) -> bool {
        true
    }
}

#[derive(Clone, Debug, Default, Deserialize, Serialize)]
#[serde(bound = "D: LibraryMetadata")]
pub struct SequencingLibrary<D = NoData> {
    #[serde(flatten)]
    base: SequencingLibraryBase,
    #[serde(default, skip_serializing_if = "LibraryMetadata::omit_from_yaml")]
    data: D,
}

impl<D> SequencingLibrary<D> {
    pub fn new(base: SequencingLibraryBase, data: D) -> Self {
        Self { base, data }
    }
    pub fn data(&self) -> &D {
        &self.data
    }
    pub fn data_mut(&mut self) -> &mut D {
        &mut self.data
    }
}

impl<D> Deref for SequencingLibrary<D> {
    type Target = SequencingLibraryBase;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}

impl<D> DerefMut for SequencingLibrary<D> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(transparent, bound = "D: LibraryMetadata")]
pub struct DataSet<D = NoData> {
    libraries: Vec<SequencingLibrary<D>>,
}

impl<D> Default for DataSet<D> {
    fn default() -> Self {
        Self {
            libraries: Vec::new(),
        }
    }
}

impl<D> DataSet<D> {
    pub fn clear(&mut self) {
        self.libraries.clear();
    }
    pub fn push_back(&mut self, library: SequencingLibrary<D>) {
        self.libraries.push(library);
    }
    pub fn lib_count(&self) -> usize {
        self.libraries.len()
    }
    pub fn libraries(&self) -> &[SequencingLibrary<D>] {
        &self.libraries
    }
    pub fn libraries_mut(&mut self) -> &mut [SequencingLibrary<D>] {
        &mut self.libraries
    }
    pub fn reads(&self) -> impl Iterator<Item = &Path> {
        self.libraries.iter().flat_map(|library| library.reads())
    }
    pub fn single_reads(&self) -> impl Iterator<Item = &Path> {
        self.libraries
            .iter()
            .flat_map(|library| library.single_reads())
    }
    pub fn paired_reads(&self) -> impl Iterator<Item = (&Path, &Path)> {
        self.libraries
            .iter()
            .flat_map(|library| library.paired_reads())
    }
}

impl<D: LibraryMetadata> DataSet<D> {
    pub fn from_path(filename: impl AsRef<Path>) -> io::Result<Self> {
        let mut dataset = Self::default();
        dataset.load(filename)?;
        Ok(dataset)
    }

    pub fn load(&mut self, filename: impl AsRef<Path>) -> io::Result<()> {
        let filename = filename.as_ref();
        let file = BufReader::new(File::open(filename)?);
        let mut libraries: Vec<SequencingLibrary<D>> =
            serde_yaml::from_reader(file).map_err(invalid_yaml)?;
        let input_dir = filename.parent().unwrap_or_else(|| Path::new(""));
        for (index, library) in libraries.iter_mut().enumerate() {
            library.validate().map_err(|error| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{}: library {index}: {error}", filename.display()),
                )
            })?;
            if library.artificial() {
                library.set_number(
                    u32::try_from(index)
                        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?,
                );
            }
            library.update_relative_reads_filenames(input_dir);
        }
        self.libraries = libraries;
        Ok(())
    }

    pub fn save(&self, filename: impl AsRef<Path>) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(filename)?);
        serde_yaml::to_writer(&mut writer, &self.libraries).map_err(invalid_yaml)?;
        writer.flush()
    }
}

fn invalid_yaml(error: serde_yaml::Error) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}

impl<D> Index<usize> for DataSet<D> {
    type Output = SequencingLibrary<D>;
    fn index(&self, index: usize) -> &Self::Output {
        &self.libraries[index]
    }
}

impl<D> IndexMut<usize> for DataSet<D> {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.libraries[index]
    }
}

impl<'a, D> IntoIterator for &'a DataSet<D> {
    type Item = &'a SequencingLibrary<D>;
    type IntoIter = std::slice::Iter<'a, SequencingLibrary<D>>;
    fn into_iter(self) -> Self::IntoIter {
        self.libraries.iter()
    }
}

impl<'a, D> IntoIterator for &'a mut DataSet<D> {
    type Item = &'a mut SequencingLibrary<D>;
    type IntoIter = std::slice::IterMut<'a, SequencingLibrary<D>>;
    fn into_iter(self) -> Self::IntoIter {
        self.libraries.iter_mut()
    }
}
