use std::io;
use std::path::Path;

use crate::common::alignment::bwa_polishing;
#[cfg(feature = "modern-aligners")]
use crate::common::alignment::{bwa_mem2, minibwa};

use super::config_struct::PolishingAligner;

/// Read files for a single alignment operation.
#[derive(Clone, Copy, Debug)]
pub enum ReadFiles<'a> {
    Single(&'a Path),
    Paired { left: &'a Path, right: &'a Path },
    Interlaced(&'a Path),
}

/// A loaded reference that can be used to align multiple samples or libraries.
pub struct PolishingIndex {
    index: Backend,
}

enum Backend {
    Bwa(bwa_polishing::ReferenceIndex),
    #[cfg(feature = "modern-aligners")]
    BwaMem2(bwa_mem2::ReferenceIndex),
    #[cfg(feature = "modern-aligners")]
    Minibwa(minibwa::ReferenceIndex),
}

impl PolishingIndex {
    /// Builds and loads the reference from a FASTA file.
    pub fn build(aligner: PolishingAligner, reference: &Path, threads: usize) -> io::Result<Self> {
        let threads = threads.max(1);
        let index = match aligner {
            PolishingAligner::Bwa => Backend::Bwa(bwa_polishing::ReferenceIndex::build(reference)?),
            #[cfg(feature = "modern-aligners")]
            PolishingAligner::BwaMem2 => {
                Backend::BwaMem2(bwa_mem2::ReferenceIndex::build(reference, threads)?)
            }
            #[cfg(feature = "modern-aligners")]
            PolishingAligner::Minibwa => {
                Backend::Minibwa(minibwa::ReferenceIndex::build(reference, threads)?)
            }
            #[cfg(not(feature = "modern-aligners"))]
            _ => {
                let _ = threads;
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "the selected polishing aligner requires the modern-aligners feature",
                ));
            }
        };
        Ok(Self { index })
    }

    /// Aligns the reads and writes SAM records to `output`.
    pub fn map(&mut self, input: ReadFiles<'_>, threads: usize, output: &Path) -> io::Result<()> {
        let single;
        let paired;
        let (reads, interlaced): (&[&Path], bool) = match input {
            ReadFiles::Single(path) => {
                single = [path];
                (&single, false)
            }
            ReadFiles::Paired { left, right } => {
                paired = [left, right];
                (&paired, false)
            }
            ReadFiles::Interlaced(path) => {
                single = [path];
                (&single, true)
            }
        };
        let threads = threads.max(1);
        match &mut self.index {
            Backend::Bwa(index) => index.map_files(reads, interlaced, threads, output),
            #[cfg(feature = "modern-aligners")]
            Backend::BwaMem2(index) => index.map_files(reads, interlaced, threads, output),
            #[cfg(feature = "modern-aligners")]
            Backend::Minibwa(index) => index.map_files(reads, interlaced, threads, output),
        }
    }
}
