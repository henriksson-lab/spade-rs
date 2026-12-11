// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeMap, btree_map::Entry};
use std::fs::{File, create_dir_all};
use std::io::{self, BufWriter, Write};
use std::path::Path;

use flate2::{Compression, write::GzEncoder};

use crate::common::alignment::{
    sequence_mapper::BasicSequenceMapper, sequence_mapper_fwd::SequenceMapper,
};
use crate::common::io::{
    append_suffix,
    reads::{
        file_read_flags::FileReadFlags,
        io_helper::{PairedStream, paired_easy_stream},
        osequencestream::{FastqWriter, RecordWriter},
        paired_read::PairedRead,
        single_read::SingleRead,
    },
};
use crate::common::library::library_fwd::LibraryOrientation;
use crate::common::pipeline::{graph_pack::GraphPack, sequence_mapper_gp_api::mapper_instance};

use super::{
    annotation::EdgeAnnotation,
    formats::{BinId, BinSet},
};

type GzipWriter = GzEncoder<BufWriter<File>>;

struct PairedFastqOutput {
    left: GzipWriter,
    right: GzipWriter,
}

impl PairedFastqOutput {
    fn new(out_root: &Path, bin: &str, sample_name: &Path) -> io::Result<Self> {
        let out_dir = out_root.join(bin);
        create_dir_all(&out_dir)?;
        let open = |suffix| {
            let file = File::create(out_dir.join(append_suffix(sample_name, suffix)))?;
            Ok::<_, io::Error>(GzEncoder::new(BufWriter::new(file), Compression::default()))
        };
        Ok(Self {
            left: open("_1.fastq.gz")?,
            right: open("_2.fastq.gz")?,
        })
    }

    fn write(&mut self, read: &PairedRead) -> io::Result<()> {
        FastqWriter::write(&mut self.left, read.first())?;
        FastqWriter::write(&mut self.right, read.second())
    }

    fn close(self) -> io::Result<()> {
        let left = self.left.finish().and_then(|mut output| output.flush());
        let right = self.right.finish().and_then(|mut output| output.flush());
        left.and(right)
    }
}

pub struct ContigBinner<'a> {
    annotation: &'a EdgeAnnotation,
    out_root: &'a Path,
    sample_name: &'a Path,
    mapper: BasicSequenceMapper<'a>,
    bins_of_interest: BinSet,
    outputs: BTreeMap<BinId, PairedFastqOutput>,
}

impl<'a> ContigBinner<'a> {
    pub fn new(
        pack: &'a GraphPack,
        annotation: &'a EdgeAnnotation,
        out_root: &'a Path,
        sample_name: &'a Path,
        bins_of_interest: &[BinId],
    ) -> Self {
        Self {
            annotation,
            out_root,
            sample_name,
            mapper: mapper_instance(pack),
            bins_of_interest: bins_of_interest.iter().cloned().collect(),
            outputs: BTreeMap::new(),
        }
    }

    fn relevant_bins(&self, read: &SingleRead) -> BinSet {
        let path = self.mapper.map_read(read, false);
        self.annotation.relevant_bins(path.simple_path())
    }

    pub fn run(mut self, paired_reads: &mut PairedStream) -> io::Result<()> {
        let mut read = PairedRead::default();
        while !paired_reads.eof() {
            paired_reads.read(&mut read)?;
            let mut bins = self.relevant_bins(read.first());
            bins.extend(self.relevant_bins(read.second()));
            for bin in bins {
                if !self.bins_of_interest.is_empty() && !self.bins_of_interest.contains(&bin) {
                    continue;
                }
                let output = match self.outputs.entry(bin) {
                    Entry::Occupied(entry) => entry.into_mut(),
                    Entry::Vacant(entry) => {
                        let writer =
                            PairedFastqOutput::new(self.out_root, entry.key(), self.sample_name)?;
                        entry.insert(writer)
                    }
                };
                output.write(&read)?;
            }
        }
        for output in self.outputs.into_values() {
            output.close()?;
        }
        Ok(())
    }
}

pub fn bin_reads(
    pack: &GraphPack,
    out_root: &Path,
    sample: &Path,
    left: &Path,
    right: &Path,
    annotation: &EdgeAnnotation,
    bins_of_interest: &[BinId],
) -> io::Result<()> {
    let binner = ContigBinner::new(pack, annotation, out_root, sample, bins_of_interest);
    let mut reads = paired_easy_stream(
        left,
        right,
        false,
        0,
        true,
        true,
        LibraryOrientation::Fr,
        FileReadFlags::default(),
    )?;
    binner.run(&mut reads)?;
    reads.close()
}
