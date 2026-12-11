// Copyright (c) 2023-2026 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::Path};

use crate::common::{
    alignment::kmer_sequence_mapper::ShortKmerReadMapper,
    assembly_graph::core::graph::Graph,
    barcode_index::{
        barcode_index::FrameBarcodeIndex,
        barcode_index_builder::{FrameBarcodeIndexBuilder, downsample_barcode_index as downsample},
        barcode_info_extractor::FrameBarcodeIndexInfoExtractor,
    },
    io::{
        binary::io_base,
        dataset_support::{
            dataset_readers::{paired_easy_readers, tell_seq_easy_readers},
            read_converter::SequencingLibraryT,
        },
        reads::file_read_flags::FileReadFlags,
    },
    library::library_fwd::LibraryType,
    math::xmath,
};

pub fn construct_barcode_index(
    index: &mut FrameBarcodeIndex,
    library: &SequencingLibraryT,
    graph: &Graph,
    work_dir: &Path,
    threads: usize,
    frame_size: usize,
    mapping_k: u32,
    bin_load: bool,
    bin_save: bool,
) -> io::Result<()> {
    let path = work_dir.join("barcode_index");
    let core = graph.view().core();
    if bin_load {
        eprintln!("Loading barcode index");
        if !io_base::load(&path, index)? {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                "barcode_index.bmap is unavailable",
            ));
        }
        if graph.e_size() != index.size()
            || index.iter().any(|(edge, _)| !graph.contains_edge(edge))
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "barcode index edges do not match the assembly graph",
            ));
        }
    } else {
        const BARCODE_PREFIXES: &[&[u8]] = &[b"BC:Z:", b"BX:Z:"];
        let mapper = ShortKmerReadMapper::new(
            core,
            work_dir,
            mapping_k,
            ShortKmerReadMapper::DEFAULT_MIN_OCC,
        )?;
        let builder =
            FrameBarcodeIndexBuilder::new(core, &mapper, BARCODE_PREFIXES, frame_size, threads);
        if library.library_type() == LibraryType::TellSeqReads {
            eprintln!("Constructing from TellSeq library");
            let streams =
                tell_seq_easy_readers(library, false, 0, true, true, FileReadFlags::default())?;
            builder.construct_tell_seq_index(streams, index)?;
        } else {
            let streams =
                paired_easy_readers(library, false, 0, true, true, FileReadFlags::default())?;
            builder.construct_paired_index(streams, index)?;
        }
        eprintln!("Barcode index construction finished");
        if bin_save {
            eprintln!("Saving barcode index");
            io_base::save(&path, index)?;
        }
    }

    eprintln!("Barcode index size: {}", index.size());
    let extractor = FrameBarcodeIndexInfoExtractor::new(index, core);
    let total_reads: usize = graph
        .edges()
        .flat_map(|edge| extractor.barcode_iter(edge))
        .map(|(_, info)| info.get_count())
        .sum();
    eprintln!("{total_reads} total reads in the barcode index");
    Ok(())
}

pub fn downsample_barcode_index(
    graph: &Graph,
    index: &FrameBarcodeIndex,
    sampling_fraction: f64,
    seed: i32,
) -> io::Result<FrameBarcodeIndex> {
    if sampling_fraction < 0.0 || !xmath::ls(sampling_fraction, 1.0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "sampling fraction must be in [0, 1)",
        ));
    }
    Ok(downsample(
        graph.view().core(),
        index,
        sampling_fraction,
        seed,
    ))
}
