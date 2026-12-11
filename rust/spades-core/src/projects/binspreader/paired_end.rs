// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::Path};

use crate::common::{
    alignment::{kmer_sequence_mapper::ShortKmerReadMapper, sequence_mapper_notifier::MapLibFunc},
    assembly_graph::core::graph::Graph,
    io::{
        binary::{io_base::IoBase, paired_index::PairedIndexIo},
        dataset_support::read_converter::{ReadConverter, SequencingLibraryT},
        reads::file_read_flags::FileReadFlags,
    },
    paired_info::{
        index_point::{DeWeight, IndexPoint},
        paired_info::UnclusteredPairedInfoIndex,
        paired_info_utils::fill_paired_index,
    },
};

use super::link_index::LinkIndex;

pub fn fill_paired_end_links(
    links: &mut LinkIndex<'_>,
    library: &mut SequencingLibraryT,
    graph: &Graph,
    work_dir: &Path,
    threads: usize,
    bin_load: bool,
    bin_save: bool,
) -> io::Result<()> {
    if !bin_load || !ReadConverter::load_lib_if_exists(library)? {
        ReadConverter::convert_to_binary_with_threads(
            library,
            FileReadFlags::default(),
            None,
            threads,
        )?;
    }

    let mut index = UnclusteredPairedInfoIndex::new();
    let index_path = work_dir.join("paired_index");
    let core = graph.view().core();
    let mut codec = PairedIndexIo::for_graph(core);
    if bin_load {
        eprintln!("Loading paired-end information");
        if !codec.load(&index_path, &mut index)? {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                "paired_index.prd is unavailable",
            ));
        }
    } else {
        let mapper = ShortKmerReadMapper::new(
            core,
            work_dir,
            ShortKmerReadMapper::DEFAULT_K,
            ShortKmerReadMapper::DEFAULT_MIN_OCC,
        )?;
        fill_paired_index(
            graph,
            &MapLibFunc,
            &mapper,
            library,
            &mut index,
            None,
            0,
            u32::MAX,
            true,
            threads,
        )?;
        if bin_save {
            eprintln!("Saving paired-end information");
            codec.save(&index_path, &index)?;
        }
    }

    for first in graph.edges() {
        for (second, histogram) in index.get_half(core, first).iter() {
            assert_eq!(histogram.size(), 1);
            let opposite = graph.conjugate_edge(second);
            if first == second || second > opposite {
                continue;
            }

            let mut weight = DeWeight::default();
            for (source, target) in [
                (first, second),
                (first, opposite),
                (second, first),
                (opposite, first),
            ] {
                if let Some(point) = index.get(core, source, target).iter().next() {
                    weight += f64::from(point.weight());
                }
            }
            links.add(first, second, weight.into());
        }
    }

    Ok(())
}
