// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::{
    alignment::{
        rna::{ss_coverage::SsCoverageSplitter, ss_coverage_filler::SsBinCoverageFiller},
        sequence_mapper_notifier::{MapLibBase, MapLibFunc},
    },
    configs::config_common::{InfoTree, load, load_child},
    io::dataset_support::read_converter::single_binary_readers,
    pipeline::{
        graph_pack_helpers::{detach_edge_index, ensure_basic_mapping},
        sequence_mapper_gp_api::mapper_instance,
        stage::{AssemblyStage, SavesPolicy},
    },
};

use super::construction::ConstructionContext;

#[derive(Clone, Copy, Default)]
pub struct SsEdgeSplit {
    pub enabled: bool,
    strand_specific: bool,
    bin_size: usize,
    min_edge_len: usize,
    min_edge_coverage: f64,
    coverage_margin: f64,
    min_flanking_coverage: f64,
}

impl SsEdgeSplit {
    pub fn is_enabled_for(&self, main_iteration: bool) -> bool {
        self.enabled && self.strand_specific && main_iteration
    }

    pub fn from_info(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Self> {
        let mut config = Self::default();
        for (index, tree) in std::iter::once(base).chain(overlays.iter()).enumerate() {
            let complete = index == 0;
            load_child(
                &mut config.strand_specific,
                tree,
                "strand_specificity",
                complete,
                |enabled, node, complete| load(enabled, node, "ss_enabled", complete),
            )?;
            load_child(
                &mut config,
                tree,
                "ss_coverage_splitter",
                complete,
                |config, node, complete| {
                    load(&mut config.enabled, node, "enabled", complete)?;
                    load(&mut config.bin_size, node, "bin_size", complete)?;
                    load(&mut config.min_edge_len, node, "min_edge_len", complete)?;
                    load(
                        &mut config.min_edge_coverage,
                        node,
                        "min_edge_coverage",
                        complete,
                    )?;
                    load(
                        &mut config.coverage_margin,
                        node,
                        "coverage_margin",
                        complete,
                    )?;
                    load(
                        &mut config.min_flanking_coverage,
                        node,
                        "min_flanking_coverage",
                        complete,
                    )
                },
            )?;
        }
        Ok(config)
    }
}

impl<C: ConstructionContext> AssemblyStage<C> for SsEdgeSplit {
    fn name(&self) -> &str {
        "Strand-specific Edge Spliting"
    }

    fn id(&self) -> &str {
        "ss_edge_splitting"
    }

    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        if !self.strand_specific {
            return Ok(());
        }
        let check_mapper = !context.launch_info().frugal;
        ensure_basic_mapping(context.graph_pack_mut(), check_mapper)?;
        let pack = context.graph_pack();
        let k = pack.k() as usize;
        let library = context
            .launch_info()
            .dataset
            .reads
            .libraries()
            .iter()
            .find(|lib| lib.is_graph_constructable() && lib.data().unmerged_read_length >= k);
        let Some(library) = library else {
            return Ok(());
        };

        let mut splitter = SsCoverageSplitter::new(
            &pack.graph,
            self.bin_size,
            self.min_edge_len,
            self.min_edge_coverage,
            self.coverage_margin,
            self.min_flanking_coverage,
        );
        let mut streams = single_binary_readers(library, false, true, 0)?;
        let mapper = mapper_instance(pack);
        let filler = SsBinCoverageFiller::new(&pack.graph, &mut splitter);
        MapLibFunc.map_single_seq(&[&filler], &mapper, &mut streams)?;
        drop(filler);

        let pack = context.graph_pack_mut();
        detach_edge_index(pack);
        pack.edge_index.clear();
        splitter.split_edges(&mut pack.graph);
        Ok(())
    }
}
