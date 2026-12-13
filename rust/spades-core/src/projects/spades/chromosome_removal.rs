// All rights reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{cell::RefCell, io, rc::Rc};

use crate::common::assembly_graph::core::basic_graph_stats::{
    AvgCoverageCounter, CumulativeLengthCounter, nx,
};
use crate::common::configs::launch_info::PipelineType;
use crate::common::modules::chromosome_remover::{ChromosomeRemover, PlasmidConfig};
use crate::common::pipeline::{
    assembly_context::AssemblyContext,
    stage::{AssemblyStage, SavesPolicy},
};

use super::contig_output_stage::PlasmidOutputState;

pub struct ChromosomeRemoval {
    ext_limit: usize,
    config: PlasmidConfig,
    state: Rc<RefCell<PlasmidOutputState>>,
}

impl ChromosomeRemoval {
    pub fn new(
        ext_limit: usize,
        config: PlasmidConfig,
        state: Rc<RefCell<PlasmidOutputState>>,
    ) -> Self {
        Self {
            ext_limit,
            config,
            state,
        }
    }
}

impl AssemblyStage<AssemblyContext> for ChromosomeRemoval {
    fn name(&self) -> &str {
        "Chromosome Removal"
    }

    fn id(&self) -> &str {
        "chromosome_removal"
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        eprintln!(
            "Starting chromosomal removal procedure, external coverage limit set to {}, there are {} vertices in graph",
            self.ext_limit,
            context.pack.graph.size(),
        );
        let launch = &mut context.launch;
        let mut remover = ChromosomeRemover::new(
            &mut context.pack,
            self.ext_limit,
            &self.config,
            &launch.output_dir,
        );
        let mut state = self.state.borrow_mut();
        if launch.mode == PipelineType::Metaextrachromosomal {
            let PlasmidOutputState {
                used_edges,
                paths,
                forbidden_vertices,
            } = &mut *state;
            remover.run_meta_pipeline(
                launch.dataset.reads.lib_count(),
                used_edges,
                forbidden_vertices,
                paths,
            )?;
        } else {
            remover.run_isolated_pipeline()?;
            state.forbidden_vertices = Some(Default::default());
        }

        let graph = &context.pack.graph;
        launch.dataset.average_coverage = AvgCoverageCounter::new(graph, 0).count();
        eprintln!("After chromosome removal:");
        eprintln!("  Average coverage = {}", launch.dataset.average_coverage);
        eprintln!(
            "  Total length = {}",
            CumulativeLengthCounter::new(graph, 0).count(true)
        );
        eprintln!("  Median edge length: {}", nx(graph, 50.0));
        eprintln!("  Edges: {}", graph.e_size());
        eprintln!("  Vertices: {}", graph.size());
        Ok(())
    }
}
