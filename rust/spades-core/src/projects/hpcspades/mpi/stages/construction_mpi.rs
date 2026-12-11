// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, rc::Rc, thread};

use crate::common::{
    assembly_graph::graph_support::coverage_filling::fill_coverage_and_flanking_from_phm,
    configs::launch_info::PipelineType,
    io::reads::read_stream_vector::ReadStreamList,
    kmer_index::{
        kmer_mph::{
            kmer_index::KmerIndex, kmer_index_builder::KmerDiskStorage,
            kmer_splitters::SplitterRead,
        },
        ph_map::coverage_hash_map_builder::{CoverageHashMapBuilder, CoverageMap},
    },
    pipeline::{
        assembly_context::AssemblyContext,
        graph_pack_helpers::detach_edge_index,
        stage::{AssemblyStage, StagePhase},
    },
    sequence::rtseq::RtSeq,
    stages::construction::{
        ConstructionConfig, ConstructionPhase, ConstructionStorage, temp_merge_read_streams,
    },
};

use super::super::{
    assembly_graph::construction::{
        debruijn_graph_constructor_mpi::construct_graph_mpi,
        early_simplification_mpi::{clip_tips_mpi, remove_at_edges_and_tips_mpi},
    },
    kmer_index::{
        extension_index::kmer_extension_index_builder_mpi::{
            DeBruijnExtensionIndexBuilderMpi, count_kpomers_mpi,
        },
        kmer_mph::kmer_index_builder_mpi::KmerIndexBuilderMpi,
    },
    pipeline::{mpi_stage::MpiCompositeStage, partask_mpi::World},
};

fn collect_kmer_coverage_mpi<R: SplitterRead>(
    world: &World,
    storage: &mut KmerDiskStorage<RtSeq>,
    streams: &mut ReadStreamList<'_, R>,
    threads: usize,
) -> io::Result<CoverageMap> {
    let mut k = if world.master() { storage.k() } else { 0 };
    world.broadcast(&mut k, 0)?;
    let mut phm = KmerIndex::new();
    KmerIndexBuilderMpi::new(world, threads).build_index_mpi(&mut phm, storage, false)?;
    let mut coverage = CoverageMap::with_index(k, phm);
    let mut local_streams: Vec<_> = streams
        .iter_mut()
        .skip(world.world_rank())
        .step_by(world.world_size())
        .collect();
    let chunk_size = local_streams.len().div_ceil(threads).max(1);
    let (index, values) = coverage.split_atomic_values();
    let collected = thread::scope(|scope| {
        let jobs: Vec<_> = local_streams
            .chunks_mut(chunk_size)
            .map(|streams| {
                scope.spawn(move || {
                    for stream in streams {
                        stream.reset()?;
                        CoverageHashMapBuilder.fill_coverage_from_stream(stream, index, values)?;
                    }
                    Ok::<_, io::Error>(())
                })
            })
            .collect();
        for job in jobs {
            job.join()
                .map_err(|_| io::Error::other("MPI coverage counter panicked"))??;
        }
        Ok(())
    });
    world.agree(collected)?;
    world.allreduce_coverage(coverage.values_mut())?;
    Ok(coverage)
}

pub fn construction_mpi(
    world: Rc<World>,
    params: ConstructionConfig,
    mode: PipelineType,
) -> impl AssemblyStage<AssemblyContext> {
    let init_world = Rc::clone(&world);
    let mut stage = MpiCompositeStage::new(
        Rc::clone(&world),
        "de Bruijn graph construction",
        "construction",
        move |context, _| {
            ConstructionStorage::init_with_stream_count(
                context,
                params,
                init_world.overall_num_threads(context.launch.max_threads)?,
            )
        },
        |_, _| Ok(()),
    );
    let mut add = |phase| {
        stage.add(ConstructionPhaseMpi {
            world: Rc::clone(&world),
            phase,
        });
    };
    if params.read_cov_threshold != 0 {
        add(ConstructionPhase::CoverageFilter);
    }
    add(ConstructionPhase::KmerCounting);
    add(ConstructionPhase::ExtensionIndexBuilder);
    if matches!(mode, PipelineType::Rna | PipelineType::Rnaviral) {
        add(ConstructionPhase::EarlyAtClipper);
    }
    if params.early_tip_clipper && !params.gap_closer_enable {
        add(ConstructionPhase::EarlyTipClipper);
    }
    add(ConstructionPhase::GraphCondenser);
    add(ConstructionPhase::PhmCoverageFiller);
    stage
}

struct ConstructionPhaseMpi {
    world: Rc<World>,
    phase: ConstructionPhase,
}

impl StagePhase<AssemblyContext, ConstructionStorage> for ConstructionPhaseMpi {
    fn name(&self) -> &str {
        match self.phase {
            ConstructionPhase::GraphCondenser => "Condensing graph (MPI)",
            _ => <ConstructionPhase as StagePhase<AssemblyContext, ConstructionStorage>>::name(
                &self.phase,
            ),
        }
    }

    fn id(&self) -> &str {
        match self.phase {
            ConstructionPhase::GraphCondenser => "graph_condensing_mpi",
            _ => <ConstructionPhase as StagePhase<AssemblyContext, ConstructionStorage>>::id(
                &self.phase,
            ),
        }
    }

    fn distributed(&self) -> bool {
        true
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        storage: &mut ConstructionStorage,
        start: Option<&str>,
    ) -> io::Result<()> {
        let world = &self.world;
        let threads = context.launch.max_threads.max(1);
        match self.phase {
            ConstructionPhase::CoverageFilter => {
                // All ranks need the same filter before splitting the reader lanes.
                self.phase.run(context, storage, start)?;
            }
            ConstructionPhase::KmerCounting => {
                let mut streams = temp_merge_read_streams(
                    &mut storage.read_streams,
                    &mut storage.contigs_streams,
                );
                storage.kmers = Some(count_kpomers_mpi(
                    world,
                    storage.workdir.clone(),
                    storage.k,
                    &mut streams,
                    threads,
                    storage.params.read_buffer_size,
                )?);
            }
            ConstructionPhase::ExtensionIndexBuilder => {
                let kmers = storage.kmers.as_ref().expect("MPI k-mer counting phase");
                let builder = DeBruijnExtensionIndexBuilderMpi::new(world);
                storage.extension = Some(builder.build_extension_index_from_kpomers_mpi(
                    storage.workdir.clone(),
                    storage.k,
                    kmers,
                    threads,
                    storage.params.read_buffer_size,
                )?);
            }
            ConstructionPhase::EarlyAtClipper => {
                let index = storage
                    .extension
                    .as_mut()
                    .expect("MPI extension index phase");
                remove_at_edges_and_tips_mpi(world, index, threads)?;
            }
            ConstructionPhase::EarlyTipClipper => {
                let bound = storage.params.early_tip_length_bound.unwrap_or_else(|| {
                    context.launch.dataset.read_length.saturating_sub(storage.k)
                });
                let index = storage
                    .extension
                    .as_mut()
                    .expect("MPI extension index phase");
                clip_tips_mpi(world, index, bound, threads)?;
            }
            ConstructionPhase::GraphCondenser => {
                detach_edge_index(&mut context.pack);
                let index = storage
                    .extension
                    .as_ref()
                    .expect("MPI extension index phase");
                construct_graph_mpi(
                    world,
                    &mut context.pack.graph,
                    index,
                    storage.params.keep_perfect_loops,
                    threads,
                )?;
            }
            ConstructionPhase::PhmCoverageFiller => {
                let kmers = storage.kmers.as_mut().expect("MPI k-mer counting phase");
                let coverage =
                    collect_kmer_coverage_mpi(world, kmers, &mut storage.read_streams, threads)?;
                let pack = &mut context.pack;
                fill_coverage_and_flanking_from_phm(
                    &coverage,
                    &mut pack.graph,
                    &pack.flanking_coverage,
                    threads,
                );
                let mut histogram = Vec::new();
                for &count in coverage.values().iter().filter(|&&count| count != 0) {
                    let count = count as usize;
                    if histogram.len() < count {
                        histogram.resize(count, 0);
                    }
                    histogram[count - 1] += 2;
                }
                pack.genomic_info.set_cov_histogram(histogram);
            }
        }
        Ok(())
    }
}
