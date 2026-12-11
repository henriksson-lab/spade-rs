// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{collections::HashSet, io, path::Path};

use crate::common::{
    alignment::sequence_mapper_fwd::SequenceMapper,
    assembly_graph::core::{graph::EdgeId, graph_iterators::SmartEdgeSet},
    io::{
        dataset_support::dataset_readers::single_easy_reader,
        reads::{
            file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStream,
            single_read::SingleRead, wrapper_collection::FixingWrapper,
        },
    },
    library::library_fwd::LibraryType,
    pipeline::{
        assembly_context::AssemblyContext,
        graph_pack::GraphPack,
        graph_pack_helpers::ensure_basic_mapping,
        sequence_mapper_gp_api::mapper_instance,
        stage::{AssemblyStage, SavesPolicy},
    },
};

fn map_restricted_edges(
    pack: &GraphPack,
    reader: &mut ReadStream<'_, SingleRead>,
    edges: &mut HashSet<EdgeId>,
) -> io::Result<()> {
    let mapper = mapper_instance(pack);
    let mut read = SingleRead::default();
    while !reader.eof() {
        reader.read(&mut read)?;
        let mapping = mapper.map_sequence(&read.sequence(false), false);
        for &edge in mapping.simple_path() {
            edges.insert(edge);
            edges.insert(pack.graph.conjugate_edge(edge));
        }
    }
    Ok(())
}

fn map_restricted_edges_from_file(pack: &mut GraphPack, filename: &Path) -> io::Result<()> {
    let source = FileReadStream::new(filename, FileReadFlags::default())?;
    let mut reader = ReadStream::new(FixingWrapper::new(ReadStream::new(source)));
    let mut edges = HashSet::new();
    map_restricted_edges(pack, &mut reader, &mut edges)?;
    pack.restricted_edges = Some(SmartEdgeSet::new(&mut pack.graph, edges));
    Ok(())
}

fn map_restricted_edges_from_trusted_contigs(context: &mut AssemblyContext) -> io::Result<()> {
    let pack = &mut context.pack;
    pack.set_attached(pack.kmer_mapper_handler(), true);
    ensure_basic_mapping(pack, !context.launch.frugal)?;
    let mut edges = HashSet::new();
    for lib in context.launch.dataset.reads.libraries() {
        if lib.library_type() == LibraryType::TrustedContigs {
            let mut reader = single_easy_reader(lib, false, false, true, FileReadFlags::default())?;
            map_restricted_edges(pack, &mut reader, &mut edges)?;
        }
    }
    pack.restricted_edges = Some(SmartEdgeSet::new(&mut pack.graph, edges));
    Ok(())
}

pub struct RestrictedEdgesFilling {
    sewage: bool,
}

impl RestrictedEdgesFilling {
    pub fn new(sewage: bool) -> Self {
        Self { sewage }
    }

    pub fn execute(&self, context: &mut AssemblyContext) -> io::Result<()> {
        if self.sewage {
            map_restricted_edges_from_trusted_contigs(context)?;
        }
        let filename = context
            .launch
            .output_dir
            .join("temp_anti/restricted_edges.fasta");
        if filename.try_exists()? {
            map_restricted_edges_from_file(&mut context.pack, &filename)?;
        }
        Ok(())
    }
}

impl AssemblyStage<AssemblyContext> for RestrictedEdgesFilling {
    fn name(&self) -> &str {
        "Restricted Edges Filling"
    }

    fn id(&self) -> &str {
        "restricted_edges_filling"
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        self.execute(context)
    }
}
