// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    env,
    ffi::{OsStr, OsString},
    fmt::Write as _,
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    thread,
};

use crate::common::alignment::{
    edge_index::EdgeIndex,
    kmer_mapper::KmerMapper,
    sequence_mapper::{BasicSequenceMapper, ReadPathFinder},
    sequence_mapper_fwd::SequenceMapper,
};
use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph},
    index::edge_position_index::PositionGraph,
    paths::mapping_path::MappingPath,
};
use crate::common::io::{
    reads::{
        file_read_flags::FileReadFlags,
        file_reader::FileReadStream,
        read_stream::{ReadStream, ReadStreamSource},
        single_read::SingleRead,
        wrapper_collection::FixingWrapper,
    },
    utils::{
        edge_namer::{CanonicalEdgeHelper, map_naming_f},
        id_mapper::IdMapper,
    },
};
use crate::common::utils::filesystem::temporary::make_temp_dir;

use super::align_longreads::load_graph;

pub const USAGE: &str =
    "form_truealignments <K> <saves path> <long reads file (fasta)> <output-prefix>";

pub struct Arguments {
    pub kmer: u32,
    pub saves_path: PathBuf,
    pub reads_fasta: PathBuf,
    pub output_prefix: PathBuf,
}

#[derive(Default)]
pub struct ReadMappingStr {
    pub path_str: String,
    pub pathlen_str: String,
    pub edgelen_str: String,
    pub str: String,
    pub hits_num: usize,
    pub paths_num: usize,
    pub mapped: bool,
}

impl ReadMappingStr {
    pub fn new(hits_num: usize, paths_num: usize) -> Self {
        Self {
            hits_num,
            paths_num,
            ..Self::default()
        }
    }
}

pub struct KmerAligner<'a, 'n> {
    graph: &'a Graph,
    edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
    mapper: BasicSequenceMapper<'a>,
    output_file: BufWriter<File>,
}

impl<'a, 'n> KmerAligner<'a, 'n> {
    pub fn new(
        graph: &'a Graph,
        edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
        output_prefix: &Path,
        mapper: BasicSequenceMapper<'a>,
    ) -> io::Result<Self> {
        let mut output_name = output_prefix.as_os_str().to_os_string();
        output_name.push(".tsv");
        Ok(Self {
            graph,
            edge_namer,
            mapper,
            output_file: BufWriter::new(File::create(output_name)?),
        })
    }

    pub fn align_read(&self, read: &SingleRead) -> ReadMappingStr {
        let (mapping, path) = Self::find_read_path(self.graph, &self.mapper, read);
        self.format_read_mapping(read, &mapping, &path)
    }

    fn find_read_path(
        graph: &PositionGraph,
        mapper: &BasicSequenceMapper<'_>,
        read: &SingleRead,
    ) -> (MappingPath<EdgeId>, Vec<EdgeId>) {
        let mapping = mapper.map_read(read, false);
        let path = ReadPathFinder::new(graph, true, 70).find_read_path(&mapping);
        (mapping, path)
    }

    fn format_read_mapping(
        &self,
        read: &SingleRead,
        mapping: &MappingPath<EdgeId>,
        path: &[EdgeId],
    ) -> ReadMappingStr {
        eprintln!("Read {}.", String::from_utf8_lossy(read.name()));
        if mapping.empty() || path.is_empty() {
            eprintln!(
                "Read {} wasn't aligned",
                String::from_utf8_lossy(read.name())
            );
        }

        let indices = self.check_path_consistency(path, mapping);
        let mut result = ReadMappingStr::new(path.len(), mapping.size());
        if indices.is_empty() {
            return result;
        }
        let mut j = 0;
        let mut length_before = 0;
        for i in 0..path.len() {
            if !self.form_mapping_string(
                path,
                &indices,
                mapping,
                i,
                &mut j,
                &mut length_before,
                &mut result,
            ) {
                return result;
            }
        }
        result.mapped = result.str.len() == read.get_sequence_string().len();
        result
    }

    pub fn print(&mut self, read: &SingleRead, mapping: &ReadMappingStr) -> io::Result<()> {
        self.output_file.write_all(read.name())?;
        writeln!(
            self.output_file,
            "\t{}\t{}\t{}\t{}\t{}\t{}",
            read.get_sequence_string().len(),
            mapping.hits_num,
            mapping.path_str,
            mapping.pathlen_str,
            mapping.edgelen_str,
            mapping.str,
        )
    }

    fn str_id(&self, edge: EdgeId) -> String {
        self.edge_namer.edge_orientation_string(edge, "")
    }

    pub fn is_canonical(&self, edge: EdgeId) -> bool {
        self.edge_namer.is_canonical(edge)
    }

    pub fn canonical(&self, edge: EdgeId) -> EdgeId {
        self.edge_namer.canonical(edge)
    }

    fn check_path_consistency(&self, path: &[EdgeId], mapping: &MappingPath<EdgeId>) -> Vec<usize> {
        let mut indices = Vec::new();
        let mut j = 0;
        let mut length_before = 0;

        for (i, &edge) in path.iter().enumerate() {
            if i > 0 && self.graph.edge_end(path[i - 1]) != self.graph.edge_start(edge) {
                return Vec::new();
            }

            if let Some((mapped, range)) = mapping.get(j)
                && mapped == edge
                && length_before == range.initial_range.start_pos
            {
                indices.push(i);
                j += 1;
                length_before = range.initial_range.end_pos;
            } else {
                length_before += self.graph.edge_length(edge);
            }
        }

        if j != mapping.size() {
            return Vec::new();
        }
        indices
    }

    fn form_mapping_string(
        &self,
        path: &[EdgeId],
        indices: &[usize],
        mapping: &MappingPath<EdgeId>,
        i: usize,
        j: &mut usize,
        length_before: &mut usize,
        result: &mut ReadMappingStr,
    ) -> bool {
        let edge = path[i];
        let length = self.graph.edge_length(edge);
        let mut mapping_start = 0;
        let mut mapping_end = length;
        let mut initial_start = *length_before;
        let mut initial_end = *length_before + length;
        if indices.get(*j) == Some(&i) {
            let (_, range) = mapping
                .get(*j)
                .expect("path indices refer to existing mappings");
            let tail = if *j + 1 == indices.len() {
                self.graph.k() as usize
            } else {
                0
            };
            mapping_start = range.mapped_range.start_pos;
            mapping_end = range.mapped_range.end_pos + tail;
            initial_start = range.initial_range.start_pos;
            initial_end = range.initial_range.end_pos + tail;
            if i > 0
                && i + 1 < path.len()
                && (mapping_end - mapping_start != initial_end - initial_start
                    || mapping_end - mapping_start != length)
            {
                return false;
            }
            *j += 1;
        }
        *length_before += length;
        write!(
            result.path_str,
            "{} ({mapping_start},{mapping_end}) [{initial_start},{initial_end}], ",
            self.str_id(edge),
        )
        .expect("formatting into String");
        write!(result.pathlen_str, "{},", mapping_end - mapping_start)
            .expect("formatting into String");
        write!(result.edgelen_str, "{length},").expect("formatting into String");
        result.str.push_str(
            &self
                .graph
                .edge_nucls(edge)
                .subseq(mapping_start, mapping_end)
                .str(),
        );
        true
    }

    fn align_batch(&mut self, reads: &[SingleRead]) -> io::Result<()> {
        const NUM_THREADS: usize = 16;
        let graph = self.graph.view().core();
        let mapper = &self.mapper;
        let chunk_size = reads.len().div_ceil(NUM_THREADS).max(1);
        let mappings = thread::scope(|scope| {
            let workers: Vec<_> = reads
                .chunks(chunk_size)
                .map(|chunk| {
                    scope.spawn(move || {
                        chunk
                            .iter()
                            .map(|read| Self::find_read_path(graph, mapper, read))
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            workers
                .into_iter()
                .map(|worker| {
                    worker
                        .join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic))
                })
                .collect::<Vec<_>>()
        });

        for (read, (mapping, path)) in reads.iter().zip(mappings.into_iter().flatten()) {
            let result = self.format_read_mapping(read, &mapping, &path);
            if result.mapped {
                self.print(read, &result)?;
            }
        }
        Ok(())
    }
}

pub fn launch(args: &Arguments) -> io::Result<()> {
    let tmp_dir = make_temp_dir(&env::current_dir()?, "tmp")?;
    let mut graph = Graph::new(args.kmer);
    let mut names = IdMapper::default();
    load_graph(&args.saves_path, &mut graph, &mut names)?;

    let kmer_mapper = KmerMapper::new(&graph);
    let edge_index = EdgeIndex::with_threads(tmp_dir.path(), 1);
    edge_index.refill(&graph)?;
    let mapper = BasicSequenceMapper::new(&graph, &edge_index, &kmer_mapper, true);
    eprintln!("Loaded graph with {} vertices", graph.size());

    let reader = FileReadStream::new(&args.reads_fasta, FileReadFlags::default())?;
    let mut reads_stream = FixingWrapper::new(ReadStream::new(reader));
    let edge_namer = CanonicalEdgeHelper::new(&graph, map_naming_f(&names, None));
    let mut aligner = KmerAligner::new(&graph, &edge_namer, &args.output_prefix, mapper)?;
    let mut reads = Vec::with_capacity(4096);
    while !reads_stream.eof() {
        reads.clear();
        while reads.len() < reads.capacity() && !reads_stream.eof() {
            let mut read = SingleRead::default();
            reads_stream.read(&mut read)?;
            reads.push(read);
        }
        aligner.align_batch(&reads)?;
    }
    aligner.output_file.flush()
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Arguments>> {
    let Some(kmer) = args.next() else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected k-mer size",
        ));
    };
    if kmer == OsStr::new("--help") || kmer == OsStr::new("-h") {
        return Ok(None);
    }
    let kmer = kmer
        .to_str()
        .and_then(|value| value.parse::<u32>().ok())
        .filter(|&value| value > 0)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid k-mer size"))?;
    let mut next_path = |what| {
        args.next()
            .map(PathBuf::from)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, what))
    };
    Ok(Some(Arguments {
        kmer,
        saves_path: next_path("missing graph path")?,
        reads_fasta: next_path("missing long reads FASTA")?,
        output_prefix: next_path("missing output prefix")?,
    }))
}

pub fn run(args: Arguments) -> io::Result<()> {
    eprintln!("Load graph from {}", args.saves_path.display());
    eprintln!("Load long reads from {}", args.reads_fasta.display());
    launch(&args)
}
