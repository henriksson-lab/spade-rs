// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::io::{self, BufRead, Write};
use std::sync::{Arc, RwLock};
use std::thread;

use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::core::{
    action_handlers::{ActionHandler, GraphActionHandler},
    debruijn_data::DeBruijnDataMaster,
    graph::{EdgeId, Graph},
    observable_graph::HandlerId,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::io::format_general_float;
use crate::common::io::reads::{read_stream::ReadStream, read_stream_vector::ReadStreamList};
use crate::common::io::utils::edge_namer::EdgeNamingF;
use crate::common::kmer_index::kmer_counting::KmerCountingRead;
use crate::common::math::xmath;
use crate::common::toolchain::edge_label_helper::EdgeLabelHelper;

type RawAbundanceVector = Vec<usize>;
pub type AbundanceVector = Vec<f64>;
type Profiles = BTreeMap<EdgeId, RawAbundanceVector>;

#[derive(Clone)]
pub struct EdgeProfileStorage {
    sample_count: usize,
    profiles: Arc<RwLock<Profiles>>,
}

impl EdgeProfileStorage {
    pub fn new(sample_count: usize) -> Self {
        Self {
            sample_count,
            profiles: Arc::new(RwLock::new(BTreeMap::new())),
        }
    }

    pub fn attach(&self, graph: &mut Graph) -> HandlerId {
        graph.add_action_handler(GraphActionHandler::new("EdgeProfileStorage", self.clone()))
    }

    pub fn sample_cnt(&self) -> usize {
        self.sample_count
    }

    fn normalize(profile: &[usize], length: usize) -> AbundanceVector {
        profile
            .iter()
            .map(|&value| value as f64 / length as f64)
            .collect()
    }

    fn add(profile: &mut [usize], other: &[usize]) {
        for (total, &value) in profile.iter_mut().zip(other) {
            *total = total.wrapping_add(value);
        }
    }

    fn multiply_escape_zero(profile: &[f64], factor: usize) -> RawAbundanceVector {
        profile
            .iter()
            .map(|&value| {
                let raw = xmath::round(value * factor as f64) as usize;
                if raw == 0 && xmath::gr(value, 0.0) {
                    1
                } else {
                    raw
                }
            })
            .collect()
    }

    fn load_abundance_vector<'a>(
        &self,
        values: impl Iterator<Item = &'a str>,
    ) -> io::Result<AbundanceVector> {
        let profile: Vec<f64> = values
            .take(self.sample_count)
            .map(|value| value.parse::<f64>())
            .collect::<Result<_, _>>()
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
        if profile.len() != self.sample_count
            || profile
                .iter()
                .any(|value| !value.is_finite() || *value < 0.0)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "expected {} finite, nonnegative abundance values",
                    self.sample_count
                ),
            ));
        }
        Ok(profile)
    }

    fn fill_sample(
        stream: &mut ReadStream<'_, impl KmerCountingRead>,
        mapper: &dyn SequenceMapper,
    ) -> io::Result<BTreeMap<EdgeId, usize>> {
        let mut sample = BTreeMap::new();
        let mut read = Default::default();
        while !stream.eof() {
            stream.read(&mut read)?;
            let mapping = mapper.map_sequence(&read.counting_sequence(), false);
            for (edge, range) in &mapping {
                let count = sample.entry(edge).or_insert(0_usize);
                *count = count.wrapping_add(range.mapped_range.size());
            }
        }
        Ok(sample)
    }

    pub fn fill<R: KmerCountingRead + Send>(
        &self,
        graph: &Graph,
        streams: &mut ReadStreamList<'_, R>,
        mapper: &dyn SequenceMapper,
    ) -> io::Result<()> {
        let workers = thread::available_parallelism().map_or(1, usize::from);
        self.fill_with_threads(graph, streams, mapper, workers)
    }

    pub fn fill_with_threads<R: KmerCountingRead + Send>(
        &self,
        graph: &Graph,
        streams: &mut ReadStreamList<'_, R>,
        mapper: &dyn SequenceMapper,
        workers: usize,
    ) -> io::Result<()> {
        if streams.size() < self.sample_count {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected one read stream per sample",
            ));
        }
        if workers == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "worker count must be positive",
            ));
        }
        let mut profiles: Profiles = graph
            .edges()
            .map(|edge| (edge, vec![0; self.sample_count]))
            .collect();
        let mut streams: Vec<_> = streams.iter_mut().take(self.sample_count).collect();
        let mut sample_index = 0;
        for batch in streams.chunks_mut(workers) {
            thread::scope(|scope| {
                let tasks: Vec<_> = batch
                    .iter_mut()
                    .map(|stream| scope.spawn(move || Self::fill_sample(stream, mapper)))
                    .collect();
                for task in tasks {
                    for (edge, count) in task.join().expect("profile worker panicked")? {
                        if let Some(profile) = profiles.get_mut(&edge) {
                            profile[sample_index] = count;
                        } else {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("profile mapped to unknown edge {edge}"),
                            ));
                        }
                    }
                    sample_index += 1;
                }
                Ok(())
            })?;
        }
        *self.profiles.write().expect("profiles lock") = profiles;
        Ok(())
    }

    pub fn profile(&self, graph: &PositionGraph, edge: EdgeId) -> io::Result<AbundanceVector> {
        self.profiles
            .read()
            .expect("profiles lock")
            .get(&edge)
            .map(|profile| Self::normalize(profile, graph.edge_length(edge)))
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("missing profile for edge {edge}"),
                )
            })
    }

    pub fn save(
        &self,
        graph: &Graph,
        output: &mut impl Write,
        edge_namer: EdgeNamingF<'_>,
    ) -> io::Result<()> {
        for edge in graph.canonical_edges() {
            write!(output, "{}\t", edge_namer(graph, edge))?;
            for value in self.profile(graph, edge)? {
                write!(output, "{}\t", format_general_float(value))?;
            }
            writeln!(output)?;
        }
        Ok(())
    }

    pub fn load(
        &self,
        graph: &Graph,
        input: impl BufRead,
        labels: &EdgeLabelHelper,
        check_consistency: bool,
    ) -> io::Result<()> {
        let mut profiles = self.profiles.write().expect("profiles lock");
        for line in input.lines() {
            let line = line?;
            let mut fields = line.split_whitespace();
            let label = fields.next().unwrap_or_default();
            let edge = labels.edge(graph, label).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("unknown edge label {label:?}"),
                )
            })?;
            let abundances = self.load_abundance_vector(fields)?;
            let profile = Self::multiply_escape_zero(&abundances, graph.edge_length(edge));
            let conjugate = graph.conjugate_edge(edge);
            if edge != conjugate {
                profiles.insert(conjugate, profile.clone());
            }
            profiles.insert(edge, profile);
        }
        if check_consistency && graph.edges().any(|edge| !profiles.contains_key(&edge)) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "graph has an edge without a profile",
            ));
        }
        Ok(())
    }
}

impl ActionHandler<DeBruijnDataMaster> for EdgeProfileStorage {
    fn handle_delete_edge(&mut self, _: &mut PositionGraph, edge: EdgeId) {
        self.profiles.write().expect("profiles lock").remove(&edge);
    }

    fn handle_merge(&mut self, _: &mut PositionGraph, old: &[EdgeId], new: EdgeId) {
        let mut profiles = self.profiles.write().expect("profiles lock");
        let mut merged = vec![0; self.sample_count];
        for edge in old {
            Self::add(&mut merged, &profiles[edge]);
        }
        profiles.insert(new, merged);
    }

    fn handle_glue(&mut self, _: &mut PositionGraph, new: EdgeId, first: EdgeId, second: EdgeId) {
        let mut profiles = self.profiles.write().expect("profiles lock");
        let mut merged = profiles[&first].clone();
        Self::add(&mut merged, &profiles[&second]);
        profiles.insert(new, merged);
    }

    fn handle_split(
        &mut self,
        graph: &mut PositionGraph,
        old: EdgeId,
        first: EdgeId,
        second: EdgeId,
    ) {
        let mut profiles = self.profiles.write().expect("profiles lock");
        let abundance = Self::normalize(&profiles[&old], graph.edge_length(old));
        let raw_first = Self::multiply_escape_zero(&abundance, graph.edge_length(first));
        if old == graph.conjugate_edge(old) {
            profiles.insert(graph.conjugate_edge(first), raw_first.clone());
        }
        profiles.insert(first, raw_first);
        profiles.insert(
            second,
            Self::multiply_escape_zero(&abundance, graph.edge_length(second)),
        );
    }
}
