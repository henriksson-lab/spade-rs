// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::{BTreeSet, HashMap, VecDeque, hash_map::Entry};
use std::sync::LazyLock;

use crate::common::assembly_graph::{
    core::graph::{EdgeId, Graph},
    paths::{mapping_path::Path, path_utils::path_length},
};
use crate::common::sequence::sequence::Sequence;

pub type EdgePath = Path<EdgeId>;
pub type CodonSet = Vec<Sequence>;
pub type GraphPos = (EdgeId, usize);

pub static STOP_CODONS: LazyLock<CodonSet> = LazyLock::new(|| {
    [b"TAG", b"TAA", b"TGA"]
        .iter()
        .map(|&codon| Sequence::from_sequence(codon.as_slice(), false))
        .collect()
});

pub static RC_STOP_CODONS: LazyLock<CodonSet> = LazyLock::new(|| rc(&STOP_CODONS));

fn rc(codons: &[Sequence]) -> CodonSet {
    codons.iter().map(Sequence::reverse_complement).collect()
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub struct FramedPos {
    pub edge: EdgeId,
    pub offset: usize,
    pub frame: u8,
}

impl FramedPos {
    pub fn new(edge: EdgeId, offset: usize, frame: u8) -> Self {
        Self {
            edge,
            offset,
            frame,
        }
    }

    pub fn good_frame(self) -> bool {
        self.frame == 0
    }

    pub fn last(self, graph: &Graph) -> bool {
        let length = graph.edge_length(self.edge);
        assert!(self.offset < length);
        self.offset + 1 == length
    }

    pub fn next(self) -> Self {
        Self::new(self.edge, self.offset + 1, (self.frame + 1) % 3)
    }

    pub fn next_on_edge(self, neighbor: EdgeId) -> Self {
        Self::new(neighbor, 0, (self.frame + 1) % 3)
    }
}

pub struct CodonFinder<'a> {
    graph: &'a Graph,
    initial: GraphPos,
    terminators: &'a [Sequence],
}

impl<'a> CodonFinder<'a> {
    pub fn new(graph: &'a Graph, initial: GraphPos, terminators: &'a [Sequence]) -> Self {
        Self {
            graph,
            initial,
            terminators,
        }
    }

    fn codon(&self, (edge, offset): GraphPos) -> Sequence {
        assert!(offset < self.graph.edge_length(edge));
        let end = offset + self.graph.k() as usize + 1;
        self.graph.edge_nucls(edge).subseq(end - 3, end)
    }

    fn codon_in_set(&self, position: GraphPos, codons: &[Sequence]) -> bool {
        codons.contains(&self.codon(position))
    }

    fn terminate(&self, position: FramedPos) -> bool {
        position.good_frame()
            && self.codon_in_set((position.edge, position.offset), self.terminators)
    }

    fn next_to_queue(
        &self,
        position: FramedPos,
        queue: &mut VecDeque<(FramedPos, Option<FramedPos>)>,
    ) {
        if position.last(self.graph) {
            for edge in self
                .graph
                .outgoing_edges(self.graph.edge_end(position.edge))
            {
                queue.push_back((position.next_on_edge(edge), Some(position)));
            }
        } else {
            queue.push_back((position.next(), Some(position)));
        }
    }

    pub fn terminates(&self, paths: &[EdgePath]) -> HashMap<GraphPos, usize> {
        paths
            .iter()
            .map(|path| {
                let &last = path.sequence().last().expect("stop codon path edge");
                ((last, path.end_pos()), path_length(self.graph, path))
            })
            .collect()
    }

    pub fn edges(&self, paths: &[EdgePath]) -> BTreeSet<EdgeId> {
        paths
            .iter()
            .flat_map(|path| path.sequence().iter().copied())
            .collect()
    }

    pub fn go(&self) -> Vec<EdgePath> {
        let initial = FramedPos::new(self.initial.0, self.initial.1, 0);
        let mut queue = VecDeque::from([(initial, None)]);
        let mut predecessors = HashMap::new();
        let mut terminated = Vec::new();
        while let Some((position, predecessor)) = queue.pop_front() {
            if let Entry::Vacant(entry) = predecessors.entry(position) {
                entry.insert(predecessor);
                if self.terminate(position) {
                    terminated.push(position);
                } else {
                    self.next_to_queue(position, &mut queue);
                }
            }
        }

        terminated
            .into_iter()
            .map(|end| {
                let mut edges = vec![end.edge];
                if end == initial {
                    return EdgePath::new(edges, initial.offset + 1, initial.offset + 1);
                }
                let mut position = end;
                while let Some(predecessor) = predecessors[&position] {
                    if predecessor == initial {
                        break;
                    }
                    if predecessor.edge != position.edge
                        || position.offset != predecessor.offset + 1
                    {
                        edges.push(predecessor.edge);
                    }
                    position = predecessor;
                }
                edges.reverse();
                EdgePath::new(edges, position.offset, end.offset + 1)
            })
            .collect()
    }
}
