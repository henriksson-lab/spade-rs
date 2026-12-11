// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeMap;
use std::io::{self, BufRead, Write};
use std::sync::{Arc, RwLock};

use crate::common::assembly_graph::core::{
    action_handlers::{ActionHandler, GraphActionHandler},
    debruijn_data::DeBruijnDataMaster,
    graph::{EdgeId, Graph},
    observable_graph::HandlerId,
};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::io::utils::edge_namer::{CanonicalEdgeHelper, EdgeNamingF};
use crate::common::toolchain::edge_label_helper::EdgeLabelHelper;

#[derive(Clone, Default)]
pub struct PositionStorage {
    positions: Arc<RwLock<BTreeMap<EdgeId, Vec<i32>>>>,
}

impl PositionStorage {
    pub fn attach(&self, graph: &mut Graph) -> HandlerId {
        graph.add_action_handler(GraphActionHandler::new("PositionStorage", self.clone()))
    }

    pub fn save(
        &self,
        graph: &Graph,
        output: &mut impl Write,
        naming: EdgeNamingF<'_>,
    ) -> io::Result<()> {
        let canonical = CanonicalEdgeHelper::new(graph, naming);
        for (&edge, positions) in self.positions.read().expect("positions lock").iter() {
            let orientation = canonical.edge_orientation_string(edge, "\t");
            for position in positions {
                writeln!(output, "{orientation}\t{position}")?;
            }
        }
        Ok(())
    }

    pub fn load(
        &self,
        graph: &Graph,
        input: impl BufRead,
        labels: &EdgeLabelHelper,
    ) -> io::Result<()> {
        let mut positions = self.positions.write().expect("positions lock");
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
            let edge = match fields.next() {
                Some("+") => edge,
                Some("-") => graph.conjugate_edge(edge),
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid edge orientation",
                    ));
                }
            };
            // Upstream uses -1 as an edge annotation and ignores the coordinate in the file.
            positions.entry(edge).or_default().push(-1);
        }
        Ok(())
    }
}

impl ActionHandler<DeBruijnDataMaster> for PositionStorage {
    fn handle_delete_edge(&mut self, _: &mut PositionGraph, edge: EdgeId) {
        self.positions
            .write()
            .expect("positions lock")
            .remove(&edge);
    }

    fn handle_merge(&mut self, graph: &mut PositionGraph, old: &[EdgeId], new: EdgeId) {
        let mut positions = self.positions.write().expect("positions lock");
        let mut merged = Vec::new();
        let mut cumulative_length = 0;
        for edge in old {
            if let Some(values) = positions.get(edge) {
                merged.extend(values.iter().map(|&position| {
                    if position < 0 {
                        -1
                    } else {
                        (cumulative_length + position as usize) as i32
                    }
                }));
            }
            cumulative_length += graph.edge_length(*edge);
        }
        if !merged.is_empty() {
            positions.entry(new).or_default().extend(merged);
        }
    }

    fn handle_glue(&mut self, _: &mut PositionGraph, _: EdgeId, _: EdgeId, _: EdgeId) {
        panic!("position storage does not support edge gluing");
    }

    fn handle_split(
        &mut self,
        graph: &mut PositionGraph,
        old: EdgeId,
        first: EdgeId,
        second: EdgeId,
    ) {
        let mut positions = self.positions.write().expect("positions lock");
        if positions.contains_key(&old) {
            positions.entry(first).or_default().push(-1);
            if old == graph.conjugate_edge(old) {
                positions
                    .entry(graph.conjugate_edge(first))
                    .or_default()
                    .push(-1);
            }
            positions.entry(second).or_default().push(-1);
        }
    }
}
