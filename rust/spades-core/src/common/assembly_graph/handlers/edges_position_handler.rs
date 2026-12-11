// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::borrow::Borrow;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::{self, Write};
use std::sync::{Arc, RwLock, RwLockReadGuard, Weak};

use crate::common::sequence::range::Range;

use super::super::core::action_handlers::{ActionHandler, GraphActionHandler};
use super::super::core::debruijn_data::DeBruijnDataMaster;
use super::super::core::graph_core::{EdgeId, GraphCore};
use super::super::core::observable_graph::{HandlerId, ObservableGraph};
use super::super::paths::mapping_path::MappingRange;

type Graph = GraphCore<DeBruijnDataMaster>;
pub type RangeSet = BTreeSet<MappingRange>;
pub type ContigPositions = BTreeMap<Vec<u8>, RangeSet>;
pub(crate) type PositionTable = BTreeMap<EdgeId, ContigPositions>;

#[derive(Clone, Debug, Default)]
pub struct EdgePosition {
    pub contig_id: Vec<u8>,
    pub mr: MappingRange,
}

impl EdgePosition {
    pub fn new(contig_id: impl Into<Vec<u8>>, mr: MappingRange) -> Self {
        Self {
            contig_id: contig_id.into(),
            mr,
        }
    }
}

impl fmt::Display for EdgePosition {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "{} {}",
            String::from_utf8_lossy(&self.contig_id),
            self.mr
        )
    }
}

#[derive(Clone, Copy)]
struct MappingLimits {
    max_mapping_gap: usize,
    max_gap_diff: usize,
}

impl MappingLimits {
    fn erase_and_extract_at(
        self,
        ranges: &mut RangeSet,
        old: MappingRange,
        new: MappingRange,
    ) -> MappingRange {
        if old.intersect_left_of(&new)
            || old.strictly_continues_with(&new, self.max_mapping_gap, self.max_gap_diff)
        {
            ranges.remove(&old);
            old.merge(&new)
        } else if new.intersect_left_of(&old)
            || new.strictly_continues_with(&old, self.max_mapping_gap, self.max_gap_diff)
        {
            ranges.remove(&old);
            new.merge(&old)
        } else {
            new
        }
    }

    fn erase_and_extract(self, ranges: &mut RangeSet, mut new: MappingRange) -> MappingRange {
        if let Some(old) = ranges.range(new..).next().copied() {
            new = self.erase_and_extract_at(ranges, old, new);
        }
        if let Some(old) = ranges.range(..new).next_back().copied() {
            new = self.erase_and_extract_at(ranges, old, new);
        }
        new
    }

    fn add_edge_position(
        self,
        table: &mut PositionTable,
        edge: EdgeId,
        contig_id: &[u8],
        mapping: MappingRange,
    ) {
        if mapping.empty() {
            return;
        }
        let contigs = table.entry(edge).or_default();
        let positions = contigs.entry(contig_id.to_vec()).or_default();
        let mapping = self.erase_and_extract(positions, mapping);
        positions.insert(mapping);
    }

    fn add_and_shift_edge_positions(
        self,
        table: &mut PositionTable,
        edge: EdgeId,
        edge_length: usize,
        contig_map: &ContigPositions,
        shift: i32,
    ) {
        for (contig, ranges) in contig_map {
            for mapping in ranges {
                self.add_edge_position(table, edge, contig, mapping.shift(shift).fit(edge_length));
            }
        }
    }
}

pub struct EdgesPositionHandler {
    limits: MappingLimits,
    positions: Arc<RwLock<PositionTable>>,
}

impl EdgesPositionHandler {
    /// `max_mapping_gap` is the maximum gap on the query and `max_gap_diff`
    /// bounds the difference between query and edge gaps when merging mappings.
    pub fn new(max_mapping_gap: usize, max_gap_diff: usize) -> Self {
        Self {
            limits: MappingLimits {
                max_mapping_gap,
                max_gap_diff,
            },
            positions: Arc::new(RwLock::new(BTreeMap::new())),
        }
    }

    pub fn attach(&self, graph: &mut ObservableGraph<DeBruijnDataMaster>) -> HandlerId {
        graph.add_action_handler(GraphActionHandler::new(
            "EdgePositionHandler",
            EdgesPositionObserver {
                limits: self.limits,
                positions: Arc::downgrade(&self.positions),
            },
        ))
    }

    pub fn erase_and_extract(&self, ranges: &mut RangeSet, mapping: MappingRange) -> MappingRange {
        self.limits.erase_and_extract(ranges, mapping)
    }

    pub fn get_edge_positions_for_contig(
        &self,
        edge: EdgeId,
        contig_id: impl AsRef<[u8]>,
    ) -> RangeSet {
        self.positions_view()
            .get(&edge)
            .and_then(|positions| positions.get(contig_id.as_ref()))
            .cloned()
            .unwrap_or_default()
    }

    pub fn get_unique_edge_position(
        &self,
        edge: EdgeId,
        contig_id: impl AsRef<[u8]>,
    ) -> MappingRange {
        let positions = self.get_edge_positions_for_contig(edge, contig_id);
        assert_eq!(
            positions.len(),
            1,
            "expected one position for the edge and contig"
        );
        *positions.first().expect("there is one position")
    }

    pub fn get_edge_positions(&self, edge: EdgeId) -> Vec<EdgePosition> {
        let table = self.positions_view();
        collect_positions(&table, edge)
    }

    pub fn add_edge_position_with_bounds(
        &self,
        edge: EdgeId,
        contig_id: impl AsRef<[u8]>,
        start: usize,
        end: usize,
        mapped_start: usize,
        mapped_end: usize,
    ) {
        self.add_edge_position(
            edge,
            contig_id,
            MappingRange::from_positions(start, end, mapped_start, mapped_end),
        );
    }

    pub fn add_edge_position(
        &self,
        edge: EdgeId,
        contig_id: impl AsRef<[u8]>,
        mapping: MappingRange,
    ) {
        let mut table = self
            .positions
            .write()
            .expect("edge positions lock poisoned");
        self.add_to_table(&mut table, edge, contig_id.as_ref(), mapping);
    }

    pub fn add_and_shift_edge_positions(
        &self,
        graph: &Graph,
        edge: EdgeId,
        contig_map: &ContigPositions,
        shift: i32,
    ) {
        let mut table = self
            .positions
            .write()
            .expect("edge positions lock poisoned");
        self.limits.add_and_shift_edge_positions(
            &mut table,
            edge,
            graph.edge_length(edge),
            contig_map,
            shift,
        );
    }

    pub fn add_edge_positions<P: Borrow<EdgePosition>>(
        &self,
        edge: EdgeId,
        positions: impl IntoIterator<Item = P>,
    ) {
        let mut table = self
            .positions
            .write()
            .expect("edge positions lock poisoned");
        for position in positions {
            let position = position.borrow();
            self.add_to_table(&mut table, edge, &position.contig_id, position.mr);
        }
    }

    pub fn str(&self, edge: EdgeId) -> String {
        let positions = self.get_edge_positions(edge);
        let mut output = String::new();
        for (index, position) in positions.iter().enumerate() {
            write!(
                output,
                "({}: {} --> {})\\n",
                String::from_utf8_lossy(&position.contig_id),
                range_str(&position.mr.initial_range),
                range_str(&position.mr.mapped_range)
            )
            .expect("writing to a String cannot fail");
            if index >= 30 {
                write!(
                    output,
                    "and many more. Totally {} positions.",
                    positions.len()
                )
                .expect("writing to a String cannot fail");
                break;
            }
        }
        output
    }

    pub fn clear(&self) {
        self.positions
            .write()
            .expect("edge positions lock poisoned")
            .clear();
    }

    pub(crate) fn positions_view(&self) -> RwLockReadGuard<'_, PositionTable> {
        self.positions.read().expect("edge positions lock poisoned")
    }

    pub(crate) fn add_to_table(
        &self,
        table: &mut PositionTable,
        edge: EdgeId,
        contig_id: &[u8],
        mapping: MappingRange,
    ) {
        self.limits
            .add_edge_position(table, edge, contig_id, mapping);
    }

    pub(crate) fn replace_table(&self, table: PositionTable) {
        *self
            .positions
            .write()
            .expect("edge positions lock poisoned") = table;
    }
}

fn collect_positions(table: &PositionTable, edge: EdgeId) -> Vec<EdgePosition> {
    table
        .get(&edge)
        .into_iter()
        .flat_map(|positions| positions.iter())
        .flat_map(|(contig, mappings)| {
            mappings
                .iter()
                .map(move |&mapping| EdgePosition::new(contig.clone(), mapping))
        })
        .collect()
}

fn range_str(range: &Range) -> String {
    format!("[{} - {}]", range.start_pos.wrapping_add(1), range.end_pos)
}

struct EdgesPositionObserver {
    limits: MappingLimits,
    positions: Weak<RwLock<PositionTable>>,
}

impl ActionHandler<DeBruijnDataMaster> for EdgesPositionObserver {
    fn is_alive(&self) -> bool {
        self.positions.strong_count() != 0
    }

    fn handle_glue(&mut self, _graph: &mut Graph, edge: EdgeId, first: EdgeId, second: EdgeId) {
        if let Some(positions) = self.positions.upgrade() {
            let mut table = positions.write().expect("edge positions lock poisoned");
            let first_positions = collect_positions(&table, first);
            let second_positions = collect_positions(&table, second);
            for position in first_positions.iter().chain(&second_positions) {
                self.limits
                    .add_edge_position(&mut table, edge, &position.contig_id, position.mr);
            }
        }
    }

    fn handle_split(&mut self, graph: &mut Graph, old: EdgeId, first: EdgeId, second: EdgeId) {
        if old == graph.conjugate_edge(old) {
            return;
        }
        if let Some(positions) = self.positions.upgrade() {
            let mut table = positions.write().expect("edge positions lock poisoned");
            if let Some(contig_map) = table.get(&old).cloned() {
                let first_length = graph.edge_length(first);
                self.limits.add_and_shift_edge_positions(
                    &mut table,
                    first,
                    first_length,
                    &contig_map,
                    0,
                );
                self.limits.add_and_shift_edge_positions(
                    &mut table,
                    second,
                    graph.edge_length(second),
                    &contig_map,
                    (first_length as i32).wrapping_neg(),
                );
            }
        }
    }

    fn handle_merge(&mut self, graph: &mut Graph, old: &[EdgeId], new: EdgeId) {
        if let Some(positions) = self.positions.upgrade() {
            let mut table = positions.write().expect("edge positions lock poisoned");
            let mut shift = 0i32;
            let new_length = graph.edge_length(new);
            for &edge in old {
                if let Some(contig_map) = table.get(&edge).cloned() {
                    self.limits.add_and_shift_edge_positions(
                        &mut table,
                        new,
                        new_length,
                        &contig_map,
                        shift,
                    );
                }
                shift = shift.wrapping_add(graph.edge_length(edge) as i32);
            }
        }
    }

    fn handle_delete_edge(&mut self, _graph: &mut Graph, edge: EdgeId) {
        if let Some(positions) = self.positions.upgrade() {
            positions
                .write()
                .expect("edge positions lock poisoned")
                .remove(&edge);
        }
    }
}
