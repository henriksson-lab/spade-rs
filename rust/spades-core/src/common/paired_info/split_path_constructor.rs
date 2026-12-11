// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::cmp::Ordering;
use std::fmt::Write as _;

use crate::common::assembly_graph::core::graph::Graph;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::dijkstra::dijkstra_helper::create_bounded_dijkstra;
use crate::common::assembly_graph::paths::path_utils::get_common_paths_end;
use crate::common::math::xmath::le;

use super::distance_estimation::DistanceGraph;
use super::index_point::PairInfo;
use super::pair_info_bounds::pair_info_path_length_upper_bound;
use super::paired_info::PairedInfoIndex;

#[derive(Default)]
pub struct PathInfoClass {
    pub base_edge: EdgeId,
    pub path: Vec<PairInfo<EdgeId>>,
}

impl PathInfoClass {
    pub fn new(base_edge: EdgeId) -> Self {
        Self {
            base_edge,
            path: Vec::new(),
        }
    }

    pub fn get(&self, index: usize) -> Option<(EdgeId, f64)> {
        if index == 0 {
            return Some((self.base_edge, 0.0));
        }
        let info = self.path.get(index - 1)?;
        Some((info.second, info.d()))
    }

    pub fn size(&self) -> usize {
        self.path.len() + 1
    }

    pub fn push_back(&mut self, info: PairInfo<EdgeId>) {
        self.path.push(info);
    }

    pub fn iter(&self) -> impl Iterator<Item = &PairInfo<EdgeId>> + '_ {
        self.path.iter()
    }

    pub fn print_path(&self) -> String {
        let mut result = format!(" {}: ", self.base_edge.int_id());
        for info in &self.path {
            write!(&mut result, "({}, {}), ", info.second.int_id(), info.d())
                .expect("formatting split path into a string");
        }
        result
    }
}

pub struct SplitPathConstructor<'g> {
    graph: &'g DistanceGraph,
    k: usize,
}

impl<'g> SplitPathConstructor<'g> {
    const MAX_DIJKSTRA_DEPTH: usize = 3000;

    pub fn new(graph: &'g Graph) -> Self {
        Self::from_core(graph, graph.k() as usize)
    }

    pub fn from_core(graph: &'g DistanceGraph, k: usize) -> Self {
        Self { graph, k }
    }

    pub fn convert_pi_to_split_paths(
        &self,
        edge: EdgeId,
        index: &PairedInfoIndex,
        insert_size: f64,
        insert_size_variance: f64,
    ) -> Vec<PathInfoClass> {
        let mut pair_infos: Vec<_> = index
            .get_edge(self.graph, edge)
            .into_iter()
            .flat_map(|(second, histogram)| {
                histogram
                    .into_iter()
                    .map(move |point| PairInfo::new(edge, second, point))
            })
            .collect();
        pair_infos.sort_unstable_by(|first, second| {
            second
                .point
                .d
                .partial_cmp(&first.point.d)
                .unwrap_or(Ordering::Equal)
                .then_with(|| first.second.cmp(&second.second))
        });
        if pair_infos.is_empty() {
            return Vec::new();
        }

        let mut used = vec![false; pair_infos.len()];
        let path_bound =
            pair_info_path_length_upper_bound(self.k, insert_size as usize, insert_size_variance);
        let mut dijkstra =
            create_bounded_dijkstra(self.graph, path_bound, Self::MAX_DIJKSTRA_DEPTH);
        dijkstra.run(self.graph.edge_end(edge));
        let mut result = Vec::new();
        for index in (0..pair_infos.len()).rev() {
            let current = pair_infos[index];
            if le(current.d(), 0.0) || used[index] {
                continue;
            }

            let common = get_common_paths_end(
                self.graph,
                edge,
                current.second,
                (current.d() - current.var()) as usize,
                (current.d() + current.var()) as usize,
                |vertex| {
                    dijkstra
                        .distance_counted(vertex)
                        .then(|| dijkstra.get_distance(vertex))
                },
            );
            let mut path = PathInfoClass::new(edge);
            let mut total_length = common
                .iter()
                .map(|&item| self.graph.edge_length(item))
                .sum::<usize>();
            for item in common {
                let info = PairInfo::from_distance(
                    edge,
                    item,
                    (current.d() - total_length as f64).into(),
                    current.weight().into(),
                    current.var().into(),
                );
                path.push_back(info);
                total_length -= self.graph.edge_length(item);
                for (earlier, used) in pair_infos[..index].iter().zip(&mut used) {
                    if info == *earlier {
                        *used = true;
                    }
                }
            }
            path.push_back(current);
            result.push(path);
        }
        result
    }
}
