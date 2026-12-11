// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use super::graph_component::{ComponentGraph, GraphComponent};
use crate::common::assembly_graph::core::basic_graph_stats::GraphStatistics;
use crate::common::assembly_graph::core::graph::EdgeId;

pub trait AbstractFilter<T> {
    fn check(&self, element: &T) -> bool;
}

pub struct TrueFilter;

impl<T> AbstractFilter<T> for TrueFilter {
    fn check(&self, _element: &T) -> bool {
        true
    }
}

pub trait GraphComponentFilter<G: ComponentGraph>:
    for<'a> AbstractFilter<GraphComponent<'a, G>>
{
}

impl<G, F> GraphComponentFilter<G> for F
where
    G: ComponentGraph,
    F: for<'a> AbstractFilter<GraphComponent<'a, G>>,
{
}

pub struct AnyEdgeContainFilter {
    edges_of_interest: Vec<EdgeId>,
}

impl AnyEdgeContainFilter {
    pub fn new(edges_of_interest: Vec<EdgeId>) -> Self {
        Self { edges_of_interest }
    }

    pub fn from_edge(edge_of_interest: EdgeId) -> Self {
        Self::new(vec![edge_of_interest])
    }

    pub fn contains_edge<G: ComponentGraph>(
        &self,
        component: &GraphComponent<'_, G>,
        edge: EdgeId,
    ) -> bool {
        component.contains_edge(edge)
    }
}

impl<G: ComponentGraph> AbstractFilter<GraphComponent<'_, G>> for AnyEdgeContainFilter {
    fn check(&self, component: &GraphComponent<'_, G>) -> bool {
        self.edges_of_interest
            .iter()
            .any(|&edge| self.contains_edge(component, edge))
    }
}

pub struct ComponentSizeFilter {
    max_length: usize,
    min_vertex_number: usize,
    max_vertex_number: usize,
}

impl ComponentSizeFilter {
    pub fn new(max_length: usize, min_vertex_number: usize, max_vertex_number: usize) -> Self {
        Self {
            max_length,
            min_vertex_number,
            max_vertex_number,
        }
    }
}

impl<G: ComponentGraph + GraphStatistics> AbstractFilter<GraphComponent<'_, G>>
    for ComponentSizeFilter
{
    fn check(&self, component: &GraphComponent<'_, G>) -> bool {
        (self.min_vertex_number..=self.max_vertex_number).contains(&component.v_size())
            && component
                .edge_iter()
                .any(|edge| component.g().length(edge) <= self.max_length)
    }
}

pub struct SmallComponentFilter {
    min_vertex_number: usize,
}

impl SmallComponentFilter {
    pub fn new(min_vertex_number: usize) -> Self {
        Self { min_vertex_number }
    }
}

impl<G: ComponentGraph> AbstractFilter<GraphComponent<'_, G>> for SmallComponentFilter {
    fn check(&self, component: &GraphComponent<'_, G>) -> bool {
        component.v_size() >= self.min_vertex_number
    }
}
