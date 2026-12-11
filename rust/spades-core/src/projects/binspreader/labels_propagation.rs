// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{collections::BTreeSet, thread};

use crate::common::{
    assembly_graph::{
        core::graph::{EdgeId, Graph},
        index::edge_position_index::PositionGraph,
    },
    math::xmath,
};

use super::{
    alpha_assigner::AlphaAssignment,
    binning::{LabelProbabilities, SoftBinsAssignment},
    binning_refiner::BinningRefiner,
    id_map::IdMap,
    link_index::{EdgeLinks, LinkIndex},
};

pub struct LabelsPropagation<'a, 'g> {
    graph: &'g Graph,
    links: &'a LinkIndex<'g>,
    labeled_alpha: AlphaAssignment,
    nonpropagating_edges: BTreeSet<EdgeId>,
    eps: f64,
    niter: usize,
    threads: usize,
    rdeg: AlphaAssignment,
    rweight: AlphaAssignment,
}

impl<'a, 'g> LabelsPropagation<'a, 'g> {
    pub fn new(
        graph: &'g Graph,
        links: &'a LinkIndex<'g>,
        labeled_alpha: AlphaAssignment,
        nonpropagating_edges: BTreeSet<EdgeId>,
        eps: f64,
        niter: usize,
        threads: usize,
    ) -> Self {
        let mut rdeg = AlphaAssignment::new(graph.max_eid() as usize);
        let mut rweight = AlphaAssignment::new(graph.max_eid() as usize);
        let mut average_degree = 0.0;
        let mut average_link_weight = 0.0;
        eprintln!("Calculating weights");
        for edge in graph.canonical_edges() {
            let mut weight = 0.0;
            for link in links.links(edge).iter() {
                weight += link.w;
                average_degree += 1.0;
            }
            average_link_weight += weight;
            if weight > 0.0 {
                let value = 1.0 / weight.sqrt();
                rdeg.emplace(edge, value);
                rdeg.emplace(graph.conjugate_edge(edge), value);
            }
        }

        let edge_pairs = graph.e_size() as f64 / 2.0;
        average_degree /= edge_pairs;
        average_link_weight /= edge_pairs;
        eprintln!("Average edge degree: {average_degree}");
        eprintln!("Average edge link weight: {average_link_weight}");
        if average_degree < 0.75 {
            eprintln!("Graph seems to be very fragmented, the results might be suboptimal");
        }

        let mut average_weight = 0.0;
        for edge in graph.canonical_edges() {
            let weight: f64 = links
                .links(edge)
                .iter()
                .map(|link| link.w * rdeg[link.e])
                .sum();
            average_weight += weight;
            if weight > 0.0 {
                let value = 1.0 / weight;
                rweight.emplace(edge, value);
                rweight.emplace(graph.conjugate_edge(edge), value);
            }
        }
        eprintln!("Average edge weight: {}", average_weight / edge_pairs);
        Self {
            graph,
            links,
            labeled_alpha,
            nonpropagating_edges,
            eps,
            niter,
            threads: threads.max(1),
            rdeg,
            rweight,
        }
    }

    pub fn equalize_conjugates(&self, state: &mut SoftBinsAssignment) {
        let edges: Vec<_> = state.iter().map(|(edge, _)| edge).collect();
        for edge in edges {
            let labels = state.at(edge);
            if labels.is_binned && !labels.is_repetitive {
                continue;
            }

            let conjugate = self.graph.conjugate_edge(edge);
            let mut average = labels.labels_probabilities.clone();
            for (bin, probability) in state.at(conjugate).labels_probabilities.iter() {
                average.add(bin, probability);
            }
            average.scale(0.5);
            state[edge].labels_probabilities = average.clone();
            state[conjugate].labels_probabilities = average;
        }
    }

    fn propagation_iteration(
        &self,
        new_state: &mut SoftBinsAssignment,
        current: &SoftBinsAssignment,
        origin: &SoftBinsAssignment,
        iteration: usize,
        active: &[EdgeId],
        size: usize,
    ) -> bool {
        let mut sum_diff = 0.0;
        let mut after_prob = 0.0;
        let step = PropagationStep {
            graph: self.graph,
            links: self.links.data(),
            alpha: &self.labeled_alpha,
            nonpropagating: &self.nonpropagating_edges,
            rdeg: &self.rdeg,
            rweight: &self.rweight,
            current,
            origin,
        };
        let chunk = active.len().div_ceil(self.threads).max(1);
        thread::scope(|scope| {
            let mut workers = Vec::new();
            for edges in active.chunks(chunk) {
                let step = &step;
                workers.push(scope.spawn(move || step.propagate_range(edges, size)));
            }
            for worker in workers {
                let (updates, difference, probability) =
                    worker.join().expect("label propagation worker panicked");
                sum_diff += difference;
                after_prob += probability;
                for (edge, conjugate, probabilities) in updates {
                    new_state[edge].labels_probabilities = probabilities.clone();
                    new_state[conjugate].labels_probabilities = probabilities;
                }
            }
        });

        let eps = sum_diff / after_prob;
        if eps <= self.eps {
            eprintln!(
                "Converged at iteration {iteration}, prob {after_prob}, diff {sum_diff}, eps {eps}"
            );
            true
        } else if iteration > self.niter {
            eprintln!(
                "Maximum number of iterations exceeded at {iteration}, prob {after_prob}, diff {sum_diff}, eps {eps}"
            );
            true
        } else {
            false
        }
    }
}

impl BinningRefiner for LabelsPropagation<'_, '_> {
    fn refine_binning(&self, origin_state: &SoftBinsAssignment) -> SoftBinsAssignment {
        let Some((_, label)) = origin_state.iter().next() else {
            return origin_state.clone();
        };
        let size = label.labels_probabilities.size();
        let active: Vec<_> = origin_state
            .iter()
            .filter_map(|(edge, _)| {
                (edge <= self.graph.conjugate_edge(edge)
                    && !xmath::eq(self.labeled_alpha[edge], 0.0)
                    && self.rweight.count(edge))
                .then_some(edge)
            })
            .collect();

        let mut current = origin_state.clone();
        let mut next = origin_state.clone();
        for iteration in 0.. {
            if self.propagation_iteration(
                &mut next,
                &current,
                origin_state,
                iteration,
                &active,
                size,
            ) {
                return next;
            }
            std::mem::swap(&mut current, &mut next);
        }
        unreachable!()
    }
}

type Updates = Vec<(EdgeId, EdgeId, LabelProbabilities)>;

struct PropagationStep<'a> {
    graph: &'a PositionGraph,
    links: &'a IdMap<EdgeLinks, EdgeId>,
    alpha: &'a AlphaAssignment,
    nonpropagating: &'a BTreeSet<EdgeId>,
    rdeg: &'a AlphaAssignment,
    rweight: &'a AlphaAssignment,
    current: &'a SoftBinsAssignment,
    origin: &'a SoftBinsAssignment,
}

fn propagate_from_edge(
    probabilities: &mut [f64],
    neighbor: EdgeId,
    current: &SoftBinsAssignment,
    weight: f64,
) {
    for (bin, probability) in current.at(neighbor).labels_probabilities.iter() {
        probabilities[bin] += weight * probability;
    }
}

impl PropagationStep<'_> {
    fn propagate_range(&self, edges: &[EdgeId], size: usize) -> (Updates, f64, f64) {
        let mut updates = Vec::with_capacity(edges.len());
        let mut probabilities = vec![0.0; size];
        let mut difference = 0.0;
        let mut mass = 0.0;
        for &edge in edges {
            probabilities.fill(0.0);
            let alpha = self.alpha[edge];
            if alpha < 1.0 {
                propagate_from_edge(&mut probabilities, edge, self.origin, 1.0 - alpha);
            }
            if !self.nonpropagating.contains(&edge) {
                let self_weight = self.rweight[edge] * alpha;
                for link in self.links.at(edge).iter() {
                    let incoming = self_weight * self.rdeg[link.e] * link.w;
                    propagate_from_edge(&mut probabilities, link.e, self.current, incoming);
                }
            }

            let mut next = LabelProbabilities::new(size);
            let previous = &self.current.at(edge).labels_probabilities;
            let mut previous = previous.iter().peekable();
            for (bin, &prob) in probabilities.iter().enumerate() {
                mass += prob;
                let before = if previous.peek().is_some_and(|&(id, _)| id == bin) {
                    previous.next().expect("previous label").1
                } else {
                    0.0
                };
                difference += (prob - before).abs();
                if prob >= 1e-6 {
                    next.set(bin, prob);
                }
            }
            updates.push((edge, self.graph.conjugate_edge(edge), next));
        }
        (updates, difference, mass)
    }
}
