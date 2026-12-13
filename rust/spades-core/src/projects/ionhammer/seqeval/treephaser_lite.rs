// Copyright (c) 2023-2024 SPAdes team
// Copyright (C) 2013 Ion Torrent Systems, Inc.
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{array, mem};

use super::base_caller_utils::FlowOrder;

/// Input and output of flow-signal simulation and tree search.
#[derive(Clone, Debug, Default)]
pub struct BasecallerRead {
    pub key_normalizer: f32,
    pub raw_measurements: Vec<f32>,
    pub normalized_measurements: Vec<f32>,
    pub prediction: Vec<f32>,
    pub sequence: Vec<u8>,
}

impl BasecallerRead {
    pub fn set_data(&mut self, measurements: &[f32], num_flows: usize) {
        self.raw_measurements.clear();
        self.raw_measurements.extend_from_slice(measurements);
        self.raw_measurements.resize(num_flows, 0.0);
        for measurement in &mut self.raw_measurements {
            if measurement.is_nan() {
                eprintln!("Warning: Basecaller Read: NAN in measurements!");
                *measurement = 0.0;
            }
        }

        self.key_normalizer = 1.0;
        self.normalized_measurements
            .clone_from(&self.raw_measurements);
        self.sequence.clear();
        self.sequence.reserve(2 * num_flows);
        self.prediction.clear();
        self.prediction.resize(num_flows, 0.0);
    }

    pub fn set_data_and_key_normalize(&mut self, measurements: &[f32], key_flows: &[i32]) {
        let num_flows = measurements.len();
        self.prediction.clear();
        self.prediction.resize(num_flows, 0.0);
        self.sequence
            .reserve((2 * num_flows).saturating_sub(self.sequence.len()));

        let mut onemer_sum = 0.0;
        let mut onemer_count = 0;
        for (flow, &key_flow) in key_flows.iter().enumerate() {
            if key_flow == 1 {
                onemer_sum += measurements[flow];
                onemer_count += 1;
            }
        }

        self.key_normalizer = if onemer_sum != 0.0 && onemer_count != 0 {
            onemer_count as f32 / onemer_sum
        } else {
            1.0
        };

        self.raw_measurements.clear();
        self.raw_measurements
            .extend(measurements.iter().map(|value| value * self.key_normalizer));
        self.normalized_measurements
            .clone_from(&self.raw_measurements);
    }
}

pub const MAX_HPXLEN: usize = 23;
const MIN_WINDOW_SIZE: usize = 20;
const MAX_WINDOW_SIZE: usize = 60;
const NUM_PATHS: usize = 8;
const EXTEND_THRESHOLD: f32 = 0.2;
const NEGATIVE_MULTIPLIER: f32 = 2.0;
const DOT_THRESHOLD: f32 = 0.3;
const STATE_WINDOW_CUTOFF: f32 = 1e-6;
const MAX_PATH_DELAY: usize = 40;

#[derive(Clone, Debug, Default)]
pub struct TreephaserPath {
    pub in_use: bool,
    pub flow: usize,
    pub state: Vec<f32>,
    pub window_start: usize,
    pub window_end: usize,
    pub prediction: Vec<f32>,
    pub sequence: Vec<u8>,
    pub last_hp: usize,
    pub path_metric: f32,
    pub residual_left_of_window: f32,
    pub per_flow_metric: f32,
    pub dot_counter: usize,
}

impl TreephaserPath {
    fn new(num_flows: usize) -> Self {
        Self {
            state: vec![0.0; num_flows],
            prediction: vec![0.0; num_flows],
            sequence: Vec::with_capacity(2 * num_flows),
            ..Self::default()
        }
    }
}

struct PhasingModel {
    flow_order: FlowOrder,
    transition_base: [Vec<f32>; 8],
    transition_flow: [Vec<f32>; 8],
}

impl PhasingModel {
    fn initialize_state(&self, state: &mut TreephaserPath) {
        let num_flows = self.flow_order.num_flows();
        state.flow = 0;
        state.state.resize(num_flows, 0.0);
        if let Some(first) = state.state.first_mut() {
            *first = 1.0;
        }
        state.window_start = 0;
        state.window_end = usize::from(num_flows > 0);
        state.prediction.clear();
        state.prediction.resize(num_flows, 0.0);
        state.sequence.clear();
        state.sequence.reserve(2 * num_flows);
        state.last_hp = 0;
    }

    fn advance_state(
        &self,
        child: &mut TreephaserPath,
        parent: &TreephaserPath,
        nuc: u8,
        max_flow: usize,
    ) {
        child.flow = parent.flow;
        while child.flow < max_flow && self.flow_order[child.flow] != nuc {
            child.flow += 1;
        }

        child.last_hp = if child.flow == parent.flow {
            parent.last_hp + 1
        } else {
            1
        };

        child.window_start = parent.window_start;
        child.window_end = parent.window_end.min(max_flow);

        if parent.flow != child.flow || parent.flow == 0 {
            let nuc_index = usize::from(nuc & 7);
            let mut alive = 0.0;
            let mut flow = parent.window_start;
            if let Some(state) = child.state.get_mut(flow) {
                *state = 0.0;
            }

            while flow < child.window_end {
                if flow < parent.window_end {
                    alive += parent.state[flow];
                }
                child.state[flow] = alive * self.transition_base[nuc_index][flow];
                alive *= self.transition_flow[nuc_index][flow];

                if flow == child.window_start && child.state[flow] < STATE_WINDOW_CUTOFF {
                    child.window_start += 1;
                }
                if flow + 1 == child.window_end
                    && child.window_end < max_flow
                    && alive > STATE_WINDOW_CUTOFF
                {
                    child.window_end += 1;
                }
                flow += 1;
            }
        } else if child.window_start < child.window_end {
            let window = child.window_start..child.window_end;
            child.state[window.clone()].copy_from_slice(&parent.state[window]);
        }

        for flow in parent.window_start..parent.window_end {
            child.prediction[flow] = parent.prediction[flow] + child.state[flow];
        }
        for flow in parent.window_end..child.window_end {
            child.prediction[flow] = child.state[flow];
        }
    }

    fn advance_state_in_place(&self, state: &mut TreephaserPath, nuc: u8, max_flow: usize) {
        let old_flow = state.flow;
        let old_window_start = state.window_start;
        let old_window_end = state.window_end;

        while state.flow < max_flow && self.flow_order[state.flow] != nuc {
            state.flow += 1;
        }
        if state.flow == max_flow {
            return;
        }

        if old_flow == state.flow {
            state.last_hp += 1;
        } else {
            state.last_hp = 1;
        }

        if old_flow != state.flow || old_flow == 0 {
            let nuc_index = usize::from(nuc & 7);
            let mut alive = 0.0;
            let mut flow = old_window_start;
            while flow < state.window_end {
                if flow < old_window_end {
                    alive += state.state[flow];
                }
                state.state[flow] = alive * self.transition_base[nuc_index][flow];
                alive *= self.transition_flow[nuc_index][flow];

                if flow == state.window_start && state.state[flow] < STATE_WINDOW_CUTOFF {
                    state.window_start += 1;
                }
                if flow + 1 == state.window_end
                    && state.window_end < max_flow
                    && alive > STATE_WINDOW_CUTOFF
                {
                    state.window_end += 1;
                }
                flow += 1;
            }
        }

        for flow in old_window_start..state.window_end {
            state.prediction[flow] += state.state[flow];
        }
    }
}

/// Performs phasing simulation, normalization, and base calling by tree search.
pub struct TreephaserLite {
    window_size: usize,
    model: PhasingModel,
    path: [TreephaserPath; NUM_PATHS],
}

impl TreephaserLite {
    pub const WINDOW_SIZE_DEFAULT: usize = 38;

    pub fn new(flow_order: &FlowOrder, window_size: usize) -> Self {
        let num_flows = flow_order.num_flows();
        let mut treephaser = Self {
            window_size,
            model: PhasingModel {
                flow_order: flow_order.clone(),
                transition_base: array::from_fn(|_| vec![0.0; num_flows]),
                transition_flow: array::from_fn(|_| vec![0.0; num_flows]),
            },
            path: array::from_fn(|_| TreephaserPath::new(num_flows)),
        };
        treephaser.set_normalization_window_size(window_size);
        treephaser
    }

    pub fn set_normalization_window_size(&mut self, window_size: usize) {
        self.window_size = window_size.clamp(MIN_WINDOW_SIZE, MAX_WINDOW_SIZE);
    }

    pub fn set_model_parameters(
        &mut self,
        carry_forward_rate: f64,
        incomplete_extension_rate: f64,
        droop_rate: f64,
    ) {
        let mut nuc_availability = [0.0; 8];
        for (flow, &base) in self.model.flow_order.full_nucs().iter().enumerate() {
            nuc_availability[usize::from(base & 7)] = 1.0;
            for (nuc, availability) in nuc_availability.iter_mut().enumerate() {
                self.model.transition_base[nuc][flow] =
                    (*availability * (1.0 - droop_rate) * (1.0 - incomplete_extension_rate)) as f32;
                self.model.transition_flow[nuc][flow] = ((1.0 - *availability)
                    + *availability * (1.0 - droop_rate) * incomplete_extension_rate)
                    as f32;
                *availability *= carry_forward_rate;
            }
        }
    }

    pub fn path(&mut self, index: usize) -> &mut TreephaserPath {
        &mut self.path[index]
    }

    pub fn initialize_state(&self, state: &mut TreephaserPath) {
        self.model.initialize_state(state);
    }

    pub fn advance_state(
        &self,
        child: &mut TreephaserPath,
        parent: &TreephaserPath,
        nuc: u8,
        max_flow: usize,
    ) {
        self.model.advance_state(child, parent, nuc, max_flow);
    }

    pub fn advance_state_in_place(&self, state: &mut TreephaserPath, nuc: u8, max_flow: usize) {
        self.model.advance_state_in_place(state, nuc, max_flow);
    }

    pub fn windowed_normalize(
        &self,
        read: &mut BasecallerRead,
        num_steps: usize,
        window_size: usize,
    ) {
        assert!(window_size > 0);
        let num_flows = read.raw_measurements.len();
        let mut median_set = Vec::with_capacity(window_size);

        // Estimate and correct for additive offset.
        let mut next_normalizer = 0.0;
        let mut estim_flow = 0;
        let mut apply_flow = 0;
        for step in 0..num_steps {
            let window_end = estim_flow + window_size;
            let window_middle = estim_flow + window_size / 2;
            if window_middle > num_flows {
                break;
            }

            let mut normalizer = next_normalizer;
            median_set.clear();
            while estim_flow < window_end.min(num_flows) {
                if f64::from(read.prediction[estim_flow]) < 0.3 {
                    median_set
                        .push(read.raw_measurements[estim_flow] - read.prediction[estim_flow]);
                }
                estim_flow += 1;
            }
            if median_set.len() > 5 {
                let middle = median_set.len() / 2;
                let (_, &mut median, _) = median_set.select_nth_unstable_by(middle, f32::total_cmp);
                next_normalizer = median;
                if step == 0 {
                    normalizer = next_normalizer;
                }
            }

            let delta = (next_normalizer - normalizer) / window_size as f32;
            while apply_flow < window_middle.min(num_flows) {
                read.normalized_measurements[apply_flow] =
                    read.raw_measurements[apply_flow] - normalizer;
                normalizer += delta;
                apply_flow += 1;
            }
        }
        while apply_flow < num_flows {
            read.normalized_measurements[apply_flow] =
                read.raw_measurements[apply_flow] - next_normalizer;
            apply_flow += 1;
        }

        // Estimate and correct for multiplicative scaling.
        next_normalizer = 1.0;
        estim_flow = 0;
        apply_flow = 0;
        for step in 0..num_steps {
            let window_end = estim_flow + window_size;
            let window_middle = estim_flow + window_size / 2;
            if window_middle > num_flows {
                break;
            }

            let mut normalizer = next_normalizer;
            median_set.clear();
            while estim_flow < window_end.min(num_flows) {
                if read.prediction[estim_flow] > 0.5
                    && read.normalized_measurements[estim_flow] > 0.0
                {
                    median_set.push(
                        read.normalized_measurements[estim_flow] / read.prediction[estim_flow],
                    );
                }
                estim_flow += 1;
            }
            if median_set.len() > 5 {
                let middle = median_set.len() / 2;
                let (_, &mut median, _) = median_set.select_nth_unstable_by(middle, f32::total_cmp);
                next_normalizer = median;
                if step == 0 {
                    normalizer = next_normalizer;
                }
            }

            let delta = (next_normalizer - normalizer) / window_size as f32;
            while apply_flow < window_middle.min(num_flows) {
                read.normalized_measurements[apply_flow] /= normalizer;
                normalizer += delta;
                apply_flow += 1;
            }
        }
        read.normalized_measurements[apply_flow..num_flows]
            .iter_mut()
            .for_each(|measurement| *measurement /= next_normalizer);
    }

    pub fn normalize_and_solve(
        &mut self,
        read: &mut BasecallerRead,
        max_flows: usize,
        sliding_window: bool,
    ) {
        let window_size = self.window_size;
        let mut solve_flows = 0;
        let mut num_steps = 1;
        while solve_flows < max_flows {
            solve_flows = ((num_steps + 1) * window_size).min(max_flows);
            let restart_flows = if sliding_window {
                solve_flows.saturating_sub(100)
            } else {
                0
            };
            self.solve(read, solve_flows, restart_flows);
            self.windowed_normalize(read, num_steps, window_size);
            num_steps += 1;
        }
        self.solve(read, max_flows, 0);
    }

    pub fn simulate(&mut self, data: &mut BasecallerRead, max_flows: usize) {
        let path = &mut self.path[0];
        self.model.initialize_state(path);
        for &nuc in &data.sequence {
            if path.flow >= max_flows {
                break;
            }
            self.model
                .advance_state_in_place(path, nuc, self.model.flow_order.num_flows());
        }
        mem::swap(&mut data.prediction, &mut path.prediction);
    }

    pub fn solve(&mut self, read: &mut BasecallerRead, max_flows: usize, restart_flows: usize) {
        const NUC_INT_TO_CHAR: &[u8; 4] = b"ACGT";

        let num_flows = self.model.flow_order.num_flows();
        assert!(max_flows <= num_flows);

        for path in &mut self.path[1..] {
            path.in_use = false;
        }
        let root = &mut self.path[0];
        self.model.initialize_state(root);
        root.path_metric = 0.0;
        root.per_flow_metric = 0.0;
        root.residual_left_of_window = 0.0;
        root.dot_counter = 0;
        root.in_use = true;
        let mut space_on_stack = NUM_PATHS - 1;
        let mut sum_of_squares_upper_bound = 1e20;

        if restart_flows > 0 {
            let restart_flows = restart_flows.min(num_flows);
            for &nuc in &read.sequence {
                if root.flow >= restart_flows {
                    break;
                }
                self.model.advance_state_in_place(root, nuc, num_flows);
                if root.flow < num_flows {
                    root.sequence.push(nuc);
                }
            }
            if root.flow < restart_flows.saturating_sub(10) {
                mem::swap(&mut read.prediction, &mut root.prediction);
                return;
            }
            for flow in 0..root.window_start {
                let residual = read.normalized_measurements[flow] - root.prediction[flow];
                root.residual_left_of_window += residual * residual;
            }
        }

        read.sequence.clear();
        read.sequence.reserve(2 * num_flows);
        read.prediction.clear();
        read.prediction.resize(num_flows, 0.0);

        loop {
            // Prune paths that trail the most advanced path by too many flows.
            if space_on_stack < NUM_PATHS - 3 {
                let longest_path = self
                    .path
                    .iter()
                    .filter(|path| path.in_use)
                    .map(|path| path.flow)
                    .max()
                    .unwrap_or(0);
                if longest_path > MAX_PATH_DELAY {
                    for path in &mut self.path {
                        if path.in_use && path.flow < longest_path - MAX_PATH_DELAY {
                            path.in_use = false;
                            space_on_stack += 1;
                        }
                    }
                }
            }

            while space_on_stack < 4 {
                let mut max_per_flow_metric = -0.1;
                let mut max_metric_path = None;
                for (index, path) in self.path.iter().enumerate() {
                    if path.in_use && path.per_flow_metric > max_per_flow_metric {
                        max_per_flow_metric = path.per_flow_metric;
                        max_metric_path = Some(index);
                    }
                }
                let index = max_metric_path.expect("Treephaser path to prune");
                self.path[index].in_use = false;
                space_on_stack += 1;
            }

            // Select a path to expand in stack order.
            let mut parent_idx = None;
            let mut min_path_metric = 1000.0;
            for (index, path) in self.path.iter().enumerate() {
                if path.in_use && path.path_metric < min_path_metric {
                    min_path_metric = path.path_metric;
                    parent_idx = Some(index);
                }
            }
            let Some(parent_idx) = parent_idx else {
                break;
            };

            let mut empty = self
                .path
                .iter()
                .enumerate()
                .filter(|(_, path)| !path.in_use);
            let children: [usize; 4] =
                array::from_fn(|_| empty.next().expect("Treephaser free path").0);
            let mut penalties = [0.0; 4];

            for (index, &child_idx) in children.iter().enumerate() {
                let (parent, child) = parent_and_child(&mut self.path, parent_idx, child_idx);
                self.model
                    .advance_state(child, parent, NUC_INT_TO_CHAR[index], max_flows);
                if child.flow >= max_flows
                    || child.last_hp > MAX_HPXLEN
                    || parent.sequence.len() >= (2 * num_flows).saturating_sub(10)
                {
                    penalties[index] = 25.0;
                    continue;
                }

                child.path_metric = parent.residual_left_of_window;
                child.residual_left_of_window = parent.residual_left_of_window;
                let mut negative_penalty = 0.0;
                let mut other_penalty = 0.0;

                for flow in parent.window_start..child.window_end {
                    let residual = read.normalized_measurements[flow] - child.prediction[flow];
                    let residual_squared = residual * residual;
                    if flow < child.window_start {
                        child.residual_left_of_window += residual_squared;
                        child.path_metric += residual_squared;
                    } else if residual <= 0.0 {
                        child.path_metric += residual_squared;
                    }
                    if residual <= 0.0 {
                        negative_penalty += residual_squared;
                    } else if flow < child.flow {
                        other_penalty += residual_squared;
                    }
                }

                penalties[index] = other_penalty + NEGATIVE_MULTIPLIER * negative_penalty;
                other_penalty += negative_penalty;
                if child.flow > 0 {
                    child.per_flow_metric = ((f64::from(child.path_metric)
                        + 0.5 * f64::from(other_penalty))
                        / child.flow as f64) as f32;
                }
            }

            let mut best_nuc = 0;
            for index in 1..penalties.len() {
                if penalties[best_nuc] > penalties[index] {
                    best_nuc = index;
                }
            }

            for (index, &child_idx) in children.iter().enumerate() {
                let (parent, child) = parent_and_child(&mut self.path, parent_idx, child_idx);
                if penalties[index] >= 20.0
                    || child.path_metric > sum_of_squares_upper_bound
                    || penalties[index] - penalties[best_nuc] >= EXTEND_THRESHOLD
                {
                    continue;
                }

                let dot_signal = (read.normalized_measurements[child.flow]
                    - parent.prediction[child.flow])
                    / child.state[child.flow];
                child.dot_counter = if dot_signal < DOT_THRESHOLD {
                    parent.dot_counter + 1
                } else {
                    0
                };
                if child.dot_counter > 1 {
                    continue;
                }

                child.in_use = true;
                space_on_stack -= 1;
                child.prediction[..parent.window_start]
                    .copy_from_slice(&parent.prediction[..parent.window_start]);
                if child.window_end < max_flows {
                    child.prediction[child.window_end..max_flows].fill(0.0);
                }
                child.sequence.clone_from(&parent.sequence);
                child.sequence.push(NUC_INT_TO_CHAR[index]);
            }

            let parent = &mut self.path[parent_idx];
            let mut sum_of_squares = parent.residual_left_of_window;
            for flow in parent.window_start..max_flows {
                let residual = read.normalized_measurements[flow] - parent.prediction[flow];
                sum_of_squares += residual * residual;
            }
            if sum_of_squares < sum_of_squares_upper_bound {
                mem::swap(&mut read.prediction, &mut parent.prediction);
                mem::swap(&mut read.sequence, &mut parent.sequence);
                sum_of_squares_upper_bound = sum_of_squares;
            }

            parent.in_use = false;
            space_on_stack += 1;
        }
    }
}

fn parent_and_child(
    paths: &mut [TreephaserPath],
    parent: usize,
    child: usize,
) -> (&TreephaserPath, &mut TreephaserPath) {
    debug_assert_ne!(parent, child);
    if parent < child {
        let (left, right) = paths.split_at_mut(child);
        (&left[parent], &mut right[0])
    } else {
        let (left, right) = paths.split_at_mut(parent);
        (&right[0], &mut left[child])
    }
}
