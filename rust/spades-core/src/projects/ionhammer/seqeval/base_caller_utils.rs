// Copyright (c) 2023-2024 SPAdes team
// Copyright (C) 2012 Ion Torrent Systems, Inc.
// All Rights Reserved. See upstream LICENSE for details.

use std::ops::Index;

#[derive(Clone, Debug)]
pub struct FlowOrder {
    cycle_nucs: Vec<u8>,
    full_nucs: Vec<u8>,
    full_ints: Vec<i32>,
    num_flows: usize,
}

impl FlowOrder {
    pub fn new(cycle_nucs: &[u8], num_flows: usize) -> Self {
        let mut order = Self {
            cycle_nucs: cycle_nucs.to_vec(),
            full_nucs: Vec::new(),
            full_ints: Vec::new(),
            num_flows,
        };
        order.build_full_arrays();
        order
    }

    pub fn set_flow_order(&mut self, cycle_nucs: &[u8], num_flows: usize) {
        self.cycle_nucs.clear();
        self.cycle_nucs.extend_from_slice(cycle_nucs);
        self.num_flows = num_flows;
        self.build_full_arrays();
    }

    pub fn set_cycle_nucs(&mut self, cycle_nucs: &[u8]) {
        self.set_flow_order(cycle_nucs, self.num_flows);
    }

    pub fn set_num_flows(&mut self, num_flows: usize) {
        self.num_flows = num_flows;
        self.build_full_arrays();
    }

    pub fn str(&self) -> &[u8] {
        &self.cycle_nucs
    }

    pub fn is_ok(&self) -> bool {
        self.num_flows > 0 && !self.cycle_nucs.is_empty()
    }

    pub fn int_at(&self, flow: usize) -> i32 {
        self.full_ints[flow]
    }

    pub fn nuc_at(&self, flow: usize) -> u8 {
        self.full_nucs[flow]
    }

    pub fn num_flows(&self) -> usize {
        self.num_flows
    }

    pub fn full_nucs(&self) -> &[u8] {
        &self.full_nucs
    }

    pub fn bases_to_flows(&self, sequence: &[u8], ionogram: &mut [i32]) -> usize {
        let mut flows = 0;
        let mut bases = 0;
        while flows < ionogram.len().min(self.num_flows) && bases < sequence.len() {
            ionogram[flows] = 0;
            while sequence.get(bases) == Some(&self.full_nucs[flows]) {
                ionogram[flows] += 1;
                bases += 1;
            }
            flows += 1;
        }
        flows
    }

    pub fn flows_to_bases(&self, ionogram: &[i8], bases: &mut Vec<u8>) -> i32 {
        let ionogram = &ionogram[..ionogram.len().min(self.num_flows)];
        let num_bases = ionogram.iter().map(|&len| i32::from(len)).sum::<i32>();
        bases.clear();
        bases.reserve(num_bases.max(0) as usize + 1);
        for (flow, &len) in ionogram.iter().enumerate() {
            bases.extend((0..len).map(|_| self.nuc_at(flow)));
        }
        num_bases
    }

    pub fn nuc_to_int(nuc: u8) -> i32 {
        match nuc {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => -1,
        }
    }

    pub fn int_to_nuc(idx: i32) -> u8 {
        match idx {
            0 => b'A',
            1 => b'C',
            2 => b'G',
            3 => b'T',
            _ => b'N',
        }
    }

    fn build_full_arrays(&mut self) {
        if self.cycle_nucs.is_empty() {
            return;
        }
        self.full_nucs.clear();
        self.full_nucs
            .extend(self.cycle_nucs.iter().copied().cycle().take(self.num_flows));
        self.full_ints.clear();
        self.full_ints
            .extend(self.full_nucs.iter().copied().map(Self::nuc_to_int));
    }
}

impl Default for FlowOrder {
    fn default() -> Self {
        Self::new(b"TACG", 0)
    }
}

impl Index<usize> for FlowOrder {
    type Output = u8;

    fn index(&self, index: usize) -> &Self::Output {
        &self.full_nucs[index]
    }
}

pub const MAX_KEY_FLOWS: usize = 64;

#[derive(Clone, Debug)]
pub struct KeySequence {
    name: Vec<u8>,
    bases: Vec<u8>,
    flows_length: usize,
    flows: [i32; MAX_KEY_FLOWS],
}

impl KeySequence {
    pub fn new(flow_order: &FlowOrder, key_string: &[u8], key_name: &[u8]) -> Self {
        let mut sequence = Self::default();
        sequence.set(flow_order, key_string, key_name);
        sequence
    }

    pub fn set(&mut self, flow_order: &FlowOrder, key_string: &[u8], key_name: &[u8]) {
        self.name.clear();
        self.name.extend_from_slice(key_name);
        self.bases.clear();
        self.bases.extend_from_slice(key_string);
        self.bases.make_ascii_uppercase();
        self.flows_length = flow_order.bases_to_flows(&self.bases, &mut self.flows);
    }

    pub fn name(&self) -> &[u8] {
        &self.name
    }

    pub fn bases(&self) -> &[u8] {
        &self.bases
    }

    pub fn bases_length(&self) -> usize {
        self.bases.len()
    }

    pub fn flows(&self) -> &[i32] {
        &self.flows
    }

    pub fn flows_length(&self) -> usize {
        self.flows_length
    }
}

impl Default for KeySequence {
    fn default() -> Self {
        Self {
            name: Vec::new(),
            bases: Vec::new(),
            flows_length: 0,
            flows: [0; MAX_KEY_FLOWS],
        }
    }
}

impl Index<usize> for KeySequence {
    type Output = i32;

    fn index(&self, index: usize) -> &Self::Output {
        &self.flows[index]
    }
}
