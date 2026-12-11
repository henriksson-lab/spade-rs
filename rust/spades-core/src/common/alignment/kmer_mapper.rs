// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};
use std::sync::{Arc, RwLock, RwLockReadGuard, Weak};

use super::kmer_map::KmerMap;
use crate::common::adt::kmer_vector::KmerVector;
use crate::common::assembly_graph::core::action_handlers::{ActionHandler, GraphActionHandler};
use crate::common::assembly_graph::core::debruijn_data::DeBruijnDataMaster;
use crate::common::assembly_graph::core::graph_core::EdgeId;
use crate::common::assembly_graph::core::observable_graph::{HandlerId, ObservableGraph};
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::io::binary::NativeValue;
use crate::common::sequence::rtseq::{RtSeq, RuntimeSeqLess2};
use crate::common::sequence::seq_common::{MAX_TS, SeqElementType};
use crate::common::sequence::sequence::Sequence;
use crate::common::sequence::sequence_tools::UniformPositionAligner;

struct MapperState {
    k: u32,
    mapping: KmerMap,
    normalized: bool,
}

impl MapperState {
    fn new(k: u32) -> Self {
        Self {
            k,
            mapping: KmerMap::new(k),
            normalized: false,
        }
    }

    fn get_non_trivial_root(&self, kmer: &[SeqElementType]) -> Option<&[SeqElementType]> {
        let mut answer = None;
        let mut rawval = self.mapping.find_raw(kmer);
        let mut steps = 0;
        while let Some(value) = rawval {
            if steps == self.mapping.size() {
                // A malformed archive can contain a cycle.
                return None;
            }
            answer = Some(value);
            rawval = self.mapping.find_raw(value);
            steps += 1;
        }
        if steps > 1 { answer } else { None }
    }

    fn normalize(&mut self) {
        if self.normalized {
            return;
        }

        let k = self.k as usize;
        let padding = (RtSeq::T_NUCL - k % RtSeq::T_NUCL) % RtSeq::T_NUCL;
        let last_word_mask = SeqElementType::MAX >> (2 * padding);
        let mut all = KmerVector::<RtSeq>::new(k, self.mapping.size() / 20);
        for (kmer, value) in self.mapping.raw_entries() {
            if kmer[kmer.len() - 1] & !last_word_mask != 0 {
                // Archive reads can preserve padding bits. Keep the masked-key
                // lookup used by the typed iterator for those records.
                let masked = RtSeq::from_const_data(k, kmer);
                if self
                    .mapping
                    .find(&masked)
                    .and_then(|value| self.mapping.find_raw(value))
                    .is_some()
                {
                    all.push_sequence(&masked);
                }
            } else if self.mapping.find_raw(value).is_some() {
                all.push_back(kmer);
            }
        }

        for kmer in all.iter() {
            if let Some(root) = self.get_non_trivial_root(kmer) {
                let mut words = [0; MAX_TS];
                words[..root.len()].copy_from_slice(root);
                let inserted = self.mapping.set_raw(kmer, &words);
                debug_assert!(!inserted, "normalization must update an existing key");
            }
        }
        self.normalized = true;
    }

    fn remap_kmers(&mut self, old_s: &Sequence, new_s: &Sequence) {
        let k = self.k as usize;
        if old_s.size() < k || new_s.size() < k {
            return;
        }
        let old_length = old_s.size() - k + 1;
        let new_length = new_s.size() - k + 1;
        let aligner = UniformPositionAligner::new(old_length, new_length);
        let mut old_kmer: RtSeq = old_s.start_runtime(k);
        old_kmer >>= b'A';
        for i in k - 1..old_s.size() {
            old_kmer <<= old_s.get(i);
            if self.mapping.count(&old_kmer) {
                continue;
            }

            let old_kmer_offset = i - (k - 1);
            let mut new_kmer_offset = aligner.get_position(old_kmer_offset);
            if old_kmer_offset * 2 + 1 == old_length && new_length % 2 == 0 {
                let middle = RtSeq::from_sequence(k - 1, new_s, new_length / 2);
                if RuntimeSeqLess2::less(&middle, &!middle) != 0 {
                    new_kmer_offset = new_length - 1 - new_kmer_offset;
                }
            }
            let new_kmer = RtSeq::from_sequence(k, new_s, new_kmer_offset);
            if old_kmer == new_kmer {
                continue;
            }

            if self.mapping.count(&new_kmer) {
                if self.substitute(&new_kmer) == old_kmer {
                    self.mapping.erase(&new_kmer);
                } else {
                    continue;
                }
            }
            self.mapping.set(&old_kmer, &new_kmer);
            self.normalized = false;
        }
    }

    fn substitute(&self, kmer: &RtSeq) -> RtSeq {
        if kmer.size() != self.k as usize {
            return *kmer;
        }
        let Some(mut value) = self.mapping.find(kmer) else {
            return *kmer;
        };
        for _ in 0..self.mapping.size() {
            if let Some(next) = self.mapping.find_raw(value) {
                value = next;
            } else {
                return RtSeq::from_const_data(self.k as usize, value);
            }
        }
        // A cyclic chain has no terminal substitution.
        *kmer
    }

    fn can_substitute(&self, kmer: &RtSeq) -> bool {
        kmer.size() == self.k as usize && self.mapping.count(kmer)
    }

    fn clear(&mut self) {
        self.normalized = false;
        self.mapping.clear();
    }
}

/// Tracks k-mer substitutions created by graph glue events.
pub struct KmerMapper {
    k: u32,
    inner: Arc<RwLock<MapperState>>,
}

impl KmerMapper {
    pub fn new(graph: &PositionGraph) -> Self {
        Self::with_k(graph.master().k() + 1)
    }

    pub fn with_k(k: u32) -> Self {
        assert!(k > 0, "k-mer mapper requires positive k");
        Self {
            k,
            inner: Arc::new(RwLock::new(MapperState::new(k))),
        }
    }

    pub fn attach(&self, graph: &mut ObservableGraph<DeBruijnDataMaster>) -> HandlerId {
        graph.add_action_handler(GraphActionHandler::new(
            "KmerMapper",
            KmerMapperHandler(Arc::downgrade(&self.inner)),
        ))
    }

    pub fn view(&self) -> KmerMapperView<'_> {
        KmerMapperView(self.inner.read().expect("k-mer mapper lock poisoned"))
    }

    pub fn k(&self) -> u32 {
        self.k
    }

    pub fn normalize(&self) {
        self.inner
            .write()
            .expect("k-mer mapper lock poisoned")
            .normalize();
    }

    pub fn remap_kmers(&self, old_s: &Sequence, new_s: &Sequence) {
        self.inner
            .write()
            .expect("k-mer mapper lock poisoned")
            .remap_kmers(old_s, new_s);
    }

    pub fn substitute(&self, kmer: &RtSeq) -> RtSeq {
        self.view().substitute(kmer)
    }

    pub fn can_substitute(&self, kmer: &RtSeq) -> bool {
        self.view().can_substitute(kmer)
    }

    pub fn bin_write(&self, file: &mut impl Write) -> io::Result<()> {
        let view = self.view();
        view.size().write_raw(file)?;
        for (key, value) in view.iter() {
            if !key.bin_write(file) || !value.bin_write(file) {
                return Err(io::Error::other("could not write k-mer substitution"));
            }
        }
        Ok(())
    }

    pub fn bin_read(&self, file: &mut impl Read) -> io::Result<()> {
        let mut state = MapperState::new(self.k);
        let size = usize::read_raw(file)?;
        for _ in 0..size {
            let mut key = RtSeq::new(self.k as usize);
            let mut value = RtSeq::new(self.k as usize);
            if !key.bin_read(file) || !value.bin_read(file) {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "incomplete k-mer substitution",
                ));
            }
            state.mapping.set(&key, &value);
        }
        *self.inner.write().expect("k-mer mapper lock poisoned") = state;
        Ok(())
    }

    pub fn clear(&self) {
        self.inner
            .write()
            .expect("k-mer mapper lock poisoned")
            .clear();
    }

    pub fn size(&self) -> usize {
        self.view().size()
    }
}

pub struct KmerMapperView<'a>(RwLockReadGuard<'a, MapperState>);

impl KmerMapperView<'_> {
    pub fn iter(&self) -> impl Iterator<Item = (RtSeq, RtSeq)> + '_ {
        self.0.mapping.iter()
    }

    pub fn substitute(&self, kmer: &RtSeq) -> RtSeq {
        self.0.substitute(kmer)
    }

    pub fn can_substitute(&self, kmer: &RtSeq) -> bool {
        self.0.can_substitute(kmer)
    }

    pub fn size(&self) -> usize {
        self.0.mapping.size()
    }
}

struct KmerMapperHandler(Weak<RwLock<MapperState>>);

impl ActionHandler<DeBruijnDataMaster> for KmerMapperHandler {
    fn is_alive(&self) -> bool {
        self.0.strong_count() != 0
    }

    fn handle_glue(
        &mut self,
        graph: &mut PositionGraph,
        new_edge: EdgeId,
        edge1: EdgeId,
        edge2: EdgeId,
    ) {
        if let Some(inner) = self.0.upgrade() {
            let old = graph.edge_data(edge1).nucls();
            let replacement = graph.edge_data(edge2).nucls();
            debug_assert!(graph.edge_data(new_edge).nucls() == replacement);
            inner
                .write()
                .expect("k-mer mapper lock poisoned")
                .remap_kmers(old, replacement);
        }
    }
}
