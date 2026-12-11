// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::HashMap;
use std::hash::{Hash, Hasher};

use bytemuck::cast_slice;
use xxhash_rust::xxh3::Xxh3DefaultBuilder;

use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::seq_common::SeqElementType;

type Word = SeqElementType;

#[derive(PartialEq, Eq)]
struct PackedKey<const N: usize>([Word; N]);

impl<const N: usize> PackedKey<N> {
    fn new(words: &[Word]) -> Self {
        Self(words[..N].try_into().expect("fixed k-mer width"))
    }
}

impl<const N: usize> Hash for PackedKey<N> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write(cast_slice(&self.0));
    }
}

type Entries<'a> = Box<dyn Iterator<Item = (&'a [Word], &'a [Word])> + 'a>;

trait PackedMap: Send + Sync {
    fn erase(&mut self, key: &[Word]);
    fn set(&mut self, key: &[Word], value: &[Word]) -> bool;
    fn find(&self, key: &[Word]) -> Option<&[Word]>;
    fn clear(&mut self);
    fn size(&self) -> usize;
    fn entries(&self) -> Entries<'_>;
}

type WordMap<const N: usize> = HashMap<PackedKey<N>, [Word; N], Xxh3DefaultBuilder>;

impl<const N: usize> PackedMap for WordMap<N> {
    fn erase(&mut self, key: &[Word]) {
        self.remove(&PackedKey::new(key));
    }

    fn set(&mut self, key: &[Word], value: &[Word]) -> bool {
        let value = value[..N].try_into().expect("fixed k-mer width");
        self.insert(PackedKey::new(key), value).is_none()
    }

    fn find(&self, key: &[Word]) -> Option<&[Word]> {
        self.get(&PackedKey::new(key)).map(<[Word; N]>::as_slice)
    }

    fn clear(&mut self) {
        HashMap::clear(self);
    }

    fn size(&self) -> usize {
        self.len()
    }

    fn entries(&self) -> Entries<'_> {
        Box::new(self.iter().map(|(key, value)| (&key.0[..], &value[..])))
    }
}

/// A k-mer substitution table keyed by exactly the active native words.
/// The buckets use the same zero-seed XXH3 byte hash as the upstream trie.
pub struct KmerMap {
    k: u32,
    mapping: Box<dyn PackedMap>,
}

impl KmerMap {
    pub fn new(k: u32) -> Self {
        assert!(
            k as usize <= RtSeq::MAX_SIZE,
            "k-mer map exceeds packed capacity"
        );
        let word_count = RtSeq::get_data_size(k as usize);
        let mapping: Box<dyn PackedMap> =
            include!(concat!(env!("OUT_DIR"), "/kmer_map_dispatch.rs"));
        Self { k, mapping }
    }

    pub fn erase(&mut self, key: &RtSeq) {
        self.mapping.erase(key.data());
    }

    pub fn set(&mut self, key: &RtSeq, value: &RtSeq) -> bool {
        self.set_raw(key.data(), value.data())
    }

    pub fn set_raw(&mut self, key: &[Word], value: &[Word]) -> bool {
        self.mapping.set(key, value)
    }

    pub fn count(&self, key: &RtSeq) -> bool {
        self.find(key).is_some()
    }

    pub fn find(&self, key: &RtSeq) -> Option<&[Word]> {
        self.find_raw(key.data())
    }

    pub fn find_raw(&self, key: &[Word]) -> Option<&[Word]> {
        self.mapping.find(key)
    }

    pub fn clear(&mut self) {
        self.mapping.clear();
    }

    pub fn size(&self) -> usize {
        self.mapping.size()
    }

    pub(super) fn raw_entries(&self) -> impl Iterator<Item = (&[Word], &[Word])> + '_ {
        self.mapping.entries()
    }

    pub fn iter(&self) -> impl Iterator<Item = (RtSeq, RtSeq)> + '_ {
        self.raw_entries().map(|(key, value)| {
            (
                RtSeq::from_const_data(self.k as usize, key),
                RtSeq::from_const_data(self.k as usize, value),
            )
        })
    }
}
