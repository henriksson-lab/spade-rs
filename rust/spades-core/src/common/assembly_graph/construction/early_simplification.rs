// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, thread};

use crate::common::io::kmers::kmer_iterator::RawKmerIterator;
use crate::common::kmer_index::extension_index::kmer_extension_index::{
    DeBruijnExtensionIndex, KeyWithHash,
};
use crate::common::kmer_index::kmer_mph::kmer_index::MphfBackend;
use crate::common::math::xmath;
use crate::common::sequence::rtseq::RtSeq;
use crate::common::sequence::seq_common::SeqElementType;

type TipsArray<'a, M> = [Vec<KeyWithHash<'a, M>>; 4];

fn remove_inconsistent_forward_links<M: MphfBackend>(
    index: &DeBruijnExtensionIndex<M>,
    key: &KeyWithHash<'_, M>,
) -> usize {
    let mut count = 0;
    let mask = index.get_value(key);
    for c in 0..4 {
        if mask.check_outgoing(c) {
            let next = index.get_outgoing(key, c);
            if !index.check_incoming(&next, key.get(0)) {
                index.delete_outgoing(key, c);
                count += 1;
            }
        }
    }
    count
}

fn chunk_count(nthreads: usize) -> io::Result<usize> {
    nthreads
        .checked_mul(10)
        .filter(|&chunks| chunks != 0)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid clipping thread count"))
}

fn map_chunks<T: Send, R: Send>(
    chunks: &mut [T],
    nthreads: usize,
    process: impl Fn(&mut T) -> R + Sync,
) -> io::Result<Vec<R>> {
    if nthreads == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected at least one clipping worker",
        ));
    }
    if nthreads == 1 || chunks.len() <= 1 {
        return Ok(chunks.iter_mut().map(process).collect());
    }

    let group_size = chunks.len().div_ceil(nthreads);
    thread::scope(|scope| {
        let process = &process;
        let workers: Vec<_> = chunks
            .chunks_mut(group_size)
            .map(|group| scope.spawn(move || group.iter_mut().map(process).collect::<Vec<_>>()))
            .collect();
        let mut results = Vec::new();
        for worker in workers {
            results.extend(worker.join().expect("clipping worker panicked"));
        }
        Ok(results)
    })
}

fn read_kmer(reader: &mut RawKmerIterator<RtSeq>, k: usize) -> io::Result<Option<RtSeq>> {
    let Some(words) = reader.next_record()? else {
        return Ok(None);
    };
    if words.len() != RtSeq::get_data_size(k) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "clipping input record disagrees with the extension index k-mer width",
        ));
    }
    let packed: &[SeqElementType] = words;
    Ok(Some(RtSeq::from_const_data(k, packed)))
}

struct ClippedChunk<'a, M> {
    junctions: Vec<KeyWithHash<'a, M>>,
    removed_kmers: usize,
    error: Option<io::Error>,
}

impl<M> Default for ClippedChunk<'_, M> {
    fn default() -> Self {
        Self {
            junctions: Vec::new(),
            removed_kmers: 0,
            error: None,
        }
    }
}

fn finish_clipping<M: MphfBackend + Sync>(
    index: &DeBruijnExtensionIndex<M>,
    mut chunks: Vec<ClippedChunk<'_, M>>,
    nthreads: usize,
) -> io::Result<usize> {
    // The tips have been isolated, so their roots can still reference them
    // even if a reader reported an error partway through its chunk.
    map_chunks(&mut chunks, nthreads, |chunk| {
        for key in &chunk.junctions {
            remove_inconsistent_forward_links(index, key);
        }
    })?;
    chunks.into_iter().try_fold(0, |total, chunk| {
        if let Some(error) = chunk.error {
            Err(error)
        } else {
            Ok(total + chunk.removed_kmers)
        }
    })
}

pub struct EarlyTipClipperProcessor<'a, M> {
    index: &'a DeBruijnExtensionIndex<M>,
    length_bound: usize,
}

impl<'a, M: MphfBackend + Sync> EarlyTipClipperProcessor<'a, M> {
    pub fn new(index: &'a DeBruijnExtensionIndex<M>, length_bound: usize) -> Self {
        Self {
            index,
            length_bound,
        }
    }

    pub fn clip_tips(&self, nthreads: usize) -> io::Result<usize> {
        self.clip_tips_with_chunks(chunk_count(nthreads)?, nthreads)
    }

    pub fn clip_tips_from_readers(
        &self,
        readers: &mut [RawKmerIterator<RtSeq>],
        nthreads: usize,
    ) -> io::Result<usize> {
        let chunks = map_chunks(readers, nthreads, |reader| {
            let mut chunk = ClippedChunk::default();
            chunk.error = self.clip_tip_chunk(reader, &mut chunk).err();
            chunk
        })?;
        finish_clipping(self.index, chunks, nthreads)
    }

    fn clip_tip_chunk(
        &self,
        reader: &mut RawKmerIterator<RtSeq>,
        chunk: &mut ClippedChunk<'a, M>,
    ) -> io::Result<()> {
        let mut tips = std::array::from_fn(|_| Vec::with_capacity(self.length_bound));
        while let Some(sequence) = read_kmer(reader, self.index.k())? {
            for oriented in [sequence, !sequence] {
                let key = self.index.construct_kwh(oriented);
                if self.index.outgoing_edge_count(&key) >= 2 {
                    let removed = self.remove_forward(&key, &mut tips);
                    chunk.removed_kmers += removed;
                    if removed != 0 {
                        chunk.junctions.push(key);
                    }
                }
            }
        }
        Ok(())
    }

    fn find_forward<'k>(&self, mut key: KeyWithHash<'k, M>, tip: &mut Vec<KeyWithHash<'k, M>>) {
        let mut mask = self.index.get_value(&key);
        while tip.len() < self.length_bound
            && mask.check_unique_incoming()
            && mask.check_unique_outgoing()
        {
            let next = self.index.get_outgoing(&key, mask.get_unique_outgoing());
            tip.push(key);
            key = next;
            mask = self.index.get_value(&key);
        }
        tip.push(key);
        if !mask.check_unique_incoming() || !mask.is_dead_end() {
            tip.clear();
        }
    }

    fn remove_tip(&self, tip: &[KeyWithHash<'_, M>]) -> usize {
        for key in tip {
            self.index.isolate_vertex(key);
        }
        tip.len()
    }

    fn remove_tips(&self, tips: &TipsArray<'_, M>, max: usize) -> usize {
        tips.iter()
            .filter(|tip| tip.len() < max)
            .map(|tip| self.remove_tip(tip))
            .sum()
    }

    fn remove_forward<'k>(&self, key: &KeyWithHash<'k, M>, tips: &mut TipsArray<'k, M>) -> usize {
        let mut max = 0;
        let mask = self.index.get_value(key);
        for (c, tip) in tips.iter_mut().enumerate() {
            tip.clear();
            if mask.check_outgoing(c as u8) {
                let next = self.index.get_outgoing(key, c as u8);
                self.find_forward(next, tip);
                let length = if tip.is_empty() {
                    usize::MAX
                } else {
                    tip.len()
                };
                max = max.max(length);
            }
        }
        self.remove_tips(tips, max)
    }

    fn clip_tips_with_chunks(&self, n_chunks: usize, nthreads: usize) -> io::Result<usize> {
        self.clip_tips_from_readers(&mut self.index.kmer_readers(n_chunks)?, nthreads)
    }
}

type AtEdge<'a, M> = (KeyWithHash<'a, M>, u8);

pub struct EarlyLowComplexityClipperProcessor<'a, M> {
    index: &'a DeBruijnExtensionIndex<M>,
    ratio: f64,
    min_len: usize,
    max_len: usize,
}

impl<'a, M: MphfBackend + Sync> EarlyLowComplexityClipperProcessor<'a, M> {
    pub fn new(
        index: &'a DeBruijnExtensionIndex<M>,
        at_ratio: f64,
        min_length: usize,
        max_length: usize,
    ) -> Self {
        Self {
            index,
            ratio: at_ratio,
            min_len: min_length,
            max_len: max_length,
        }
    }

    pub fn remove_at_edges(&self, nthreads: usize) -> io::Result<usize> {
        let mut readers = self.index.kmer_readers(chunk_count(nthreads)?)?;
        self.remove_at_edges_from_readers(&mut readers, nthreads)
    }

    pub fn remove_at_edges_from_readers(
        &self,
        readers: &mut [RawKmerIterator<RtSeq>],
        nthreads: usize,
    ) -> io::Result<usize> {
        let threshold = self.index.k() as f64 * self.ratio;
        let mut at_edges = map_chunks(readers, nthreads, |reader| {
            self.find_at_edges(reader, threshold)
        })?
        .into_iter()
        .collect::<io::Result<Vec<_>>>()?;

        let n_edges = at_edges.iter().map(Vec::len).sum();
        map_chunks(&mut at_edges, nthreads, |edges| {
            for (key, c) in edges {
                if self.index.check_outgoing(key, *c) {
                    let next = self.index.get_outgoing(key, *c);
                    self.index.delete_outgoing(key, *c);
                    self.index.delete_incoming(&next, key.get(0));
                }
            }
        })?;
        Ok(n_edges)
    }

    fn find_at_edges(
        &self,
        reader: &mut RawKmerIterator<RtSeq>,
        threshold: f64,
    ) -> io::Result<Vec<AtEdge<'a, M>>> {
        let k = self.index.k();
        let mut edges = Vec::new();
        while let Some(sequence) = read_kmer(reader, k)? {
            for oriented in [sequence, !sequence] {
                let key = self.index.construct_kwh(oriented);
                let extensions = self.index.get_value(&key);
                if !extensions.is_junction() {
                    continue;
                }

                let mut counts = [0; 4];
                for i in 0..k {
                    counts[oriented.get(i) as usize] += 1;
                }
                let most_common = counts.into_iter().max().expect("four nucleotide counts");
                if xmath::ls(most_common as f64, threshold) {
                    continue;
                }

                for c in 0..4 {
                    if extensions.check_outgoing(c) {
                        let next = self.index.get_value(&self.index.get_outgoing(&key, c));
                        if next.is_junction() || next.is_dead_end() {
                            edges.push((key.clone(), c));
                        }
                    }
                }
            }
        }
        Ok(edges)
    }

    pub fn remove_at_tips(&self, nthreads: usize) -> io::Result<usize> {
        let mut readers = self.index.kmer_readers(chunk_count(nthreads)?)?;
        self.remove_at_tips_from_readers(&mut readers, nthreads)
    }

    pub fn remove_at_tips_from_readers(
        &self,
        readers: &mut [RawKmerIterator<RtSeq>],
        nthreads: usize,
    ) -> io::Result<usize> {
        let chunks = map_chunks(readers, nthreads, |reader| {
            let mut chunk = ClippedChunk::default();
            chunk.error = self.clip_at_tip_chunk(reader, &mut chunk).err();
            chunk
        })?;
        finish_clipping(self.index, chunks, nthreads)
    }

    fn clip_at_tip_chunk(
        &self,
        reader: &mut RawKmerIterator<RtSeq>,
        chunk: &mut ClippedChunk<'a, M>,
    ) -> io::Result<()> {
        let k = self.index.k();
        let mut tip = Vec::with_capacity(self.max_len);
        while let Some(sequence) = read_kmer(reader, k)? {
            for oriented in [sequence, !sequence] {
                let mut key = self.index.construct_kwh(oriented);
                let mut mask = self.index.get_value(&key);
                if !mask.is_dead_end() || !mask.check_unique_incoming() {
                    continue;
                }

                let mut counts = [0; 4];
                tip.clear();
                loop {
                    counts[key.get(k - 1) as usize] += 1;
                    let previous = self.index.get_incoming(&key, mask.get_unique_incoming());
                    tip.push(key);
                    key = previous;
                    mask = self.index.get_value(&key);
                    if tip.len() >= self.max_len || mask.is_junction() {
                        break;
                    }
                }

                if mask.is_dead_start() || !mask.is_junction() {
                    continue;
                }
                let flank = tip.len() - 1..self.min_len;
                if !flank.is_empty() && self.min_len > k {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "A/T tip complexity window exceeds the junction k-mer width",
                    ));
                }
                for i in flank {
                    counts[key.get(k - 1 - i) as usize] += 1;
                }
                let most_common = counts.into_iter().max().expect("four nucleotide counts");
                let threshold = tip.len().max(self.min_len) as f64 * self.ratio;
                if xmath::ls(most_common as f64, threshold) {
                    continue;
                }

                chunk.junctions.push(key);
                chunk.removed_kmers += tip.len();
                for key in &tip {
                    self.index.isolate_vertex(key);
                }
            }
        }
        Ok(())
    }
}
