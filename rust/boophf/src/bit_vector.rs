// Port of boomphf::bitVector in the vendored BooPHF.h. See LICENSE.

use std::io::{self, Read, Write};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

use crate::archive::{
    allocation_error, invalid_archive, read_u64, read_usize, read_words, write_words,
};

const WORD_BITS: u64 = 64;
const RANK_BITS: u64 = 512;

#[derive(Debug, Default)]
pub struct BitVector {
    size: u64,
    words: Vec<AtomicU64>,
    ranks: Vec<u64>,
}

impl Clone for BitVector {
    fn clone(&self) -> Self {
        Self {
            size: self.size,
            words: self
                .words
                .iter()
                .map(|word| AtomicU64::new(word.load(Relaxed)))
                .collect(),
            ranks: self.ranks.clone(),
        }
    }
}

impl BitVector {
    pub fn new(size: u64) -> io::Result<Self> {
        let mut result = Self::default();
        result.resize(size)?;
        Ok(result)
    }

    pub fn resize(&mut self, size: u64) -> io::Result<()> {
        let count = word_count(size)?;
        self.words
            .try_reserve_exact(count.saturating_sub(self.words.len()))
            .map_err(allocation_error)?;
        self.words.resize_with(count, AtomicU64::default);
        self.size = size;
        Ok(())
    }

    pub fn size(&self) -> u64 {
        self.size
    }

    pub fn is_empty(&self) -> bool {
        self.size == 0
    }

    pub fn bit_size(&self) -> u64 {
        (self.words.len() as u64 + self.ranks.capacity() as u64) * WORD_BITS
    }

    pub fn clear(&mut self) {
        for word in &mut self.words {
            *word.get_mut() = 0;
        }
    }

    pub fn clear_interval(&mut self, start: u64, size: u64) {
        let range = Self::word_interval(start, size);
        for word in &mut self.words[range] {
            *word.get_mut() = 0;
        }
    }

    pub fn clear_collisions(&mut self, start: u64, size: u64, collisions: &mut Self) {
        let range = Self::word_interval(start, size);
        let count = range.len();
        for (word, collision) in self.words[range]
            .iter_mut()
            .zip(&mut collisions.words[..count])
        {
            *word.get_mut() &= !*collision.get_mut();
        }
        collisions.clear();
    }

    fn word_interval(start: u64, size: u64) -> std::ops::Range<usize> {
        assert_eq!(start % WORD_BITS, 0);
        assert_eq!(size % WORD_BITS, 0);
        let start = (start / WORD_BITS) as usize;
        start..start + (size / WORD_BITS) as usize
    }

    #[inline]
    pub fn get(&self, pos: u64) -> u64 {
        (self.get64(pos / WORD_BITS) >> (pos % WORD_BITS)) & 1
    }

    #[inline]
    pub fn get64(&self, word: u64) -> u64 {
        self.words[word as usize].load(Relaxed)
    }

    #[inline]
    pub fn atomic_test_and_set(&self, pos: u64) -> u64 {
        let mask = 1 << (pos % WORD_BITS);
        let old = self.words[(pos / WORD_BITS) as usize].fetch_or(mask, Relaxed);
        u64::from(old & mask != 0)
    }

    pub fn set(&self, pos: u64) {
        assert!(pos < self.size);
        self.atomic_test_and_set(pos);
    }

    pub fn reset(&self, pos: u64) {
        let mask = 1 << (pos % WORD_BITS);
        self.words[(pos / WORD_BITS) as usize].fetch_and(!mask, Relaxed);
    }

    /// Appends samples and returns the last rank, matching the native method.
    pub fn build_ranks(&mut self, offset: u64) -> io::Result<u64> {
        let native_capacity = (2 + self.size / RANK_BITS) as usize;
        self.ranks
            .try_reserve_exact(native_capacity.saturating_sub(self.ranks.len()))
            .map_err(allocation_error)?;
        let mut rank = offset;
        for (i, word) in self.words.iter_mut().enumerate() {
            if i % (RANK_BITS / WORD_BITS) as usize == 0 {
                self.ranks.push(rank);
            }
            rank = rank.wrapping_add(u64::from(word.get_mut().count_ones()));
        }
        Ok(rank)
    }

    #[inline(always)]
    pub fn rank(&self, pos: u64) -> u64 {
        let word = (pos / WORD_BITS) as usize;
        let block = (pos / RANK_BITS) as usize;
        let start = block * (RANK_BITS / WORD_BITS) as usize;
        let mut rank = self.ranks[block];
        for previous in &self.words[start..word] {
            rank = rank.wrapping_add(u64::from(previous.load(Relaxed).count_ones()));
        }
        let mask = (1 << (pos % WORD_BITS)) - 1;
        rank.wrapping_add(u64::from(
            (self.words[word].load(Relaxed) & mask).count_ones(),
        ))
    }

    pub fn print(&self, output: &mut (impl Write + ?Sized)) -> io::Result<()> {
        writeln!(output, "bit array of size {}: ", self.size)?;
        for pos in 0..self.size {
            if pos % 10 == 0 {
                write!(output, " ({pos}) ")?;
            }
            write!(output, "{}", self.get(pos))?;
        }
        writeln!(output, "\nrank array : size {} ", self.ranks.len())?;
        for (i, rank) in self.ranks.iter().enumerate() {
            write!(output, "{i} :  {rank},  ")?;
        }
        writeln!(output)
    }

    pub fn save(&self, output: &mut (impl Write + ?Sized)) -> io::Result<()> {
        output.write_all(&self.size.to_ne_bytes())?;
        output.write_all(&(self.words.len() as u64).to_ne_bytes())?;
        write_words(output, self.words.iter().map(|word| word.load(Relaxed)))?;
        output.write_all(&self.ranks.len().to_ne_bytes())?;
        write_words(output, self.ranks.iter().copied())
    }

    pub fn load(input: &mut (impl Read + ?Sized)) -> io::Result<Self> {
        Self::read(input, None)
    }

    pub(crate) fn read(
        input: &mut (impl Read + ?Sized),
        expected: Option<(u64, u64)>,
    ) -> io::Result<Self> {
        let size = read_u64(input)?;
        let count = read_u64(input)?;
        let word_count = if expected.is_none() && size == 0 && count == 0 {
            0
        } else {
            word_count(size).map_err(|_| invalid_archive("invalid BooPHF bit size"))?
        };
        if expected.is_some_and(|(domain, _)| size != domain) || count != word_count as u64 {
            return Err(invalid_archive("invalid BooPHF bitmap shape"));
        }
        let mut words = read_words(input, word_count, AtomicU64::new)?;
        let rank_count = read_usize(input)?;
        if expected.is_some() && rank_count as u64 != size / RANK_BITS + 1 {
            return Err(invalid_archive("invalid BooPHF rank count"));
        }
        let mut ranks = read_words(input, rank_count, |word| word)?;
        if let Some((_, size)) = expected
            && ranks.iter().any(|&rank| rank > size)
        {
            return Err(invalid_archive("invalid BooPHF rank"));
        }
        words.shrink_to_fit();
        ranks.shrink_to_fit();
        Ok(Self { size, words, ranks })
    }
}

fn word_count(size: u64) -> io::Result<usize> {
    usize::try_from(size / WORD_BITS + 1)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "BooPHF bitmap is too large"))
}
