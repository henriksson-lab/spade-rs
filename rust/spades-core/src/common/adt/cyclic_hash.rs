// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use crate::common::sequence::nucl::{dignucl, nucl_complement};

pub type Digest = u64;
pub type CharType = u8;

pub trait SequenceHasher: Default {
    fn new(seed: u32) -> Self;
    fn hash(&self, value: CharType) -> Digest;
}

#[derive(Clone, Copy, Default)]
pub struct NdnaSeqHash {
    seed: u32,
}

impl NdnaSeqHash {
    const DA: Digest = 0x3c8bfbb395c60474;
    const DC: Digest = 0x3193c18562a02b4c;
    const DG: Digest = 0x20323ed082572324;
    const DT: Digest = 0x295549f54be24456;

    pub fn new(seed: u32) -> Self {
        Self { seed }
    }

    pub fn hash(&self, value: CharType) -> Digest {
        let hash = match value {
            0 => Self::DA,
            1 => Self::DC,
            2 => Self::DG,
            3 => Self::DT,
            _ => {
                #[cfg(feature = "expensive-checks")]
                assert!(false, "expected an encoded nucleotide");
                0
            }
        };
        hash ^ (hash.wrapping_mul(u64::from(self.seed)) >> 23)
    }
}

impl SequenceHasher for NdnaSeqHash {
    fn new(seed: u32) -> Self {
        Self::new(seed)
    }

    fn hash(&self, value: CharType) -> Digest {
        self.hash(value)
    }
}

#[derive(Clone, Copy, Default)]
pub struct DnaSeqHash {
    inner_hash: NdnaSeqHash,
}

impl DnaSeqHash {
    pub fn new(seed: u32) -> Self {
        Self {
            inner_hash: NdnaSeqHash::new(seed),
        }
    }

    pub fn hash(&self, value: CharType) -> Digest {
        self.inner_hash.hash(dignucl(value))
    }
}

impl SequenceHasher for DnaSeqHash {
    fn new(seed: u32) -> Self {
        Self::new(seed)
    }

    fn hash(&self, value: CharType) -> Digest {
        self.hash(value)
    }
}

pub struct CyclicHash<H = NdnaSeqHash, const PRECISION: u32 = 64> {
    n: usize,
    r: u32,
    hasher: H,
    mask1: Digest,
    maskn: Digest,
}

impl<H: SequenceHasher, const PRECISION: u32> CyclicHash<H, PRECISION> {
    const fn mask(bits: u32) -> Digest {
        let high_bit = 1 << (bits - 1);
        high_bit ^ (high_bit - 1)
    }

    const fn roln(&self, value: Digest) -> Digest {
        ((value & self.maskn) << self.r) | value.wrapping_shr(PRECISION - self.r)
    }

    const fn rol1(&self, value: Digest) -> Digest {
        ((value & self.mask1) << 1) | (value >> (PRECISION - 1))
    }

    #[allow(dead_code)]
    const fn ror1(&self, value: Digest) -> Digest {
        (value >> 1) | ((value & 1) << (PRECISION - 1))
    }

    pub fn new(n: u32) -> Self {
        assert!((2..=Digest::BITS).contains(&PRECISION));
        let r = n % PRECISION;
        Self {
            n: n as usize,
            r,
            hasher: H::new(Self::mask(PRECISION) as u32),
            mask1: Self::mask(PRECISION - 1),
            maskn: Self::mask(PRECISION - r),
        }
    }

    fn compute(&self, sequence: impl ExactSizeIterator<Item = CharType>) -> Digest {
        assert!(self.n <= sequence.len());
        let mut answer = 0;
        for value in sequence.take(self.n) {
            answer = self.rol1(answer) ^ self.hasher.hash(value);
        }
        answer
    }

    pub fn hash(&self, sequence: impl ExactSizeIterator<Item = CharType>) -> Digest {
        self.compute(sequence)
    }

    pub fn hash_update(&self, hash: Digest, outgoing: CharType, incoming: CharType) -> Digest {
        self.rol1(hash) ^ self.roln(self.hasher.hash(outgoing)) ^ self.hasher.hash(incoming)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CyclicDigest {
    pub fwd: Digest,
    pub rvs: Digest,
}

impl CyclicDigest {
    pub const fn new() -> Self {
        Self { fwd: 0, rvs: 0 }
    }

    pub const fn value(&self) -> Digest {
        self.fwd.wrapping_add(self.rvs)
    }

    pub fn str(&self) -> String {
        format!("fwd {}; rvs {}; val {}", self.fwd, self.rvs, self.value())
    }
}

impl From<CyclicDigest> for Digest {
    fn from(value: CyclicDigest) -> Self {
        value.value()
    }
}

#[derive(Clone)]
pub struct SymmetricCyclicHash<H = NdnaSeqHash> {
    hasher: H,
    n: u32,
}

impl<H: SequenceHasher> SymmetricCyclicHash<H> {
    const fn rol(value: Digest, shift: u32) -> Digest {
        value.rotate_left(shift)
    }

    const fn ror(value: Digest, shift: u32) -> Digest {
        value.rotate_right(shift)
    }

    pub fn new(n: u32) -> Self {
        Self {
            hasher: H::default(),
            n,
        }
    }

    fn compute<I>(&self, sequence: I) -> CyclicDigest
    where
        I: Iterator<Item = CharType> + ExactSizeIterator + DoubleEndedIterator + Clone,
    {
        let n = self.n as usize;
        assert!(n <= sequence.len());
        let mut answer = CyclicDigest::new();
        let prefix = sequence.take(n);
        for value in prefix.clone() {
            answer.fwd = Self::rol(answer.fwd, 1) ^ self.hasher.hash(value);
        }
        for value in prefix.rev() {
            answer.rvs = Self::rol(answer.rvs, 1) ^ self.hasher.hash(nucl_complement(value));
        }
        answer
    }

    pub fn hash<I>(&self, sequence: I) -> CyclicDigest
    where
        I: Iterator<Item = CharType> + ExactSizeIterator + DoubleEndedIterator + Clone,
    {
        self.compute(sequence)
    }

    pub fn hash_update(
        &self,
        hash: CyclicDigest,
        outgoing: CharType,
        incoming: CharType,
    ) -> CyclicDigest {
        CyclicDigest {
            fwd: Self::rol(hash.fwd, 1)
                ^ Self::rol(self.hasher.hash(outgoing), self.n)
                ^ self.hasher.hash(incoming),
            rvs: Self::ror(hash.rvs, 1)
                ^ Self::ror(self.hasher.hash(nucl_complement(outgoing)), 1)
                ^ Self::rol(
                    self.hasher.hash(nucl_complement(incoming)),
                    self.n.wrapping_sub(1),
                ),
        }
    }
}
