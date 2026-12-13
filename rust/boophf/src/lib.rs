// Port of the BooPHF header vendored by SPAdes. Copyright (c) 2015 Guillaume Rizk.
// The xorshift generator was written by Sebastiano Vigna and dedicated to the
// public domain. See LICENSE and SOURCES.md.

//! BooPHF's cascade of collision-free bitmaps and exact final-level hash table.

mod archive;
mod bit_vector;
mod build_workers;
mod final_hash;

use std::collections::HashMap;
use std::collections::hash_map::Entry;
use std::io::{self, Read, Write};
use std::sync::RwLock;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use archive::{allocation_error, invalid_archive, read_array, read_u64, read_usize};
pub use bit_vector::BitVector;
use build_workers::{BuildWorkers, lane_slice};
use final_hash::gnu_archive_order;

/// The first two cascade hashes, in high/low order for a 128-bit digest.
pub type HashPair = [u64; 2];
pub type InternalHash = HashPair;

pub const NOT_FOUND: u64 = u64::MAX;

#[inline]
pub fn popcount_64(word: u64) -> u32 {
    word.count_ones()
}

/// Native hasher for a key stored in the exact final table.
#[inline]
pub fn internal_hash([first, mut second]: HashPair) -> u64 {
    second ^= second << 23;
    (second ^ first ^ (second >> 17) ^ (first >> 26)).wrapping_add(first)
}

/// Advance the vendored xorshift128+ recurrence.
#[inline]
pub fn next_hash(state: &mut HashPair) -> u64 {
    let [mut first, second] = *state;
    first ^= first << 23;
    let next = first ^ second ^ (first >> 17) ^ (second >> 26);
    *state = [second, next];
    next.wrapping_add(second)
}

#[inline]
pub fn fast_range64(word: u64, domain: u64) -> u64 {
    (u128::from(word) * u128::from(domain) >> 64) as u64
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ConflictPolicy {
    /// Return an error if multiple records have the same 128-bit hash.
    Error,
    /// Report a collision and keep the first assigned slot.
    #[default]
    Warning,
    /// Remove collided hashes from lookup.
    Ignore,
}

#[derive(Clone, Copy, Debug)]
pub struct BuildOptions {
    pub gamma: f64,
    pub percent_elements_loaded: f32,
    pub levels: u32,
    pub conflict_policy: ConflictPolicy,
}

impl Default for BuildOptions {
    fn default() -> Self {
        Self {
            gamma: 2.0,
            percent_elements_loaded: 0.03,
            levels: 25,
            conflict_policy: ConflictPolicy::Warning,
        }
    }
}

impl BuildOptions {
    pub const fn spades() -> Self {
        Self {
            gamma: 4.0,
            percent_elements_loaded: 0.03,
            levels: 25,
            conflict_policy: ConflictPolicy::Ignore,
        }
    }
}

#[derive(Debug, Default)]
pub struct Level {
    pub hash_domain: u64,
    pub bitset: BitVector,
}

impl Level {
    #[inline]
    pub fn get(&self, raw_hash: u64) -> u64 {
        self.bitset.get(fast_range64(raw_hash, self.hash_domain))
    }
}

#[derive(Debug)]
pub struct Mphf {
    options: BuildOptions,
    levels: Vec<Level>,
    size: u64,
    collision_probability: f64,
    last_rank: u64,
    final_hash: HashMap<HashPair, u64>,
    final_insertions: Vec<HashPair>,
    built: bool,
}

impl Default for Mphf {
    fn default() -> Self {
        Self {
            options: BuildOptions::default(),
            levels: Vec::new(),
            size: 0,
            collision_probability: f64::NAN,
            last_rank: 0,
            final_hash: HashMap::new(),
            final_insertions: Vec::new(),
            built: false,
        }
    }
}

impl Mphf {
    pub const NOT_FOUND: u64 = NOT_FOUND;

    pub fn new(size: usize, options: BuildOptions) -> io::Result<Self> {
        let mut result = Self::default();
        result.init(size, options)?;
        Ok(result)
    }

    pub fn init(&mut self, size: usize, options: BuildOptions) -> io::Result<()> {
        if !options.percent_elements_loaded.is_finite() {
            return Err(invalid_setup("invalid BooPHF fast-mode fraction"));
        }
        let (unrounded_domain, collision_probability) = setup(size as u64, options)?;
        let mut levels = Vec::new();
        levels
            .try_reserve_exact(options.levels as usize)
            .map_err(allocation_error)?;
        for index in 0..options.levels {
            levels.push(Level {
                hash_domain: level_domain(unrounded_domain, collision_probability, index)?,
                bitset: BitVector::default(),
            });
        }
        *self = Self {
            options,
            levels,
            size: size as u64,
            collision_probability,
            ..Self::default()
        };
        Ok(())
    }

    pub fn build<R>(
        &mut self,
        range: R,
        hasher: impl Fn(R::Item) -> HashPair + Sync,
    ) -> io::Result<()>
    where
        R: Clone + IntoIterator + Sync,
    {
        self.build_ranges(&[range], 1, hasher)
    }

    pub fn build_hashes(&mut self, hashes: &[HashPair]) -> io::Result<()> {
        self.build(hashes, |&hash| hash)
    }

    /// Build from reiterable ranges. Each worker scans a disjoint set of
    /// ranges. Fast-mode captures and final slots retain input order.
    pub fn build_ranges<R>(
        &mut self,
        ranges: &[R],
        threads: usize,
        hasher: impl Fn(R::Item) -> HashPair + Sync,
    ) -> io::Result<()>
    where
        R: Clone + IntoIterator + Sync,
    {
        if threads == 0 {
            return Err(invalid_setup("BooPHF requires a positive thread count"));
        }
        if self.size == 0 {
            return Ok(());
        }
        self.built = false;
        self.final_hash.clear();
        self.final_insertions.clear();
        let fast_portion = f64::from(self.options.percent_elements_loaded);
        let mut fast_mode = fast_portion > 0.0;
        let fast_limit = fast_portion * self.size as f64;
        if fast_limit >= usize::MAX as f64 {
            return Err(invalid_setup("BooPHF fast-mode capture is too large"));
        }
        let fast_limit = fast_limit as usize;
        let fast_level = (0..self.levels.len())
            .find(|&level| self.collision_probability.powf(level as f64) < fast_portion)
            .unwrap_or(self.levels.len());
        let final_level = self.levels.len() - 1;
        let lanes = threads.min(ranges.len()).max(1);
        let shared = RwLock::new(BuildState {
            mphf: self,
            captured: Vec::new(),
            phase: None,
        });
        let work = |lane| {
            let state = shared.read().expect("BooPHF build state");
            let phase = state.phase.as_ref().expect("active BooPHF build level");
            if phase.from_capture {
                for &hash in lane_slice(&state.captured, lanes, lane) {
                    phase.insert(state.mphf, hash);
                }
                return CapturedRecords::default();
            }
            let mut captured = CapturedRecords::default();
            for range in lane_slice(ranges, lanes, lane) {
                for item in range.clone() {
                    let hash = hasher(item);
                    if phase.insert(state.mphf, hash) {
                        captured.push(hash);
                    }
                }
            }
            captured
        };

        BuildWorkers::scoped(lanes, &work, |team| {
            let mut rank = 0;
            for index in 0..=final_level {
                let mut state = shared.write().expect("BooPHF build state");
                let domain = state.mphf.levels[index].hash_domain;
                let mut bitmap = BitVector::new(domain)?;
                let from_capture = fast_mode && index > fast_level;
                if index == final_level {
                    let BuildState { mphf, captured, .. } = &mut *state;
                    mphf.process_final_level(
                        index,
                        ranges,
                        &hasher,
                        from_capture.then_some(captured.as_slice()),
                    )?;
                } else {
                    let capture_limit = (fast_mode && index == fast_level).then_some(fast_limit);
                    state.phase = Some(BuildPhase {
                        index,
                        domain,
                        from_capture,
                        capture_limit,
                        seen: AtomicUsize::new(0),
                        bitmap,
                        collisions: BitVector::new(domain)?,
                    });
                    drop(state);
                    let parts = team.dispatch(&work);
                    state = shared.write().expect("BooPHF build state");
                    let phase = state.phase.take().expect("completed BooPHF build level");
                    bitmap = phase.bitmap;
                    let mut collisions = phase.collisions;
                    if capture_limit.is_some() {
                        let count = phase.seen.into_inner();
                        fast_mode = count <= fast_limit
                            && parts.iter().all(|part| !part.allocation_failed)
                            && state.captured.try_reserve_exact(count).is_ok();
                        if fast_mode {
                            state
                                .captured
                                .extend(parts.into_iter().flat_map(|part| part.hashes));
                        }
                    }
                    bitmap.clear_collisions(0, domain, &mut collisions);
                }
                rank = bitmap.build_ranks(rank)?;
                state.mphf.levels[index].bitset = bitmap;
            }
            let mut state = shared.write().expect("BooPHF build state");
            state.mphf.last_rank = rank;
            state.mphf.built = true;
            Ok(())
        })
    }

    /// SPAdes packed-record convenience. Records are borrowed without copying.
    pub fn build_packed(
        ranges: &[&[u8]],
        record_bytes: usize,
        threads: usize,
        hasher: impl Fn(&[u8]) -> HashPair + Sync,
    ) -> io::Result<Self> {
        if record_bytes == 0 || !ranges.iter().all(|bytes| bytes.len() % record_bytes == 0) {
            return Err(invalid_setup(
                "BooPHF requires complete nonzero-width records",
            ));
        }
        let size = ranges.iter().try_fold(0usize, |total, bytes| {
            total
                .checked_add(bytes.len() / record_bytes)
                .ok_or_else(|| invalid_setup("too many BooPHF records"))
        })?;
        let ranges: Vec<_> = ranges
            .iter()
            .filter(|bytes| !bytes.is_empty())
            .map(|bytes| bytes.chunks_exact(record_bytes))
            .collect();
        let mut result = Self::new(size, BuildOptions::spades())?;
        result.build_ranges(&ranges, threads, hasher)?;
        Ok(result)
    }

    fn process_final_level<R>(
        &mut self,
        index: usize,
        ranges: &[R],
        hasher: &impl Fn(R::Item) -> HashPair,
        captured: Option<&[HashPair]>,
    ) -> io::Result<()>
    where
        R: Clone + IntoIterator,
    {
        let mut next_index = 0;
        let mut insert = |hash: HashPair| {
            if self.get_level(hash, index).0 != index {
                return Ok(());
            }
            let slot = next_index;
            next_index += 1;
            self.insert_final(hash, slot)
        };
        if let Some(hashes) = captured {
            for &hash in hashes {
                insert(hash)?;
            }
        } else {
            for range in ranges {
                for item in range.clone() {
                    insert(hasher(item))?;
                }
            }
        }
        Ok(())
    }

    fn insert_final(&mut self, hash: HashPair, slot: u64) -> io::Result<()> {
        match self.final_hash.entry(hash) {
            Entry::Vacant(entry) => {
                self.final_insertions.push(hash);
                entry.insert(slot);
            }
            Entry::Occupied(mut entry) => match self.options.conflict_policy {
                ConflictPolicy::Error => {
                    return Err(invalid_setup("collision on a 128-bit BooPHF key"));
                }
                ConflictPolicy::Warning => {
                    eprintln!("BooPHF collision on a 128-bit hash. Check for duplicate input keys.")
                }
                ConflictPolicy::Ignore => {
                    entry.insert(NOT_FOUND);
                }
            },
        }
        Ok(())
    }

    #[inline(always)]
    fn get_level(&self, mut hash: HashPair, max_level: usize) -> (usize, u64) {
        let stop = max_level.min(self.levels.len() - 1);
        for (index, level) in self.levels[..stop].iter().enumerate() {
            let raw = iterate_hash(&mut hash, index);
            if level.get(raw) != 0 {
                return (index, raw);
            }
        }
        (stop, iterate_hash(&mut hash, stop))
    }

    /// This is a minimal perfect hash, so a non-member can map to an occupied slot.
    #[inline]
    pub fn lookup_hash(&self, hash: HashPair) -> u64 {
        #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
        if std::arch::is_x86_feature_detected!("popcnt") {
            // SAFETY: Runtime CPU detection guarantees popcnt support.
            return unsafe { self.lookup_popcnt(hash) };
        }
        self.lookup_impl(hash)
    }

    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    #[target_feature(enable = "popcnt")]
    unsafe fn lookup_popcnt(&self, hash: HashPair) -> u64 {
        self.lookup_impl(hash)
    }

    #[inline(always)]
    fn lookup_impl(&self, hash: HashPair) -> u64 {
        if !self.built || self.size == 0 {
            return NOT_FOUND;
        }
        let (index, raw) = self.get_level(hash, self.levels.len());
        if index == self.levels.len() - 1 {
            let slot = self.final_hash.get(&hash).copied().unwrap_or(NOT_FOUND);
            return if slot == NOT_FOUND {
                slot
            } else {
                slot.wrapping_add(self.last_rank)
            };
        }
        let level = &self.levels[index];
        level.bitset.rank(fast_range64(raw, level.hash_domain))
    }

    #[inline]
    pub fn lookup<K>(&self, key: K, hasher: impl FnOnce(K) -> HashPair) -> u64 {
        self.lookup_hash(hasher(key))
    }

    pub fn size(&self) -> u64 {
        self.size
    }

    pub fn is_empty(&self) -> bool {
        self.size == 0
    }

    pub fn mem_size(&self) -> u64 {
        if !self.built || self.size == 0 {
            return 0;
        }
        self.levels
            .iter()
            .map(|level| level.bitset.bit_size() / 8)
            .sum::<u64>()
            + self.last_level_size() * 42
    }

    pub fn prob_collision(&self) -> f64 {
        self.collision_probability
    }

    pub fn last_level_size(&self) -> u64 {
        self.final_hash.len() as u64
    }

    pub fn save(&self, output: &mut (impl Write + ?Sized)) -> io::Result<()> {
        if !self.built && self.size != 0 {
            return Err(invalid_setup("cannot save an unbuilt BooPHF index"));
        }
        output.write_all(&self.options.gamma.to_ne_bytes())?;
        output.write_all(&self.options.levels.to_ne_bytes())?;
        output.write_all(&self.last_rank.to_ne_bytes())?;
        output.write_all(&self.size.to_ne_bytes())?;
        if self.size != 0 {
            for level in &self.levels {
                level.bitset.save(output)?;
            }
        }
        output.write_all(&self.final_hash.len().to_ne_bytes())?;
        for hash in gnu_archive_order(&self.final_insertions) {
            for word in hash {
                output.write_all(&word.to_ne_bytes())?;
            }
            output.write_all(&self.final_hash[&hash].to_ne_bytes())?;
        }
        Ok(())
    }

    pub fn load(input: &mut (impl Read + ?Sized)) -> io::Result<Self> {
        let gamma = f64::from_ne_bytes(read_array(input)?);
        let levels = u32::from_ne_bytes(read_array(input)?);
        let last_rank = read_u64(input)?;
        let size = read_u64(input)?;
        let options = BuildOptions {
            gamma,
            levels,
            ..BuildOptions::default()
        };
        let (unrounded_domain, collision_probability) =
            setup(size, options).map_err(|_| invalid_archive("invalid BooPHF archive header"))?;
        if size != 0 && last_rank > size {
            return Err(invalid_archive("invalid BooPHF final rank"));
        }
        let mut result = Self {
            options,
            size,
            last_rank,
            collision_probability,
            built: true,
            ..Self::default()
        };
        if size != 0 {
            for index in 0..levels {
                let hash_domain = level_domain(unrounded_domain, collision_probability, index)
                    .map_err(|_| invalid_archive("invalid BooPHF level domain"))?;
                let bitset = BitVector::read(input, Some((hash_domain, size)))?;
                result.levels.push(Level {
                    hash_domain,
                    bitset,
                });
            }
        }
        let final_count = read_usize(input)?;
        if final_count as u64 > size || final_count > u32::MAX as usize {
            return Err(invalid_archive("invalid BooPHF final hash size"));
        }
        for _ in 0..final_count {
            let hash = [read_u64(input)?, read_u64(input)?];
            let slot = read_u64(input)?;
            if slot != NOT_FOUND && slot >= size {
                return Err(invalid_archive("invalid BooPHF final hash slot"));
            }
            if result.final_hash.insert(hash, slot).is_none() {
                result.final_insertions.push(hash);
            }
        }
        Ok(result)
    }
}

#[inline]
fn iterate_hash(hash: &mut HashPair, level: usize) -> u64 {
    match level {
        0 => hash[0],
        1 => hash[1],
        _ => next_hash(hash),
    }
}

fn setup(size: u64, options: BuildOptions) -> io::Result<(u64, f64)> {
    if !options.gamma.is_finite()
        || options.gamma <= 0.0
        || options.levels == 0
        || options.levels > i32::MAX as u32
    {
        return Err(invalid_setup("invalid BooPHF gamma or level count"));
    }
    let slots = options.gamma * size as f64;
    let domain = slots.ceil();
    if domain >= isize::MAX as f64 {
        return Err(invalid_setup("BooPHF domain is too large"));
    }
    let probability = if size == 0 {
        f64::NAN
    } else {
        1.0 - ((slots - 1.0) / slots).powf((size - 1) as f64)
    };
    Ok((domain as u64, probability))
}

fn level_domain(domain: u64, probability: f64, index: u32) -> io::Result<u64> {
    let scaled = domain as f64 * probability.powf(f64::from(index));
    if domain == 0 {
        return Ok(64);
    }
    if !scaled.is_finite() || scaled < 0.0 || scaled >= isize::MAX as f64 {
        return Err(invalid_setup("invalid BooPHF cascade domain"));
    }
    Ok(((scaled as u64).div_ceil(64) * 64).max(64))
}

struct BuildState<'a> {
    mphf: &'a mut Mphf,
    captured: Vec<HashPair>,
    phase: Option<BuildPhase>,
}

struct BuildPhase {
    index: usize,
    domain: u64,
    from_capture: bool,
    capture_limit: Option<usize>,
    seen: AtomicUsize,
    bitmap: BitVector,
    collisions: BitVector,
}

impl BuildPhase {
    #[inline]
    fn insert(&self, mphf: &Mphf, hash: HashPair) -> bool {
        let (level, raw_hash) = mphf.get_level(hash, self.index);
        if level != self.index {
            return false;
        }
        let slot = fast_range64(raw_hash, self.domain);
        if self.bitmap.atomic_test_and_set(slot) != 0 {
            self.collisions.atomic_test_and_set(slot);
        }
        self.capture_limit
            .is_some_and(|limit| self.seen.fetch_add(1, Relaxed) < limit)
    }
}

#[derive(Default)]
struct CapturedRecords {
    hashes: Vec<HashPair>,
    allocation_failed: bool,
}

impl CapturedRecords {
    fn push(&mut self, hash: HashPair) {
        if self.allocation_failed {
            return;
        }
        if self.hashes.len() == self.hashes.capacity() && self.hashes.try_reserve(1).is_err() {
            self.allocation_failed = true;
        } else {
            self.hashes.push(hash);
        }
    }
}

fn invalid_setup(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message)
}
