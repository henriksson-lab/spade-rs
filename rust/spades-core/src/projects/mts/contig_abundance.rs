// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fmt::{self, Write},
    fs::File,
    io::{self, BufReader},
    marker::PhantomData,
    path::{Path, PathBuf},
};

use crate::common::{
    io::kmers::mmapped_reader::MmappedRecordArrayReader,
    kmer_index::{
        kmer_mph::boophf::Boophf,
        ph_map::{
            kmer_maps::KeyStoringMap, perfect_hash_map::InvertableMapKey,
            storing_traits::InvertableStoring,
        },
    },
    math::xmath::ls,
    sequence::{nucl::is_nucl, rtseq::RtSeq},
};

pub type Mpl = u16;
pub const INVALID_MPL: Mpl = Mpl::MAX;
pub type MplVector = Vec<Mpl>;
pub type Abundance = f32;
pub type Var = f32;
pub type Profile<T> = Vec<T>;
pub type KmerProfile<'a> = &'a [Mpl];
pub type KmerProfiles<'a> = Vec<KmerProfile<'a>>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AbVar {
    pub ab: Abundance,
    pub var: Var,
}

impl fmt::Display for AbVar {
    fn fmt(&self, output: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(output, "{}\t{}", self.ab, self.var)
    }
}

pub struct KmerProfileIndex {
    index: KeyStoringMap<RtSeq, usize, Boophf, InvertableStoring>,
    profiles: MmappedRecordArrayReader<Mpl>,
    sample_count: usize,
}

fn with_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    let mut path = prefix.as_os_str().to_os_string();
    path.push(suffix);
    path.into()
}

impl KmerProfileIndex {
    pub fn new(k: u32, prefix: &Path, sample_count: usize) -> io::Result<Self> {
        if k == 0 || k as usize > RtSeq::MAX_SIZE || sample_count == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid abundance index k-mer length or sample count",
            ));
        }
        let index_file = with_suffix(prefix, ".kmm");
        let mut index = KeyStoringMap::new(k);
        index.bin_read(&mut BufReader::new(File::open(&index_file)?), &index_file)?;
        if index.k() != k {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "abundance index k-mer length differs from configuration",
            ));
        }
        let data_size = sample_count
            .checked_mul(index.size())
            .and_then(|size| size.checked_mul(size_of::<Mpl>()))
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "profile size overflow"))?;
        let profiles_file = with_suffix(prefix, ".bpr");
        let profiles = MmappedRecordArrayReader::read_owned(
            &profiles_file,
            sample_count,
            false,
            0,
            data_size,
        )?;
        let checksum = profiles
            .data()
            .iter()
            .step_by(4096 / size_of::<Mpl>())
            .fold(0_u16, |sum, &value| sum.wrapping_add(value));
        eprintln!("K-mer abundance index loaded. Checksum {checksum}");
        Ok(Self {
            index,
            profiles,
            sample_count,
        })
    }

    pub fn sample_count(&self) -> usize {
        self.sample_count
    }

    pub fn construct(&self, sequence: RtSeq) -> InvertableMapKey<'_, RtSeq, Boophf> {
        self.index.construct_kwh(sequence)
    }

    pub fn get(
        &self,
        key: &InvertableMapKey<'_, RtSeq, Boophf>,
    ) -> io::Result<Option<KmerProfile<'_>>> {
        if !self.index.valid(key) {
            return Ok(None);
        }
        let offset = self.index.get_value_with(key, |offset, _| *offset);
        let profile = offset
            .checked_add(self.sample_count)
            .and_then(|end| self.profiles.data().get(offset..end))
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid k-mer profile offset")
            })?;
        Ok(Some(profile))
    }
}

pub fn mean_vector(profiles: &[impl AsRef<[Abundance]>]) -> Option<Profile<Abundance>> {
    let mut mean = vec![0.0; profiles.first()?.as_ref().len()];
    for profile in profiles {
        for (total, &value) in mean.iter_mut().zip(profile.as_ref()) {
            *total += value;
        }
    }
    for value in &mut mean {
        *value /= profiles.len() as f32;
    }
    Some(mean)
}

pub fn print_vector(profile: &[impl fmt::Display], delimiter: &str) -> String {
    let mut output = String::new();
    for value in profile {
        write!(output, "{value}{delimiter}").expect("writing to a String");
    }
    output
}

pub fn sample_mpls(profiles: &[KmerProfile<'_>], sample: usize) -> MplVector {
    profiles.iter().map(|profile| profile[sample]).collect()
}

pub fn sample_median(sample: &mut [Mpl]) -> Abundance {
    let middle = sample.len() / 2;
    f32::from(*sample.select_nth_unstable(middle).1)
}

pub fn sample_median_with_variance(sample: &mut [Mpl]) -> AbVar {
    let ab = sample_median(&mut sample.to_vec());
    for value in sample.iter_mut() {
        *value = value.abs_diff(ab as Mpl);
    }
    AbVar {
        ab,
        var: sample_median(sample),
    }
}

pub fn winsored_mean_impl(sample: &mut [Mpl]) -> Abundance {
    if sample.len() == 1 {
        return f32::from(sample[0]);
    }
    let offset = (sample.len() as f32 * 0.05).ceil() as usize;
    let length = sample.len();
    sample.select_nth_unstable(length - offset);
    for position in 0..offset {
        sample[position] = sample[offset];
        sample[length - position - 1] = sample[length - offset - 1];
    }
    sample.iter().map(|&value| u64::from(value)).sum::<u64>() as f32 / length as f32
}

pub fn variance(sample: &[Mpl], mean: Abundance) -> Var {
    let sum = sample
        .iter()
        .map(|&value| u64::from(value).pow(2))
        .sum::<u64>();
    sum as f32 / sample.len() as f32 - mean * mean
}

pub trait WinsoredMean {
    fn winsored_mean(sample: &mut [Mpl]) -> Self;
}

impl WinsoredMean for Abundance {
    fn winsored_mean(sample: &mut [Mpl]) -> Self {
        winsored_mean_impl(sample)
    }
}

impl WinsoredMean for AbVar {
    fn winsored_mean(sample: &mut [Mpl]) -> Self {
        let ab = winsored_mean_impl(sample);
        Self {
            ab,
            var: variance(sample, ab),
        }
    }
}

pub fn count_profile<T>(
    profiles: &[KmerProfile<'_>],
    estimator: impl Fn(&mut [Mpl]) -> T,
) -> Profile<T> {
    (0..profiles[0].len())
        .map(|sample| estimator(&mut sample_mpls(profiles, sample)))
        .collect()
}

pub trait ClusterAnalyzer<T> {
    fn analyze(&self, profiles: &[KmerProfile<'_>]) -> Option<Profile<T>>;
}

pub struct TrivialClusterAnalyzer<T>(PhantomData<T>);

impl<T: WinsoredMean> ClusterAnalyzer<T> for TrivialClusterAnalyzer<T> {
    fn analyze(&self, profiles: &[KmerProfile<'_>]) -> Option<Profile<T>> {
        (!profiles.is_empty()).then(|| count_profile(profiles, T::winsored_mean))
    }
}

pub fn split_on_ns(sequence: &[u8]) -> impl Iterator<Item = &[u8]> {
    sequence
        .split(|&base| !is_nucl(base))
        .filter(|fragment| !fragment.is_empty())
}

pub struct ProfileCounter<T> {
    k: usize,
    cluster_analyzer: Box<dyn ClusterAnalyzer<T>>,
    min_earmark_share: f64,
    profile_index: KmerProfileIndex,
}

impl<T> ProfileCounter<T> {
    pub fn new(
        k: u32,
        cluster_analyzer: Box<dyn ClusterAnalyzer<T>>,
        prefix: &Path,
        sample_count: usize,
        min_earmark_share: f64,
    ) -> io::Result<Self> {
        Ok(Self {
            k: k as usize,
            cluster_analyzer,
            min_earmark_share,
            profile_index: KmerProfileIndex::new(k, prefix, sample_count)?,
        })
    }

    pub fn profile(&self, sequence: &[u8]) -> io::Result<Option<Profile<T>>> {
        if sequence.len() < self.k {
            return Ok(None);
        }
        let mut profiles = Vec::new();
        for fragment in split_on_ns(sequence).filter(|fragment| fragment.len() >= self.k) {
            let kmer = RtSeq::from_sequence(self.k, fragment, 0).shift_right(b'A');
            let mut key = self.profile_index.construct(kmer);
            for &base in &fragment[self.k - 1..] {
                key <<= base;
                if let Some(profile) = self.profile_index.get(&key)? {
                    profiles.push(profile);
                }
            }
        }
        let share = profiles.len() as f64 / (sequence.len() - self.k + 1) as f64;
        if ls(share, self.min_earmark_share) {
            return Ok(None);
        }
        Ok(self.cluster_analyzer.analyze(&profiles))
    }
}

pub fn make_trivial<T: WinsoredMean + 'static>(
    k: u32,
    prefix: &Path,
    sample_count: usize,
) -> io::Result<ProfileCounter<T>> {
    ProfileCounter::new(
        k,
        Box::new(TrivialClusterAnalyzer(PhantomData)),
        prefix,
        sample_count,
        0.7,
    )
}
