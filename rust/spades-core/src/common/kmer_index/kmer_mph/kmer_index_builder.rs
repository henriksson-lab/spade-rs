// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::{self, File, OpenOptions};
use std::io::{self, BufWriter, Read, Write};
use std::mem::size_of;
use std::path::Path;
use std::thread;

use super::boophf::Boophf;
use super::kmer_buckets::KmerSegmentPolicy;
use super::kmer_index::KmerIndex;
use crate::common::adt::loser_tree::LoserTree;
use crate::common::io::binary::Serializer;
use crate::common::io::kmers::kmer_iterator::{
    RawKmerIterator, RawKmerWord, read_owned_kmer_iterators,
};
use crate::common::io::kmers::mmapped_reader::{MmappedRecordArrayReader, MmappedRecordReader};
use crate::common::utils::filesystem::temporary::{
    DependentTmpFile, TmpDir, TmpFile, make_temp_dir,
};
use crate::common::utils::perf::serial_time_trace::scope;

fn invalid_data(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn file_record_count(path: &Path, width: usize) -> io::Result<usize> {
    let size = usize::try_from(fs::metadata(path)?.len()).map_err(io::Error::other)?;
    if width == 0 || !size.is_multiple_of(width) {
        return Err(invalid_data("k-mer file ends inside a record"));
    }
    Ok(size / width)
}

pub struct KmerDiskStorage<S> {
    work_dir: Option<TmpDir>,
    kmer_prefix: Option<TmpFile>,
    all_kmers: Option<TmpFile>,
    k: u32,
    buckets: Vec<Option<DependentTmpFile>>,
    segment_policy: KmerSegmentPolicy<S>,
}

impl<S> Clone for KmerDiskStorage<S> {
    fn clone(&self) -> Self {
        Self {
            work_dir: self.work_dir.clone(),
            kmer_prefix: self.kmer_prefix.clone(),
            all_kmers: self.all_kmers.clone(),
            k: self.k,
            buckets: self.buckets.clone(),
            segment_policy: self.segment_policy(),
        }
    }
}

impl<S> KmerDiskStorage<S> {
    pub fn new(work_dir: TmpDir, k: u32, policy: KmerSegmentPolicy<S>) -> io::Result<Self> {
        let prefix = work_dir.tmp_file("kmers")?;
        let mut storage = Self {
            work_dir: Some(work_dir),
            kmer_prefix: Some(prefix),
            all_kmers: None,
            k,
            buckets: Vec::new(),
            segment_policy: policy,
        };
        storage.resize(storage.segment_policy.num_segments());
        Ok(storage)
    }

    pub fn create(&mut self) -> io::Result<DependentTmpFile> {
        let index = self.buckets.len();
        self.buckets.push(None);
        self.create_at(index)
    }

    pub fn create_at(&mut self, index: usize) -> io::Result<DependentTmpFile> {
        let prefix = self
            .kmer_prefix
            .as_ref()
            .ok_or_else(|| invalid_data("missing k-mer file prefix"))?;
        let bucket = self
            .buckets
            .get_mut(index)
            .ok_or_else(|| invalid_data("invalid k-mer bucket index"))?;
        if let Some(bucket) = bucket {
            return Ok(bucket.clone());
        }
        let file = prefix.create_dep(&index.to_string());
        *bucket = Some(file.clone());
        Ok(file)
    }

    pub fn resize(&mut self, count: usize) {
        self.buckets.resize_with(count, || None);
    }
    pub fn k(&self) -> u32 {
        self.k
    }
    pub fn num_buckets(&self) -> usize {
        self.buckets.len()
    }
    pub fn segment_policy(&self) -> KmerSegmentPolicy<S> {
        KmerSegmentPolicy::new(self.segment_policy.num_segments())
    }

    pub fn bucket_file(&self, index: usize) -> io::Result<&DependentTmpFile> {
        self.buckets
            .get(index)
            .and_then(Option::as_ref)
            .ok_or_else(|| invalid_data("missing k-mer bucket"))
    }

    pub fn release_all(&self) -> io::Result<()> {
        if let Some(merged) = &self.all_kmers {
            merged.release()?;
        } else {
            for i in 0..self.buckets.len() {
                self.bucket_file(i)?.release()?;
            }
        }
        Ok(())
    }

    pub fn final_kmers(&self) -> io::Result<TmpFile> {
        self.all_kmers
            .clone()
            .ok_or_else(|| invalid_data("k-mers were not merged yet"))
    }

    pub fn bin_read(&mut self, stream: &mut impl Read) -> io::Result<()> {
        let k = u32::read(stream)?;
        let mut segment_policy = KmerSegmentPolicy::default();
        segment_policy.bin_read(stream)?;
        let work_dir = Option::<TmpDir>::read(stream)?;
        let kmer_prefix = Option::<TmpFile>::read(stream)?;
        let all_kmers = Option::<TmpFile>::read(stream)?;
        let buckets = Vec::<Option<DependentTmpFile>>::read(stream)?;
        *self = Self {
            work_dir,
            kmer_prefix,
            all_kmers,
            k,
            buckets,
            segment_policy,
        };
        Ok(())
    }

    pub fn bin_write(&self, stream: &mut impl Write) -> io::Result<()> {
        self.k.write(stream)?;
        self.segment_policy.bin_write(stream)?;
        self.work_dir.write(stream)?;
        self.kmer_prefix.write(stream)?;
        self.all_kmers.write(stream)?;
        self.buckets.write(stream)
    }
}

impl<S> Default for KmerDiskStorage<S> {
    fn default() -> Self {
        Self {
            work_dir: None,
            kmer_prefix: None,
            all_kmers: None,
            k: 0,
            buckets: Vec::new(),
            segment_policy: KmerSegmentPolicy::default(),
        }
    }
}

impl<S: RawKmerWord> KmerDiskStorage<S> {
    fn record_width(&self) -> usize {
        S::word_count(self.k as usize) * size_of::<S::Word>()
    }

    pub fn total_kmers(&self) -> io::Result<usize> {
        if let Some(merged) = &self.all_kmers {
            return file_record_count(merged.path(), self.record_width());
        }
        (0..self.num_buckets()).try_fold(0_usize, |count, index| {
            count
                .checked_add(self.bucket_size(index)?)
                .ok_or_else(|| invalid_data("total k-mer count overflow"))
        })
    }

    pub fn bucket_size(&self, index: usize) -> io::Result<usize> {
        file_record_count(self.bucket_file(index)?.path(), self.record_width())
    }

    pub fn bucket_begin(&self, index: usize) -> io::Result<RawKmerIterator<S>> {
        let mut readers =
            read_owned_kmer_iterators::<S>(self.bucket_file(index)?.path(), self.k as usize, 1)?;
        Ok(readers.pop().expect("one bucket reader"))
    }

    pub fn bucket(&self, index: usize) -> io::Result<RawKmerIterator<S>> {
        self.bucket_begin(index)
    }

    pub fn merge(&mut self) -> io::Result<()> {
        if self.all_kmers.is_some() && self.buckets.is_empty() {
            return Ok(());
        }
        let _scope = scope("KMerDiskStorage::MergeFinal", "");
        let work_dir = self
            .work_dir
            .as_ref()
            .ok_or_else(|| invalid_data("missing k-mer work directory"))?;
        let merged = work_dir.tmp_file("final_kmers")?;
        let mut writer = BufWriter::new(merged.try_clone_file()?);
        for i in 0..self.num_buckets() {
            io::copy(&mut File::open(self.bucket_file(i)?.path())?, &mut writer)?;
        }
        writer.flush()?;
        self.all_kmers = Some(merged);
        self.buckets.clear();
        Ok(())
    }

    pub fn is_unique_and_sorted(&self) -> io::Result<bool>
    where
        S::Word: Ord,
    {
        if self.all_kmers.is_some() {
            return Ok(true);
        }
        for i in 0..self.num_buckets() {
            let records = self.open_bucket(i)?;
            let words = records.elcnt();
            let mut rows = records.data().chunks_exact(words);
            let Some(mut previous) = rows.next() else {
                continue;
            };
            for row in rows {
                if previous >= row {
                    return Ok(false);
                }
                previous = row;
            }
        }
        Ok(true)
    }

    fn open_bucket(&self, index: usize) -> io::Result<MmappedRecordArrayReader<S::Word>> {
        MmappedRecordArrayReader::read_owned(
            self.bucket_file(index)?.path(),
            S::word_count(self.k as usize),
            false,
            0,
            0,
        )
    }
}

pub trait KmerCounter<S> {
    fn kmer_size(&self) -> usize;
    fn k(&self) -> u32;
    fn count(&mut self, num_buckets: usize, nthreads: usize) -> io::Result<KmerDiskStorage<S>>;
    fn count_all(
        &mut self,
        num_buckets: usize,
        nthreads: usize,
        merge: bool,
    ) -> io::Result<KmerDiskStorage<S>>;
}

pub struct KmerDiskCounter<S, Splitter> {
    splitter: Splitter,
    work_dir: TmpDir,
    k: u32,
    sequence: std::marker::PhantomData<fn() -> S>,
}

impl<S, Splitter: super::kmer_splitter::KmerSplitter<S>> KmerDiskCounter<S, Splitter> {
    pub fn new(work_dir: TmpDir, splitter: Splitter) -> io::Result<Self> {
        let k = u32::try_from(splitter.k()).map_err(io::Error::other)?;
        Ok(Self {
            splitter,
            work_dir,
            k,
            sequence: std::marker::PhantomData,
        })
    }

    pub fn in_directory(work_dir: &Path, splitter: Splitter) -> io::Result<Self> {
        Self::new(make_temp_dir(work_dir, "kmer_counter")?, splitter)
    }
}

impl<S, Splitter> KmerCounter<S> for KmerDiskCounter<S, Splitter>
where
    S: RawKmerWord,
    S::Word: Ord,
    Splitter: super::kmer_splitter::KmerSplitter<S>,
{
    fn kmer_size(&self) -> usize {
        self.splitter.kmer_size()
    }
    fn k(&self) -> u32 {
        self.k
    }

    fn count(&mut self, num_buckets: usize, nthreads: usize) -> io::Result<KmerDiskStorage<S>> {
        if num_buckets == 0 || nthreads == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected positive k-mer bucket and worker counts",
            ));
        }
        let raw = {
            let _scope = scope("KMerDiskCounter::Split", "");
            self.splitter.split(num_buckets, nthreads)?
        };
        if raw.len() != num_buckets {
            return Err(invalid_data("incorrect number of raw k-mer buckets"));
        }
        let mut storage = KmerDiskStorage::<S>::new(
            self.work_dir.clone(),
            self.k,
            self.splitter.bucket_policy(),
        )?;
        storage.resize(raw.len());
        let outputs = (0..raw.len())
            .map(|i| storage.create_at(i))
            .collect::<io::Result<Vec<_>>>()?;
        let work: Vec<_> = raw.into_iter().zip(outputs).collect();
        let width = S::word_count(self.k as usize);
        let _scope = scope("KMerDiskCounter::Count", "");
        thread::scope(|scope| {
            let group_size = work.len().div_ceil(nthreads).max(1);
            let tasks: Vec<_> = work
                .chunks(group_size)
                .map(|items| {
                    scope.spawn(move || {
                        for (raw, output) in items {
                            merge_kmers::<S>(raw.path(), output.path(), width)?;
                        }
                        Ok::<_, io::Error>(())
                    })
                })
                .collect();
            for task in tasks {
                task.join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
            }
            Ok::<_, io::Error>(())
        })?;
        Ok(storage)
    }

    fn count_all(
        &mut self,
        num_buckets: usize,
        nthreads: usize,
        merge: bool,
    ) -> io::Result<KmerDiskStorage<S>> {
        let mut storage = self.count(num_buckets, nthreads)?;
        if merge {
            storage.merge()?;
        }
        Ok(storage)
    }
}

fn merge_kmers<S: RawKmerWord>(input: &Path, output: &Path, width: usize) -> io::Result<usize>
where
    S::Word: Ord,
{
    use super::kmer_splitter::{run_index_path, sort_and_dedup_records};

    let rows = MmappedRecordArrayReader::<S::Word>::read_owned(input, width, false, 0, 0)?;
    let index = match MmappedRecordReader::<usize>::read_owned(
        &run_index_path(input),
        true,
        usize::MAX,
        0,
        0,
    ) {
        Ok(index) => Some(index),
        Err(error) if error.kind() == io::ErrorKind::NotFound => None,
        Err(error) => return Err(error),
    };
    if let Some(index) = index {
        let mut runs = Vec::new();
        let mut offset = 0_usize;
        for &count in index.data() {
            let end = offset
                .checked_add(
                    count
                        .checked_mul(width)
                        .ok_or_else(|| invalid_data("k-mer run size overflow"))?,
                )
                .ok_or_else(|| invalid_data("k-mer run offset overflow"))?;
            let words = rows
                .data()
                .get(offset..end)
                .ok_or_else(|| invalid_data("k-mer run exceeds raw file"))?;
            runs.push(words.chunks_exact(width));
            offset = end;
        }
        if offset != rows.data().len() {
            return Err(invalid_data("k-mer runs do not cover the raw file"));
        }
        let mut output = BufWriter::with_capacity(
            1024 * 1024,
            OpenOptions::new().create(true).append(true).open(output)?,
        );
        let mut tree = LoserTree::new(runs, |a, b| a < b);
        let mut previous = None;
        let mut total = 0;
        while let Some(record) = tree.pop() {
            if previous != Some(record) {
                output.write_all(bytemuck::cast_slice(record))?;
                previous = Some(record);
                total += 1;
            }
        }
        output.flush()?;
        return Ok(total);
    }

    let mut words = rows.data().to_vec();
    drop(rows);
    let count = sort_and_dedup_records(&mut words, width);
    let mut writer = BufWriter::new(File::create(output)?);
    writer.write_all(bytemuck::cast_slice(&words[..count * width]))?;
    writer.flush()?;
    Ok(count)
}

pub struct KmerIndexBuilder {
    num_buckets: usize,
    num_threads: usize,
}

impl KmerIndexBuilder {
    pub fn new(num_threads: usize) -> Self {
        Self::with_buckets(0, num_threads)
    }

    pub fn with_buckets(num_buckets: usize, num_threads: usize) -> Self {
        Self {
            num_buckets,
            num_threads,
        }
    }

    pub fn build_index<S: RawKmerWord>(
        &self,
        index: &mut KmerIndex<S, Boophf>,
        storage: &KmerDiskStorage<S>,
    ) -> io::Result<()> {
        let _scope = scope("KMerIndexBuilder::BuildIndex(storage)", "");
        let segments = storage.segment_policy.num_segments();
        let mut starts = vec![0_usize; segments + 1];
        let width = S::word_count(storage.k as usize);
        let buckets = storage.num_buckets();
        let backends = if segments == buckets && buckets != 0 {
            let _scope = scope("KMerIndexBuilder::BuildIndex(storage, segmented)", "");
            let group_size = buckets.div_ceil(self.num_threads.max(1));
            let built: Vec<_> = thread::scope(|scope| {
                let tasks: Vec<_> = (0..buckets)
                    .step_by(group_size)
                    .map(|start| {
                        scope.spawn(move || {
                            (start..(start + group_size).min(buckets))
                                .map(|i| {
                                    let bucket = storage.open_bucket(i)?;
                                    Ok((Boophf::build(bucket.data(), width)?, bucket.size()))
                                })
                                .collect::<io::Result<Vec<_>>>()
                        })
                    })
                    .collect();
                let mut built = Vec::with_capacity(buckets);
                for task in tasks {
                    let group = task
                        .join()
                        .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
                    built.extend(group);
                }
                Ok::<_, io::Error>(built)
            })?;
            let mut backends = Vec::with_capacity(built.len());
            for (i, (backend, count)) in built.into_iter().enumerate() {
                starts[i + 1] = count;
                backends.push(backend);
            }
            backends
        } else if segments == 1 {
            let _scope = scope("KMerIndexBuilder::BuildIndex(storage, parallel)", "");
            let maps: Vec<_> = (0..buckets)
                .map(|i| storage.open_bucket(i))
                .collect::<io::Result<_>>()?;
            let ranges: Vec<_> = maps.iter().map(MmappedRecordArrayReader::data).collect();
            let threads = u32::try_from(self.num_threads.max(1)).map_err(io::Error::other)?;
            vec![Boophf::build_ranges(&ranges, width, threads)?]
        } else {
            return Err(invalid_data("unsupported k-mer index segmentation"));
        };
        for i in 1..segments {
            starts[i] = starts[i]
                .checked_add(starts[i - 1])
                .ok_or_else(|| invalid_data("k-mer bucket offset overflow"))?;
        }
        *index = KmerIndex::from_segments(backends, starts)?;
        Ok(())
    }

    pub fn build_index_from_counter<S: RawKmerWord>(
        &self,
        index: &mut KmerIndex<S, Boophf>,
        counter: &mut impl KmerCounter<S>,
        save_final: bool,
    ) -> io::Result<KmerDiskStorage<S>> {
        let _scope = scope("KMerIndexBuilder::BuildIndex(counter)", "");
        let mut storage = counter.count(self.num_buckets, self.num_threads)?;
        self.build_index(index, &storage)?;
        if save_final {
            storage.merge()?;
        }
        Ok(storage)
    }
}
