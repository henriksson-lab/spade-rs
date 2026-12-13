// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::ffi::OsString;
use std::fs::OpenOptions;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::thread;

use bytemuck::{Pod, cast_slice, cast_slice_mut};

use super::kmer_buckets::{HashKmer, KmerSegmentPolicy};
use crate::common::adt::kmer_vector::{KmerVector, PackedKmer};
use crate::common::io::binary::NativeValue;
use crate::common::utils::filesystem::file_limit::limit_file;
use crate::common::utils::filesystem::temporary::{DependentTmpFile, TmpDir, make_temp_dir};
use crate::common::utils::memory_limit::get_free_memory;

pub type RawKmers = Vec<DependentTmpFile>;
type Word<S> = <S as PackedKmer>::Word;

pub trait KmerSplitter<S> {
    fn split(&mut self, num_files: usize, nthreads: usize) -> io::Result<RawKmers>;
    fn kmer_size(&self) -> usize;
    fn k(&self) -> usize;
    fn bucket_policy(&self) -> KmerSegmentPolicy<S>;
}

pub struct KmerSortingSplitter<S: PackedKmer> {
    work_dir: TmpDir,
    k: usize,
    bucket: KmerSegmentPolicy<S>,
    kmer_buffers: Vec<Vec<KmerVector<S>>>,
    cell_size: usize,
    num_files: usize,
}

impl<S: PackedKmer> KmerSortingSplitter<S> {
    pub fn from_path(work_dir: &Path, k: usize) -> io::Result<Self> {
        Ok(Self::new(make_temp_dir(work_dir, "kmer_splitter")?, k))
    }

    pub fn new(work_dir: TmpDir, k: usize) -> Self {
        Self {
            work_dir,
            k,
            bucket: KmerSegmentPolicy::default(),
            kmer_buffers: Vec::new(),
            cell_size: 0,
            num_files: 0,
        }
    }

    pub fn kmer_size(&self) -> usize {
        S::get_data_size(self.k) * size_of::<Word<S>>()
    }

    pub const fn k(&self) -> usize {
        self.k
    }

    pub fn bucket_policy(&self) -> KmerSegmentPolicy<S> {
        KmerSegmentPolicy::new(self.bucket.num_segments())
    }

    pub fn prepare_buffers(
        &mut self,
        num_files: usize,
        nthreads: usize,
        mut reads_buffer_size: usize,
    ) -> io::Result<RawKmers> {
        let bytes_per_row = num_files
            .checked_mul(self.kmer_size())
            .filter(|&value| value != 0 && nthreads != 0)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid k-mer splitter dimensions",
                )
            })?;
        self.num_files = num_files;
        self.bucket.reset(num_files);

        let mut out = RawKmers::with_capacity(num_files);
        let tmp_prefix = self.work_dir.tmp_file("kmers_raw")?;
        for i in 0..num_files {
            let file = tmp_prefix.create_dep(&i.to_string());
            append_file(file.path())?;
            out.push(file);
        }

        let file_limit = num_files.saturating_add(nthreads.saturating_mul(2));
        if !matches!(limit_file(file_limit), Ok(limit) if limit >= file_limit) {
            eprintln!("Could not raise the open-file limit to {file_limit} for k-mer splitting");
        }

        if reads_buffer_size == 0 {
            let mem_limit =
                (get_free_memory() as f64 / (nthreads.saturating_mul(3) as f64)) as usize;
            reads_buffer_size = 536_870_912.min(mem_limit);
        }
        self.cell_size = (reads_buffer_size / bytes_per_row).max(16_384);

        let capacity = (1.1 * self.cell_size as f64) as usize;
        self.kmer_buffers.clear();
        self.kmer_buffers.resize_with(nthreads, || {
            (0..num_files)
                .map(|_| KmerVector::new(self.k, capacity))
                .collect()
        });
        Ok(out)
    }

    pub fn clear_buffers(&mut self) {
        for entry in &mut self.kmer_buffers {
            for buffer in entry {
                buffer.clear();
                buffer.shrink_to_fit();
            }
        }
    }
}

impl<S> KmerSortingSplitter<S>
where
    S: PackedKmer + HashKmer<Word = Word<S>>,
{
    pub fn push_back_internal(&mut self, seq: &S, thread_id: usize) -> bool {
        let mut buffer = KmerBufferLane {
            buffers: &mut self.kmer_buffers[thread_id],
            bucket: &self.bucket,
            cell_size: self.cell_size,
        };
        buffer.push_sequence(seq)
    }

    /// Runs each input once per round, with each worker owning its bucket buffers.
    pub(crate) fn for_each_lane<I: Send>(
        &mut self,
        inputs: &mut [I],
        visit: impl Fn(&mut KmerBufferLane<'_, S>, &mut I) -> io::Result<usize> + Sync,
    ) -> io::Result<usize>
    where
        Word<S>: Send,
    {
        if inputs.is_empty() {
            return Ok(0);
        }
        let workers = self.kmer_buffers.len().min(inputs.len());
        debug_assert!(workers > 0);
        let bucket = &self.bucket;
        let cell_size = self.cell_size;
        let visit_lane = |buffers: &mut [KmerVector<S>], inputs: &mut [I]| {
            let mut lane = KmerBufferLane {
                buffers,
                bucket,
                cell_size,
            };
            let mut count = 0_usize;
            for input in inputs {
                count = count.wrapping_add(visit(&mut lane, input)?);
            }
            Ok(count)
        };
        if workers == 1 {
            return visit_lane(&mut self.kmer_buffers[0], inputs);
        }
        let size = inputs.len() / workers;
        let extra = inputs.len() % workers;

        thread::scope(|scope| {
            let mut tasks = Vec::with_capacity(workers);
            let mut remaining = inputs;
            for (i, buffers) in self.kmer_buffers.iter_mut().take(workers).enumerate() {
                let (chunk, tail) = remaining.split_at_mut(size + usize::from(i < extra));
                remaining = tail;
                let visit_lane = &visit_lane;
                tasks.push(
                    thread::Builder::new()
                        .spawn_scoped(scope, move || visit_lane(buffers, chunk))?,
                );
            }
            join_counts(tasks)
        })
    }
}

impl<S> KmerSortingSplitter<S>
where
    S: PackedKmer,
    Word<S>: Pod + Ord + Sync,
{
    pub fn dump_buffers(&mut self, streams: &[DependentTmpFile]) -> io::Result<()> {
        assert_eq!(streams.len(), self.num_files);
        debug_assert_eq!(self.kmer_buffers[0].len(), self.num_files);
        let workers = self.kmer_buffers.len().min(streams.len());
        let buffers = &self.kmer_buffers;
        if workers == 1 {
            dump_buckets(buffers, streams, 0, None)?;
        } else {
            let chunk_size = streams.len().div_ceil(workers);
            // Keep each data and index append together if a caller aliases paths.
            let output = Mutex::new(());
            thread::scope(|scope| {
                let mut tasks = Vec::with_capacity(workers);
                for (chunk, output_streams) in streams.chunks(chunk_size).enumerate() {
                    let output = &output;
                    tasks.push(thread::Builder::new().spawn_scoped(scope, move || {
                        dump_buckets(buffers, output_streams, chunk * chunk_size, Some(output))?;
                        Ok(0)
                    })?);
                }
                join_counts(tasks)
            })?;
        }

        for entry in &mut self.kmer_buffers {
            for buffer in entry {
                buffer.clear();
            }
        }
        Ok(())
    }
}

fn dump_buckets<S>(
    buffers: &[Vec<KmerVector<S>>],
    streams: &[DependentTmpFile],
    first_bucket: usize,
    output: Option<&Mutex<()>>,
) -> io::Result<()>
where
    S: PackedKmer,
    Word<S>: Pod + Ord,
{
    let mut words = Vec::new();
    for (bucket, stream) in (first_bucket..).zip(streams) {
        words.clear();
        let size = buffers.iter().map(|lane| lane[bucket].data().len()).sum();
        words.reserve_exact(size);
        for lane in buffers {
            words.extend_from_slice(lane[bucket].data());
        }
        let width = buffers[0][bucket].el_size();
        let count = sort_and_dedup_records(&mut words, width);
        let _guard = output.map(|lock| lock.lock().unwrap_or_else(|error| error.into_inner()));
        append_file(stream.path())?.write_all(cast_slice(&words[..count * width]))?;
        count.write_raw(&mut append_file(&run_index_path(stream.path()))?)?;
    }
    Ok(())
}

pub(crate) struct KmerBufferLane<'a, S: PackedKmer> {
    buffers: &'a mut [KmerVector<S>],
    bucket: &'a KmerSegmentPolicy<S>,
    cell_size: usize,
}

impl<S: PackedKmer + HashKmer<Word = Word<S>>> KmerBufferLane<'_, S> {
    pub(crate) fn push_sequence(&mut self, seq: &S) -> bool {
        let idx = self.bucket.segment(seq);
        self.buffers[idx].push_sequence(seq);
        self.buffers[idx].size() > self.cell_size
    }
}

fn join_counts(tasks: Vec<thread::ScopedJoinHandle<'_, io::Result<usize>>>) -> io::Result<usize> {
    let mut result = Ok(0_usize);
    for task in tasks {
        let count = task
            .join()
            .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
        result = result.and_then(|total| count.map(|count| total.wrapping_add(count)));
    }
    result
}

fn append_file(path: &Path) -> io::Result<std::fs::File> {
    OpenOptions::new().create(true).append(true).open(path)
}

pub(super) fn run_index_path(path: &Path) -> PathBuf {
    let mut index = OsString::from(path);
    index.push(".idx");
    index.into()
}

/// Sort native packed records lexicographically by word, then keep the unique
/// records at the start of the buffer. This is the order used by pdqsort_pod.
pub(super) fn sort_and_dedup_records<T: Pod + Ord>(words: &mut [T], width: usize) -> usize {
    sort_packed_records(words, width);
    let mut unique = 0;
    for i in (0..words.len()).step_by(width) {
        if unique == 0 || words[unique - width..unique] != words[i..i + width] {
            if i != unique {
                words.copy_within(i..i + width, unique);
            }
            unique += width;
        }
    }
    unique / width
}

pub(crate) fn sort_packed_records<T: Pod + Ord>(words: &mut [T], width: usize) {
    match width {
        1 => words.sort_unstable(),
        2 => cast_slice_mut::<T, [T; 2]>(words).sort_unstable(),
        3 => cast_slice_mut::<T, [T; 3]>(words).sort_unstable(),
        4 => cast_slice_mut::<T, [T; 4]>(words).sort_unstable(),
        5 => cast_slice_mut::<T, [T; 5]>(words).sort_unstable(),
        _ => sort_variable_width_records(words, width),
    }
}

fn sort_variable_width_records<T: Pod + Ord>(words: &mut [T], width: usize) {
    let mut order: Vec<_> = (0..words.len()).step_by(width).collect();
    order.sort_unstable_by(|&a, &b| words[a..a + width].cmp(&words[b..b + width]));

    let mut saved = vec![T::zeroed(); width];
    for i in 0..order.len() {
        let start = i * width;
        if order[i] == start {
            continue;
        }
        saved.copy_from_slice(&words[start..start + width]);
        let mut at = i;
        while order[at] != start {
            let from = order[at];
            words.copy_within(from..from + width, at * width);
            order[at] = at * width;
            at = from / width;
        }
        words[at * width..(at + 1) * width].copy_from_slice(&saved);
        order[at] = at * width;
    }
}
