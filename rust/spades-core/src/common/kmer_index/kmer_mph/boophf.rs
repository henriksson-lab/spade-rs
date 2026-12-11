//! Adapter for the exact BooPHF implementation shipped with SPAdes.

use std::any::Any;
use std::ffi::{c_int, c_uint, c_void};
use std::io::{self, Read, Write};
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::ptr::{self, NonNull};
use std::slice;

use bytemuck::{Pod, cast_slice};

use super::kmer_index::MphfBackend;

#[repr(C)]
struct PackedRange {
    data: *const u8,
    size: usize,
    record_bytes: usize,
}

type ReadCallback = unsafe extern "C" fn(*mut c_void, *mut u8, usize) -> c_int;
type WriteCallback = unsafe extern "C" fn(*mut c_void, *const u8, usize) -> c_int;

unsafe extern "C" {
    fn spades_boophf_build(
        ranges: *const PackedRange,
        range_count: usize,
        threads: c_uint,
        out: *mut *mut c_void,
    ) -> c_int;
    fn spades_boophf_lookup(index: *const c_void, high: u64, low: u64) -> u64;
    fn spades_boophf_size(index: *const c_void) -> usize;
    fn spades_boophf_mem_size(index: *const c_void) -> usize;
    fn spades_boophf_save(
        index: *const c_void,
        context: *mut c_void,
        callback: WriteCallback,
    ) -> c_int;
    fn spades_boophf_load(
        context: *mut c_void,
        callback: ReadCallback,
        out: *mut *mut c_void,
    ) -> c_int;
    fn spades_boophf_drop(index: *mut c_void);
}

/// A constructed BooPHF segment. The native object is immutable after building
/// or loading, and it owns all memory needed for lookup.
pub struct Boophf(NonNull<c_void>);

// SAFETY: Each handle owns its native allocations; it can be destroyed on any
// thread. The published handle is immutable.
unsafe impl Send for Boophf {}
// SAFETY: Shared methods invoke only const native operations; native code does
// not store callback contexts or modify the handle during those operations.
unsafe impl Sync for Boophf {}

impl Boophf {
    pub fn build<T: Pod>(words: &[T], words_per_record: usize) -> io::Result<Self> {
        Self::build_ranges(&[words], words_per_record, 1)
    }

    /// Builds a segment from complete packed record ranges without copying the
    /// input records or materializing an additional array of digests.
    pub fn build_ranges<T: Pod>(
        ranges: &[&[T]],
        words_per_record: usize,
        threads: u32,
    ) -> io::Result<Self> {
        let record_bytes = words_per_record
            .checked_mul(size_of::<T>())
            .filter(|&size| size != 0)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "invalid k-mer record width")
            })?;
        if threads == 0
            || !ranges
                .iter()
                .all(|words| words.len() % words_per_record == 0)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "BooPHF requires full records and a positive thread count",
            ));
        }

        let packed_ranges: Vec<_> = ranges
            .iter()
            .map(|&words| {
                let bytes = cast_slice::<T, u8>(words);
                PackedRange {
                    data: bytes.as_ptr(),
                    size: bytes.len(),
                    record_bytes,
                }
            })
            .collect();
        let mut out = ptr::null_mut();
        // SAFETY: The descriptors and all ranges remain borrowed until the
        // synchronous native build returns. The native side does not retain
        // input pointers, and initializes out to null on failure.
        let status = unsafe {
            spades_boophf_build(
                packed_ranges.as_ptr(),
                packed_ranges.len(),
                threads,
                &mut out,
            )
        };
        let index = NonNull::new(out).map(Self);
        status_result(status)?;
        index.ok_or_else(missing_handle)
    }
}

impl Drop for Boophf {
    fn drop(&mut self) {
        // SAFETY: The native handle was returned by the shim and has one owner.
        unsafe { spades_boophf_drop(self.0.as_ptr()) }
    }
}

impl MphfBackend for Boophf {
    fn lookup(&self, (high, low): (u64, u64)) -> u64 {
        // SAFETY: The handle is live and lookup borrows it immutably.
        unsafe { spades_boophf_lookup(self.0.as_ptr(), high, low) }
    }

    fn size(&self) -> usize {
        // SAFETY: The handle is live for this call.
        unsafe { spades_boophf_size(self.0.as_ptr()) }
    }

    fn mem_size(&self) -> usize {
        // SAFETY: The handle is live for this call.
        unsafe { spades_boophf_mem_size(self.0.as_ptr()) }
    }

    fn save(&self, writer: &mut impl Write) -> io::Result<()> {
        save(self, writer)
    }

    fn load(reader: &mut impl Read) -> io::Result<Self> {
        load(reader)
    }
}

fn save<W: Write>(index: &Boophf, writer: &mut W) -> io::Result<()> {
    let mut context = StreamContext::new(writer);
    // SAFETY: The native stream calls write_callback only during this call.
    // The context points to a live, exclusively borrowed Rust stream.
    let status =
        unsafe { spades_boophf_save(index.0.as_ptr(), context.as_ptr(), write_callback::<W>) };
    context.finish(status)
}

fn load<R: Read>(reader: &mut R) -> io::Result<Boophf> {
    let mut context = StreamContext::new(reader);
    let mut out = ptr::null_mut();
    // SAFETY: The callback is synchronous and the native side checks the input
    // archive's allocation sizes and lookup layout before publishing a handle.
    let status = unsafe { spades_boophf_load(context.as_ptr(), read_callback::<R>, &mut out) };
    let index = NonNull::new(out).map(Boophf);
    context.finish(status)?;
    index.ok_or_else(missing_handle)
}

enum StreamFailure {
    Io(io::Error),
    Panic(Box<dyn Any + Send>),
}

struct StreamContext<'a, S> {
    stream: &'a mut S,
    failure: Option<StreamFailure>,
}

impl<'a, S> StreamContext<'a, S> {
    fn new(stream: &'a mut S) -> Self {
        Self {
            stream,
            failure: None,
        }
    }

    fn as_ptr(&mut self) -> *mut c_void {
        ptr::from_mut(self).cast()
    }

    fn run(&mut self, f: impl FnOnce(&mut S) -> io::Result<()>) -> c_int {
        if self.failure.is_some() {
            return -1;
        }
        match catch_unwind(AssertUnwindSafe(|| f(self.stream))) {
            Ok(Ok(())) => 0,
            Ok(Err(err)) => {
                self.failure = Some(StreamFailure::Io(err));
                -1
            }
            Err(panic) => {
                self.failure = Some(StreamFailure::Panic(panic));
                -1
            }
        }
    }

    fn finish(self, status: c_int) -> io::Result<()> {
        match self.failure {
            Some(StreamFailure::Io(err)) => Err(err),
            Some(StreamFailure::Panic(payload)) => resume_unwind(payload),
            None => status_result(status),
        }
    }
}

unsafe extern "C" fn read_callback<R: Read>(
    context: *mut c_void,
    data: *mut u8,
    count: usize,
) -> c_int {
    // SAFETY: load installs the live context together with this callback and
    // the native shim calls it sequentially on the same thread.
    let context = unsafe { &mut *context.cast::<StreamContext<'_, R>>() };
    context.run(|reader| {
        if count == 0 {
            return Ok(());
        }
        let count = checked_buffer(data, count)?;
        // SAFETY: The native stream provides writable storage for count bytes.
        // Initialize it before exposing a Rust byte slice to arbitrary Read.
        unsafe {
            ptr::write_bytes(data, 0, count);
            reader.read_exact(slice::from_raw_parts_mut(data, count))
        }
    })
}

unsafe extern "C" fn write_callback<W: Write>(
    context: *mut c_void,
    data: *const u8,
    count: usize,
) -> c_int {
    // SAFETY: save installs the live context together with this callback and
    // the native shim calls it sequentially on the same thread.
    let context = unsafe { &mut *context.cast::<StreamContext<'_, W>>() };
    context.run(|writer| {
        if count == 0 {
            return Ok(());
        }
        let count = checked_buffer(data, count)?;
        // SAFETY: The native stream exposes count initialized bytes until the
        // callback returns.
        writer.write_all(unsafe { slice::from_raw_parts(data, count) })
    })
}

fn checked_buffer(data: *const u8, count: usize) -> io::Result<usize> {
    if data.is_null() || count > isize::MAX as usize {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BooPHF callback buffer",
        ));
    }
    Ok(count)
}

fn status_result(status: c_int) -> io::Result<()> {
    let (kind, message) = match status {
        0 => return Ok(()),
        1 => (io::ErrorKind::Other, "BooPHF stream failure"),
        2 => (io::ErrorKind::InvalidData, "invalid BooPHF archive"),
        3 => (io::ErrorKind::OutOfMemory, "BooPHF allocation failed"),
        _ => (io::ErrorKind::Other, "BooPHF native operation failed"),
    };
    Err(io::Error::new(kind, message))
}

fn missing_handle() -> io::Error {
    io::Error::other("BooPHF returned no index")
}
