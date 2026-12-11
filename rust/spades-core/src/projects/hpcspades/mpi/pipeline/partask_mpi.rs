// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cell::RefCell,
    ffi::{c_int, c_void},
    io,
    marker::PhantomData,
    ptr::{self, NonNull},
    rc::Rc,
    sync::atomic::{AtomicBool, Ordering},
};

use crate::common::{
    io::{binary::Serializer, reads::read_stream_vector::ReadStreamList},
    utils::perf::timetracer::{TimeTraceProfiler, TimeTraceScope},
};

unsafe extern "C" {
    fn spades_mpi_initialize(world: *mut *mut c_void, rank: *mut c_int, size: *mut c_int) -> c_int;
    fn spades_mpi_finalize(world: *mut c_void) -> c_int;
    fn spades_mpi_barrier(world: *const c_void) -> c_int;
    fn spades_mpi_broadcast(
        world: *const c_void,
        data: *mut u8,
        count: c_int,
        root: c_int,
    ) -> c_int;
    fn spades_mpi_send(
        world: *const c_void,
        data: *const u8,
        count: c_int,
        rank: c_int,
        tag: c_int,
    ) -> c_int;
    fn spades_mpi_recv(
        world: *const c_void,
        data: *mut u8,
        count: c_int,
        rank: c_int,
        tag: c_int,
    ) -> c_int;
    fn spades_mpi_min_rank(world: *const c_void, rank: *mut c_int) -> c_int;
    fn spades_mpi_sum_u64(world: *const c_void, values: *mut u64, count: c_int) -> c_int;
    fn spades_mpi_sum_u32(world: *const c_void, values: *mut u32, count: c_int) -> c_int;
    fn spades_mpi_bit_reduce(
        world: *const c_void,
        values: *mut u8,
        count: c_int,
        use_and: c_int,
    ) -> c_int;
    fn spades_mpi_abort(world: *const c_void, status: c_int) -> c_int;
}

const MPI_MAX_COUNT: usize = 1 << 30;
const MAX_ERROR_MESSAGE: usize = 4096;
static WORLD_ACTIVE: AtomicBool = AtomicBool::new(false);

fn check(operation: &str, status: c_int) -> io::Result<()> {
    if status == 0 {
        Ok(())
    } else {
        Err(io::Error::other(format!(
            "{operation} failed with MPI status {status}"
        )))
    }
}

/// A duplicate of the application world, owned by its MPI main thread.
///
/// Initialize collectively on every rank. All methods use MPI_THREAD_FUNNELED,
/// and collective methods must be called in the same order on every rank.
pub struct World {
    handle: NonNull<c_void>,
    rank: c_int,
    size: c_int,
    time_profiler: RefCell<Option<Rc<TimeTraceProfiler>>>,
    main_thread: PhantomData<Rc<()>>,
}

impl World {
    pub fn initialize() -> io::Result<Self> {
        if WORLD_ACTIVE.swap(true, Ordering::AcqRel) {
            return Err(io::Error::other("SPAdes already has an active MPI world"));
        }
        let mut world = ptr::null_mut();
        let mut rank = 0;
        let mut size = 0;
        // SAFETY: All three out parameters are live and uniquely borrowed.
        let status = unsafe { spades_mpi_initialize(&mut world, &mut rank, &mut size) };
        let handle = match (check("MPI initialization", status), NonNull::new(world)) {
            (Ok(()), Some(handle)) => handle,
            (result, _) => {
                WORLD_ACTIVE.store(false, Ordering::Release);
                result?;
                return Err(io::Error::other(
                    "MPI initialization did not supply a world",
                ));
            }
        };
        Ok(Self {
            handle,
            rank,
            size,
            time_profiler: RefCell::default(),
            main_thread: PhantomData,
        })
    }

    pub fn world_rank(&self) -> usize {
        self.rank as usize
    }

    pub fn world_size(&self) -> usize {
        self.size as usize
    }

    pub fn master(&self) -> bool {
        self.rank == 0
    }

    pub fn worker(&self) -> bool {
        !self.master()
    }

    pub(crate) fn replace_time_profiler(
        &self,
        profiler: Option<Rc<TimeTraceProfiler>>,
    ) -> Option<Rc<TimeTraceProfiler>> {
        self.time_profiler.replace(profiler)
    }

    pub(crate) fn time_trace_scope<'a>(
        &self,
        name: &'a str,
        detail: &'a str,
    ) -> TimeTraceScope<'a> {
        TimeTraceScope::new(self.time_profiler.borrow().clone(), name, detail)
    }

    fn rank(&self, rank: usize) -> io::Result<c_int> {
        if rank < self.world_size() {
            Ok(rank as c_int)
        } else {
            Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid MPI rank",
            ))
        }
    }

    pub fn barrier(&self) -> io::Result<()> {
        // SAFETY: The communicator belongs to this live world.
        check("MPI_Barrier", unsafe {
            spades_mpi_barrier(self.handle.as_ptr())
        })
    }

    fn block_size(&self) -> usize {
        (MPI_MAX_COUNT / self.world_size()).max(1)
    }

    pub fn membroadcast(&self, buffer: &mut [u8], root: usize) -> io::Result<()> {
        let root = self.rank(root)?;
        for block in buffer.chunks_mut(self.block_size()) {
            // SAFETY: The block is writable for count bytes, which fits in c_int.
            check("MPI_Bcast", unsafe {
                spades_mpi_broadcast(
                    self.handle.as_ptr(),
                    block.as_mut_ptr(),
                    block.len() as c_int,
                    root,
                )
            })?;
        }
        Ok(())
    }

    pub fn memsend(&self, buffer: &[u8], rank: usize, tag: c_int) -> io::Result<()> {
        let rank = self.rank(rank)?;
        for block in buffer.chunks(self.block_size()) {
            // SAFETY: The block is readable for count bytes, and the send is synchronous.
            check("MPI_Send", unsafe {
                spades_mpi_send(
                    self.handle.as_ptr(),
                    block.as_ptr(),
                    block.len() as c_int,
                    rank,
                    tag,
                )
            })?;
        }
        Ok(())
    }

    pub fn memrecv(&self, buffer: &mut [u8], rank: usize, tag: Option<c_int>) -> io::Result<()> {
        let rank = self.rank(rank)?;
        for block in buffer.chunks_mut(self.block_size()) {
            // SAFETY: The block is writable for count bytes, and the receive is synchronous.
            check("MPI_Recv", unsafe {
                spades_mpi_recv(
                    self.handle.as_ptr(),
                    block.as_mut_ptr(),
                    block.len() as c_int,
                    rank,
                    tag.unwrap_or(-1),
                )
            })?;
        }
        Ok(())
    }

    pub fn allreduce_sum(&self, values: &mut [u64]) -> io::Result<()> {
        for block in values.chunks_mut(self.block_size()) {
            // SAFETY: The mutable u64 slice matches the bridge's MPI datatype and count.
            check("MPI_Allreduce", unsafe {
                spades_mpi_sum_u64(
                    self.handle.as_ptr(),
                    block.as_mut_ptr(),
                    block.len() as c_int,
                )
            })?;
        }
        Ok(())
    }

    pub fn allreduce_coverage(&self, values: &mut [u32]) -> io::Result<()> {
        for block in values.chunks_mut(self.block_size()) {
            // SAFETY: Each block is a writable u32 slice of the supplied count.
            check("MPI_Allreduce", unsafe {
                spades_mpi_sum_u32(
                    self.handle.as_ptr(),
                    block.as_mut_ptr(),
                    block.len() as c_int,
                )
            })?;
        }
        Ok(())
    }

    fn allreduce_bits(&self, values: &mut [u8], use_and: bool) -> io::Result<()> {
        for block in values.chunks_mut(self.block_size()) {
            // SAFETY: Each block is writable for count bytes and matches MPI_UNSIGNED_CHAR.
            check("MPI_Allreduce", unsafe {
                spades_mpi_bit_reduce(
                    self.handle.as_ptr(),
                    block.as_mut_ptr(),
                    block.len() as c_int,
                    c_int::from(use_and),
                )
            })?;
        }
        Ok(())
    }

    pub fn allreduce_or(&self, values: &mut [u8]) -> io::Result<()> {
        self.allreduce_bits(values, false)
    }

    pub fn allreduce_and(&self, values: &mut [u8]) -> io::Result<()> {
        self.allreduce_bits(values, true)
    }

    /// Shares a local preparation or decode failure before entering subsequent collectives.
    pub fn agree<T>(&self, local: io::Result<T>) -> io::Result<T> {
        let mut failed_rank = if local.is_err() { self.rank } else { self.size };
        // SAFETY: The output is a live c_int and the communicator is valid.
        check("MPI_Allreduce", unsafe {
            spades_mpi_min_rank(self.handle.as_ptr(), &mut failed_rank)
        })?;
        if failed_rank == self.size {
            return local;
        }
        let mut message = [0_u8; MAX_ERROR_MESSAGE];
        if failed_rank == self.rank {
            let error = local.as_ref().err().expect("failed rank has an error");
            let error = error.to_string();
            let length = error.len().min(message.len() - 1);
            message[..length].copy_from_slice(&error.as_bytes()[..length]);
        }
        self.membroadcast(&mut message, failed_rank as usize)?;
        let end = message
            .iter()
            .position(|&byte| byte == 0)
            .unwrap_or(message.len());
        let message = String::from_utf8_lossy(&message[..end]);
        Err(io::Error::other(format!(
            "MPI rank {failed_rank}: {message}"
        )))
    }

    pub fn broadcast_bytes(&self, bytes: &mut Vec<u8>, root: usize) -> io::Result<()> {
        let mut length = (bytes.len() as u64).to_le_bytes();
        self.membroadcast(&mut length, root)?;
        let length = usize::try_from(u64::from_le_bytes(length)).map_err(io::Error::other);
        let reserved = length.and_then(|length| {
            bytes
                .try_reserve_exact(length.saturating_sub(bytes.len()))
                .map_err(io::Error::other)?;
            bytes.resize(length, 0);
            Ok(())
        });
        self.agree(reserved)?;
        self.membroadcast(bytes, root)
    }

    pub fn broadcast<T: Serializer>(&self, value: &mut T, root: usize) -> io::Result<()> {
        let mut bytes = Vec::new();
        let serialized = if self.world_rank() == root {
            value.write(&mut bytes)
        } else {
            Ok(())
        };
        self.agree(serialized)?;
        self.broadcast_bytes(&mut bytes, root)?;
        let read = if self.world_rank() == root {
            Ok(())
        } else {
            T::read(&mut bytes.as_slice()).map(|received| *value = received)
        };
        self.agree(read)
    }

    pub fn critical_ordered<T>(&self, operation: impl FnOnce() -> io::Result<T>) -> io::Result<T> {
        let mut operation = Some(operation);
        let mut result = None;
        for rank in 0..self.world_size() {
            let local = if self.world_rank() == rank {
                operation
                    .take()
                    .expect("local MPI operation runs exactly once")()
                .map(Some)
            } else {
                Ok(None)
            };
            if let Some(value) = self.agree(local)? {
                result = Some(value);
            }
        }
        Ok(result.expect("local MPI operation ran"))
    }

    pub fn chunks_rr(&self, count: usize) -> impl Iterator<Item = usize> {
        (self.world_rank()..count).step_by(self.world_size())
    }

    pub fn execute_on_subset<'a, R, T>(
        &self,
        streams: &mut ReadStreamList<'a, R>,
        operation: impl FnOnce(&mut ReadStreamList<'a, R>) -> io::Result<T>,
    ) -> io::Result<T> {
        let positions: Vec<_> = self.chunks_rr(streams.size()).collect();
        let mut local = ReadStreamList::default();
        for &position in &positions {
            local.push_back(std::mem::take(&mut streams[position]));
        }
        let result = operation(&mut local);
        for (position, stream) in positions.into_iter().zip(local) {
            streams[position] = stream;
        }
        self.agree(result)
    }

    pub fn overall_num_threads(&self, local_threads: usize) -> io::Result<usize> {
        let mut threads = [local_threads.max(1) as u64];
        self.allreduce_sum(&mut threads)?;
        usize::try_from(threads[0]).map_err(io::Error::other)
    }

    pub fn abort(&self, status: c_int) -> ! {
        // SAFETY: The communicator remains live until MPI terminates the job.
        unsafe { spades_mpi_abort(self.handle.as_ptr(), status) };
        std::process::exit(status)
    }
}

impl Drop for World {
    fn drop(&mut self) {
        // SAFETY: The MPI handle is freed on its initializing thread and exactly once.
        let status = unsafe { spades_mpi_finalize(self.handle.as_ptr()) };
        if let Err(error) = check("MPI finalization", status) {
            eprintln!("{error}");
        }
        WORLD_ACTIVE.store(false, Ordering::Release);
    }
}
