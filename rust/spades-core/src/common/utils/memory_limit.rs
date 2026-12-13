// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2017-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cell::Cell,
    io,
    sync::{Mutex, MutexGuard, PoisonError},
};

static MEMORY_LIMIT_LOCK: Mutex<()> = Mutex::new(());

#[derive(Clone, Copy)]
struct MemoryBudget {
    bytes: usize,
    initial_peak: usize,
}

thread_local! {
    static ACTIVE_BUDGET: Cell<Option<MemoryBudget>> = const { Cell::new(None) };
}

fn memory_bytes(gib: usize) -> io::Result<usize> {
    gib.checked_mul(1 << 30).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "memory limit exceeded platform range",
        )
    })
}

pub(crate) enum StageMemoryLimit {
    InProcess { _budget: ScopedMemoryBudget },
    Isolated { _limit: ScopedMemoryLimit },
}

impl StageMemoryLimit {
    pub(crate) fn set(memory_gib: usize, in_process: bool) -> io::Result<Self> {
        if in_process {
            Ok(Self::InProcess {
                _budget: ScopedMemoryBudget::set(memory_gib)?,
            })
        } else {
            Ok(Self::Isolated {
                _limit: ScopedMemoryLimit::set(memory_gib)?,
            })
        }
    }
}

/// Workflow allocation budget for estimators on the stage thread.
pub(crate) struct ScopedMemoryBudget(Option<MemoryBudget>);

impl ScopedMemoryBudget {
    fn set(memory_gib: usize) -> io::Result<Self> {
        let bytes = memory_bytes(memory_gib)?.min(process_memory_limit().unwrap_or(usize::MAX));
        let budget = MemoryBudget {
            bytes,
            initial_peak: get_used_memory(),
        };
        Ok(Self(ACTIVE_BUDGET.with(|slot| slot.replace(Some(budget)))))
    }
}

impl Drop for ScopedMemoryBudget {
    fn drop(&mut self) {
        ACTIVE_BUDGET.with(|slot| slot.set(self.0));
    }
}

pub(crate) struct ScopedMemoryLimit {
    _lock: MutexGuard<'static, ()>,
    restore: Option<usize>,
}

impl ScopedMemoryLimit {
    pub(crate) fn set(memory_gib: usize) -> io::Result<Self> {
        let bytes = memory_bytes(memory_gib)?;
        let _lock = MEMORY_LIMIT_LOCK
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        let restore = match process_memory_limit().and_then(|previous| {
            limit_memory(bytes)?;
            Ok(previous)
        }) {
            Ok(previous) => Some(previous),
            Err(error) => {
                eprintln!("Failed to set virtual memory limit: {error}");
                None
            }
        };
        Ok(Self { _lock, restore })
    }
}

impl Drop for ScopedMemoryLimit {
    fn drop(&mut self) {
        if let Some(previous) = self.restore
            && let Err(error) = limit_memory(previous)
        {
            eprintln!("Failed to restore virtual memory limit: {error}");
        }
    }
}

#[cfg(unix)]
fn address_space_limit() -> io::Result<libc::rlimit> {
    let mut limits = std::mem::MaybeUninit::uninit();
    // SAFETY: getrlimit initializes the supplied object on success.
    unsafe {
        if libc::getrlimit(libc::RLIMIT_AS, limits.as_mut_ptr()) != 0 {
            return Err(io::Error::last_os_error());
        }
        Ok(limits.assume_init())
    }
}

/// Sets the process virtual memory limit in bytes.
#[cfg(unix)]
pub fn limit_memory(limit: usize) -> io::Result<()> {
    if usize::BITS < 64 {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "virtual memory limits require a 64-bit target",
        ));
    }
    let mut limits = address_space_limit()?;
    limits.rlim_cur = libc::rlim_t::try_from(limit)
        .unwrap_or(libc::RLIM_INFINITY)
        .min(limits.rlim_max);
    // SAFETY: limits is an initialized rlimit for RLIMIT_AS.
    if unsafe { libc::setrlimit(libc::RLIMIT_AS, &limits) } != 0 {
        return Err(io::Error::last_os_error());
    }
    Ok(())
}

#[cfg(not(unix))]
pub fn limit_memory(_: usize) -> io::Result<()> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "POSIX memory limits are unavailable",
    ))
}

pub fn get_memory_limit() -> io::Result<usize> {
    match ACTIVE_BUDGET.with(Cell::get) {
        Some(budget) => Ok(budget.bytes),
        None => process_memory_limit(),
    }
}

#[cfg(unix)]
fn process_memory_limit() -> io::Result<usize> {
    Ok(usize::try_from(address_space_limit()?.rlim_cur).unwrap_or(usize::MAX))
}

#[cfg(not(unix))]
fn process_memory_limit() -> io::Result<usize> {
    Ok(usize::MAX)
}

/// Reports peak resident size in KiB, as used in upstream status output.
#[cfg(unix)]
pub fn get_max_rss() -> io::Result<usize> {
    let mut usage = std::mem::MaybeUninit::<libc::rusage>::uninit();
    // SAFETY: getrusage initializes the supplied object on success.
    let peak = unsafe {
        if libc::getrusage(libc::RUSAGE_SELF, usage.as_mut_ptr()) != 0 {
            return Err(io::Error::last_os_error());
        }
        usage.assume_init().ru_maxrss
    };
    let peak = usize::try_from(peak).map_err(io::Error::other)?;
    Ok(if cfg!(target_vendor = "apple") {
        peak / 1024
    } else {
        peak
    })
}

#[cfg(not(unix))]
pub fn get_max_rss() -> io::Result<usize> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "resident memory accounting is unavailable",
    ))
}

/// The stock allocator fallback uses the resident peak as the used-memory
/// estimate. Convert KiB to bytes for comparison to RLIMIT_AS.
pub fn get_used_memory() -> usize {
    get_max_rss().map_or(0, |kib| kib.saturating_mul(1024))
}

pub fn get_free_memory() -> usize {
    let used = get_used_memory();
    match ACTIVE_BUDGET.with(Cell::get) {
        Some(budget) => budget
            .bytes
            .saturating_sub(used.saturating_sub(budget.initial_peak)),
        None => process_memory_limit()
            .unwrap_or(usize::MAX)
            .saturating_sub(used),
    }
}
