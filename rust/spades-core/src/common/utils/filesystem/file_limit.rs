// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{cell::Cell, io};

thread_local! {
    static PRESERVE_LIMIT: Cell<bool> = const { Cell::new(false) };
}

pub(crate) struct PreserveFileLimit(bool);

impl PreserveFileLimit {
    pub(crate) fn new() -> Self {
        Self(PRESERVE_LIMIT.with(|preserve| preserve.replace(true)))
    }
}

impl Drop for PreserveFileLimit {
    fn drop(&mut self) {
        PRESERVE_LIMIT.with(|preserve| preserve.set(self.0));
    }
}

/// Raises the soft descriptor limit up to the process hard limit and returns
/// the resulting value. A failed raise leaves the existing limit unchanged.
#[cfg(unix)]
pub fn limit_file(limit: usize) -> io::Result<usize> {
    let mut limits = std::mem::MaybeUninit::<libc::rlimit>::uninit();
    // SAFETY: getrlimit initializes the supplied object on success.
    let mut limits = unsafe {
        if libc::getrlimit(libc::RLIMIT_NOFILE, limits.as_mut_ptr()) != 0 {
            return Err(io::Error::last_os_error());
        }
        limits.assume_init()
    };
    let requested = libc::rlim_t::try_from(limit).unwrap_or(libc::RLIM_INFINITY);
    let initial = limits.rlim_cur;
    if PRESERVE_LIMIT.with(Cell::get) {
        return Ok(usize::try_from(initial).unwrap_or(usize::MAX));
    }
    limits.rlim_cur = requested.max(initial).min(limits.rlim_max);
    // SAFETY: limits is an initialized rlimit for RLIMIT_NOFILE.
    if limits.rlim_cur != initial && unsafe { libc::setrlimit(libc::RLIMIT_NOFILE, &limits) } != 0 {
        return Err(io::Error::last_os_error());
    }
    Ok(usize::try_from(limits.rlim_cur).unwrap_or(usize::MAX))
}

#[cfg(not(unix))]
pub fn limit_file(_: usize) -> io::Result<usize> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "POSIX file descriptor limits are unavailable",
    ))
}
