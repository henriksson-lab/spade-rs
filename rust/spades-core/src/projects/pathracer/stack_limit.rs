// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

#[cfg(unix)]
pub fn stack_limit() -> io::Result<usize> {
    let mut limit = std::mem::MaybeUninit::uninit();
    // SAFETY: getrlimit initializes the supplied object on success.
    if unsafe { libc::getrlimit(libc::RLIMIT_STACK, limit.as_mut_ptr()) } != 0 {
        return Err(io::Error::last_os_error());
    }
    // SAFETY: The successful getrlimit call initialized the output.
    let limit = unsafe { limit.assume_init() };
    Ok(usize::try_from(limit.rlim_cur).unwrap_or(usize::MAX))
}

#[cfg(not(unix))]
pub fn stack_limit() -> io::Result<usize> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "stack limit requires POSIX getrlimit",
    ))
}
