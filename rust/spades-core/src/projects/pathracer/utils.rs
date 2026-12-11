// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cell::Cell,
    ffi::CStr,
    fmt,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    sync::{Arc, Mutex},
};

pub(crate) trait NativeCursorHash {
    fn native_hash(&self) -> usize;
}

pub(crate) fn cursor_vector_hash(cursors: &[impl NativeCursorHash]) -> usize {
    cursors.iter().fold(0xDEADBEEF, |hash, cursor| {
        hash_size_t_pair(hash, cursor.native_hash())
    })
}

pub fn hash_size_t_pair(s0: usize, mut s1: usize) -> usize {
    s1 ^= s1 << 23;
    (s1 ^ s0 ^ (s1 >> 17) ^ (s0 >> 26)).wrapping_add(s0)
}

pub fn compress_alignment(alignment: &[u8], x_as_m: bool) -> String {
    use fmt::Write;
    let mut ops = alignment
        .iter()
        .copied()
        .map(|op| if x_as_m && op == b'X' { b'M' } else { op })
        .peekable();
    let mut result = String::new();
    while let Some(op) = ops.next() {
        let mut count = 1;
        while ops.peek() == Some(&op) {
            ops.next();
            count += 1;
        }
        let letter = if op == b'-' { 'D' } else { char::from(op) };
        let _ = write!(result, "{count}{letter}");
    }
    result
}

pub fn int_max_binsearch(
    mut pred: impl FnMut(usize) -> bool,
    mut surely_true: usize,
    mut surely_false: usize,
) -> usize {
    while surely_false - surely_true > 1 {
        let mid = surely_true + (surely_false - surely_true) / 2;
        if pred(mid) {
            surely_true = mid;
        } else {
            surely_false = mid;
        }
    }
    surely_true
}

/// C++ ostream default floating-point precision.
pub(crate) fn format_decimal(value: f64) -> String {
    let mut buffer = [0; 64];
    // SAFETY: the buffer is writable, the format string is NUL terminated,
    // and its one conversion accepts a C double.
    unsafe {
        libc::snprintf(buffer.as_mut_ptr(), buffer.len(), c"%g".as_ptr(), value);
        CStr::from_ptr(buffer.as_ptr())
            .to_string_lossy()
            .into_owned()
    }
}

pub struct Logger {
    quiet: bool,
    file: Option<Mutex<BufWriter<File>>>,
}

impl Logger {
    pub fn new(path: Option<&Path>, quiet: bool) -> io::Result<Arc<Self>> {
        let file = path
            .map(File::create)
            .transpose()?
            .map(BufWriter::new)
            .map(Mutex::new);
        Ok(Arc::new(Self { quiet, file }))
    }

    pub fn scoped<T>(self: &Arc<Self>, run: impl FnOnce() -> T) -> T {
        struct Reset(Option<Arc<Logger>>);
        impl Drop for Reset {
            fn drop(&mut self) {
                LOGGER.set(self.0.take());
            }
        }
        let _reset = Reset(LOGGER.replace(Some(self.clone())));
        run()
    }

    fn write(&self, message: fmt::Arguments<'_>) {
        if !self.quiet {
            eprintln!("{message}");
        }
        if let Some(file) = &self.file {
            let _ = writeln!(
                file.lock().unwrap_or_else(|err| err.into_inner()),
                "{message}"
            );
        }
    }
}

thread_local! {
    static LOGGER: Cell<Option<Arc<Logger>>> = const { Cell::new(None) };
}

pub(crate) fn log(message: fmt::Arguments<'_>) {
    LOGGER.with(|slot| {
        if let Some(logger) = slot.take() {
            slot.set(Some(logger.clone()));
            logger.write(message);
        }
    });
}

macro_rules! path_log {
    ($($arg:tt)*) => {
        $crate::projects::pathracer::utils::log(format_args!($($arg)*))
    };
}
