// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::cell::RefCell;
use std::ffi::{CStr, CString, c_char, c_int, c_void};
use std::ptr::{self, NonNull};
use std::sync::atomic::{AtomicI64, Ordering};
use std::sync::{Mutex, MutexGuard};

use super::history::History;

type Generator = unsafe extern "C" fn(*const c_char, c_int) -> *mut c_char;
type Completion = unsafe extern "C" fn(*const c_char, c_int, c_int) -> *mut *mut c_char;
type CompletionMatches = unsafe extern "C" fn(*const c_char, Generator) -> *mut *mut c_char;
type Readline = unsafe extern "C" fn(*const c_char) -> *mut c_char;
type AddHistory = unsafe extern "C" fn(*const c_char);

static TERMINAL: Mutex<()> = Mutex::new(());
static LAST_INTERRUPT: AtomicI64 = AtomicI64::new(-1);
thread_local! {
    static COMPLETION: RefCell<Option<CompletionState>> = const { RefCell::new(None) };
}

struct CompletionState {
    commands: Vec<CString>,
    matches: CompletionMatches,
    next: usize,
}

unsafe extern "C" fn command_generator(text: *const c_char, state: c_int) -> *mut c_char {
    // Readline passes a NUL-terminated prefix for the duration of this callback.
    let prefix = unsafe { CStr::from_ptr(text) }.to_bytes();
    COMPLETION.with_borrow_mut(|current| {
        let Some(current) = current else {
            return ptr::null_mut();
        };
        if state == 0 {
            current.next = 0;
        }
        while let Some(command) = current.commands.get(current.next) {
            current.next += 1;
            if command.to_bytes().starts_with(prefix) {
                // Readline frees candidates with the C allocator.
                return unsafe { libc::strdup(command.as_ptr()) };
            }
        }
        ptr::null_mut()
    })
}

unsafe extern "C" fn gaf_completion(
    text: *const c_char,
    start: c_int,
    _: c_int,
) -> *mut *mut c_char {
    if start != 0 {
        return ptr::null_mut(); // The default Readline handler completes file names.
    }
    let matches = COMPLETION.with_borrow(|current| current.as_ref().map(|state| state.matches));
    match matches {
        Some(matches) => unsafe { matches(text, command_generator) },
        None => ptr::null_mut(),
    }
}

extern "C" fn ctrlc_handler(_: c_int) {
    let mut time = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    // The handler only uses lock-free atomics and async-signal-safe POSIX functions.
    unsafe {
        let errno = libc::__errno_location();
        let old_errno = *errno;
        if libc::clock_gettime(libc::CLOCK_MONOTONIC, &mut time) == 0 {
            let now = time.tv_sec as i64 * 1000 + time.tv_nsec as i64 / 1_000_000;
            let previous = LAST_INTERRUPT.swap(now, Ordering::Relaxed);
            if previous >= 0 && now - previous <= 1000 {
                libc::_exit(255);
            }
        }
        let message = b"\nHit Ctrl+C within 1 second once more to exit\n";
        libc::write(libc::STDERR_FILENO, message.as_ptr().cast(), message.len());
        *errno = old_errno;
    }
}

struct ReadlineLibrary(NonNull<c_void>);

impl ReadlineLibrary {
    fn open() -> Option<Self> {
        [c"libreadline.so.8", c"libreadline.so"]
            .into_iter()
            .find_map(|name| {
                NonNull::new(unsafe {
                    libc::dlopen(name.as_ptr(), libc::RTLD_NOW | libc::RTLD_LOCAL)
                })
                .map(Self)
            })
    }

    fn symbol(&self, name: &CStr) -> Option<NonNull<c_void>> {
        NonNull::new(unsafe { libc::dlsym(self.0.as_ptr(), name.as_ptr()) })
    }
}

impl Drop for ReadlineLibrary {
    fn drop(&mut self) {
        unsafe { libc::dlclose(self.0.as_ptr()) };
    }
}

pub(super) struct TerminalInput {
    _library: ReadlineLibrary,
    _terminal: MutexGuard<'static, ()>,
    readline: Readline,
    add_history: AddHistory,
    history_size: usize,
    callback: NonNull<Option<Completion>>,
    old_callback: Option<Completion>,
    old_sigint: libc::sigaction,
}

impl TerminalInput {
    pub(super) fn open(commands: impl IntoIterator<Item = &'static str>) -> Option<Self> {
        if unsafe {
            libc::isatty(libc::STDIN_FILENO) == 0 || libc::isatty(libc::STDOUT_FILENO) == 0
        } {
            return None;
        }
        let terminal = TERMINAL.try_lock().ok()?;
        let library = ReadlineLibrary::open()?;
        let callback: NonNull<Option<Completion>> =
            library.symbol(c"rl_attempted_completion_function")?.cast();
        let readline = library.symbol(c"readline")?;
        let add_history = library.symbol(c"add_history")?;
        let matches = library.symbol(c"rl_completion_matches")?;
        let commands = commands
            .into_iter()
            .filter_map(|command| CString::new(command).ok())
            .collect();
        // All symbols above are defined with these C signatures by GNU Readline.
        unsafe {
            let mut action: libc::sigaction = std::mem::zeroed();
            let mut old_sigint: libc::sigaction = std::mem::zeroed();
            action.sa_sigaction = ctrlc_handler as *const () as libc::sighandler_t;
            action.sa_flags = libc::SA_RESTART;
            libc::sigemptyset(&mut action.sa_mask);
            LAST_INTERRUPT.store(-1, Ordering::Relaxed);
            if libc::sigaction(libc::SIGINT, &action, &mut old_sigint) != 0 {
                return None;
            }
            COMPLETION.set(Some(CompletionState {
                commands,
                matches: std::mem::transmute::<*mut c_void, CompletionMatches>(matches.as_ptr()),
                next: 0,
            }));
            let old_callback = callback
                .as_ptr()
                .replace(Some(gaf_completion as Completion));
            Some(Self {
                _library: library,
                _terminal: terminal,
                readline: std::mem::transmute::<*mut c_void, Readline>(readline.as_ptr()),
                add_history: std::mem::transmute::<*mut c_void, AddHistory>(add_history.as_ptr()),
                callback,
                old_callback,
                old_sigint,
                history_size: 0,
            })
        }
    }

    pub(super) fn read_line(&mut self, history: &History, line: &mut String) -> bool {
        for entry in history.suffix(history.size().saturating_sub(self.history_size)) {
            if let Ok(entry) = CString::new(entry.as_str()) {
                unsafe { (self.add_history)(entry.as_ptr()) };
            }
        }
        self.history_size = history.size();
        // Readline returns a malloc-allocated line or null at end of input.
        unsafe {
            let input = (self.readline)(c"GAF$> ".as_ptr());
            if input.is_null() {
                return false;
            }
            line.push_str(&CStr::from_ptr(input).to_string_lossy());
            libc::free(input.cast());
        }
        true
    }
}

impl Drop for TerminalInput {
    fn drop(&mut self) {
        unsafe {
            self.callback.as_ptr().write(self.old_callback);
            libc::sigaction(libc::SIGINT, &self.old_sigint, ptr::null_mut());
        }
        COMPLETION.set(None);
    }
}
