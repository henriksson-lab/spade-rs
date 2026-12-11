// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    ffi::{CStr, CString, c_char, c_int, c_void},
    io,
    marker::PhantomData,
    mem::MaybeUninit,
    path::Path,
    ptr::{self, NonNull},
    sync::Mutex,
};

use super::hmmfile::{Hmm, check_status, handle, initialize};

#[repr(C)]
#[derive(Clone, Copy)]
pub struct HmmerConfig {
    pub acc: c_int,
    pub noali: c_int,
    pub e: f64,
    pub t: f64,
    pub dom_e: f64,
    pub dom_t: f64,
    pub inc_e: f64,
    pub inc_t: f64,
    pub incdom_e: f64,
    pub incdom_t: f64,
    pub cut_ga: c_int,
    pub cut_nc: c_int,
    pub cut_tc: c_int,
    pub z: usize,
    pub max: c_int,
    pub f1: f64,
    pub f2: f64,
    pub f3: f64,
    pub nobias: c_int,
}

impl Default for HmmerConfig {
    fn default() -> Self {
        Self {
            acc: 0,
            noali: 0,
            e: 10.0,
            t: 0.0,
            dom_e: 10.0,
            dom_t: 0.0,
            inc_e: 0.01,
            inc_t: 0.0,
            incdom_e: 0.01,
            incdom_t: 0.0,
            cut_ga: 0,
            cut_nc: 0,
            cut_tc: 0,
            z: 0,
            max: 0,
            f1: 0.02,
            f2: 1e-3,
            f3: 1e-5,
            nobias: 0,
        }
    }
}

#[repr(C)]
struct NativeHit {
    name: *const c_char,
    reported: c_int,
    included: c_int,
    domains: usize,
    accession: *const c_char,
    description: *const c_char,
    score: f32,
    ln_p: f64,
    flags: u32,
}

#[repr(C)]
pub struct Domain {
    seq_from: i64,
    seq_to: i64,
    hmm_from: c_int,
    hmm_to: c_int,
    reported: c_int,
    included: c_int,
    bitscore: f32,
    oasc: f32,
    ln_p: f64,
    env_from: i64,
    env_to: i64,
    target_len: i64,
    model_len: c_int,
}

#[repr(i32)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HmmerTableFormat {
    Targets,
    Domains,
    Xfam,
}

unsafe extern "C" {
    fn spades_hmm_matcher_new(
        model: *const c_void,
        config: *const HmmerConfig,
        output: *mut *mut c_void,
    ) -> c_int;
    fn spades_hmm_matcher_drop(matcher: *mut c_void);
    fn spades_hmm_match(
        matcher: *mut c_void,
        name: *const c_char,
        data: *const c_char,
        description: *const c_char,
    ) -> c_int;
    fn spades_hmm_reset_hits(matcher: *mut c_void) -> c_int;
    fn spades_hmm_summarize(matcher: *mut c_void) -> c_int;
    fn spades_hmm_write_tabular(
        matcher: *mut c_void,
        model: *const c_void,
        filename: *const c_char,
        format: c_int,
    ) -> c_int;
    fn spades_hmm_write_debug_stdout(matcher: *mut c_void) -> c_int;
    fn spades_hmm_hit_count(matcher: *const c_void) -> usize;
    fn spades_hmm_hit_at(matcher: *const c_void, index: usize, output: *mut NativeHit);
    fn spades_hmm_domain_at(
        matcher: *const c_void,
        hit_index: usize,
        domain_index: usize,
        output: *mut Domain,
    );
}

pub struct HmmMatcher<'m> {
    ptr: NonNull<c_void>,
    model: &'m Hmm,
}

impl<'m> HmmMatcher<'m> {
    pub fn new(model: &'m Hmm, config: &HmmerConfig) -> io::Result<Self> {
        initialize();
        Self::new_for_pathracer(model, config)
    }

    pub(crate) fn new_for_pathracer(model: &'m Hmm, config: &HmmerConfig) -> io::Result<Self> {
        let mut matcher = ptr::null_mut();
        // SAFETY: Model and config are live during construction. The returned
        // matcher borrows the model's alphabet for the lifetime of Self.
        let status = unsafe { spades_hmm_matcher_new(model.as_ptr(), config, &mut matcher) };
        Ok(Self {
            ptr: handle(status, matcher, "creating model matcher")?,
            model,
        })
    }

    pub fn match_sequence(
        &mut self,
        name: &CStr,
        sequence: &CStr,
        desc: Option<&CStr>,
    ) -> io::Result<()> {
        let desc = desc.map_or(ptr::null(), CStr::as_ptr);
        // SAFETY: The matcher is exclusively borrowed and all strings are NUL-terminated.
        let status =
            unsafe { spades_hmm_match(self.ptr.as_ptr(), name.as_ptr(), sequence.as_ptr(), desc) };
        check_status(status, "matching sequence")
    }

    pub fn reset(&mut self) -> io::Result<()> {
        self.reset_top_hits()
    }

    pub fn reset_top_hits(&mut self) -> io::Result<()> {
        // SAFETY: Exclusive access prevents use of the hit list during reset.
        check_status(
            unsafe { spades_hmm_reset_hits(self.ptr.as_ptr()) },
            "resetting model hits",
        )
    }

    pub fn summarize(&mut self) -> io::Result<()> {
        // SAFETY: Exclusive access prevents use of the hit list during sort.
        check_status(
            unsafe { spades_hmm_summarize(self.ptr.as_ptr()) },
            "summarizing model hits",
        )
    }

    pub fn write_tabular(&mut self, path: &Path, format: HmmerTableFormat) -> io::Result<()> {
        let filename = CString::new(path.as_os_str().as_encoded_bytes())?;
        // SAFETY: The live matcher is exclusively borrowed, the model outlives it,
        // and the filename is NUL terminated.
        let status = unsafe {
            spades_hmm_write_tabular(
                self.ptr.as_ptr(),
                self.model.as_ptr(),
                filename.as_ptr(),
                format as c_int,
            )
        };
        check_status(status, &format!("writing HMMER table {}", path.display()))
    }

    pub fn write_debug_stdout(&mut self) -> io::Result<()> {
        static STDOUT: Mutex<()> = Mutex::new(());
        let _guard = STDOUT.lock().unwrap_or_else(|error| error.into_inner());
        // SAFETY: The matcher is exclusively borrowed.
        let status = unsafe { spades_hmm_write_debug_stdout(self.ptr.as_ptr()) };
        check_status(status, "writing HMMER debug report")
    }

    pub fn hits(&self) -> impl ExactSizeIterator<Item = Hit<'_>> {
        // SAFETY: The matcher is live and immutable while the iterator is borrowed.
        let count = unsafe { spades_hmm_hit_count(self.ptr.as_ptr()) };
        (0..count).map(|index| {
            let mut native = MaybeUninit::uninit();
            // SAFETY: This index is in bounds, and the output is completely initialized.
            unsafe { spades_hmm_hit_at(self.ptr.as_ptr(), index, native.as_mut_ptr()) };
            Hit {
                matcher: self.ptr,
                index,
                // SAFETY: The native method initialized the complete record.
                raw: unsafe { native.assume_init() },
                borrowed: PhantomData,
            }
        })
    }
}

impl Drop for HmmMatcher<'_> {
    fn drop(&mut self) {
        // SAFETY: The matcher is owned by self.
        unsafe { spades_hmm_matcher_drop(self.ptr.as_ptr()) };
    }
}

pub struct Hit<'a> {
    matcher: NonNull<c_void>,
    index: usize,
    raw: NativeHit,
    borrowed: PhantomData<&'a HmmMatcher<'a>>,
}

impl Hit<'_> {
    pub fn name(&self) -> &CStr {
        // SAFETY: The name is a NUL-terminated string stored in the borrowed hit list.
        unsafe { CStr::from_ptr(self.raw.name) }
    }

    pub fn acc(&self) -> Option<&CStr> {
        // SAFETY: A present accession is a NUL-terminated string stored in the borrowed hit list.
        (!self.raw.accession.is_null()).then(|| unsafe { CStr::from_ptr(self.raw.accession) })
    }

    pub fn desc(&self) -> Option<&CStr> {
        // SAFETY: A present description is a NUL-terminated string stored in the borrowed hit list.
        (!self.raw.description.is_null()).then(|| unsafe { CStr::from_ptr(self.raw.description) })
    }

    pub fn score(&self) -> f32 {
        self.raw.score
    }
    pub fn ln_p(&self) -> f64 {
        self.raw.ln_p
    }
    pub fn ndom(&self) -> usize {
        self.raw.domains
    }
    pub fn flags(&self) -> u32 {
        self.raw.flags
    }
    pub fn reported(&self) -> bool {
        self.raw.reported != 0
    }
    pub fn included(&self) -> bool {
        self.raw.included != 0
    }

    pub fn domains(&self) -> impl ExactSizeIterator<Item = Domain> + '_ {
        (0..self.raw.domains).map(|domain_index| {
            let mut native = MaybeUninit::uninit();
            // SAFETY: Both indices are in bounds of the borrowed hit list.
            unsafe {
                spades_hmm_domain_at(
                    self.matcher.as_ptr(),
                    self.index,
                    domain_index,
                    native.as_mut_ptr(),
                );
                native.assume_init()
            }
        })
    }
}

impl Domain {
    pub fn seqpos(&self) -> (i64, i64) {
        (self.seq_from, self.seq_to)
    }
    pub fn hmmpos(&self) -> (i32, i32) {
        (self.hmm_from, self.hmm_to)
    }
    pub fn env(&self) -> (i64, i64) {
        (self.env_from, self.env_to)
    }
    pub fn target_len(&self) -> i64 {
        self.target_len
    }
    pub fn model_len(&self) -> i32 {
        self.model_len
    }
    pub fn reported(&self) -> bool {
        self.reported != 0
    }
    pub fn included(&self) -> bool {
        self.included != 0
    }
    pub fn bitscore(&self) -> f32 {
        self.bitscore
    }
    pub fn oasc(&self) -> f32 {
        self.oasc
    }
    pub fn ln_p(&self) -> f64 {
        self.ln_p
    }
}
