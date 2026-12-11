// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    ffi::{CStr, CString, c_char, c_int, c_void},
    fs::File,
    io::{self, Write},
    marker::PhantomData,
    path::Path,
    ptr::{self, NonNull},
    slice,
    sync::Once,
};

use flate2::bufread::MultiGzDecoder;
use tempfile::NamedTempFile;

unsafe extern "C" {
    fn spades_hmmer_logsum_scope_new() -> *mut c_void;
    fn spades_hmmer_logsum_scope_drop(scope: *mut c_void);
    fn spades_hmmer_logsum_scope_swap(scope: *mut c_void) -> *mut c_void;
    fn spades_hmmer_init() -> c_int;
    fn spades_hmmer_is_eof(status: c_int) -> c_int;
    fn spades_hmmer_is_not_found(status: c_int) -> c_int;
    fn spades_hmm_open(filename: *const c_char, file: *mut *mut c_void) -> c_int;
    fn spades_hmm_close(file: *mut c_void);
    fn spades_hmm_read(file: *mut c_void, output: *mut *mut c_void) -> c_int;
    fn spades_hmm_drop(model: *mut c_void);
    fn spades_hmm_name(model: *const c_void) -> *const c_char;
    fn spades_hmm_accession(model: *const c_void) -> *const c_char;
    fn spades_hmm_description(model: *const c_void) -> *const c_char;
    fn spades_hmm_length(model: *const c_void) -> c_int;
    fn spades_hmm_is_amino(model: *const c_void) -> c_int;
    fn spades_hmm_ga_cutoff(model: *const c_void, local: c_int) -> f32;
    fn spades_hmm_consensus(model: *const c_void) -> *const c_char;
    fn spades_hmm_alphabet_size(model: *const c_void) -> c_int;
    fn spades_hmm_alphabet_input_map(model: *const c_void) -> *const [u8; 128];
    fn spades_hmm_transitions(model: *const c_void, node: usize) -> *const [f32; 7];
    fn spades_hmm_match_emissions(model: *const c_void, node: usize) -> *const f32;
    fn spades_hmm_insert_emissions(model: *const c_void, node: usize) -> *const f32;
    fn spades_hmm_amino_frequencies(frequencies: *mut f32) -> c_int;
    fn spades_hmm_builder_new(
        amino: c_int,
        score: *const c_char,
        open: f64,
        extend: f64,
        output: *mut *mut c_void,
    ) -> c_int;
    fn spades_hmm_builder_drop(builder: *mut c_void);
    fn spades_hmm_fasta_open(filename: *const c_char, output: *mut *mut c_void) -> c_int;
    fn spades_hmm_fasta_close(file: *mut c_void);
    fn spades_hmm_fasta_read(
        file: *mut c_void,
        builder: *const c_void,
        output: *mut *mut c_void,
    ) -> c_int;
    fn spades_hmm_sequence_drop(sequence: *mut c_void);
    fn spades_hmm_sequence_set_name(sequence: *mut c_void, name: *const c_char) -> c_int;
    fn spades_hmm_sequence_name(sequence: *const c_void) -> *const c_char;
    fn spades_hmm_sequence_length(sequence: *const c_void) -> i64;
    fn spades_hmm_build_sequence(
        builder: *mut c_void,
        sequence: *mut c_void,
        output: *mut *mut c_void,
    ) -> c_int;
    fn spades_hmm_build_string(
        builder: *mut c_void,
        name: *const c_char,
        data: *const c_char,
        description: *const c_char,
        output: *mut *mut c_void,
    ) -> c_int;
}

pub(super) fn initialize() {
    static INITIALIZE: Once = Once::new();
    INITIALIZE.call_once(|| {
        // SAFETY: Initialization serializes the native process-global log-sum table.
        assert_eq!(unsafe { spades_hmmer_init() }, 0);
    });
}

/// Tracks HMMER's native initialization order within a PathRacer invocation.
///
/// Native code uses the same lookup table for all runs. The scope isolates the
/// initial zero-table behavior from other users of HMMER in the same process.
pub(crate) struct HmmerLogsumScope(NonNull<c_void>);

// SAFETY: The native scope's state is atomic. Each attached thread restores
// its previous scope before releasing its borrow.
unsafe impl Send for HmmerLogsumScope {}
unsafe impl Sync for HmmerLogsumScope {}

impl HmmerLogsumScope {
    pub(crate) fn new() -> io::Result<Self> {
        // SAFETY: The native constructor requires no input.
        NonNull::new(unsafe { spades_hmmer_logsum_scope_new() })
            .map(Self)
            .ok_or_else(|| io::Error::other("allocating HMMER scope"))
    }

    pub(crate) fn scoped<T>(&self, run: impl FnOnce() -> T) -> T {
        struct Reset(*mut c_void);
        impl Drop for Reset {
            fn drop(&mut self) {
                // SAFETY: An enclosing scope outlives this call and its reset.
                unsafe { spades_hmmer_logsum_scope_swap(self.0) };
            }
        }
        // SAFETY: This thread uses the scope only while it is borrowed.
        let _reset = Reset(unsafe { spades_hmmer_logsum_scope_swap(self.0.as_ptr()) });
        run()
    }
}

impl Drop for HmmerLogsumScope {
    fn drop(&mut self) {
        // SAFETY: The owner has no remaining attached borrows.
        unsafe { spades_hmmer_logsum_scope_drop(self.0.as_ptr()) };
    }
}

pub(super) fn check_status(status: c_int, operation: &str) -> io::Result<()> {
    if status == 0 {
        return Ok(());
    }
    // SAFETY: This compares a value to the constant from the linked Easel build.
    let kind = if unsafe { spades_hmmer_is_not_found(status) } != 0 {
        io::ErrorKind::NotFound
    } else {
        io::ErrorKind::InvalidData
    };
    Err(io::Error::new(
        kind,
        format!("{operation} failed with HMMER status {status}"),
    ))
}

fn is_eof(status: c_int) -> bool {
    // SAFETY: This compares a value to the constant from the linked Easel build.
    unsafe { spades_hmmer_is_eof(status) != 0 }
}

pub(super) fn handle(
    status: c_int,
    ptr: *mut c_void,
    operation: &str,
) -> io::Result<NonNull<c_void>> {
    check_status(status, operation)?;
    NonNull::new(ptr).ok_or_else(|| io::Error::other(format!("{operation} returned no handle")))
}

pub(super) fn cstring(data: impl Into<Vec<u8>>) -> io::Result<CString> {
    CString::new(data).map_err(|error| io::Error::new(io::ErrorKind::InvalidInput, error))
}

struct InputPath {
    path: CString,
    _expanded: Option<NamedTempFile>,
}

impl InputPath {
    fn new(path: &Path) -> io::Result<Self> {
        let expanded = if path.extension().is_some_and(|ext| ext == "gz") {
            // Easel's gzip path is shell-based. Read compression here so every
            // input pathname is passed to the native library as file data.
            let file = File::open(path)?;
            let mut reader = MultiGzDecoder::new(io::BufReader::new(file));
            let mut temporary = NamedTempFile::new()?;
            io::copy(&mut reader, &mut temporary)?;
            temporary.flush()?;
            Some(temporary)
        } else {
            None
        };
        let expanded_path = expanded.as_ref().map_or(path, NamedTempFile::path);
        Ok(Self {
            path: cstring(expanded_path.as_os_str().as_encoded_bytes().to_vec())?,
            _expanded: expanded,
        })
    }
}

/// A model and its privately owned alphabet.
pub struct Hmm {
    ptr: NonNull<c_void>,
}

// SAFETY: Ownership is transferred with the model and its private alphabet.
// Searches only borrow a model and have their own mutable pipeline and profiles.
unsafe impl Send for Hmm {}

impl Hmm {
    pub(super) fn as_ptr(&self) -> *const c_void {
        self.ptr.as_ptr()
    }

    pub fn length(&self) -> usize {
        // SAFETY: The native handle is owned for the duration of this call.
        unsafe { spades_hmm_length(self.as_ptr()) as usize }
    }

    pub fn name(&self) -> &CStr {
        // SAFETY: The name is a NUL-terminated string stored in the owned model.
        unsafe { CStr::from_ptr(spades_hmm_name(self.as_ptr())) }
    }

    pub fn desc(&self) -> Option<&CStr> {
        // SAFETY: A present description is stored in the owned model.
        let ptr = unsafe { spades_hmm_description(self.as_ptr()) };
        (!ptr.is_null()).then(|| {
            // SAFETY: The preceding check ensured there is a NUL-terminated description.
            unsafe { CStr::from_ptr(ptr) }
        })
    }

    pub fn acc(&self) -> Option<&CStr> {
        // SAFETY: A present accession is stored in the owned model.
        let ptr = unsafe { spades_hmm_accession(self.as_ptr()) };
        (!ptr.is_null()).then(|| {
            // SAFETY: The preceding check ensured there is a NUL-terminated accession.
            unsafe { CStr::from_ptr(ptr) }
        })
    }

    pub fn is_amino(&self) -> bool {
        // SAFETY: The owned model also owns its alphabet.
        unsafe { spades_hmm_is_amino(self.as_ptr()) != 0 }
    }

    pub fn consensus(&self) -> Option<&CStr> {
        // SAFETY: The consensus, when present, is NUL-terminated and lives with the model.
        let pointer = unsafe { spades_hmm_consensus(self.as_ptr()) };
        (!pointer.is_null()).then(|| {
            // SAFETY: The preceding check ensured there is a consensus string.
            unsafe { CStr::from_ptr(pointer) }
        })
    }

    /// Returns HMMER's GA2 cutoff for local alignment or GA1 for global alignment.
    pub fn ga_cutoff(&self, local: bool) -> f32 {
        // SAFETY: The native handle owns the fixed cutoff array.
        unsafe { spades_hmm_ga_cutoff(self.as_ptr(), c_int::from(local)) }
    }

    pub fn alphabet_size(&self) -> usize {
        // SAFETY: The native handle owns the alphabet data.
        unsafe { spades_hmm_alphabet_size(self.as_ptr()) as usize }
    }

    pub fn alphabet_input_map(&self) -> &[u8; 128] {
        // SAFETY: The existing alphabet stores an initialized 128-entry input map.
        unsafe { &*spades_hmm_alphabet_input_map(self.as_ptr()) }
    }

    /// Returns MM, MI, MD, IM, II, DM, and DD transition probabilities.
    pub fn transitions(&self, node: usize) -> &[f32; 7] {
        assert!(node <= self.length());
        // SAFETY: The checked node has seven initialized transition probabilities.
        unsafe { &*spades_hmm_transitions(self.as_ptr(), node) }
    }

    pub fn match_emissions(&self, node: usize) -> &[f32] {
        assert!(node <= self.length());
        let size = self.alphabet_size();
        // SAFETY: Each valid node stores one match emission per canonical symbol.
        unsafe { slice::from_raw_parts(spades_hmm_match_emissions(self.as_ptr(), node), size) }
    }

    pub fn insert_emissions(&self, node: usize) -> &[f32] {
        assert!(node <= self.length());
        let size = self.alphabet_size();
        // SAFETY: Each valid node stores one insert emission per canonical symbol.
        unsafe { slice::from_raw_parts(spades_hmm_insert_emissions(self.as_ptr(), node), size) }
    }
}

pub fn amino_frequencies() -> [f32; 20] {
    let mut frequencies = [0.0; 20];
    // SAFETY: HMMER writes 20 amino acid background frequencies into the array.
    assert_eq!(
        unsafe { spades_hmm_amino_frequencies(frequencies.as_mut_ptr()) },
        0
    );
    frequencies
}

impl Drop for Hmm {
    fn drop(&mut self) {
        // SAFETY: There is one owner of this handle.
        unsafe { spades_hmm_drop(self.ptr.as_ptr()) };
    }
}

pub struct HmmFile {
    ptr: NonNull<c_void>,
    _source: InputPath,
}

pub fn open_file(path: &Path) -> io::Result<HmmFile> {
    initialize();
    open_file_for_pathracer(path)
}

// Upstream PathRacer leaves HMMER initialization to its native algorithms.
pub(crate) fn open_file_for_pathracer(path: &Path) -> io::Result<HmmFile> {
    let source = InputPath::new(path)?;
    let mut file = ptr::null_mut();
    // SAFETY: The path is NUL-terminated and the out-parameter is writable.
    let status = unsafe { spades_hmm_open(source.path.as_ptr(), &mut file) };
    let ptr = handle(
        status,
        file,
        &format!("opening HMM file {}", path.display()),
    )?;
    Ok(HmmFile {
        ptr,
        _source: source,
    })
}

impl HmmFile {
    pub fn read(&mut self) -> io::Result<Option<Hmm>> {
        let mut model = ptr::null_mut();
        // SAFETY: The file handle is valid, exclusive, and owned by self.
        let status = unsafe { spades_hmm_read(self.ptr.as_ptr(), &mut model) };
        if is_eof(status) {
            return Ok(None);
        }
        let ptr = handle(status, model, "reading HMM model")?;
        Ok(Some(Hmm { ptr }))
    }
}

impl Drop for HmmFile {
    fn drop(&mut self) {
        // SAFETY: Close the native handle before dropping its source.
        unsafe { spades_hmm_close(self.ptr.as_ptr()) };
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Alphabet {
    Dna,
    Amino,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ScoreSystem {
    #[default]
    Default,
    Pam30,
    Pam70,
    Pam120,
    Pam240,
    Blosum45,
    Blosum50,
    Blosum62,
    Blosum80,
    Blosum90,
}

impl ScoreSystem {
    fn score_name(self, alphabet: Alphabet) -> &'static CStr {
        match self {
            Self::Default if alphabet == Alphabet::Dna => c"DNA1",
            Self::Default | Self::Blosum62 => c"BLOSUM62",
            Self::Pam30 => c"PAM30",
            Self::Pam70 => c"PAM70",
            Self::Pam120 => c"PAM120",
            Self::Pam240 => c"PAM240",
            Self::Blosum45 => c"BLOSUM45",
            Self::Blosum50 => c"BLOSUM50",
            Self::Blosum80 => c"BLOSUM80",
            Self::Blosum90 => c"BLOSUM90",
        }
    }
}

pub struct HmmSequenceBuilder {
    ptr: NonNull<c_void>,
}

impl HmmSequenceBuilder {
    pub fn new(alphabet: Alphabet, score: ScoreSystem, popen: f64, pext: f64) -> io::Result<Self> {
        initialize();
        Self::new_for_pathracer(alphabet, score, popen, pext)
    }

    pub(crate) fn new_for_pathracer(
        alphabet: Alphabet,
        score: ScoreSystem,
        popen: f64,
        pext: f64,
    ) -> io::Result<Self> {
        let mut builder = ptr::null_mut();
        // SAFETY: The score name is NUL-terminated and the out-parameter is writable.
        let status = unsafe {
            spades_hmm_builder_new(
                c_int::from(alphabet == Alphabet::Amino),
                score.score_name(alphabet).as_ptr(),
                popen,
                pext,
                &mut builder,
            )
        };
        Ok(Self {
            ptr: handle(status, builder, "creating model builder")?,
        })
    }

    pub fn from_string(
        &self,
        name: &CStr,
        sequence: &CStr,
        desc: Option<&CStr>,
    ) -> io::Result<Hmm> {
        let mut model = ptr::null_mut();
        let desc = desc.map_or(ptr::null(), CStr::as_ptr);
        // SAFETY: The builder remains live, and strings are NUL-terminated.
        let status = unsafe {
            spades_hmm_build_string(
                self.ptr.as_ptr(),
                name.as_ptr(),
                sequence.as_ptr(),
                desc,
                &mut model,
            )
        };
        Ok(Hmm {
            ptr: handle(status, model, "building a sequence model")?,
        })
    }

    pub fn from_sequence(&self, sequence: &mut DigitalSequence<'_>) -> io::Result<Hmm> {
        assert_eq!(
            self.ptr, sequence.builder,
            "sequence alphabet must match the builder"
        );
        let mut model = ptr::null_mut();
        // SAFETY: The builder and compatible digital sequence remain live.
        let status = unsafe {
            spades_hmm_build_sequence(self.ptr.as_ptr(), sequence.ptr.as_ptr(), &mut model)
        };
        Ok(Hmm {
            ptr: handle(status, model, "building a digital sequence model")?,
        })
    }
}

impl Drop for HmmSequenceBuilder {
    fn drop(&mut self) {
        // SAFETY: There is one owner of the handle and no outstanding digital sequence.
        unsafe { spades_hmm_builder_drop(self.ptr.as_ptr()) };
    }
}

pub struct FastaFile {
    ptr: NonNull<c_void>,
    _source: InputPath,
}

impl FastaFile {
    pub fn open(path: &Path) -> io::Result<Self> {
        let source = InputPath::new(path)?;
        let mut file = ptr::null_mut();
        // SAFETY: The path is NUL-terminated and the out-parameter is writable.
        let status = unsafe { spades_hmm_fasta_open(source.path.as_ptr(), &mut file) };
        let ptr = handle(
            status,
            file,
            &format!("opening query FASTA {}", path.display()),
        )?;
        Ok(Self {
            ptr,
            _source: source,
        })
    }

    pub fn read<'b>(
        &mut self,
        builder: &'b HmmSequenceBuilder,
    ) -> io::Result<Option<DigitalSequence<'b>>> {
        let mut sequence = ptr::null_mut();
        // SAFETY: The live builder supplies the alphabet for the sequence.
        let status = unsafe {
            spades_hmm_fasta_read(self.ptr.as_ptr(), builder.ptr.as_ptr(), &mut sequence)
        };
        if is_eof(status) {
            return Ok(None);
        }
        let ptr = handle(status, sequence, "reading query FASTA")?;
        Ok(Some(DigitalSequence {
            ptr,
            builder: builder.ptr,
            alphabet: PhantomData,
        }))
    }
}

impl Drop for FastaFile {
    fn drop(&mut self) {
        // SAFETY: Close the native handle before dropping its source.
        unsafe { spades_hmm_fasta_close(self.ptr.as_ptr()) };
    }
}

pub struct DigitalSequence<'a> {
    ptr: NonNull<c_void>,
    builder: NonNull<c_void>,
    alphabet: PhantomData<&'a HmmSequenceBuilder>,
}

impl DigitalSequence<'_> {
    pub fn name(&self) -> &CStr {
        // SAFETY: The name is a NUL-terminated string owned by the live sequence.
        unsafe { CStr::from_ptr(spades_hmm_sequence_name(self.ptr.as_ptr())) }
    }

    pub fn set_name(&mut self, name: &CStr) -> io::Result<()> {
        // SAFETY: The sequence is exclusively borrowed and Easel copies the name.
        let status = unsafe { spades_hmm_sequence_set_name(self.ptr.as_ptr(), name.as_ptr()) };
        check_status(status, "setting query sequence name")
    }

    pub fn length(&self) -> usize {
        // SAFETY: The sequence is owned by self.
        unsafe { spades_hmm_sequence_length(self.ptr.as_ptr()) as usize }
    }
}

impl Drop for DigitalSequence<'_> {
    fn drop(&mut self) {
        // SAFETY: This value is the sole owner of the native sequence.
        unsafe { spades_hmm_sequence_drop(self.ptr.as_ptr()) };
    }
}
