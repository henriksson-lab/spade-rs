use std::{
    ffi::{c_int, c_void},
    io,
    path::Path,
    ptr::{self, NonNull},
};

#[cfg(windows)]
use std::os::windows::ffi::OsStrExt;
#[cfg(unix)]
use std::{ffi::CString, os::unix::ffi::OsStrExt};

#[cfg(windows)]
type PathChar = u16;
#[cfg(not(windows))]
type PathChar = std::ffi::c_char;

unsafe extern "C" {
    fn spades_bwa_polishing_build(reference: *const PathChar, index: *mut *mut c_void) -> c_int;
    fn spades_bwa_polishing_map(
        index: *const c_void,
        first: *const PathChar,
        second: *const PathChar,
        interlaced: c_int,
        threads: c_int,
        output: *const PathChar,
    ) -> c_int;
    fn bwa_idx_destroy(index: *mut c_void);
}

/// A reference index for the pinned BWA-MEM polishing workflow.
pub struct ReferenceIndex(NonNull<c_void>);

// SAFETY: BWA allocates and frees the index and its contents on demand. The
// loaded index contains owned data and mapping does not use thread-local state
// associated with the thread that built the index.
unsafe impl Send for ReferenceIndex {}
// SAFETY: Mapping only reads the index. Each invocation has its own files,
// BWA options, batch pipeline, and worker state.
unsafe impl Sync for ReferenceIndex {}

impl ReferenceIndex {
    /// Build a forward and reverse-complement index from a plain or gzipped FASTA.
    pub fn build(reference: &Path) -> io::Result<Self> {
        let path = native_path(reference)?;
        let mut index = ptr::null_mut();
        // SAFETY: The path is NUL-terminated and the output pointer is writable.
        let status = unsafe { spades_bwa_polishing_build(path.as_ptr(), &mut index) };
        check_status(status, "indexing", reference)?;
        NonNull::new(index)
            .map(Self)
            .ok_or_else(|| io::Error::other("BWA returned no polishing index"))
    }

    /// Write BWA-MEM SAM from one single-end or interlaced file, or two mate files.
    pub fn map_files(
        &self,
        reads: &[&Path],
        interlaced: bool,
        threads: usize,
        output: &Path,
    ) -> io::Result<()> {
        let (first, second) = match *reads {
            [first] => (first, None),
            [first, second] if !interlaced => (first, Some(second)),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid BWA read set",
                ));
            }
        };
        if reads.contains(&output) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the BWA output path is also a read input",
            ));
        }
        let threads = c_int::try_from(threads)
            .ok()
            .filter(|&count| count > 0)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "invalid BWA thread count")
            })?;
        let first = native_path(first)?;
        let second = second.map(native_path).transpose()?;
        let parent = output.parent().filter(|path| !path.as_os_str().is_empty());
        let temporary = tempfile::NamedTempFile::new_in(parent.unwrap_or_else(|| Path::new(".")))?
            .into_temp_path();
        let temporary_path = native_path(&temporary)?;

        // SAFETY: The index is live and shared read-only. All paths are
        // NUL-terminated. Native batch workers join before this call returns.
        let status = unsafe {
            spades_bwa_polishing_map(
                self.0.as_ptr(),
                first.as_ptr(),
                second.as_ref().map_or(ptr::null(), |name| name.as_ptr()),
                interlaced.into(),
                threads,
                temporary_path.as_ptr(),
            )
        };
        check_status(status, "mapping reads to", output)?;
        temporary.persist(output).map_err(|error| error.error)
    }
}

impl Drop for ReferenceIndex {
    fn drop(&mut self) {
        // SAFETY: This handle is owned and was returned by BWA's index constructor.
        unsafe { bwa_idx_destroy(self.0.as_ptr()) };
    }
}

fn check_status(status: c_int, operation: &str, path: &Path) -> io::Result<()> {
    let source = match status {
        0 => return Ok(()),
        -1 => io::Error::new(io::ErrorKind::InvalidData, "invalid sequence input"),
        -2 => io::Error::new(io::ErrorKind::OutOfMemory, "BWA allocation failed"),
        -3 => io::Error::new(io::ErrorKind::InvalidInput, "invalid BWA options"),
        errno => io::Error::from_raw_os_error(errno),
    };
    Err(io::Error::new(
        source.kind(),
        format!("BWA failed {operation} {}: {source}", path.display()),
    ))
}

#[cfg(unix)]
fn native_path(path: &Path) -> io::Result<CString> {
    CString::new(path.as_os_str().as_bytes())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "NUL in BWA path"))
}

#[cfg(windows)]
fn native_path(path: &Path) -> io::Result<Vec<PathChar>> {
    let mut name: Vec<_> = path.as_os_str().encode_wide().collect();
    if name.contains(&0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "NUL in BWA path",
        ));
    }
    name.push(0);
    Ok(name)
}
