use std::{
    ffi::{CString, c_char, c_int, c_void},
    io,
    ptr::NonNull,
};

#[repr(C)]
#[derive(Default)]
struct AlignmentResult {
    query_begin: i32,
    query_end: i32,
    ref_begin: i32,
    ref_end: i32,
    score: u16,
    cigar_length: usize,
}

unsafe extern "C" {
    fn spades_ssw_reference(
        reference: *const c_char,
        reference_length: c_int,
        match_score: u8,
        mismatch_penalty: u8,
        gap_opening: u8,
        gap_extension: u8,
    ) -> *mut c_void;
    fn spades_ssw_align(
        aligner: *const c_void,
        query: *const c_char,
        result: *mut AlignmentResult,
        cigar: *mut u32,
        cigar_capacity: usize,
    ) -> bool;
    fn spades_ssw_free_reference(aligner: *mut c_void);
}

#[derive(Default)]
pub struct Alignment {
    result: AlignmentResult,
    cigar: Vec<u32>,
}

impl Alignment {
    pub fn score(&self) -> u16 {
        self.result.score
    }

    pub fn positions(&self) -> Option<(usize, usize, usize, usize)> {
        Some((
            usize::try_from(self.result.query_begin).ok()?,
            usize::try_from(self.result.query_end).ok()?,
            usize::try_from(self.result.ref_begin).ok()?,
            usize::try_from(self.result.ref_end).ok()?,
        ))
    }

    pub fn cigar(&self) -> &[u32] {
        &self.cigar
    }
}

pub struct Aligner {
    handle: NonNull<c_void>,
    reference_length: usize,
}

impl Aligner {
    pub fn new(
        reference: &[u8],
        match_score: u8,
        mismatch_penalty: u8,
        gap_opening: u8,
        gap_extension: u8,
    ) -> io::Result<Self> {
        if reference.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "empty SSW reference",
            ));
        }
        let length = c_int::try_from(reference.len()).map_err(io::Error::other)?;
        // SAFETY: The reference is readable for length bytes. The aligner owns
        // a translated copy of it after construction.
        let handle = unsafe {
            spades_ssw_reference(
                reference.as_ptr().cast(),
                length,
                match_score,
                mismatch_penalty,
                gap_opening,
                gap_extension,
            )
        };
        Ok(Self {
            handle: NonNull::new(handle)
                .ok_or_else(|| io::Error::other("could not initialize SSW"))?,
            reference_length: reference.len(),
        })
    }

    pub fn align(&self, query: &[u8], alignment: &mut Alignment) -> io::Result<()> {
        alignment.result = AlignmentResult::default();
        alignment.cigar.clear();
        if query.is_empty() {
            return Ok(());
        }
        c_int::try_from(query.len()).map_err(io::Error::other)?;
        let query = CString::new(query).map_err(io::Error::other)?;
        let capacity = query.as_bytes().len() + self.reference_length + 2;
        alignment.cigar.resize(capacity, 0);
        // SAFETY: The aligner owns its reference. Query is NUL-terminated
        // and both outputs are live writable values of the specified sizes.
        let success = unsafe {
            spades_ssw_align(
                self.handle.as_ptr(),
                query.as_ptr(),
                &mut alignment.result,
                alignment.cigar.as_mut_ptr(),
                alignment.cigar.len(),
            )
        };
        alignment.cigar.truncate(alignment.result.cigar_length);
        if !success {
            return Err(io::Error::other("SSW alignment failed"));
        }
        Ok(())
    }
}

impl Drop for Aligner {
    fn drop(&mut self) {
        // SAFETY: The handle came from spades_ssw_reference and is owned by self.
        unsafe { spades_ssw_free_reference(self.handle.as_ptr()) };
    }
}
