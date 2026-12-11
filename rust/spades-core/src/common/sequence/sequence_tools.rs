// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::ffi::{CStr, c_char, c_int, c_uchar, c_uint};
use std::{ptr, slice};

use super::levenshtein;
use super::nucl::nucl_complement;
use super::sequence::{Sequence, SequenceBuilder};

// Match the vendored SPAdes header, not a system Edlib installation. Its
// SHW_EXTENDED mode adds an enum variant and an end_scores pointer in the result.
const EDLIB_STATUS_OK: c_int = 0;
const EDLIB_MODE_NW: c_uint = 0;
const EDLIB_MODE_SHW: c_uint = 1;
const EDLIB_MODE_SHW_EXTENDED: c_uint = 2;
const EDLIB_TASK_DISTANCE: c_uint = 0;
const EDLIB_TASK_PATH: c_uint = 2;
const EDLIB_CIGAR_EXTENDED: c_uint = 1;

#[repr(C)]
struct EdlibEqualityPair {
    first: c_char,
    second: c_char,
}

#[repr(C)]
struct EdlibAlignConfig {
    k: c_int,
    mode: c_uint,
    task: c_uint,
    additional_equalities: *mut EdlibEqualityPair,
    additional_equalities_length: c_int,
}

#[repr(C)]
#[derive(Clone, Copy)]
struct EdlibAlignResult {
    status: c_int,
    edit_distance: c_int,
    end_scores: *mut c_int,
    end_locations: *mut c_int,
    start_locations: *mut c_int,
    num_locations: c_int,
    alignment: *mut c_uchar,
    alignment_length: c_int,
    alphabet_length: c_int,
}

unsafe extern "C" {
    #[link_name = "edlibNewAlignConfig"]
    fn edlib_new_align_config(
        k: c_int,
        mode: c_uint,
        task: c_uint,
        additional_equalities: *mut EdlibEqualityPair,
        additional_equalities_length: c_int,
    ) -> EdlibAlignConfig;

    #[link_name = "edlibAlign"]
    fn edlib_align(
        query: *const c_char,
        query_length: c_int,
        target: *const c_char,
        target_length: c_int,
        config: EdlibAlignConfig,
    ) -> EdlibAlignResult;

    #[link_name = "edlibFreeAlignResult"]
    fn edlib_free_align_result(result: EdlibAlignResult);

    #[link_name = "edlibAlignmentToCigar"]
    fn edlib_alignment_to_cigar(
        alignment: *const c_uchar,
        alignment_len: c_int,
        format: c_uint,
    ) -> *mut c_char;
}

struct OwnedEdlibResult(EdlibAlignResult);

impl OwnedEdlibResult {
    fn align(query: &[u8], target: &[u8], max_score: i32, mode: c_uint) -> Option<Self> {
        Self::align_with_task(query, target, max_score, mode, EDLIB_TASK_DISTANCE)
    }

    fn align_with_task(
        query: &[u8],
        target: &[u8],
        max_score: i32,
        mode: c_uint,
        task: c_uint,
    ) -> Option<Self> {
        if query.is_empty() || target.is_empty() {
            return None;
        }
        let query_length = c_int::try_from(query.len()).ok()?;
        let target_length = c_int::try_from(target.len()).ok()?;

        // SAFETY: Both pointers reference buffers of the lengths passed to Edlib.
        // Edlib consumes them synchronously and the null pointer represents zero
        // additional equality pairs. The build links the matching vendored ABI.
        let result = unsafe {
            let config = edlib_new_align_config(max_score, mode, task, ptr::null_mut(), 0);
            edlib_align(
                query.as_ptr().cast(),
                query_length,
                target.as_ptr().cast(),
                target_length,
                config,
            )
        };
        Some(Self(result))
    }

    fn score(&self) -> Option<i32> {
        (self.0.status == EDLIB_STATUS_OK && self.0.edit_distance >= 0)
            .then_some(self.0.edit_distance)
    }

    fn end_locations(&self) -> &[i32] {
        let len = self.0.num_locations;
        if len <= 0 {
            return &[];
        }
        assert!(!self.0.end_locations.is_null());
        // SAFETY: On a successful result with locations, Edlib owns an array of
        // num_locations ints. The borrow cannot outlive this result's cleanup.
        unsafe { slice::from_raw_parts(self.0.end_locations, len as usize) }
    }

    /// Only call this for a successful SHW_EXTENDED result.
    fn end_scores(&self) -> &[i32] {
        let len = self.0.num_locations;
        if len <= 0 {
            return &[];
        }
        assert!(!self.0.end_scores.is_null());
        // SAFETY: SHW_EXTENDED populates one score per location for successful
        // results. The borrow cannot outlive this result's cleanup.
        unsafe { slice::from_raw_parts(self.0.end_scores, len as usize) }
    }
}

impl Drop for OwnedEdlibResult {
    fn drop(&mut self) {
        // SAFETY: The result comes from edlib_align and this wrapper is its
        // only owner. Edlib frees each allocation with the matching allocator.
        unsafe { edlib_free_align_result(self.0) }
    }
}

/// Computes the extended CIGAR of an Edlib global alignment within `max_score`.
pub fn global_alignment_cigar(query: &[u8], target: &[u8], max_score: i32) -> Option<String> {
    let result = OwnedEdlibResult::align_with_task(
        query,
        target,
        max_score,
        EDLIB_MODE_NW,
        EDLIB_TASK_PATH,
    )?;
    result.score()?;
    // SAFETY: A successful path result owns this alignment until it is dropped.
    // Edlib returns a separate nul-terminated CIGAR allocated with malloc.
    unsafe {
        let cigar = edlib_alignment_to_cigar(
            result.0.alignment,
            result.0.alignment_length,
            EDLIB_CIGAR_EXTENDED,
        );
        if cigar.is_null() {
            return None;
        }
        let value = CStr::from_ptr(cigar).to_str().ok().map(str::to_owned);
        libc::free(cigar.cast());
        value
    }
}

pub fn reverse(s: &[u8]) -> Vec<u8> {
    s.iter().rev().copied().collect()
}

pub fn complement(s: &[u8]) -> Vec<u8> {
    s.iter().copied().map(nucl_complement).collect()
}

pub fn reverse_complement(s: &[u8]) -> Vec<u8> {
    let mut res = vec![0; s.len()];
    for (&c, out) in s.iter().zip(res.iter_mut().rev()) {
        *out = nucl_complement(c);
    }
    res
}

/// Returns `i32::MAX` when the two strings exceed the distance limit.
/// A limit of `-1` selects the upstream length-based default.
pub fn string_distance(a: &[u8], b: &[u8], mut max_score: i32) -> i32 {
    let (Ok(a_len), Ok(b_len)) = (i32::try_from(a.len()), i32::try_from(b.len())) else {
        return i32::MAX;
    };
    let d = (a_len / 3).min(b_len / 3).max(10);
    if a_len == 0 || b_len == 0 {
        return if d > 10 { i32::MAX } else { a_len.max(b_len) };
    }
    if max_score == -1 {
        max_score = 2 * d;
    }

    OwnedEdlibResult::align(a, b, max_score, EDLIB_MODE_NW)
        .and_then(|result| result.score())
        .unwrap_or(i32::MAX)
}

pub fn shw_distance_extended(
    target: &[u8],
    query: &[u8],
    max_score: i32,
    positions: &mut Vec<i32>,
    scores: &mut Vec<i32>,
) {
    let (Ok(target_len), Ok(query_len)) = (i32::try_from(target.len()), i32::try_from(query.len()))
    else {
        return;
    };

    if query_len == 0 {
        for i in 0..max_score.min(target_len) {
            positions.push(i);
            scores.push(i + 1);
        }
        return;
    }
    if target_len == 0 {
        if query_len <= max_score {
            positions.push(0);
            scores.push(query_len);
        }
        return;
    }
    debug_assert!(target_len > 0);

    if let Some(result) = OwnedEdlibResult::align(query, target, max_score, EDLIB_MODE_SHW_EXTENDED)
    {
        if result.score().is_some() {
            let end_locations = result.end_locations();
            let end_scores = result.end_scores();
            positions.reserve(end_locations.len().saturating_sub(positions.len()));
            scores.reserve(end_locations.len().saturating_sub(scores.len()));
            for (&end, &score) in end_locations.iter().zip(end_scores) {
                if end >= 0 {
                    positions.push(end);
                    scores.push(score);
                }
            }
        }
    }
}

pub fn shw_distance(a: &[u8], b: &[u8], max_score: i32, end_pos: &mut i32) -> i32 {
    debug_assert!(!a.is_empty());
    debug_assert!(!b.is_empty());
    let mut score = i32::MAX;
    if let Some(result) = OwnedEdlibResult::align(a, b, max_score, EDLIB_MODE_SHW) {
        if let Some(edit_distance) = result.score() {
            if let Some(&first_end) = result.end_locations().first() {
                score = edit_distance;
                *end_pos = first_end;
            }
        }
    }
    score
}

pub fn merge_overlapping_sequences(
    ss: &[Sequence],
    overlaps: &[u32],
    safe_merging: bool,
) -> Sequence {
    if ss.is_empty() {
        return Sequence::default();
    }
    debug_assert!(overlaps.len() + 1 == ss.len());

    let mut sb = SequenceBuilder::default();
    sb.append(&ss[0]);
    if ss.len() == 1 {
        return sb.build_sequence();
    }

    let mut prev_end = ss[0].subseq_from(ss[0].size() - overlaps[0] as usize);
    for i in 1..ss.len() - 1 {
        if safe_merging {
            debug_assert!(prev_end == ss[i].subseq(0, overlaps[i - 1] as usize));
            prev_end = ss[i].subseq_from(ss[i].size() - overlaps[i] as usize);
        }
        sb.append(&ss[i].subseq_from(overlaps[i - 1] as usize));
    }
    let last = &ss[ss.len() - 1];
    let last_overlap = overlaps[overlaps.len() - 1] as usize;
    if safe_merging {
        debug_assert!(prev_end == last.subseq(0, last_overlap));
    }
    sb.append(&last.subseq_from(last_overlap));
    sb.build_sequence()
}

pub fn edit_distance(s1: &Sequence, s2: &Sequence) -> usize {
    levenshtein::edit_distance(s1.str().as_bytes(), s2.str().as_bytes())
}

pub fn relax(val: &mut i32, new_val: i32) -> bool {
    if new_val > *val {
        *val = new_val;
        return true;
    }
    false
}

pub fn local_similarity(s1: &Sequence, s2: &Sequence) -> (usize, usize) {
    let m = s1.size();
    let n = s2.size();
    let mut a = vec![vec![0; n + 1]; m + 1];
    for i in 1..=m {
        for j in 1..=n {
            let above = a[i - 1][j] - 1;
            relax(&mut a[i][j], above);
            let left = a[i][j - 1] - 1;
            relax(&mut a[i][j], left);
            if s1.get(i - 1) == s2.get(j - 1) {
                let diagonal = a[i - 1][j - 1] + 1;
                relax(&mut a[i][j], diagonal);
            } else {
                let diagonal = a[i - 1][j - 1] - 1;
                relax(&mut a[i][j], diagonal);
            }
        }
    }

    let mut answer = 0;
    let mut i_m = 0;
    let mut j_m = 0;
    for (i, row) in a.iter().enumerate() {
        for (j, &cell) in row.iter().enumerate() {
            if relax(&mut answer, cell) {
                i_m = i;
                j_m = j;
            }
        }
    }

    let mut i = i_m;
    let mut j = j_m;
    while a[i][j] > 0 {
        if a[i][j] == a[i][j - 1] - 1 {
            j -= 1;
        } else if a[i][j] == a[i - 1][j] - 1 {
            i -= 1;
        } else if a[i][j] == a[i - 1][j - 1] + 1 {
            debug_assert!(s1.get(i - 1) == s2.get(j - 1));
            i -= 1;
            j -= 1;
        } else {
            debug_assert!(a[i - 1][j - 1] - 1 == a[i][j] && s1.get(i - 1) != s2.get(j - 1));
            i -= 1;
            j -= 1;
        }
    }

    (answer as usize, (i_m - i).min(j_m - j))
}

pub struct UniformPositionAligner {
    upper_length: usize,
    lower_length: usize,
}

impl UniformPositionAligner {
    pub fn new(upper_length: usize, lower_length: usize) -> Self {
        Self {
            upper_length,
            lower_length,
        }
    }

    pub fn get_position(&self, upper_position: usize) -> usize {
        let twice_position_plus_one = upper_position.wrapping_mul(2).wrapping_add(1);
        if twice_position_plus_one >= self.upper_length {
            twice_position_plus_one.wrapping_mul(self.lower_length)
                / self.upper_length.wrapping_mul(2)
        } else {
            self.lower_length.wrapping_sub(1).wrapping_sub(
                self.get_position(
                    self.upper_length
                        .wrapping_sub(1)
                        .wrapping_sub(upper_position),
                ),
            )
        }
    }
}

pub struct EnsureEndsPositionAligner {
    upper_length: usize,
    lower_length: usize,
}

impl EnsureEndsPositionAligner {
    pub fn new(upper_length: usize, lower_length: usize) -> Self {
        Self {
            upper_length,
            lower_length,
        }
    }

    pub fn get_position(&self, upper_position: usize) -> usize {
        debug_assert!(upper_position > 0);
        if self.lower_length == 1 {
            return 1;
        }
        upper_position
            .wrapping_mul(2)
            .wrapping_mul(self.lower_length)
            .wrapping_add(self.upper_length)
            / self.upper_length.wrapping_mul(2)
    }
}
