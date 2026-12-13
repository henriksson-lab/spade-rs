// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use spades_edlib::{AlignConfig, AlignMode, AlignTask, edlib_align, edlib_alignment_to_cigar};

use super::levenshtein;
use super::nucl::nucl_complement;
use super::sequence::{Sequence, SequenceBuilder};

/// Computes the extended CIGAR of an Edlib global alignment within `max_score`.
pub fn global_alignment_cigar(query: &[u8], target: &[u8], max_score: i32) -> Option<String> {
    let config = AlignConfig {
        k: max_score,
        mode: AlignMode::Nw,
        task: AlignTask::Path,
    };
    let result = edlib_align(query, target, config).ok()?;
    (result.edit_distance >= 0).then(|| edlib_alignment_to_cigar(&result.alignment))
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

    let config = AlignConfig {
        k: max_score,
        mode: AlignMode::Nw,
        task: AlignTask::Distance,
    };
    edlib_align(a, b, config)
        .ok()
        .filter(|result| result.edit_distance >= 0)
        .map_or(i32::MAX, |result| result.edit_distance)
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

    let config = AlignConfig {
        k: max_score,
        mode: AlignMode::ShwExtended,
        task: AlignTask::Distance,
    };
    if let Ok(mut result) = edlib_align(query, target, config) {
        // Edlib emits endpoints in order, including any negative padded ones first.
        let first = result.end_locations.partition_point(|&end| end < 0);
        if positions.capacity() == 0 && scores.capacity() == 0 {
            if first != 0 {
                result.end_locations.drain(..first);
                result.end_scores.drain(..first);
            }
            *positions = result.end_locations;
            *scores = result.end_scores;
        } else {
            positions.extend_from_slice(&result.end_locations[first..]);
            scores.extend_from_slice(&result.end_scores[first..]);
        }
    }
}

pub fn shw_distance(a: &[u8], b: &[u8], max_score: i32, end_pos: &mut i32) -> i32 {
    debug_assert!(!a.is_empty());
    debug_assert!(!b.is_empty());
    let config = AlignConfig {
        k: max_score,
        mode: AlignMode::Shw,
        task: AlignTask::Distance,
    };
    if let Ok(result) = edlib_align(a, b, config) {
        if let Some(&first_end) = result.end_locations.first() {
            *end_pos = first_end;
            return result.edit_distance;
        }
    }
    i32::MAX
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
