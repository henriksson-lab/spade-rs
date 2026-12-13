// Copyright (c) 2012-1015 Boston College.
// See LICENSE for details.

mod banded_sw;
#[allow(unsafe_code)]
mod lanes;

use std::io;

use banded_sw::banded_sw;
use lanes::{Byte, Word};

const N: usize = 5;

pub(super) const M: u32 = 0;
pub(super) const I: u32 = 1;
pub(super) const D: u32 = 2;

pub(super) fn to_cigar_int(len: usize, op: u32) -> u32 {
    ((len as u32) << 4) | op
}

pub(super) fn cigar_int_to_len(entry: u32) -> usize {
    (entry >> 4) as usize
}

pub(super) fn cigar_int_to_op(entry: u32) -> u32 {
    entry & 15
}

#[derive(Clone, Copy)]
pub(super) struct Scoring {
    pub matrix: [i8; N * N],
    pub gap_o: u8,
    pub gap_e: u8,
}

pub(super) struct Profile<'a> {
    query: &'a [u8],
    scoring: &'a Scoring,
}

#[derive(Clone, Copy)]
struct AlignmentEnd {
    score: u16,
    reference: i32,
    read: usize,
}

pub(super) struct SAlign {
    pub score: u16,
    pub ref_begin: i32,
    pub ref_end: i32,
    pub query_begin: i32,
    pub query_end: i32,
    pub cigar: Vec<u32>,
}

fn qp_byte(query: &[u8], matrix: &[i8; N * N], bias: u8) -> Vec<Byte> {
    let seg_len = query.len().div_ceil(16);
    let mut profile = Vec::with_capacity(N * seg_len);
    for nt in 0..N {
        for i in 0..seg_len {
            profile.push(Byte::from_array(std::array::from_fn(|lane| {
                query.get(i + lane * seg_len).map_or(bias, |&q| {
                    (i16::from(matrix[nt * N + q as usize]) + i16::from(bias)) as u8
                })
            })));
        }
    }
    profile
}

fn qp_word(query: &[u8], matrix: &[i8; N * N]) -> Vec<Word> {
    let seg_len = query.len().div_ceil(8);
    let mut profile = Vec::with_capacity(N * seg_len);
    for nt in 0..N {
        for i in 0..seg_len {
            profile.push(Word::from_array(std::array::from_fn(|lane| {
                query
                    .get(i + lane * seg_len)
                    .map_or(0, |&q| matrix[nt * N + q as usize] as i16)
            })));
        }
    }
    profile
}

fn sw_sse2_byte(
    reference: &[u8],
    reverse: bool,
    read_len: usize,
    scoring: &Scoring,
    profile: &[Byte],
    terminate: u8,
    bias: u8,
) -> AlignmentEnd {
    let seg_len = read_len.div_ceil(16);
    let gap_o = Byte::splat(scoring.gap_o);
    let gap_e = Byte::splat(scoring.gap_e);
    let v_bias = Byte::splat(bias);
    let zero = Byte::splat(0);
    let mut h_store = vec![zero; seg_len];
    let mut h_load = vec![zero; seg_len];
    let mut e = vec![zero; seg_len];
    let mut h_max = vec![zero; seg_len];
    let mut end_ref = -1;
    let mut max = 0;
    let mut max_mark = zero;

    for column in 0..reference.len() {
        let i = if reverse {
            reference.len() - 1 - column
        } else {
            column
        };
        let row = reference[i] as usize * seg_len;
        let mut h = h_store[seg_len - 1].shift_lane();
        let mut f = zero;
        let mut max_column = zero;
        std::mem::swap(&mut h_load, &mut h_store);
        let p = &profile[row..row + seg_len];
        for (((p, previous), current), e) in p.iter().zip(&h_load).zip(&mut h_store).zip(&mut e) {
            h = h.add(*p).sub(v_bias).max(*e).max(f);
            max_column = max_column.max(h);
            *current = h;
            let opened = h.sub(gap_o);
            *e = e.sub(gap_e).max(opened);
            f = f.sub(gap_e).max(opened);
            h = *previous;
        }

        // Lazy F intentionally leaves E unchanged to disallow adjacent I/D.
        let mut j = 0;
        f = f.shift_lane();
        while f.any_gt(h_store[j].sub(gap_o)) {
            let h = h_store[j].max(f);
            max_column = max_column.max(h);
            h_store[j] = h;
            f = f.sub(gap_e);
            j += 1;
            if j == seg_len {
                j = 0;
                f = f.shift_lane();
            }
        }

        let max_score = max_mark.max(max_column);
        if max_score.any_gt(max_mark) {
            max_mark = max_score;
            let score = max_score.horizontal_max();
            if score > max {
                max = score;
                if max.saturating_add(bias) == u8::MAX {
                    return AlignmentEnd {
                        score: u8::MAX as u16,
                        reference: end_ref,
                        read: 0,
                    };
                }
                end_ref = i as i32;
                h_max.copy_from_slice(&h_store);
            }
        }
        if terminate != u8::MAX && max_column.horizontal_max() == terminate {
            break;
        }
    }

    let mut end_read = read_len - 1;
    for (i, segment) in h_max.iter().enumerate() {
        for (lane, score) in segment.to_array().into_iter().enumerate() {
            if score == max {
                end_read = end_read.min(i + lane * seg_len);
            }
        }
    }
    AlignmentEnd {
        score: max as u16,
        reference: end_ref,
        read: end_read,
    }
}

fn sw_sse2_word(
    reference: &[u8],
    reverse: bool,
    read_len: usize,
    scoring: &Scoring,
    profile: &[Word],
    terminate: u16,
) -> AlignmentEnd {
    let seg_len = read_len.div_ceil(8);
    let gap_o = Word::splat(scoring.gap_o as i16);
    let gap_e = Word::splat(scoring.gap_e as i16);
    let zero = Word::splat(0);
    let mut h_store = vec![zero; seg_len];
    let mut h_load = vec![zero; seg_len];
    let mut e = vec![zero; seg_len];
    let mut h_max = vec![zero; seg_len];
    let mut end_ref = 0;
    let mut max = 0;
    let mut max_mark = zero;

    for column in 0..reference.len() {
        let i = if reverse {
            reference.len() - 1 - column
        } else {
            column
        };
        let row = reference[i] as usize * seg_len;
        let mut h = h_store[seg_len - 1].shift_lane();
        let mut f = zero;
        let mut max_column = zero;
        std::mem::swap(&mut h_load, &mut h_store);
        let p = &profile[row..row + seg_len];
        for (((p, previous), current), e) in p.iter().zip(&h_load).zip(&mut h_store).zip(&mut e) {
            h = h.add(*p).max(*e).max(f);
            max_column = max_column.max(h);
            *current = h;
            let opened = h.sub(gap_o);
            *e = e.sub(gap_e).max(opened);
            f = f.sub(gap_e).max(opened);
            h = *previous;
        }

        'lazy_f: for _ in 0..8 {
            f = f.shift_lane();
            for current in &mut h_store {
                let h = current.max(f);
                max_column = max_column.max(h);
                *current = h;
                f = f.sub(gap_e);
                if !f.any_gt(h.sub(gap_o)) {
                    break 'lazy_f;
                }
            }
        }

        let max_score = max_mark.max(max_column);
        if max_score.any_gt(max_mark) {
            max_mark = max_score;
            let score = max_score.horizontal_max();
            if score > max {
                max = score;
                end_ref = i as i32;
                h_max.copy_from_slice(&h_store);
            }
        }
        if terminate != u16::MAX && max_column.horizontal_max() as u16 == terminate {
            break;
        }
    }

    let mut end_read = read_len - 1;
    for (i, segment) in h_max.iter().enumerate() {
        for (lane, score) in segment.to_array().into_iter().enumerate() {
            if score == max {
                end_read = end_read.min(i + lane * seg_len);
            }
        }
    }
    AlignmentEnd {
        score: max as u16,
        reference: end_ref,
        read: end_read,
    }
}

fn seq_reverse(query: &[u8], end: usize) -> Vec<u8> {
    query[..=end].iter().rev().copied().collect()
}

pub(super) fn ssw_init<'a>(query: &'a [u8], scoring: &'a Scoring) -> Profile<'a> {
    Profile { query, scoring }
}

pub(super) fn ssw_align(prof: &Profile<'_>, reference: &[u8]) -> io::Result<SAlign> {
    let query = prof.query;
    let scoring = prof.scoring;
    let match_score = scoring.matrix[0];
    if match_score > 0
        && scoring.gap_o > 0
        && scoring.gap_e > 0
        && query.len() <= reference.len()
        && scoring
            .matrix
            .iter()
            .enumerate()
            .all(|(i, &score)| i / N == i % N || score < match_score)
        && query.iter().all(|&base| base < 4)
        && let Some(score) = query.len().checked_mul(match_score as usize)
        && score < i16::MAX as usize
        && let Some(begin) = reference
            .windows(query.len())
            .position(|window| window == query)
    {
        // A full strictly positive match reaches the score bound without
        // saturation. The first occurrence is the striped pass's earliest end.
        return Ok(SAlign {
            score: score as u16,
            ref_begin: begin as i32,
            ref_end: (begin + query.len() - 1) as i32,
            query_begin: 0,
            query_end: (query.len() - 1) as i32,
            cigar: vec![to_cigar_int(query.len(), M)],
        });
    }

    let bias = scoring
        .matrix
        .iter()
        .copied()
        .min()
        .unwrap_or(0)
        .min(0)
        .unsigned_abs();
    let byte = sw_sse2_byte(
        reference,
        false,
        query.len(),
        scoring,
        &qp_byte(query, &scoring.matrix, bias),
        u8::MAX,
        bias,
    );
    let word = byte.score == u8::MAX as u16;
    let best = if word {
        let profile = qp_word(query, &scoring.matrix);
        sw_sse2_word(reference, false, query.len(), scoring, &profile, u16::MAX)
    } else {
        byte
    };
    let reversed = seq_reverse(query, best.read);
    let prefix = &reference[..(best.reference + 1) as usize];
    let reverse_end = if word {
        let profile = qp_word(&reversed, &scoring.matrix);
        sw_sse2_word(prefix, true, reversed.len(), scoring, &profile, best.score)
    } else {
        let profile = qp_byte(&reversed, &scoring.matrix, bias);
        sw_sse2_byte(
            prefix,
            true,
            reversed.len(),
            scoring,
            &profile,
            best.score as u8,
            bias,
        )
    };

    let ref_begin = reverse_end.reference;
    let query_begin = best.read - reverse_end.read;
    let cigar = if best.score == 0 {
        // The native traceback emits one M even when its reference span is empty.
        vec![to_cigar_int(1, M)]
    } else {
        let reference = &reference[ref_begin as usize..=best.reference as usize];
        let query = &query[query_begin..=best.read];
        let width = reference.len().abs_diff(query.len()) + 1;
        banded_sw(reference, query, best.score as i32, scoring, width)?
    };
    Ok(SAlign {
        score: best.score,
        ref_begin,
        ref_end: best.reference,
        query_begin: query_begin as i32,
        query_end: best.read as i32,
        cigar,
    })
}
