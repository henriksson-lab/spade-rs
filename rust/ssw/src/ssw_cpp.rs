// Port of the wrapper in spades/ext/src/ssw/ssw_cpp.cpp.
// Copyright (c) 2012-1015 Boston College. See LICENSE for details.

use std::io;

use super::ssw::{
    D, I, M, SAlign, Scoring, cigar_int_to_len, cigar_int_to_op, ssw_align, ssw_init, to_cigar_int,
};

const SOFT_CLIP: u32 = 4;
const MATCH: u32 = 7;
const MISMATCH: u32 = 8;

#[derive(Default)]
pub struct Alignment {
    query_begin: i32,
    query_end: i32,
    ref_begin: i32,
    ref_end: i32,
    score: u16,
    cigar: Vec<u32>,
}

impl Alignment {
    pub fn score(&self) -> u16 {
        self.score
    }

    pub fn positions(&self) -> Option<(usize, usize, usize, usize)> {
        Some((
            usize::try_from(self.query_begin).ok()?,
            usize::try_from(self.query_end).ok()?,
            usize::try_from(self.ref_begin).ok()?,
            usize::try_from(self.ref_end).ok()?,
        ))
    }

    pub fn cigar(&self) -> &[u32] {
        &self.cigar
    }
}

pub struct Aligner {
    reference: Vec<u8>,
    scoring: Scoring,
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
        i32::try_from(reference.len()).map_err(io::Error::other)?;
        Ok(Self {
            reference: translate_base(reference),
            scoring: Scoring {
                matrix: build_sw_score_matrix(match_score, mismatch_penalty),
                gap_o: gap_opening,
                gap_e: gap_extension,
            },
        })
    }

    pub fn align(&self, query: &[u8], alignment: &mut Alignment) -> io::Result<()> {
        *alignment = Alignment::default();
        if query.is_empty() {
            return Ok(());
        }
        i32::try_from(query.len()).map_err(io::Error::other)?;
        if query.contains(&0) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "null byte in SSW query",
            ));
        }

        let query = translate_base(query);
        let profile = ssw_init(&query, &self.scoring);
        let result = ssw_align(&profile, &self.reference)?;
        *alignment = convert_alignment(result);
        calculate_number_mismatch(alignment, &self.reference, &query)?;
        Ok(())
    }
}

fn build_sw_score_matrix(match_score: u8, mismatch_penalty: u8) -> [i8; 25] {
    let mut matrix = [0; 25];
    for i in 0..4 {
        for j in 0..4 {
            matrix[i * 5 + j] = if i == j {
                match_score as i8
            } else {
                (-(mismatch_penalty as i16)) as i8
            };
        }
    }
    matrix
}

fn translate_base(bases: &[u8]) -> Vec<u8> {
    bases
        .iter()
        .map(|&base| match base {
            b'A' | b'a' | b'U' | b'u' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => 4,
        })
        .collect()
}

fn convert_alignment(s_al: SAlign) -> Alignment {
    Alignment {
        score: s_al.score,
        query_begin: s_al.query_begin,
        query_end: s_al.query_end,
        ref_begin: s_al.ref_begin,
        ref_end: s_al.ref_end,
        cigar: s_al.cigar,
    }
}

fn clean_previous_m_operator(cigar: &mut Vec<u32>, pending: &mut Option<(u32, usize)>) {
    if let Some((op, length)) = pending.take() {
        cigar.push(to_cigar_int(length, op));
    }
}

fn calculate_number_mismatch(
    alignment: &mut Alignment,
    reference: &[u8],
    query: &[u8],
) -> io::Result<()> {
    let mut new_cigar = Vec::with_capacity(alignment.cigar.len());
    let mut r = alignment.ref_begin.max(0) as usize;
    let mut q = alignment.query_begin.max(0) as usize;
    if q > 0 {
        new_cigar.push(to_cigar_int(q, SOFT_CLIP));
    }

    let mut pending = None;
    for &entry in &alignment.cigar {
        let length = cigar_int_to_len(entry);
        let op = cigar_int_to_op(entry);
        match op {
            M => {
                let (Some(ref_bases), Some(query_bases)) =
                    (reference.get(r..r + length), query.get(q..q + length))
                else {
                    return Err(io::Error::other("SSW CIGAR extends past the sequence"));
                };
                for (rb, qb) in ref_bases.iter().zip(query_bases) {
                    let op = if rb == qb { MATCH } else { MISMATCH };
                    if let Some((last, count)) = &mut pending {
                        if *last == op {
                            *count += 1;
                            continue;
                        }
                    }
                    clean_previous_m_operator(&mut new_cigar, &mut pending);
                    pending = Some((op, 1));
                }
                r += length;
                q += length;
            }
            I | D => {
                if op == I {
                    q += length;
                } else {
                    r += length;
                }
                clean_previous_m_operator(&mut new_cigar, &mut pending);
                new_cigar.push(entry);
            }
            _ => return Err(io::Error::other("invalid SSW CIGAR operation")),
        }
    }
    clean_previous_m_operator(&mut new_cigar, &mut pending);
    let end = query.len() - alignment.query_end as usize - 1;
    if end > 0 {
        new_cigar.push(to_cigar_int(end, SOFT_CLIP));
    }
    alignment.cigar = new_cigar;
    Ok(())
}
