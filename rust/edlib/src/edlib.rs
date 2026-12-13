// Port of spades/ext/src/edlib/edlib.cpp at SPAdes 76a8a75d7.
// Copyright (c) 2014 Martin Šošić. See LICENSE for details.

use std::{error::Error, fmt};

mod global;
mod semi_global;

use global::{NwTrace, myers_calc_edit_distance_nw, obtain_alignment};
use semi_global::{
    myers_calc_edit_distance_semi_global, myers_calc_edit_distance_semi_global_extended,
};

type Word = u64;
const WORD_SIZE: i32 = Word::BITS as i32;
const HIGH_BIT_MASK: Word = 1 << (WORD_SIZE - 1);
// Leave room for sums of sequence lengths and word-size offsets in the band.
const MAX_SEQUENCE_LENGTH: usize = ((i32::MAX - 4 * WORD_SIZE) / 2) as usize;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AlignMode {
    /// Global alignment.
    Nw,
    /// Align the query to a prefix of the target and report the best endpoints.
    Shw,
    /// Report every prefix endpoint within the edit limit and its score.
    ShwExtended,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AlignTask {
    Distance,
    /// Recover the global alignment path as well as its distance.
    Path,
}

#[derive(Clone, Copy, Debug)]
pub struct AlignConfig {
    /// Maximum edit distance. A negative value grows the limit until a match is found.
    pub k: i32,
    pub mode: AlignMode,
    pub task: AlignTask,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u8)]
pub enum EditOp {
    Match = 0,
    Insert = 1,
    Delete = 2,
    Mismatch = 3,
}

#[derive(Debug, Eq, PartialEq)]
pub struct AlignResult {
    /// Minimum edit distance, or `-1` when no endpoint qualifies.
    /// In extended SHW, the vendored implementation reports the search limit
    /// here when there are qualifying endpoints. See `end_scores` for their distances.
    pub edit_distance: i32,
    /// Inclusive target endpoints. The empty prefix has endpoint `-1`.
    /// Padded results from the vendored SHW algorithm can include lower values.
    pub end_locations: Vec<i32>,
    /// Per-endpoint edit distances in extended SHW.
    pub end_scores: Vec<i32>,
    pub alignment: Vec<EditOp>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AlignError {
    EmptySequence,
    SequenceTooLong,
    UnsupportedTask,
    Traceback,
}

impl fmt::Display for AlignError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::EmptySequence => "Edlib requires nonempty query and target sequences",
            Self::SequenceTooLong => "sequence exceeds Edlib's signed index range",
            Self::UnsupportedTask => "Edlib traceback is available for global alignment",
            Self::Traceback => "Edlib could not reconstruct the alignment path",
        })
    }
}

impl Error for AlignError {}

#[derive(Clone, Copy, Default)]
struct Block {
    p: Word,
    m: Word,
    score: i32,
}

struct EqualityDefinition;

impl EqualityDefinition {
    fn are_equal(&self, a: u8, b: u8) -> bool {
        a == b
    }
}

/// Aligns nonempty query and target sequences using the Edlib modes called by SPAdes.
/// Byte equality is exact. Path recovery is available for global alignment.
pub fn edlib_align(
    query_original: &[u8],
    target_original: &[u8],
    config: AlignConfig,
) -> Result<AlignResult, AlignError> {
    if query_original.is_empty() || target_original.is_empty() {
        return Err(AlignError::EmptySequence);
    }
    if query_original.len().max(target_original.len()) > MAX_SEQUENCE_LENGTH {
        return Err(AlignError::SequenceTooLong);
    }
    if config.task == AlignTask::Path && config.mode != AlignMode::Nw {
        return Err(AlignError::UnsupportedTask);
    }

    let (query, target, alphabet_length) = transform_sequences(query_original, target_original);
    let query_length = query.len() as i32;
    let target_length = target.len() as i32;
    let max_num_blocks = ceil_div(query_length, WORD_SIZE);
    if alphabet_length + 1 > (isize::MAX as usize / size_of::<Word>()) / max_num_blocks as usize {
        return Err(AlignError::SequenceTooLong);
    }
    let w = max_num_blocks * WORD_SIZE - query_length;
    let equality_definition = EqualityDefinition;
    let peq = build_peq(alphabet_length, &query, &equality_definition);

    let dynamic_k = config.k < 0;
    let mut k = if dynamic_k { WORD_SIZE } else { config.k };
    let mut result = loop {
        let (edit_distance, end_locations, end_scores) = match config.mode {
            AlignMode::Nw => {
                let (score, _, _) = myers_calc_edit_distance_nw(
                    &peq,
                    w,
                    max_num_blocks,
                    query_length,
                    &target,
                    k,
                    NwTrace::None,
                );
                let ends = if score < 0 {
                    Vec::new()
                } else {
                    vec![target_length - 1]
                };
                (score, ends, Vec::new())
            }
            AlignMode::Shw => {
                let (score, ends) =
                    myers_calc_edit_distance_semi_global(&peq, w, max_num_blocks, &target, k);
                (score, ends, Vec::new())
            }
            AlignMode::ShwExtended => {
                myers_calc_edit_distance_semi_global_extended(&peq, w, max_num_blocks, &target, k)
            }
        };
        if !dynamic_k || edit_distance >= 0 {
            break AlignResult {
                edit_distance,
                end_locations,
                end_scores,
                alignment: Vec::new(),
            };
        }
        k *= 2;
    };

    if result.edit_distance >= 0 && config.task == AlignTask::Path {
        let r_target = create_reverse_copy(&target);
        let r_query = create_reverse_copy(&query);
        result.alignment = obtain_alignment(
            &query,
            &r_query,
            &target,
            &r_target,
            &equality_definition,
            alphabet_length,
            result.edit_distance,
        )
        .ok_or(AlignError::Traceback)?;
    }
    Ok(result)
}

/// Encodes the alignment in extended CIGAR format using `=`, `I`, `D` and `X`.
pub fn edlib_alignment_to_cigar(alignment: &[EditOp]) -> String {
    use std::fmt::Write as _;

    const MOVE_CODE_TO_CHAR: [char; 4] = ['=', 'I', 'D', 'X'];
    let mut cigar = String::new();
    for run in alignment.chunk_by(|a, b| a == b) {
        let _ = write!(cigar, "{}{}", run.len(), MOVE_CODE_TO_CHAR[run[0] as usize]);
    }
    cigar
}

fn build_peq(
    alphabet_length: usize,
    query: &[u8],
    equality_definition: &EqualityDefinition,
) -> Vec<Word> {
    let max_num_blocks = ceil_div(query.len() as i32, WORD_SIZE) as usize;
    let mut peq = Vec::with_capacity((alphabet_length + 1) * max_num_blocks);

    // Query padding and the last symbol are wildcards.
    for symbol in 0..alphabet_length {
        for block in query.chunks(WORD_SIZE as usize) {
            let mut word = Word::MAX.checked_shl(block.len() as u32).unwrap_or(0);
            for (bit, &letter) in block.iter().enumerate() {
                word |= Word::from(equality_definition.are_equal(letter, symbol as u8)) << bit;
            }
            peq.push(word);
        }
    }
    peq.resize((alphabet_length + 1) * max_num_blocks, Word::MAX);
    peq
}

fn create_reverse_copy(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().copied().collect()
}

/// Advances one block of the Myers bit-vector matrix.
#[inline]
fn calculate_block(pv: Word, mv: Word, mut eq: Word, hin: i32) -> (i32, Word, Word) {
    let hin_is_neg = ((hin >> 2) as Word) & 1;
    let xv = eq | mv;
    eq |= hin_is_neg;
    let xh = ((eq & pv).wrapping_add(pv) ^ pv) | eq;
    let mut ph = mv | !(xh | pv);
    let mut mh = pv & xh;
    let hout = (ph >> (WORD_SIZE - 1)) as i32 - (mh >> (WORD_SIZE - 1)) as i32;

    ph <<= 1;
    mh <<= 1;
    mh |= hin_is_neg;
    ph |= (hin.wrapping_add(1) >> 1) as Word;

    (hout, mh | !(xv | ph), ph & xv)
}

#[inline]
fn ceil_div(x: i32, y: i32) -> i32 {
    x / y + i32::from(x % y != 0)
}

/// Reads a block starting at the bottom cell.
fn get_block_cell_values(block: Block) -> [i32; WORD_SIZE as usize] {
    let mut values = [0; WORD_SIZE as usize];
    read_block_reverse(block, &mut values);
    values
}

/// Writes cell values from top to bottom.
fn read_block(block: Block, dest: &mut [i32]) {
    let mut values = dest[..WORD_SIZE as usize].iter_mut().rev();
    let mut score = block.score;
    let mut mask = HIGH_BIT_MASK;
    for out in &mut values {
        *out = score;
        score += i32::from(block.m & mask != 0) - i32::from(block.p & mask != 0);
        mask >>= 1;
    }
}

/// Writes cell values from bottom to top.
fn read_block_reverse(block: Block, dest: &mut [i32]) {
    let mut score = block.score;
    let mut mask = HIGH_BIT_MASK;
    for out in &mut dest[..WORD_SIZE as usize] {
        *out = score;
        score += i32::from(block.m & mask != 0) - i32::from(block.p & mask != 0);
        mask >>= 1;
    }
}

fn all_block_cells_larger(block: Block, k: i32) -> bool {
    let mut score = block.score;
    let mut p = block.p;
    let mut m = block.m;
    for _ in 0..WORD_SIZE {
        if score <= k {
            return false;
        }
        let step = i32::from(m & HIGH_BIT_MASK != 0) - i32::from(p & HIGH_BIT_MASK != 0);
        score = score.wrapping_add(step);
        p <<= 1;
        m <<= 1;
    }
    true
}

/// Assigns byte indices in order of first occurrence across query and target.
fn transform_sequences(query: &[u8], target: &[u8]) -> (Vec<u8>, Vec<u8>, usize) {
    let mut letter_idx = [u16::MAX; 256];
    let mut alphabet_length = 0;
    let mut transform = |seq: &[u8]| {
        seq.iter()
            .map(|&byte| {
                let idx = &mut letter_idx[usize::from(byte)];
                if *idx == u16::MAX {
                    *idx = alphabet_length as u16;
                    alphabet_length += 1;
                }
                *idx as u8
            })
            .collect()
    };
    (transform(query), transform(target), alphabet_length)
}
