// Copyright (c) 2012-1015 Boston College.
// See LICENSE for details.

use std::io;

use super::{D, I, M, N, Scoring, to_cigar_int};

fn set_d(w: usize, i: usize, j: usize) -> usize {
    j - i.saturating_sub(w)
}

fn traceback_error() -> io::Error {
    io::Error::other("SSW alignment score and traceback are inconsistent")
}

#[derive(Clone, Copy, Default)]
struct ScoreCell {
    h: i32,
    e: i32,
}

pub(super) fn banded_sw(
    reference: &[u8],
    query: &[u8],
    score: i32,
    scoring: &Scoring,
    mut band_width: usize,
) -> io::Result<Vec<u32>> {
    let mut previous_row = Vec::new();
    let mut current_row = Vec::new();
    let mut direction = Vec::<[u8; 3]>::new();
    let mut max = 0;
    let gap_o = i32::from(scoring.gap_o);
    let gap_e = i32::from(scoring.gap_e);

    let width_d = loop {
        let width_d = band_width * 2 + 1;
        let width = width_d + 2;
        let dir_len = width_d
            .checked_mul(query.len())
            .ok_or_else(traceback_error)?;
        direction.try_reserve(dir_len.saturating_sub(direction.len()))?;
        direction.resize(dir_len, [0; 3]);
        previous_row.resize(width, ScoreCell::default());
        current_row.resize(width, ScoreCell::default());
        previous_row.fill(ScoreCell::default());

        for (i, &q) in query.iter().enumerate() {
            let beg = i.saturating_sub(band_width);
            let end = (i + band_width).min(reference.len() - 1);
            let edge = (end + 1).min(width - 1);
            previous_row[0] = ScoreCell::default();
            previous_row[edge] = ScoreCell::default();
            if beg > end {
                continue;
            }
            let mut f = 0;
            let mut left = 0;
            let columns = end - beg + 1;
            // The previous row starts one column earlier once the band moves.
            let previous = usize::from(beg != 0);
            let row = i * width_d;
            let direction_line = &mut direction[row..row + columns];
            let neighbors = previous_row[previous..=previous + columns].windows(2);
            let cells = reference[beg..=end]
                .iter()
                .zip(neighbors)
                .zip(&mut current_row[1..=columns])
                .zip(direction_line);
            for (((&r, previous_cells), current), directions) in cells {
                let [diagonal, up] = previous_cells else {
                    unreachable!();
                };
                let (open, extend) = if i == 0 {
                    (-gap_o, -gap_e)
                } else {
                    (up.h - gap_o, up.e - gap_e)
                };
                let e = open.max(extend);
                let e_direction = if open > extend { 3 } else { 2 };

                let open = left - gap_o;
                let extend = f - gap_e;
                f = open.max(extend);
                let f_direction = if open > extend { 5 } else { 4 };

                let e1 = e.max(0);
                let f1 = f.max(0);
                let gap = e1.max(f1);
                let matched = diagonal.h + i32::from(scoring.matrix[r as usize * N + q as usize]);
                left = gap.max(matched);
                *current = ScoreCell { h: left, e };
                max = max.max(left);
                let h_direction = if gap <= matched {
                    1
                } else if e1 > f1 {
                    e_direction
                } else {
                    f_direction
                };
                *directions = [e_direction, f_direction, h_direction];
            }
            // Each following row reads computed cells and, at the exposed
            // band edge, the zero cell initialized above.
            std::mem::swap(&mut previous_row, &mut current_row);
        }
        if max >= score {
            break width_d;
        }
        if band_width >= reference.len().max(query.len()) {
            return Err(traceback_error());
        }
        band_width *= 2;
    };

    let mut i = query.len() - 1;
    let mut j = reference.len() - 1;
    let mut state = 2;
    let mut op = M;
    let mut prev_op = M;
    let mut length = 0;
    let mut cigar = Vec::new();
    while i > 0 {
        if j < i.saturating_sub(band_width) || j > i + band_width {
            return Err(traceback_error());
        }
        let entry = direction[i * width_d + set_d(band_width, i, j)][state];
        match entry {
            1 => {
                i -= 1;
                j = j.checked_sub(1).ok_or_else(traceback_error)?;
                state = 2;
                op = M;
            }
            2 | 3 => {
                i -= 1;
                state = if entry == 2 { 0 } else { 2 };
                op = I;
            }
            4 | 5 => {
                j = j.checked_sub(1).ok_or_else(traceback_error)?;
                state = if entry == 4 { 1 } else { 2 };
                op = D;
            }
            _ => return Err(traceback_error()),
        }
        if op == prev_op {
            length += 1;
        } else {
            cigar.push(to_cigar_int(length, prev_op));
            prev_op = op;
            length = 1;
        }
    }
    if op == M {
        cigar.push(to_cigar_int(length + 1, M));
    } else {
        cigar.push(to_cigar_int(length, op));
        cigar.push(to_cigar_int(1, M));
    }
    cigar.reverse();
    Ok(cigar)
}
