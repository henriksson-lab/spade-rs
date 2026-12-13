use super::*;

/// Bit-vector columns saved for traceback. Only blocks within each column's
/// recorded band are meaningful.
pub(super) struct AlignmentData {
    ps: Vec<Word>,
    ms: Vec<Word>,
    scores: Vec<i32>,
    bands: Vec<(i32, i32)>,
}

impl AlignmentData {
    fn new(max_num_blocks: i32, target_length: usize) -> Self {
        let block_count = max_num_blocks as usize * target_length;
        Self {
            ps: vec![0; block_count],
            ms: vec![0; block_count],
            scores: vec![0; block_count],
            bands: vec![(0, -1); target_length],
        }
    }

    fn store_column(&mut self, column: usize, first_block: i32, last_block: i32, blocks: &[Block]) {
        self.bands[column] = (first_block, last_block);
        let offset = column * blocks.len();
        for b in first_block as usize..=last_block as usize {
            let Block { p, m, score } = blocks[b];
            self.ps[offset + b] = p;
            self.ms[offset + b] = m;
            self.scores[offset + b] = score;
        }
    }

    fn block(&self, index: usize) -> Block {
        Block {
            p: self.ps[index],
            m: self.ms[index],
            score: self.scores[index],
        }
    }

    fn contains(&self, column: i32, block: i32) -> bool {
        let (first, last) = self.bands[column as usize];
        first <= block && block <= last
    }
}

#[derive(Clone, Copy)]
pub(super) enum NwTrace {
    None,
    Full,
    StopAt(i32),
}

/// Banded Myers global edit distance. A stopped scan returns the captured
/// column and its position, leaving the full distance at the native -1 sentinel.
pub(super) fn myers_calc_edit_distance_nw(
    peq: &[Word],
    w: i32,
    max_num_blocks: i32,
    query_length: i32,
    target: &[u8],
    mut k: i32,
    trace: NwTrace,
) -> (i32, i32, Option<AlignmentData>) {
    const STRONG_REDUCE_NUM: i32 = 2048;

    let target_length = target.len() as i32;
    if k < (target_length - query_length).abs() {
        return (-1, -1, None);
    }
    k = k.min(query_length.max(target_length));

    let mut first_block = 0;
    let mut last_block = max_num_blocks.min(ceil_div(
        k.min((k + query_length - target_length) / 2) + 1,
        WORD_SIZE,
    )) - 1;
    let mut blocks = vec![Block::default(); max_num_blocks as usize];
    for b in 0..=last_block {
        blocks[b as usize] = Block {
            score: (b + 1) * WORD_SIZE,
            p: Word::MAX,
            m: 0,
        };
    }

    let mut alignment_data = match trace {
        NwTrace::None => None,
        NwTrace::Full => Some(AlignmentData::new(max_num_blocks, target.len())),
        NwTrace::StopAt(_) => Some(AlignmentData::new(max_num_blocks, 1)),
    };

    for (column, &target_char) in target.iter().enumerate() {
        let c = column as i32;
        let peq_offset = usize::from(target_char) * max_num_blocks as usize;
        let peq_column = &peq[peq_offset..peq_offset + max_num_blocks as usize];

        let mut hout = 1;
        let band = first_block as usize..=last_block as usize;
        for (block, &eq) in blocks[band.clone()].iter_mut().zip(&peq_column[band]) {
            let (new_hout, p, m) = calculate_block(block.p, block.m, eq, hout);
            block.p = p;
            block.m = m;
            // The score is bounded by the maximum padded sequence length.
            block.score = block.score.wrapping_add(new_hout);
            hout = new_hout;
        }

        // Padding makes the last block's bottom score represent an earlier
        // column. Include it when updating the upper bound.
        let last_score = blocks[last_block as usize].score;
        let remaining_target = target_length as i64 - c as i64 - 1;
        let last_row = (last_block as i64 + 1) * WORD_SIZE as i64;
        let upper_bound = last_score as i64
            + remaining_target.max(query_length as i64 - last_row)
            + if last_block == max_num_blocks - 1 {
                w as i64
            } else {
                0
            };
        k = (k as i64).min(upper_bound) as i32;
        // The three band inequalities share this diagonal offset.
        let diagonal = query_length as i64 - remaining_target;
        let last_band_limit = k as i64 + 2 * WORD_SIZE as i64 + diagonal;
        let first_band_limit = diagonal - k as i64;
        let score_limit = k as i64 + WORD_SIZE as i64;

        if last_block + 1 < max_num_blocks && last_row + last_score as i64 <= last_band_limit - 2 {
            last_block += 1;
            let (new_hout, p, m) =
                calculate_block(Word::MAX, 0, peq_column[last_block as usize], hout);
            blocks[last_block as usize] = Block {
                p,
                m,
                score: last_score - hout + WORD_SIZE + new_hout,
            };
        }

        while last_block >= first_block {
            let score = blocks[last_block as usize].score as i64;
            let row = (last_block as i64 + 1) * WORD_SIZE as i64;
            if score < score_limit && row + score <= last_band_limit - 1 {
                break;
            }
            last_block -= 1;
        }
        while first_block <= last_block {
            let score = blocks[first_block as usize].score as i64;
            let row = (first_block as i64 + 1) * WORD_SIZE as i64;
            if score < score_limit && row >= score + first_band_limit {
                break;
            }
            first_block += 1;
        }

        if c % STRONG_REDUCE_NUM == 0 {
            while last_block >= first_block {
                let scores = get_block_cell_values(blocks[last_block as usize]);
                let padding = if last_block == max_num_blocks - 1 {
                    w
                } else {
                    0
                };
                let mut row = (last_block + 1) * WORD_SIZE - padding - 1;
                let mut reduce = true;
                for &score in &scores[padding as usize..] {
                    if score <= k && row <= k - score - target_length + c + query_length + 1 {
                        reduce = false;
                        break;
                    }
                    row -= 1;
                }
                if !reduce {
                    break;
                }
                last_block -= 1;
            }
            while first_block <= last_block {
                let scores = get_block_cell_values(blocks[first_block as usize]);
                let padding = if first_block == max_num_blocks - 1 {
                    w
                } else {
                    0
                };
                let mut row = (first_block + 1) * WORD_SIZE - padding - 1;
                let mut reduce = true;
                for &score in &scores[padding as usize..] {
                    if score <= k && row >= score - k - target_length + c + query_length {
                        reduce = false;
                        break;
                    }
                    row -= 1;
                }
                if !reduce {
                    break;
                }
                first_block += 1;
            }
        }

        if last_block < first_block {
            return (-1, -1, alignment_data);
        }

        match (trace, &mut alignment_data) {
            (NwTrace::Full, Some(data)) => {
                data.store_column(column, first_block, last_block, &blocks);
            }
            (NwTrace::StopAt(stop), Some(data)) if c == stop => {
                data.store_column(0, first_block, last_block, &blocks);
                return (-1, stop, alignment_data);
            }
            _ => {}
        }
    }

    if last_block == max_num_blocks - 1 {
        let best_score = get_block_cell_values(blocks[last_block as usize])[w as usize];
        if best_score <= k {
            return (best_score, target_length - 1, alignment_data);
        }
    }

    (-1, -1, alignment_data)
}

fn obtain_alignment_traceback(
    query_length: i32,
    target_length: i32,
    best_score: i32,
    data: &AlignmentData,
) -> Vec<EditOp> {
    let max_num_blocks = ceil_div(query_length, WORD_SIZE);
    let w = max_num_blocks * WORD_SIZE - query_length;
    let mut alignment = Vec::with_capacity(query_length as usize + target_length as usize);
    let mut c = target_length - 1;
    let mut b = max_num_blocks - 1;
    let mut curr_score = best_score;
    let mut l_score = -1;
    let mut u_score = -1;
    let mut ul_score = -1;
    let mut block_pos = WORD_SIZE - w - 1;
    let index =
        |column: i32, block: i32| column as usize * max_num_blocks as usize + block as usize;

    let Block { p, m, .. } = data.block(index(c, b));
    let mut curr_p = p << w;
    let mut curr_m = m << w;
    let mut there_is_left_block = c > 0 && data.contains(c - 1, b);
    let (mut l_p, mut l_m) = (0, 0);
    if there_is_left_block {
        let Block { p, m, .. } = data.block(index(c - 1, b));
        (l_p, l_m) = (p, m);
    }

    loop {
        if c == 0 {
            there_is_left_block = true;
            l_score = b * WORD_SIZE + block_pos + 1;
            ul_score = l_score - 1;
        }

        if l_score == -1 && there_is_left_block {
            l_score = data.scores[index(c - 1, b)];
            for _ in 0..WORD_SIZE - block_pos - 1 {
                l_score -= i32::from(l_p & HIGH_BIT_MASK != 0);
                l_score += i32::from(l_m & HIGH_BIT_MASK != 0);
                l_p <<= 1;
                l_m <<= 1;
            }
        }
        if ul_score == -1 {
            if l_score != -1 {
                ul_score = l_score - i32::from(l_p & HIGH_BIT_MASK != 0)
                    + i32::from(l_m & HIGH_BIT_MASK != 0);
            } else if c > 0 && data.contains(c - 1, b - 1) {
                ul_score = data.scores[index(c - 1, b - 1)];
            }
        }
        if u_score == -1 {
            u_score = curr_score - i32::from(curr_p & HIGH_BIT_MASK != 0)
                + i32::from(curr_m & HIGH_BIT_MASK != 0);
            curr_p <<= 1;
            curr_m <<= 1;
        }

        // Match native traceback precedence: up, left, then diagonal.
        if u_score != -1 && u_score + 1 == curr_score {
            curr_score = u_score;
            l_score = ul_score;
            u_score = -1;
            ul_score = -1;
            alignment.push(EditOp::Insert);
            if block_pos == 0 {
                if b == 0 {
                    alignment.resize(alignment.len() + (c + 1) as usize, EditOp::Delete);
                    break;
                }
                block_pos = WORD_SIZE - 1;
                b -= 1;
                let Block { p, m, .. } = data.block(index(c, b));
                (curr_p, curr_m) = (p, m);
                there_is_left_block = c > 0 && data.contains(c - 1, b);
                if there_is_left_block {
                    let Block { p, m, .. } = data.block(index(c - 1, b));
                    (l_p, l_m) = (p, m);
                }
            } else {
                block_pos -= 1;
                l_p <<= 1;
                l_m <<= 1;
            }
            continue;
        }

        if l_score != -1 && l_score + 1 == curr_score {
            curr_score = l_score;
            u_score = ul_score;
            l_score = -1;
            ul_score = -1;
            c -= 1;
            alignment.push(EditOp::Delete);
            if c == -1 {
                let num_up = b * WORD_SIZE + block_pos + 1;
                alignment.resize(alignment.len() + num_up as usize, EditOp::Insert);
                break;
            }
            (curr_p, curr_m) = (l_p, l_m);
        } else if ul_score != -1 {
            let op = if ul_score == curr_score {
                EditOp::Match
            } else {
                EditOp::Mismatch
            };
            curr_score = ul_score;
            u_score = -1;
            l_score = -1;
            ul_score = -1;
            c -= 1;
            alignment.push(op);
            if c == -1 {
                let num_up = b * WORD_SIZE + block_pos;
                alignment.resize(alignment.len() + num_up as usize, EditOp::Insert);
                break;
            }
            if block_pos == 0 {
                if b == 0 {
                    alignment.resize(alignment.len() + (c + 1) as usize, EditOp::Delete);
                    break;
                }
                block_pos = WORD_SIZE - 1;
                b -= 1;
                let Block { p, m, .. } = data.block(index(c, b));
                (curr_p, curr_m) = (p, m);
            } else {
                block_pos -= 1;
                (curr_p, curr_m) = (l_p << 1, l_m << 1);
            }
        } else {
            break;
        }

        there_is_left_block = c > 0 && data.contains(c - 1, b);
        if there_is_left_block {
            let Block { p, m, .. } = data.block(index(c - 1, b));
            (l_p, l_m) = (p, m);
        } else if c == 0 {
            there_is_left_block = true;
            l_score = b * WORD_SIZE + block_pos + 1;
            ul_score = l_score - 1;
        }
    }

    alignment.reverse();
    alignment
}

/// Obtain the pinned Edlib path for a known global distance.
pub(super) fn obtain_alignment(
    query: &[u8],
    r_query: &[u8],
    target: &[u8],
    r_target: &[u8],
    equality_definition: &EqualityDefinition,
    alphabet_length: usize,
    best_score: i32,
) -> Option<Vec<EditOp>> {
    if query.is_empty() {
        return Some(vec![EditOp::Delete; target.len()]);
    }
    if target.is_empty() {
        return Some(vec![EditOp::Insert; query.len()]);
    }

    let query_length = query.len() as i32;
    let max_num_blocks = ceil_div(query_length, WORD_SIZE);
    let w = max_num_blocks * WORD_SIZE - query_length;
    let alignment_data_size = (20 * i64::from(max_num_blocks) + 8) * target.len() as i64;
    // A one-column matrix cannot be split into two nonempty halves.
    if alignment_data_size < 1024 * 1024 || target.len() == 1 {
        let peq = build_peq(alphabet_length, query, equality_definition);
        let (score, _, data) = myers_calc_edit_distance_nw(
            &peq,
            w,
            max_num_blocks,
            query_length,
            target,
            best_score,
            NwTrace::Full,
        );
        if score != best_score {
            return None;
        }
        Some(obtain_alignment_traceback(
            query_length,
            target.len() as i32,
            best_score,
            &data?,
        ))
    } else {
        obtain_alignment_hirschberg(
            query,
            r_query,
            target,
            r_target,
            equality_definition,
            alphabet_length,
            best_score,
        )
    }
}

fn obtain_alignment_hirschberg(
    query: &[u8],
    r_query: &[u8],
    target: &[u8],
    r_target: &[u8],
    equality_definition: &EqualityDefinition,
    alphabet_length: usize,
    best_score: i32,
) -> Option<Vec<EditOp>> {
    let query_length = query.len() as i32;
    let max_num_blocks = ceil_div(query_length, WORD_SIZE);
    let w = max_num_blocks * WORD_SIZE - query_length;
    let left_half_width = target.len() / 2;
    let right_half_width = target.len() - left_half_width;

    let (split, left_score, right_score) = {
        let peq = build_peq(alphabet_length, query, equality_definition);
        let r_peq = build_peq(alphabet_length, r_query, equality_definition);

        let (_, left_end, left_data) = myers_calc_edit_distance_nw(
            &peq,
            w,
            max_num_blocks,
            query_length,
            target,
            best_score,
            NwTrace::StopAt(left_half_width as i32 - 1),
        );
        let (_, right_end, right_data) = myers_calc_edit_distance_nw(
            &r_peq,
            w,
            max_num_blocks,
            query_length,
            r_target,
            best_score,
            NwTrace::StopAt(right_half_width as i32 - 1),
        );
        drop(peq);
        drop(r_peq);
        if left_end < 0 || right_end < 0 {
            return None;
        }
        let left_data = left_data?;
        let right_data = right_data?;

        let (first_left, last_left) = left_data.bands[0];
        let mut left_length = (last_left - first_left + 1) * WORD_SIZE;
        let mut left_scores = vec![0; left_length as usize];
        for b in first_left..=last_left {
            let i = ((b - first_left) * WORD_SIZE) as usize;
            read_block(
                left_data.block(b as usize),
                &mut left_scores[i..i + WORD_SIZE as usize],
            );
        }
        let left_start = first_left * WORD_SIZE;
        if last_left == max_num_blocks - 1 {
            left_length -= w;
        }
        let left_scores = &left_scores[..left_length as usize];

        let (first_right, last_right) = right_data.bands[0];
        let mut right_length = (last_right - first_right + 1) * WORD_SIZE;
        let mut right_scores = vec![0; right_length as usize];
        for b in first_right..=last_right {
            let i = ((last_right - b) * WORD_SIZE) as usize;
            read_block_reverse(
                right_data.block(b as usize),
                &mut right_scores[i..i + WORD_SIZE as usize],
            );
        }
        let mut right_start = query_length - (last_right + 1) * WORD_SIZE;
        let mut right_scores = right_scores.as_slice();
        if right_start < 0 {
            right_scores = &right_scores[w as usize..];
            right_start += w;
            right_length -= w;
        }
        drop(left_data);
        drop(right_data);

        // First try interior rows in ascending order, then the upper and
        // lower boundary rows. This order selects the native path on ties.
        let query_idx_start = left_start.max(right_start - 1);
        let query_idx_end = (left_start + left_length - 1).min(right_start + right_length - 2);
        let mut split = None;
        for row in query_idx_start..=query_idx_end {
            let left_score = left_scores[(row - left_start) as usize];
            let right_score = right_scores[(row + 1 - right_start) as usize];
            if left_score + right_score == best_score {
                split = Some((row + 1, left_score, right_score));
                break;
            }
        }
        if split.is_none() && left_start == 0 && right_start == 0 {
            let left_score = left_half_width as i32;
            let right_score = right_scores[0];
            if left_score + right_score == best_score {
                split = Some((0, left_score, right_score));
            }
        }
        if split.is_none()
            && left_start + left_length == query_length
            && right_start + right_length == query_length
        {
            let left_score = left_scores[left_scores.len() - 1];
            let right_score = right_half_width as i32;
            if left_score + right_score == best_score {
                split = Some((query_length, left_score, right_score));
            }
        }
        split?
    };

    let upper_height = split as usize;
    let lower_height = query.len() - upper_height;
    let mut alignment = obtain_alignment(
        &query[..upper_height],
        &r_query[lower_height..],
        &target[..left_half_width],
        &r_target[right_half_width..],
        equality_definition,
        alphabet_length,
        left_score,
    )?;
    let right_alignment = obtain_alignment(
        &query[upper_height..],
        &r_query[..lower_height],
        &target[left_half_width..],
        &r_target[..right_half_width],
        equality_definition,
        alphabet_length,
        right_score,
    )?;
    alignment.extend(right_alignment);
    Some(alignment)
}
