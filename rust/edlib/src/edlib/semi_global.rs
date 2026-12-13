use super::*;

const STRONG_REDUCE_NUM: usize = 2048;

struct SemiGlobalBand {
    blocks: Vec<Block>,
    first_block: usize,
    block_end: usize,
}

impl SemiGlobalBand {
    fn new(max_num_blocks: i32, k: i32) -> Self {
        debug_assert!(max_num_blocks > 0 && k >= 0);
        let mut blocks = vec![Block::default(); max_num_blocks as usize];
        let block_end = (k as usize / WORD_SIZE as usize + 1).min(blocks.len());
        for (index, block) in blocks[..block_end].iter_mut().enumerate() {
            *block = Block {
                p: Word::MAX,
                m: 0,
                score: (index as i32 + 1) * WORD_SIZE,
            };
        }
        Self {
            blocks,
            first_block: 0,
            block_end,
        }
    }

    // Inline into both prefix scans so the hot column loop keeps its band
    // state in registers.
    #[inline(always)]
    fn advance(&mut self, peq: &[Word], target_char: u8, column: usize, k: i32) -> bool {
        let profile_start = usize::from(target_char) * self.blocks.len();
        let profile = &peq[profile_start..profile_start + self.blocks.len()];
        let range = self.first_block..self.block_end;
        // SHW penalizes gaps before the query.
        let mut hout = 1;
        for (block, &eq) in self.blocks[range.clone()].iter_mut().zip(&profile[range]) {
            (hout, block.p, block.m) = calculate_block(block.p, block.m, eq, hout);
            // The score is bounded by the maximum padded sequence length.
            block.score = block.score.wrapping_add(hout);
        }

        let last_score = self.blocks[self.block_end - 1].score;
        let score_limit = k.saturating_add(WORD_SIZE);
        if self.block_end < self.blocks.len()
            && last_score.wrapping_sub(hout) <= k
            && (profile[self.block_end] & 1 != 0 || hout < 0)
        {
            let (new_hout, p, m) = calculate_block(Word::MAX, 0, profile[self.block_end], hout);
            self.blocks[self.block_end] = Block {
                p,
                m,
                score: last_score
                    .wrapping_sub(hout)
                    .wrapping_add(WORD_SIZE + new_hout),
            };
            self.block_end += 1;
        } else {
            while self.first_block < self.block_end
                && self.blocks[self.block_end - 1].score >= score_limit
            {
                self.block_end -= 1;
            }
        }

        let strongly_reduce = column % STRONG_REDUCE_NUM == 0;
        if strongly_reduce {
            while self.first_block < self.block_end
                && all_block_cells_larger(self.blocks[self.block_end - 1], k)
            {
                self.block_end -= 1;
            }
        }
        while self.first_block < self.block_end
            && self.blocks[self.first_block].score >= score_limit
        {
            self.first_block += 1;
        }
        if strongly_reduce {
            while self.first_block < self.block_end
                && all_block_cells_larger(self.blocks[self.first_block], k)
            {
                self.first_block += 1;
            }
        }
        self.first_block < self.block_end
    }

    #[inline(always)]
    fn last_query_block(&self) -> Option<Block> {
        (self.block_end == self.blocks.len()).then(|| self.blocks[self.block_end - 1])
    }
}

pub(super) fn myers_calc_edit_distance_semi_global(
    peq: &[Word],
    w: i32,
    max_num_blocks: i32,
    target: &[u8],
    mut k: i32,
) -> (i32, Vec<i32>) {
    let mut band = SemiGlobalBand::new(max_num_blocks, k);
    let mut best_score = -1;
    let mut positions = Vec::new();
    for (column, &target_char) in target.iter().enumerate() {
        if !band.advance(peq, target_char, column, k) {
            return (best_score, positions);
        }
        if let Some(block) = band.last_query_block() {
            let col_score = block.score;
            if col_score <= k && (best_score == -1 || col_score <= best_score) {
                if col_score != best_score {
                    positions.clear();
                    best_score = col_score;
                    k = best_score;
                }
                // Padding shifts the bottom cell by W target columns.
                positions.push(column as i32 - w);
            }
        }
    }

    if let Some(block) = band.last_query_block() {
        let block_scores = get_block_cell_values(block);
        for i in 0..w {
            let col_score = block_scores[i as usize + 1];
            if col_score <= k && (best_score == -1 || col_score <= best_score) {
                if col_score != best_score {
                    positions.clear();
                    best_score = col_score;
                    k = best_score;
                }
                positions.push(target.len() as i32 - w + i);
            }
        }
    }
    (best_score, positions)
}

pub(super) fn myers_calc_edit_distance_semi_global_extended(
    peq: &[Word],
    w: i32,
    max_num_blocks: i32,
    target: &[u8],
    k: i32,
) -> (i32, Vec<i32>, Vec<i32>) {
    let mut band = SemiGlobalBand::new(max_num_blocks, k);
    let mut best_score = -1;
    let mut positions = Vec::new();
    let mut scores = Vec::new();
    for (column, &target_char) in target.iter().enumerate() {
        if !band.advance(peq, target_char, column, k) {
            return (best_score, positions, scores);
        }
        if let Some(block) = band.last_query_block() {
            let col_score = block.score;
            if col_score <= k {
                // The native extended result stores the threshold as its
                // distance marker and reports actual scores per endpoint.
                best_score = k;
                positions.push(column as i32 - w);
                scores.push(col_score);
            }
        }
    }

    if let Some(block) = band.last_query_block() {
        let block_scores = get_block_cell_values(block);
        for i in 0..w {
            let col_score = block_scores[i as usize + 1];
            if col_score <= k {
                best_score = k;
                positions.push(target.len() as i32 - w + i);
                scores.push(col_score);
            }
        }
    }
    (best_score, positions, scores)
}
