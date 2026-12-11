// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

/// Edit distance with transposition, adapted upstream from merriampark.com/ldcpp.htm.
pub fn edit_distance(source: &[u8], target: &[u8]) -> usize {
    let n = source.len();
    let m = target.len();
    if n == 0 {
        return m;
    }
    if m == 0 {
        return n;
    }

    let mut matrix = vec![vec![0_usize; m + 1]; n + 1];

    for (i, row) in matrix.iter_mut().enumerate() {
        row[0] = i;
    }
    for (j, cell) in matrix[0].iter_mut().enumerate() {
        *cell = j;
    }

    for i in 1..=n {
        let s_i = source[i - 1];
        for j in 1..=m {
            let t_j = target[j - 1];
            let cost = usize::from(s_i != t_j);

            let above = matrix[i - 1][j];
            let left = matrix[i][j - 1];
            let diag = matrix[i - 1][j - 1];
            let mut cell = (above + 1).min((left + 1).min(diag + cost));

            // Berghel and Roach's extension of Ukkonen's algorithm.
            if i > 2 && j > 2 {
                let mut trans = matrix[i - 2][j - 2] + 1;
                if source[i - 2] != t_j {
                    trans += 1;
                }
                if s_i != target[j - 2] {
                    trans += 1;
                }
                if cell > trans {
                    cell = trans;
                }
            }

            matrix[i][j] = cell;
        }
    }

    matrix[n][m]
}

pub fn best_edit_distance_cigar(source: &[u8], target: &[u8]) -> ((i32, i32), String) {
    let n = source.len();
    let m = target.len();
    let mut matrix = vec![vec![0_i32; m + 1]; n + 1];

    for (i, row) in matrix.iter_mut().enumerate() {
        row[0] = i as i32;
    }
    // The first row remains zero to allow free insertions at the front.

    for i in 1..=n {
        let s_i = source[i - 1];
        for j in 1..=m {
            let t_j = target[j - 1];
            let cost = i32::from(s_i != t_j);

            let above = matrix[i - 1][j];
            let left = matrix[i][j - 1];
            let diag = matrix[i - 1][j - 1];
            let cell = (above + 1).min((left + 1).min(diag + cost));

            matrix[i][j] = cell;
        }
    }

    let mut min = matrix[n][m];
    let mut min_m = m;
    for j in 0..=m {
        if min > matrix[n][j] {
            min = matrix[n][j];
            min_m = j;
        }
    }

    let mut res = String::new();
    let mut last_operation = '\0';
    let mut cnt_last_operation = 0;
    let mut cur_pos_i = n;
    let mut cur_pos_j = min_m;

    while cur_pos_i > 0 && cur_pos_j > 0 {
        let cur_operation;
        if matrix[cur_pos_i - 1][cur_pos_j] < matrix[cur_pos_i][cur_pos_j] {
            cur_operation = 'I';
            cur_pos_i -= 1;
        } else if matrix[cur_pos_i][cur_pos_j - 1] < matrix[cur_pos_i][cur_pos_j] {
            cur_operation = 'D';
            cur_pos_j -= 1;
        } else {
            cur_operation = 'M';
            cur_pos_i -= 1;
            cur_pos_j -= 1;
        }

        if cur_operation != last_operation {
            if last_operation != '\0' {
                res = format!("{cnt_last_operation}{last_operation}{res}");
            }
            last_operation = cur_operation;
            cnt_last_operation = 1;
        } else {
            cnt_last_operation += 1;
        }
    }

    res = format!("{cnt_last_operation}{last_operation}{res}");
    ((cur_pos_j as i32, min_m as i32), res)
}
