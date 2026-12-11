// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::sync::OnceLock;

use super::h_seq::HomopolymerRun;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Hint {
    Mismatch,
    Insertion,
    Deletion,
}

const MAX_K: usize = 5;
const TABLE_OFFSETS: [usize; MAX_K] = [0, 1, 17, 273, 4369];

fn table_data() -> &'static [u32] {
    static TABLE: OnceLock<Box<[u32]>> = OnceLock::new();
    TABLE.get_or_init(|| {
        include_str!("../../../../../spades/src/projects/ionhammer/err_helper_table.inc")
            .split(',')
            .map(str::trim)
            .filter(|value| !value.is_empty())
            .map(|value| {
                value
                    .strip_suffix('U')
                    .expect("native hint table suffix")
                    .parse()
                    .expect("native hint table value")
            })
            .collect()
    })
}

pub struct HelperTable {
    k: usize,
    offset: usize,
}

impl HelperTable {
    fn lookup_hint(
        &self,
        x: &[HomopolymerRun],
        y: &[HomopolymerRun],
        x_front: usize,
        y_front: usize,
    ) -> Hint {
        assert!(self.k <= MAX_K);
        let x_code = Self::get_code(x, x_front, self.k);
        let y_code = Self::get_code(y, y_front, self.k);
        let code = x_code + (y_code << (2 * self.k));
        let word = table_data()[self.offset + code / 16];
        match (word >> ((code % 16) * 2)) & 3 {
            0 => Hint::Mismatch,
            1 => Hint::Insertion,
            2 => Hint::Deletion,
            _ => panic!("invalid native hint table entry"),
        }
    }

    fn get_code(runs: &[HomopolymerRun], front: usize, k: usize) -> usize {
        let (&first, remaining) = runs.split_first().expect("homopolymer runs");
        let mut length = front.min(k);
        let mut code = 0;
        for i in 0..length {
            code |= usize::from(first.nucl()) << (2 * i);
        }
        if length == k {
            return code;
        }
        for &run in remaining {
            for _ in 0..run.len() {
                code |= usize::from(run.nucl()) << (2 * length);
                length += 1;
                if length == k {
                    return code;
                }
            }
        }
        panic!("run suffix is shorter than the hint table key");
    }
}

fn get_number_of_remaining_bases(runs: &[HomopolymerRun], front: usize) -> usize {
    let mut length = front;
    if length >= MAX_K {
        return MAX_K;
    }
    for &run in &runs[1..] {
        length += usize::from(run.len());
        if length >= MAX_K {
            return MAX_K;
        }
    }
    length
}

pub fn get_hint(
    x: &[HomopolymerRun],
    y: &[HomopolymerRun],
    x_front: usize,
    y_front: usize,
) -> Hint {
    assert!(x_front <= usize::from(x[0].len()));
    assert!(y_front <= usize::from(y[0].len()));
    let k =
        get_number_of_remaining_bases(x, x_front).min(get_number_of_remaining_bases(y, y_front));
    let table = HelperTable {
        k,
        offset: TABLE_OFFSETS[k - 1],
    };
    table.lookup_hint(x, y, x_front, y_front)
}
