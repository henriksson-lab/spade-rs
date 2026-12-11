// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(usize)]
pub enum Variants {
    NuclA = 0,
    NuclC = 1,
    NuclT = 2,
    NuclG = 3,
    Undefined = 4,
    Deletion = 5,
    Insertion = 6,
    VariantsNumber = 7,
}

pub const MAX_VARIANTS: usize = Variants::VariantsNumber as usize;

// The vote table places G at index 2 and T at index 3, following upstream's
// lookup tables independently of the enum's historical spelling.
pub const POS_TO_VAR: [u8; MAX_VARIANTS] = *b"ACGTNDI";

pub const VAR_TO_POS: [usize; 128] = {
    let mut result = [0; 128];
    let mut index = 0;
    while index < MAX_VARIANTS {
        let upper = POS_TO_VAR[index];
        let lower = upper + (b'a' - b'A');
        result[upper as usize] = index;
        result[lower as usize] = index;
        index += 1;
    }
    result
};

pub fn variant_position(base: u8) -> usize {
    VAR_TO_POS.get(usize::from(base)).copied().unwrap_or(0)
}
