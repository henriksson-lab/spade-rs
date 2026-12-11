// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

pub const INVALID_NUCL: u8 = u8::MAX;

#[inline]
pub const fn is_dignucl(c: u8) -> bool {
    // The upstream comparison uses a signed char on the reference platform.
    (c as i8) < 4
}

#[inline]
pub const fn complement(c: u8) -> u8 {
    #[cfg(feature = "expensive-checks")]
    debug_assert!(is_dignucl(c));
    c ^ 3
}

#[inline]
pub const fn is_nucl(c: u8) -> bool {
    if c < 4 {
        return true;
    }

    matches!(c, b'a' | b'A' | b'c' | b'C' | b'g' | b'G' | b't' | b'T')
}

#[inline]
pub const fn nucl_complement(c: u8) -> u8 {
    if c < 4 {
        return complement(c);
    }

    match c {
        b'a' => b't',
        b'A' => b'T',
        b'c' => b'g',
        b'C' => b'G',
        b'g' => b'c',
        b'G' => b'C',
        b't' => b'a',
        b'T' => b'A',
        b'N' | b'n' => c,
        _ => {
            #[cfg(feature = "expensive-checks")]
            debug_assert!(false, "invalid nucleotide");
            INVALID_NUCL
        }
    }
}

#[inline]
pub const fn nucl(c: u8) -> u8 {
    if c < 4 {
        let nucl_map = u32::from_le_bytes(*b"ACGT");
        return ((nucl_map >> (8 * c)) & 0xFF) as u8;
    } else if b'A' <= c && c <= b'T' {
        return c;
    }

    c.wrapping_sub(b'a').wrapping_add(b'A')
}

/// Decodes the low two bits of a nucleotide code.
#[inline]
pub const fn nucl2(c: u8) -> u8 {
    let idx = c & 3;
    let res = 0x54474341_u32;
    (res >> (8 * idx)) as u8
}

#[inline]
pub const fn dignucl(mut c: u8) -> u8 {
    if c < 4 {
        return c;
    } else if b'a' <= c && c <= b't' {
        c = c - b'a' + b'A';
    }

    if (c as i8) <= b'C' as i8 {
        if c == b'A' { 0 } else { 1 }
    } else if c == b'G' {
        2
    } else {
        3
    }
}
