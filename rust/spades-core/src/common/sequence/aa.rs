// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

#[repr(u8)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AminoAcid {
    Alanine = 0,
    Cysteine,
    AsparticAcid,
    GlutamicAcid,
    Phenylalanine,
    Glycine,
    Histidine,
    Isoleucine,
    Lysine,
    Leucine,
    Methionine,
    Asparagine,
    Proline,
    Glutamine,
    Arginine,
    Serine,
    Threonine,
    Valine,
    Tryptophan,
    Tyrosine,
    Stop,
}

use AminoAcid::*;

pub const fn to_underlying(aa: AminoAcid) -> u8 {
    aa as u8
}

pub const ONE_LETTER_CODES: &[u8; 21] = b"ACDEFGHIKLMNPQRSTVWYX";

pub const fn to_one_letter(aa: AminoAcid) -> u8 {
    ONE_LETTER_CODES[to_underlying(aa) as usize]
}

pub const fn dignucl(ch: u8) -> u8 {
    match ch {
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 0,
    }
}

pub const fn codon_to_idx(codon0: u8, codon1: u8, codon2: u8) -> usize {
    ((dignucl(codon0) << 4) | (dignucl(codon1) << 2) | dignucl(codon2)) as usize
}

/// Matches C++ `aa::codon_to_idx(const char[3])`.
pub const fn codon_to_idx_array(codon: &[u8; 3]) -> usize {
    codon_to_idx(codon[0], codon[1], codon[2])
}

#[rustfmt::skip]
pub const AA_TABLE: [AminoAcid; 64] = [
    Lysine, Asparagine, Lysine, Asparagine, Threonine, Threonine, Threonine, Threonine,
    Arginine, Serine, Arginine, Serine, Isoleucine, Isoleucine, Methionine, Isoleucine,
    Glutamine, Histidine, Glutamine, Histidine, Proline, Proline, Proline, Proline,
    Arginine, Arginine, Arginine, Arginine, Leucine, Leucine, Leucine, Leucine,
    GlutamicAcid, AsparticAcid, GlutamicAcid, AsparticAcid, Alanine, Alanine, Alanine, Alanine,
    Glycine, Glycine, Glycine, Glycine, Valine, Valine, Valine, Valine,
    Stop, Tyrosine, Stop, Tyrosine, Serine, Serine, Serine, Serine,
    Stop, Cysteine, Tryptophan, Cysteine, Leucine, Phenylalanine, Leucine, Phenylalanine,
];

/// Matches C++ `aa::to_aa(const char[3])`.
pub const fn to_aa_array(codon: &[u8; 3]) -> AminoAcid {
    let idx = codon_to_idx_array(codon);
    AA_TABLE[idx]
}

pub const fn to_aa(codon0: u8, codon1: u8, codon2: u8) -> AminoAcid {
    let idx = codon_to_idx(codon0, codon1, codon2);
    AA_TABLE[idx]
}

/// Matches C++ `aa::translate(const char*)`.
///
/// Translation stops at the first NUL byte or the end of the slice.
pub fn translate_c_str(nts: &[u8]) -> String {
    let len_nts = nts.iter().position(|&nt| nt == 0).unwrap_or(nts.len());
    let len_aas = len_nts / 3;

    let mut aas = String::with_capacity(len_aas);
    for i in 0..len_aas {
        let offset = 3 * i;
        let codon = &[nts[offset], nts[offset + 1], nts[offset + 2]];
        aas.push(char::from(to_one_letter(to_aa_array(codon))));
    }

    aas
}

pub fn translate(nts: &[u8]) -> String {
    translate_c_str(nts)
}
