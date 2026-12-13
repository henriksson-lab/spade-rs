// Port of HMMER's read_asc20hmm and h2ascii2prob in src/p7_hmmfile.c.
// HMMER is distributed under the BSD 3-Clause license.

use super::{parse_cutoff_value, parse_hmm_yes_no, CappedLineReader, MAX_HMM_MODEL_LENGTH};
use crate::alphabet::{Alphabet, AlphabetType};
use crate::bg::Bg;
use crate::errors::{HmmerError, HmmerResult};
use crate::hmm::*;
use crate::util::{cmath::c_exp_f64, simd_env, vectorops::f_norm};
use std::io::BufRead;

pub(super) fn read_asc20hmm<B: BufRead>(lines: &mut CappedLineReader<B>) -> HmmerResult<Hmm> {
    let mut name = None;
    let mut alphabet = None;
    let mut length = 0;
    let mut null = Vec::new();
    let mut accession = None;
    let mut description = None;
    let mut date = None;
    let mut log = Vec::new();
    let mut nseq = -1;
    let mut flags = 0;
    let mut cutoffs = [CUTOFF_UNSET; NCUTOFFS];

    // H2's scoring statistics and special-state transitions do not carry
    // over to the H3 scoring algorithms.
    loop {
        let line = next_line(lines, "header")?;
        let (tag, rest) = line
            .split_once(char::is_whitespace)
            .map_or((line.as_str(), ""), |(tag, rest)| (tag, rest.trim()));
        let mut fields = rest.split_whitespace();
        let mut field = || required(fields.next(), tag);
        match tag {
            "NAME" => name = Some(field()?.to_owned()),
            "ACC" => {
                accession = Some(field()?.to_owned());
                flags |= P7H_ACC;
            }
            "DESC" if !rest.is_empty() => {
                description = Some(rest.to_owned());
                flags |= P7H_DESC;
            }
            "LENG" => length = integer(field()?, tag)?,
            "ALPH" => {
                let value = field()?;
                let kind = if value.eq_ignore_ascii_case("amino") {
                    AlphabetType::Amino
                } else if value.eq_ignore_ascii_case("nucleic") {
                    AlphabetType::Dna
                } else {
                    return Err(format_error(format!("unrecognized alphabet {value}")));
                };
                alphabet = Some(Alphabet::new(kind)?);
            }
            "RF" | "CS" | "MAP" => {
                let flag = match tag {
                    "RF" => P7H_RF,
                    "CS" => P7H_CS,
                    _ => P7H_MAP,
                };
                if parse_hmm_yes_no(tag, field()?)? {
                    flags |= flag;
                }
            }
            "DATE" | "COM" => {
                field()?;
                if tag == "DATE" {
                    date = Some(rest.to_owned());
                } else {
                    log.push(rest.to_owned());
                }
            }
            "NSEQ" => nseq = integer(field()?, tag)?,
            "GA" | "TC" | "NC" => {
                let (index, flag) = match tag {
                    "GA" => (P7_GA1, P7H_GA),
                    "TC" => (P7_TC1, P7H_TC),
                    _ => (P7_NC1, P7H_NC),
                };
                cutoffs[index] = parse_cutoff_value(tag, field()?)?;
                cutoffs[index + 1] = parse_cutoff_value(tag, field()?)?;
                flags |= flag;
            }
            "NULE" => {
                let abc = required(alphabet.as_ref(), "ALPH before NULE")?;
                null.clear();
                for _ in 0..abc.k {
                    null.push(h2ascii2prob(field()?, (1.0 / abc.k as f64) as f32)?);
                }
            }
            "HMM" => break,
            _ => {}
        }
    }

    let abc = required(alphabet, "ALPH")?;
    let name = required(name, "NAME")?;
    if null.len() != abc.k {
        return Err(format_error("missing or malformed NULE line"));
    }
    if !(1..=MAX_HMM_MODEL_LENGTH).contains(&length) {
        return Err(format_error(format!("invalid model length {length}")));
    }
    let bg = Bg::new(&abc);
    // Allocate rows as they are read so a malformed length cannot force a
    // large allocation before any model data arrive.
    let mut hmm = Hmm::new(0, abc.abc_type, abc.k);
    hmm.name = name;
    hmm.acc = accession;
    hmm.desc = description;
    hmm.ctime = date;
    hmm.comlog = (!log.is_empty()).then(|| log.join("\n"));
    hmm.nseq = nseq;
    hmm.flags = flags;
    hmm.cutoff = cutoffs;
    hmm.rf = (flags & P7H_RF != 0).then(|| vec![b' ']);
    hmm.cs = (flags & P7H_CS != 0).then(|| vec![b' ']);
    hmm.map = (flags & P7H_MAP != 0).then(|| vec![0]);

    next_line(lines, "transition header")?;
    let begin = next_line(lines, "begin transitions")?;
    let mut fields = begin.split_whitespace();
    let mm = h2ascii2prob(required(fields.next(), "B->M1")?, 1.0)?;
    required(fields.next(), "second begin field")?;
    let md = h2ascii2prob(required(fields.next(), "B->D1")?, 1.0)?;
    hmm.t[0] = [mm, 0.0, md, 1.0, 0.0, 1.0, 0.0];
    hmm.ins[0].copy_from_slice(&bg.f[..abc.k]);
    for node in 1..=length {
        let matches = next_line(lines, "match emissions")?;
        let mut fields = matches.split_whitespace();
        if integer::<usize>(required(fields.next(), "match node")?, "match node")? != node {
            return Err(format_error(format!("expected match node {node}")));
        }
        let mut emissions = Vec::with_capacity(abc.k);
        for &frequency in &null {
            emissions.push(h2ascii2prob(
                required(fields.next(), "match emission")?,
                frequency,
            )?);
        }
        hmm.mat.push(emissions);
        if let Some(map) = hmm.map.as_mut() {
            map.push(integer(required(fields.next(), "node MAP")?, "node MAP")?);
        }

        // H3 uses its own insert emission model, and ignores H2 entry/exit scores.
        let insert = next_line(lines, "insert emissions")?;
        let rf = required(insert.split_whitespace().next(), "node RF")?.as_bytes()[0];
        if let Some(annotation) = hmm.rf.as_mut() {
            annotation.push(rf);
        }
        hmm.ins.push(bg.f[..abc.k].to_vec());

        let transitions = next_line(lines, "node transitions")?;
        let mut fields = transitions.split_whitespace();
        let cs = required(fields.next(), "node CS")?.as_bytes()[0];
        if let Some(annotation) = hmm.cs.as_mut() {
            annotation.push(cs);
        }
        let mut row = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0];
        if node < length {
            for probability in &mut row {
                *probability =
                    h2ascii2prob(required(fields.next(), "transition probability")?, 1.0)?;
            }
        }
        hmm.t.push(row);
    }
    if next_line(lines, "closing //")?.split_whitespace().next() != Some("//") {
        return Err(format_error("expected closing //"));
    }

    hmm.m = length;
    for annotation in [&mut hmm.rf, &mut hmm.cs].into_iter().flatten() {
        annotation.push(0);
    }
    // p7_hmm_Renormalize; the terminal row has valid H3 transitions already.
    for node in 0..=length {
        f_norm(&mut hmm.mat[node]);
        f_norm(&mut hmm.ins[node]);
        f_norm(&mut hmm.t[node][..3]);
        f_norm(&mut hmm.t[node][5..]);
        f_norm(&mut hmm.t[node][3..5]);
    }
    set_consensus(&mut hmm, &abc, None);
    simd_env::scoped(|| crate::calibrate::calibrate(&mut hmm, &abc, &bg)).map_err(format_error)?;
    Ok(hmm)
}

fn next_line<B: BufRead>(lines: &mut CappedLineReader<B>, field: &str) -> HmmerResult<String> {
    while let Some(line) = lines.next_line()? {
        let stripped = line.split('#').next().unwrap_or("").trim();
        if !stripped.is_empty() {
            return Ok(stripped.to_owned());
        }
    }
    Err(format_error(format!("unexpected end of file at {field}")))
}

fn h2ascii2prob(value: &str, null: f32) -> HmmerResult<f32> {
    if value.starts_with('*') {
        return Ok(0.0);
    }
    let value = integer::<i32>(value, "log-odds probability")?;
    Ok((f64::from(null) * c_exp_f64(f64::from(value) * 0.00069314718)) as f32)
}

fn integer<T: std::str::FromStr>(value: &str, field: &str) -> HmmerResult<T> {
    value
        .parse()
        .map_err(|_| format_error(format!("invalid {field} integer {value}")))
}

fn required<T>(value: Option<T>, field: &str) -> HmmerResult<T> {
    value.ok_or_else(|| format_error(format!("missing {field}")))
}

fn format_error(message: impl std::fmt::Display) -> HmmerError {
    HmmerError::Format(format!("HMMER2 ASCII: {message}"))
}
