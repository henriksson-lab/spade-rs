// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    ffi::{CString, OsString},
    fs::File,
    io,
    path::PathBuf,
};

use crate::{
    common::hmm::{
        hmmfile::HmmerLogsumScope,
        hmmmatcher::{HmmMatcher, HmmerConfig},
    },
    projects::spades_tools::{invalid_option, option_value},
};

use super::{fasta_reader::read_fasta, pathracer_seq_fs::parse_hmm_file, utils::Logger};

pub const USAGE: &str =
    "Usage: pathracer_align_kmers_test <sequence file> <HMM file> <k> -o <output prefix>";

pub struct Config {
    pub sequence_file: PathBuf,
    pub hmm_file: PathBuf,
    pub k: usize,
    pub output_prefix: OsString,
}

pub fn process_cmdline(mut args: impl Iterator<Item = OsString>) -> io::Result<Option<Config>> {
    let mut positional = Vec::new();
    let mut output_prefix = None;
    while let Some(arg) = args.next() {
        match arg.to_str() {
            Some("-h" | "--help") => return Ok(None),
            Some("-o" | "--output") => output_prefix = Some(option_value(&mut args, "--output")?),
            Some(flag) if flag.starts_with('-') => {
                return Err(invalid_option(format!("unknown option {flag}")));
            }
            _ => positional.push(arg),
        }
    }
    let [sequence_file, hmm_file, k] = positional.try_into().map_err(|_: Vec<OsString>| {
        invalid_option("expected sequence file, HMM file and k-mer size")
    })?;
    let k = k
        .to_str()
        .and_then(|value| value.parse().ok())
        .ok_or_else(|| invalid_option("invalid k-mer size"))?;
    let output_prefix = output_prefix.ok_or_else(|| invalid_option("missing --output"))?;
    Ok(Some(Config {
        sequence_file: sequence_file.into(),
        hmm_file: hmm_file.into(),
        k,
        output_prefix,
    }))
}

pub fn align_kmers_main(cfg: &Config) -> io::Result<()> {
    let logsum = HmmerLogsumScope::new()?;
    let logger = Logger::new(None, false)?;
    logsum.scoped(|| {
        logger.scoped(|| {
            let hmms = parse_hmm_file(&cfg.hmm_file)?;
            let sequences = read_fasta(&cfg.sequence_file)?;
            let hcfg = HmmerConfig::default();
            for hmm in hmms {
                let mut filename = cfg.output_prefix.clone();
                filename.push(hmm.name().to_string_lossy().as_ref());
                // The upstream diagnostic opens this file even when there are no hits.
                File::create(filename)?;
                for (id, (_, sequence)) in sequences.iter().enumerate() {
                    if sequence.contains(&b'X') {
                        path_log!("Stop-codon found, skipping the sequence");
                        continue;
                    }
                    let seq: Vec<_> = sequence.iter().copied().filter(|&ch| ch != b'-').collect();
                    if cfg.k > seq.len() {
                        continue;
                    }
                    let mut matcher = HmmMatcher::new_for_pathracer(&hmm, &hcfg)?;
                    let kmer_count = seq.len() - cfg.k + 1;
                    for i in 0..kmer_count {
                        let reference = CString::new(format!("seq_{id}_kmer_{i}"))?;
                        let kmer = CString::new(&seq[i..i + cfg.k])?;
                        matcher.match_sequence(&reference, &kmer, None)?;
                    }
                    matcher.summarize()?;
                    let count = matcher
                        .hits()
                        .filter(|hit| hit.reported() && hit.included())
                        .count();
                    path_log!("Hits: {count} over {kmer_count}");
                }
                path_log!("Best scores: []");
            }
            Ok(())
        })
    })
}
