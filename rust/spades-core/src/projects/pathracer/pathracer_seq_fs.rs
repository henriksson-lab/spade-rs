// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    collections::HashSet,
    ffi::{CString, OsString},
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    thread,
};

use crate::{
    common::{
        hmm::{
            hmmfile::{Hmm, HmmerLogsumScope, open_file_for_pathracer},
            hmmmatcher::{HmmMatcher, HmmerConfig},
        },
        io::reads::osequencestream::{DEFAULT_WRAP_WIDTH, write_wrapped},
        sequence::aa,
    },
    projects::spades_tools::{invalid_option, option_number, option_value},
};

use super::{
    cached_aa_cursor::CachedAACursorContext,
    fasta_reader::{FastaRecord, read_fasta, rev_comp},
    fees::fees_from_hmm,
    find_best_path::find_best_path,
    hmm_path_info::HmmPathInfo,
    path_utils::{EdgeCursor, check_cursor_symmetry, check_path_continuity, to_nucl_path},
    pathtree::path2string,
    restricted_cursor::{
        make_optimized_restricted_cursor_context, make_optimized_restricted_cursors,
    },
    stack_limit::stack_limit,
    string_cursor::StringCursor,
    utils::{Logger, compress_alignment, format_decimal},
};

pub const USAGE: &str = "Usage: pathracer-seq-fs <input HMM file> <input sequence file> \
-o <output directory> [--global | --local] [-r <indel rate>] [--top <N>] [--max-fs <N>] \
[-t <threads>] [-m <GB>] [--cutoff <score>] [--queries <names...>] \
[--exhaustive] [--sequences <IDs...>] [-q]\n\
HMMER options: --acc --noali -E -T --domE --domT -incE -incT -incdomE -incdomT \
--cut_ga --cut_nc --cut_tc --max --F1 --F2 --F3\n\
Developer options: --max-insertion-length --expand-coef --expand-const \
--no-top-score-filter --no-fast-forward";

pub struct PathracerSeqFsConfig {
    pub sequence_file: PathBuf,
    pub hmmfile: PathBuf,
    pub output_dir: PathBuf,
    pub threads: usize,
    pub top: usize,
    pub max_fs: usize,
    pub sequences: Vec<Vec<u8>>,
    pub queries: Vec<Vec<u8>>,
    pub expand_coef: f64,
    pub expand_const: i32,
    pub state_limits_coef: usize,
    pub local: bool,
    pub memory: usize,
    pub use_experimental_i_loop_processing: bool,
    pub max_insertion_length: usize,
    pub indel_rate: f64,
    pub cutoff: f64,
    pub hcfg: HmmerConfig,
    pub exhaustive: bool,
    pub quiet: bool,
}

impl Default for PathracerSeqFsConfig {
    fn default() -> Self {
        Self {
            sequence_file: PathBuf::new(),
            hmmfile: PathBuf::new(),
            output_dir: PathBuf::new(),
            threads: 16,
            top: 100,
            max_fs: 10,
            sequences: Vec::new(),
            queries: Vec::new(),
            expand_coef: 2.0,
            expand_const: 50,
            state_limits_coef: 1,
            local: false,
            memory: 100,
            use_experimental_i_loop_processing: true,
            max_insertion_length: 30,
            indel_rate: 0.05,
            cutoff: 0.7,
            hcfg: HmmerConfig::default(),
            exhaustive: false,
            quiet: false,
        }
    }
}

pub(super) fn parse_values<I: Iterator<Item = OsString>>(
    args: &mut std::iter::Peekable<I>,
    name: &str,
) -> io::Result<Vec<Vec<u8>>> {
    let mut values = Vec::new();
    while args
        .peek()
        .is_some_and(|argument| !argument.as_encoded_bytes().starts_with(b"-"))
    {
        values.push(option_value(args, name)?.into_encoded_bytes());
    }
    if values.is_empty() {
        return Err(invalid_option(format!("missing values for {name}")));
    }
    Ok(values)
}

pub(super) fn parse_hmmer_option(
    hcfg: &mut HmmerConfig,
    option: &str,
    args: &mut impl Iterator<Item = OsString>,
) -> io::Result<bool> {
    match option {
        "--acc" => hcfg.acc = 1,
        "--noali" => hcfg.noali = 1,
        "-E" => hcfg.e = option_number(args, option, ..)?,
        "-T" => hcfg.t = option_number(args, option, ..)?,
        "--domE" => hcfg.dom_e = option_number(args, option, ..)?,
        "--domT" => hcfg.dom_t = option_number(args, option, ..)?,
        "-incE" => hcfg.inc_e = option_number(args, option, ..)?,
        "-incT" => hcfg.inc_t = option_number(args, option, ..)?,
        "-incdomE" => hcfg.incdom_e = option_number(args, option, ..)?,
        "-incdomT" => hcfg.incdom_t = option_number(args, option, ..)?,
        "--cut_ga" => hcfg.cut_ga = 1,
        "--cut_nc" => hcfg.cut_nc = 1,
        "--cut_tc" => hcfg.cut_tc = 1,
        "--max" => hcfg.max = 1,
        "--F1" => hcfg.f1 = option_number(args, option, ..)?,
        "--F2" => hcfg.f2 = option_number(args, option, ..)?,
        "--F3" => hcfg.f3 = option_number(args, option, ..)?,
        _ => return Ok(false),
    }
    Ok(true)
}

pub fn process_cmdline_seq_fs(
    args: impl Iterator<Item = OsString>,
) -> io::Result<Option<PathracerSeqFsConfig>> {
    let mut args = args.peekable();
    let mut cfg = PathracerSeqFsConfig::default();
    while let Some(argument) = args.next() {
        let option = argument.to_str().unwrap_or_default();
        match option {
            "-h" | "--help" => return Ok(None),
            "--output" | "-o" => cfg.output_dir = option_value(&mut args, option)?.into(),
            "--global" => cfg.local = false,
            "--local" => cfg.local = true,
            "--indel-rate" | "-r" => cfg.indel_rate = option_number(&mut args, option, ..)?,
            "--top" => cfg.top = option_number(&mut args, option, ..)?,
            "--max-fs" => cfg.max_fs = option_number(&mut args, option, ..)?,
            "--threads" | "-t" => cfg.threads = option_number(&mut args, option, 1..)?,
            "--memory" | "-m" => cfg.memory = option_number(&mut args, option, ..)?,
            "--cutoff" => cfg.cutoff = option_number(&mut args, option, ..)?,
            "--queries" => cfg.queries.extend(parse_values(&mut args, option)?),
            "--sequences" => cfg.sequences.extend(parse_values(&mut args, option)?),
            "--exhaustive" => cfg.exhaustive = true,
            "--quiet" | "-q" => cfg.quiet = true,
            "--max-insertion-length" => {
                cfg.max_insertion_length = option_number(&mut args, option, ..)?
            }
            "--expand-coef" => cfg.expand_coef = option_number(&mut args, option, ..)?,
            "--expand-const" => cfg.expand_const = option_number(&mut args, option, ..)?,
            "--no-top-score-filter" => cfg.state_limits_coef = 100_500,
            "--no-fast-forward" => cfg.use_experimental_i_loop_processing = false,
            _ if parse_hmmer_option(&mut cfg.hcfg, option, &mut args)? => {}
            _ if argument.as_encoded_bytes().starts_with(b"-") => {
                return Err(invalid_option(format!("unknown option {option}")));
            }
            _ if cfg.hmmfile.as_os_str().is_empty() => cfg.hmmfile = argument.into(),
            _ if cfg.sequence_file.as_os_str().is_empty() => cfg.sequence_file = argument.into(),
            _ => {
                return Err(invalid_option(format!(
                    "unexpected argument {}",
                    argument.to_string_lossy()
                )));
            }
        }
    }
    if [&cfg.hmmfile, &cfg.sequence_file, &cfg.output_dir]
        .iter()
        .any(|path| path.as_os_str().is_empty())
    {
        return Err(invalid_option(
            "input HMM, input sequence and output directory are required",
        ));
    }
    Ok(Some(cfg))
}

pub fn parse_hmm_file(filename: &Path) -> io::Result<Vec<Hmm>> {
    let mut file = open_file_for_pathracer(filename)?;
    let mut models = Vec::new();
    while let Some(hmm) = file.read()? {
        models.push(hmm);
    }
    if models.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "HMM file contains no models",
        ));
    }
    Ok(models)
}

pub fn max_bitscore(sequence: &[u8], matcher: &mut HmmMatcher<'_>) -> io::Result<f32> {
    matcher.reset()?;
    matcher.match_sequence(c"seq", &CString::new(sequence)?, None)?;
    matcher.summarize()?;
    let mut bitscore = f32::NEG_INFINITY;
    for hit in matcher
        .hits()
        .filter(|hit| hit.reported() && hit.included())
    {
        for domain in hit.domains() {
            bitscore = bitscore.max(domain.bitscore());
        }
    }
    Ok(bitscore)
}

fn split_seq<'a>(sequence: &'a [u8], delims: &[u8]) -> Vec<&'a [u8]> {
    let mut start = 0;
    let mut result = Vec::new();
    for (i, c) in sequence.iter().enumerate() {
        if i > start && delims.contains(c) {
            result.push(&sequence[start..i]);
            start = i + 1;
        }
    }
    if start < sequence.len() {
        result.push(&sequence[start..]);
    }
    result
}

fn max_bitscores(sequences: &[&[u8]], matcher: &mut HmmMatcher<'_>) -> io::Result<Vec<f32>> {
    sequences
        .iter()
        .map(|sequence| max_bitscore(sequence, matcher))
        .collect()
}

pub type PathAlnInfo = Vec<(usize, (i32, i32))>;

pub fn get_overhangs(
    matcher: &HmmMatcher<'_>,
    sequence_length: impl Fn(usize) -> usize,
    hmm: &Hmm,
) -> io::Result<PathAlnInfo> {
    let mut matches = Vec::new();
    for hit in matcher
        .hits()
        .filter(|hit| hit.reported() && hit.included())
    {
        let name = hit.name().to_string_lossy();
        let (id, shift) = match name.split_once('/') {
            Some((id, shift)) if hmm.is_amino() => (id, shift.parse::<i32>().ok()),
            None if !hmm.is_amino() => (name.as_ref(), Some(0)),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid HMM seed name",
                ));
            }
        };
        let Some((id, shift)) = id
            .parse::<usize>()
            .ok()
            .zip(shift.filter(|value| (0..3).contains(value)))
        else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid HMM seed identifier",
            ));
        };
        let len = sequence_length(id);
        for domain in hit.domains() {
            let (seq_first, seq_last) = domain.seqpos();
            let (hmm_first, hmm_last) = domain.hmmpos();
            let mut right = domain.model_len() - hmm_last - (domain.target_len() - seq_last) as i32;
            let mut left = hmm_first - seq_first as i32;
            if hmm.is_amino() {
                left = left * 3 - shift;
                right = right * 3 - ((len - shift as usize) % 3) as i32;
            }
            matches.push((id, (left, right)));
        }
    }
    Ok(matches)
}

pub(super) fn match_frames(
    matcher: &mut HmmMatcher<'_>,
    id: &str,
    sequence: &[u8],
) -> io::Result<()> {
    for shift in 0..3 {
        let reference = CString::new(format!("{id}/{shift}"))?;
        let translated = CString::new(aa::translate(sequence.get(shift..).unwrap_or_default()))?;
        matcher.match_sequence(&reference, &translated, None)?;
    }
    Ok(())
}

pub(super) fn create_output_dir(path: &Path) -> io::Result<bool> {
    match fs::create_dir(path) {
        Ok(()) => Ok(true),
        Err(error) if error.kind() == io::ErrorKind::AlreadyExists && path.is_dir() => Ok(false),
        Err(error) => Err(error),
    }
}

pub fn align_fs(cfg: &PathracerSeqFsConfig) -> io::Result<()> {
    let logsum = HmmerLogsumScope::new()?;
    let created = create_output_dir(&cfg.output_dir)?;
    let logger = Logger::new(
        Some(&cfg.output_dir.join("pathracer-seq-fs.log")),
        cfg.quiet,
    )?;
    logsum.scoped(|| {
        logger.scoped(|| {
            if !created {
                path_log!("Output directory exists: {}", cfg.output_dir.display());
            }
            path_log!("Sequence HMM aligning engine");
            if let Ok(limit) = stack_limit() {
                let limit = if limit == usize::MAX {
                    "UNLIMITED".into()
                } else {
                    limit.to_string()
                };
                path_log!("Soft stack limit: {limit}");
            }
            path_log!("Process ID: {}", std::process::id());

            let mut hmms = parse_hmm_file(&cfg.hmmfile)?;
            let all_seqs = read_fasta(&cfg.sequence_file)?;
            path_log!("Total {} input sequences", all_seqs.len());
            let selected: HashSet<_> = cfg.sequences.iter().map(Vec::as_slice).collect();
            let mut sequences = Vec::new();
            for (id, seq) in all_seqs {
                if !selected.is_empty() && !selected.contains(id.as_slice()) {
                    continue;
                }
                let reverse = rev_comp(&seq);
                if reverse != seq {
                    let mut reverse_id = id.clone();
                    reverse_id.push(b'\'');
                    sequences.push((id, seq));
                    sequences.push((reverse_id, reverse));
                } else {
                    sequences.push((id, seq));
                }
            }
            let queries: HashSet<_> = cfg.queries.iter().map(Vec::as_slice).collect();
            hmms.retain(|hmm| queries.is_empty() || queries.contains(hmm.name().to_bytes()));
            let mut hcfg = cfg.hcfg;
            hcfg.z = 3 * sequences.len();
            let chunk_size = hmms.len().div_ceil(cfg.threads.max(1)).max(1);
            let sequences = &sequences;
            thread::scope(|scope| {
                let workers: Vec<_> = hmms
                    .chunks_mut(chunk_size)
                    .map(|models| {
                        let logger = &logger;
                        let logsum = &logsum;
                        scope.spawn(move || {
                            logsum.scoped(|| {
                                logger.scoped(|| {
                                    for hmm in models {
                                        align_fs_model(hmm, sequences, cfg, &hcfg)?;
                                    }
                                    Ok::<_, io::Error>(())
                                })
                            })
                        })
                    })
                    .collect();
                for worker in workers {
                    worker
                        .join()
                        .map_err(|_| io::Error::other("PathRacer worker panicked"))??;
                }
                Ok::<_, io::Error>(())
            })?;
            path_log!("Pathracer successfully finished! Thanks for flying us!");
            Ok(())
        })
    })
}

fn align_fs_model(
    hmm: &Hmm,
    sequences: &[FastaRecord],
    cfg: &PathracerSeqFsConfig,
    hcfg: &HmmerConfig,
) -> io::Result<()> {
    let mut fees = fees_from_hmm(hmm, 0.0)?;
    if !fees.is_proteomic() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "frameshift mode requires an amino-acid HMM",
        ));
    }
    fees.state_limits.l25 = 1_000_000 * cfg.state_limits_coef;
    fees.state_limits.l100 = 50_000 * cfg.state_limits_coef;
    fees.state_limits.l500 = 10_000 * cfg.state_limits_coef;
    fees.max_insertion_length = cfg.max_insertion_length;
    fees.local = cfg.local;
    fees.use_experimental_i_loop_processing = cfg.use_experimental_i_loop_processing;
    fees.frame_shift_cost = fees.all_matches_score() / fees.m as f64 / cfg.indel_rate / 3.0;
    fees.minimal_match_length = 0;

    let name = hmm.name().to_string_lossy();
    path_log!("Query:         {name}  [M={}]", fees.m);
    if let Some(acc) = hmm.acc() {
        path_log!("Accession:     {}", acc.to_string_lossy());
    }
    if let Some(desc) = hmm.desc() {
        path_log!("Description:   {}", desc.to_string_lossy());
    }

    let seq_path = cfg.output_dir.join(format!("{name}.seqs.fa"));
    let nuc_path = cfg.output_dir.join(format!("{name}.nucs.fa"));
    let mut output_seq = BufWriter::new(File::create(&seq_path)?);
    let mut output_nuc = BufWriter::new(File::create(&nuc_path)?);
    let mut found = false;
    let mut matcher = HmmMatcher::new_for_pathracer(hmm, hcfg)?;
    for (j, (id, seq)) in sequences.iter().enumerate() {
        matcher.reset_top_hits()?;
        match_frames(&mut matcher, &j.to_string(), seq)?;
        matcher.summarize()?;
        let overs = get_overhangs(&matcher, |i| sequences[i].1.len(), hmm)?;
        let mut indices = HashSet::new();
        for &(_, (left, right)) in &overs {
            let left = left + cfg.expand_const;
            let right = right + cfg.expand_const;
            let start = (-left.min(0)) as usize;
            let finish = seq.len().saturating_sub((-right.min(0)) as usize);
            path_log!("Overhangs: {left} {right}");
            path_log!("START {start} FINISH {finish}");
            indices.extend(start..finish);
        }
        let mut indices: Vec<_> = indices.into_iter().collect();
        indices.sort_unstable();
        let mut cursors: Vec<_> = indices.into_iter().map(StringCursor::new).collect();
        if cfg.exhaustive {
            cursors.extend((0..seq.len()).map(StringCursor::new));
        }
        if cursors.is_empty() {
            continue;
        }

        let id = String::from_utf8_lossy(id);
        path_log!("Sequence: {id}, seed hits: {}", overs.len());
        let cursor_set = cursors.iter().copied().collect();
        let context = make_optimized_restricted_cursor_context(&cursor_set, seq);
        let restricted = make_optimized_restricted_cursors(&cursors);
        let cached = CachedAACursorContext::new(&restricted, &context);
        let all_cursors = cached.cursors();
        assert!(
            all_cursors
                .iter()
                .all(|&cursor| check_cursor_symmetry(cursor, &cached))
        );
        let result = find_best_path(&fees, &all_cursors, &cached);

        path_log!("Extracting top paths");
        let top_paths = result.top_k(&cached, cfg.top, 0.0);
        path_log!("Total {} paths extracted", top_paths.len());
        if !top_paths.is_empty() {
            path_log!(
                "Best score in the current component: {}",
                result.best_score()
            );
            path_log!("Best sequence in the current component");
            path_log!("{}", String::from_utf8_lossy(&top_paths.str(0, &cached)));
            path_log!(
                "Alignment: {}",
                compress_alignment(&top_paths.alignment(0, &fees, &cached), true)
            );
        }
        for annotate in top_paths {
            let seq = annotate.str(&cached);
            if seq.len() < fees.minimal_match_length {
                continue;
            }
            let unpacked = cached.unpack_path(&annotate.path, &restricted);
            let alignment = compress_alignment(&annotate.alignment(&fees, &cached), true);
            let nucl_path = to_nucl_path(&unpacked, &context);
            assert!(check_path_continuity(&nucl_path, &context));
            let info = HmmPathInfo::new(
                name.to_string(),
                annotate.score,
                seq,
                path2string(&nucl_path, &context),
                Vec::new(),
                alignment,
                "NA".into(),
                nucl_path[0].position(),
            );
            let subseqs = split_seq(&info.seq, b"=-");
            let max_subscore = max_bitscores(&subseqs, &mut matcher)?
                .into_iter()
                .fold(f32::NEG_INFINITY, f32::max);
            let bitscore = max_bitscore(&subseqs.concat(), &mut matcher)?;
            let nindels = subseqs
                .len()
                .checked_sub(1)
                .expect("empty PathRacer sequence");
            if nindels > cfg.max_fs {
                continue;
            }
            let ga = f64::from(hmm.ga_cutoff(cfg.local));
            let cutoff = if cfg.cutoff == -1.0 {
                (1.0 - nindels as f64 / fees.m as f64 * 15.0) * ga
            } else if cfg.cutoff <= 1.0 {
                cfg.cutoff * ga
            } else {
                cfg.cutoff
            };
            if f64::from(bitscore) < cutoff {
                continue;
            }
            let header = format!(
                ">Score={}|Bitscore={}|PartialBitscore={}|Seq={id}|Position={}|Frameshifts={nindels}|Alignment={}",
                format_decimal(info.score),
                format_decimal(f64::from(bitscore)),
                format_decimal(f64::from(max_subscore)),
                info.pos,
                info.alignment,
            );
            writeln!(output_seq, "{header}")?;
            write_wrapped(&info.seq, &mut output_seq, DEFAULT_WRAP_WIDTH)?;
            writeln!(output_nuc, "{header}")?;
            write_wrapped(&info.nuc_seq, &mut output_nuc, DEFAULT_WRAP_WIDTH)?;
            found = true;
        }
    }
    output_seq.flush()?;
    output_nuc.flush()?;
    drop(output_seq);
    drop(output_nuc);
    if !found {
        fs::remove_file(seq_path)?;
        fs::remove_file(nuc_path)?;
    }
    Ok(())
}
