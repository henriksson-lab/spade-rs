// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::{eprintln, inherit};

use std::{
    ffi::CString,
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::Path,
    sync::Mutex,
    thread,
};

use crate::common::{
    assembly_graph::paths::{
        bidirectional_path_container::PathContainer,
        bidirectional_path_io::io_support::{ScaffoldBreaker, ScaffoldSequenceMaker},
    },
    hmm::{
        hmmfile::{Alphabet, FastaFile, Hmm, HmmSequenceBuilder, ScoreSystem, open_file},
        hmmmatcher::{HmmMatcher, HmmerConfig},
    },
    io::reads::osequencestream::FastaWriter,
    pipeline::graph_pack::GraphPack,
    sequence::aa,
};

#[derive(Clone, Debug)]
pub struct AlnInfo {
    pub name: String,
    pub domain_type: String,
    pub desc: String,
    pub posl: u32,
    pub posr: u32,
    pub seq: Vec<u8>,
}

pub type ContigAlnInfo = Vec<AlnInfo>;

struct Contig {
    id: u64,
    seq: Vec<u8>,
}

struct MatchOutput {
    writer: BufWriter<File>,
    alignments: ContigAlnInfo,
}

fn match_contigs_internal(
    matcher: &mut HmmMatcher<'_>,
    contig: &Contig,
    domain_type: &str,
    desc: &str,
    model_length: usize,
    is_amino: bool,
    k: usize,
    result: &mut ContigAlnInfo,
    output: &Mutex<MatchOutput>,
) -> io::Result<()> {
    for shift in 0..if is_amino { 3 } else { 1 } {
        let name = CString::new(format!("{}_{shift}", contig.id)).expect("numeric contig ID");
        let sequence = if is_amino {
            aa::translate(contig.seq.get(shift..).unwrap_or_default()).into_bytes()
        } else {
            contig.seq.clone()
        };
        let sequence = CString::new(sequence)
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
        matcher.match_sequence(&name, &sequence, None)?;
    }
    matcher.summarize()?;

    for hit in matcher.hits() {
        if !hit.reported() || !hit.included() {
            continue;
        }
        let name = hit.name().to_string_lossy();
        let (_, shift) = name
            .rsplit_once('_')
            .ok_or_else(|| io::Error::other("missing reading frame in HMMER hit"))?;
        let shift: usize = shift.parse().map_err(io::Error::other)?;
        let scale = if is_amino { 3 } else { 1 };
        for domain in hit.domains() {
            let (hmm_from, hmm_to) = domain.hmmpos();
            let hmm_span = usize::try_from(hmm_to - hmm_from).unwrap_or_default();
            if hmm_span < model_length / 10 {
                continue;
            }

            let (seq_from, seq_to) = domain.seqpos();
            let from = usize::try_from(seq_from).map_err(io::Error::other)? * scale + shift;
            let to = usize::try_from(seq_to).map_err(io::Error::other)? * scale + shift;
            let length = to.saturating_sub(from).max(k + 1);
            let end = from.saturating_add(length).min(contig.seq.len());
            let seq = contig
                .seq
                .get(from..end)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "HMMER hit starts beyond its contig",
                    )
                })?
                .to_vec();
            FastaWriter::write_named(
                &mut output.lock().expect("HMMER output lock poisoned").writer,
                name.as_bytes(),
                &contig.seq,
            )?;
            result.push(AlnInfo {
                name: name.to_string(),
                domain_type: domain_type.to_owned(),
                desc: desc.to_owned(),
                posl: u32::try_from(from).map_err(io::Error::other)?,
                posr: u32::try_from(to).map_err(io::Error::other)?,
                seq,
            });
        }
    }
    matcher.reset_top_hits()
}

fn match_contigs(
    contigs: &[Contig],
    model: &Hmm,
    config: &HmmerConfig,
    k: usize,
    output: &Mutex<MatchOutput>,
) -> io::Result<ContigAlnInfo> {
    let name = model.name().to_string_lossy();
    let desc = model
        .desc()
        .map(|value| value.to_string_lossy())
        .unwrap_or_default();
    let mut matcher = HmmMatcher::new(model, config)?;
    let mut matches = Vec::new();
    let model_length = model.length();
    let is_amino = model.is_amino();
    for contig in contigs {
        match_contigs_internal(
            &mut matcher,
            contig,
            &name,
            &desc,
            model_length,
            is_amino,
            k,
            &mut matches,
            output,
        )?;
    }
    Ok(matches)
}

fn parse_hmm_file(models: &mut Vec<Hmm>, filename: &Path) -> io::Result<()> {
    let mut file = open_file(filename)?;
    while let Some(model) = file
        .read()
        .map_err(|error| io::Error::new(error.kind(), format!("{}: {error}", filename.display())))?
    {
        models.push(model);
    }
    Ok(())
}

fn parse_fasta_file(models: &mut Vec<Hmm>, filename: &Path, alphabet: Alphabet) -> io::Result<()> {
    let builder = HmmSequenceBuilder::new(alphabet, ScoreSystem::Default, 0.1, 0.4)?;
    let mut file = FastaFile::open(filename)?;
    while let Some(mut sequence) = file.read(&builder)? {
        let label = if alphabet == Alphabet::Amino {
            "AA"
        } else {
            "DNA"
        };
        eprintln!(
            "Converting {label} sequence {}, len: {}",
            sequence.name().to_string_lossy(),
            sequence.length(),
        );
        models.push(builder.from_sequence(&mut sequence)?);
    }
    Ok(())
}

#[derive(Default)]
pub struct DomainMatcher;

impl DomainMatcher {
    pub fn match_domains(
        &self,
        pack: &GraphPack,
        hmm_set: &str,
        output_dir: &Path,
    ) -> io::Result<ContigAlnInfo> {
        let tmp_dir = output_dir.join("temp_anti");
        match fs::symlink_metadata(&tmp_dir) {
            Ok(metadata) if metadata.is_dir() => fs::remove_dir_all(&tmp_dir)?,
            Ok(_) => fs::remove_file(&tmp_dir)?,
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error),
        }
        fs::create_dir_all(tmp_dir)?;
        fs::create_dir_all(output_dir.join("bgc_in_gfa"))?;

        let graph = &pack.graph;
        let mut broken = PathContainer::new();
        ScaffoldBreaker::new(pack.k() as i32).break_paths(
            graph,
            &pack.exspander_paths,
            &mut broken,
        );
        let sequence_maker = ScaffoldSequenceMaker::new(graph);
        let contigs: Vec<_> = broken
            .iter()
            .flat_map(|(path, conjugate)| [path, conjugate])
            .filter(|path| path.length() > 0)
            .map(|path| Contig {
                id: path.get_id(),
                seq: sequence_maker.make_sequence(path),
            })
            .collect();
        let output = Mutex::new(MatchOutput {
            writer: BufWriter::new(File::create(output_dir.join("restricted_edges.fasta"))?),
            alignments: Vec::new(),
        });

        let mut config = HmmerConfig {
            cut_ga: 1,
            z: 3 * broken.size(),
            ..HmmerConfig::default()
        };
        let mut models = Vec::new();
        for filename in hmm_set
            .split([',', ';'])
            .filter(|filename| !filename.is_empty())
        {
            let path = Path::new(filename);
            if filename.ends_with(".aa") || filename.ends_with(".aa.gz") {
                parse_fasta_file(&mut models, path, Alphabet::Amino)?;
                config.e = 0.01;
                config.dom_e = 0.01;
            } else if [".fa", ".fa.gz", ".fna", ".fna.gz"]
                .iter()
                .any(|suffix| filename.ends_with(*suffix))
            {
                parse_fasta_file(&mut models, path, Alphabet::Dna)?;
                config.e = 0.01;
                config.dom_e = 0.01;
            } else {
                parse_hmm_file(&mut models, path)?;
            }
        }

        let k = pack.k() as usize;
        let match_models = |models: &mut [Hmm]| -> io::Result<()> {
            for model in models {
                let name = model.name().to_string_lossy();
                {
                    let _output = output.lock().expect("HMMER output lock poisoned");
                    eprintln!("Matching contigs with {name}");
                }
                let found = match_contigs(&contigs, model, &config, k, &output)?;
                // Native appends each model's result in the same critical section as its log.
                let mut output = output.lock().expect("HMMER output lock poisoned");
                eprintln!("Matches for '{name}': {}", found.len());
                output.alignments.extend(found);
            }
            Ok(())
        };

        // The default OpenMP static schedule gives the first workers one extra model each.
        let workers = pack.options().nthreads.clamp(1, models.len().max(1));
        let models_per_worker = models.len() / workers;
        let extra_models = models.len() % workers;
        let (first, rest) = models.split_at_mut(models_per_worker + usize::from(extra_models > 0));
        thread::scope(|scope| {
            let mut jobs = Vec::with_capacity(workers - 1);
            let mut remaining = rest;
            for worker in 1..workers {
                let count = models_per_worker + usize::from(worker < extra_models);
                let (assigned, rest) = std::mem::take(&mut remaining).split_at_mut(count);
                remaining = rest;
                let match_models = &match_models;
                jobs.push(scope.spawn(inherit(move || match_models(assigned))));
            }
            let mut result = match_models(first);
            for job in jobs {
                result = result.and(job.join().expect("HMMER search worker panicked"));
            }
            result
        })?;
        let mut output = output.into_inner().expect("HMMER output lock poisoned");
        output.writer.flush()?;
        eprintln!("Total domain matches: {}", output.alignments.len());
        Ok(output.alignments)
    }
}
