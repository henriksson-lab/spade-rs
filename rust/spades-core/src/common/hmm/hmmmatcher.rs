// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    ffi::{CStr, CString, c_int},
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

use hmmer_pure_rs::{
    bg::Bg,
    hmm::{CUTOFF_UNSET, P7_GA1, P7_GA2, P7_NC1, P7_NC2, P7_TC1, P7_TC2},
    pipeline::{BitCutoff, Pipeline, ZSetBy},
    profile::{Profile, SearchMode},
    report,
    simd::oprofile::OProfile,
    tophits::{Hit as HmmHit, P7_IS_INCLUDED, P7_IS_NEW, P7_IS_REPORTED, TopHits},
    util::simd_env,
};

use super::hmmfile::{Hmm, digitize, failure, initialize};

#[repr(C)]
#[derive(Clone, Copy)]
pub struct HmmerConfig {
    pub acc: c_int,
    pub noali: c_int,
    pub e: f64,
    pub t: f64,
    pub dom_e: f64,
    pub dom_t: f64,
    pub inc_e: f64,
    pub inc_t: f64,
    pub incdom_e: f64,
    pub incdom_t: f64,
    pub cut_ga: c_int,
    pub cut_nc: c_int,
    pub cut_tc: c_int,
    pub z: usize,
    pub max: c_int,
    pub f1: f64,
    pub f2: f64,
    pub f3: f64,
    pub nobias: c_int,
}

impl Default for HmmerConfig {
    fn default() -> Self {
        Self {
            acc: 0,
            noali: 0,
            e: 10.0,
            t: 0.0,
            dom_e: 10.0,
            dom_t: 0.0,
            inc_e: 0.01,
            inc_t: 0.0,
            incdom_e: 0.01,
            incdom_t: 0.0,
            cut_ga: 0,
            cut_nc: 0,
            cut_tc: 0,
            z: 0,
            max: 0,
            f1: 0.02,
            f2: 1e-3,
            f3: 1e-5,
            nobias: 0,
        }
    }
}

#[repr(C)]
pub struct Domain {
    seq_from: i64,
    seq_to: i64,
    hmm_from: c_int,
    hmm_to: c_int,
    reported: c_int,
    included: c_int,
    bitscore: f32,
    oasc: f32,
    ln_p: f64,
    env_from: i64,
    env_to: i64,
    target_len: i64,
    model_len: c_int,
}

#[repr(i32)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HmmerTableFormat {
    Targets,
    Domains,
    Xfam,
}

pub struct HmmMatcher<'m> {
    model: &'m Hmm,
    profile: Profile,
    optimized: OProfile,
    background: Bg,
    pipeline: Pipeline,
    hits: TopHits,
    show_accessions: bool,
    show_alignments: bool,
    residues: u64,
}

impl<'m> HmmMatcher<'m> {
    pub fn new(model: &'m Hmm, config: &HmmerConfig) -> io::Result<Self> {
        initialize();
        Self::new_for_pathracer(model, config)
    }

    pub(crate) fn new_for_pathracer(model: &'m Hmm, config: &HmmerConfig) -> io::Result<Self> {
        let mut background = Bg::new(&model.alphabet);
        let profile = Profile::from_hmm(&model.model, &background, 100, SearchMode::LocalMultihit)
            .map_err(|error| failure(error, "configuring model matcher"))?;
        let optimized = OProfile::convert(&profile)
            .map_err(|error| failure(error, "optimizing model matcher"))?;
        let mut pipeline = Pipeline::new();
        pipeline.disable_reseeding();
        configure_thresholds(&mut pipeline, config, model);
        pipeline.new_model(&profile);
        if pipeline.do_biasfilter {
            background.set_filter(model.length(), &model.model.compo[..model.alphabet_size()]);
        }
        Ok(Self {
            model,
            profile,
            optimized,
            background,
            pipeline,
            hits: TopHits::new(),
            show_accessions: config.acc != 0,
            show_alignments: config.noali == 0,
            residues: 0,
        })
    }

    pub fn match_sequence(
        &mut self,
        name: &CStr,
        sequence: &CStr,
        desc: Option<&CStr>,
    ) -> io::Result<()> {
        let sequence = digitize(name, sequence, desc, &self.model.alphabet)?;
        self.residues += sequence.n as u64;
        let targets = self.pipeline.n_targets + 1;
        if self.pipeline.z_setby == ZSetBy::Ntargets {
            self.pipeline.z = targets as f64;
        }
        self.background.set_length(sequence.n);
        let result = simd_env::scoped(|| {
            self.pipeline.run(
                &mut self.profile,
                &mut self.optimized,
                &self.background,
                &self.model.model,
                &sequence,
                &mut self.hits,
            )
        });
        // Native p7_pli_NewSeq counts even empty targets and precedes scoring.
        self.pipeline.n_targets = targets;
        if result.map_err(|error| failure(error, "matching sequence"))? {
            self.hits
                .hits
                .last_mut()
                .expect("pipeline stored a hit")
                .flags &= !P7_IS_NEW;
        }
        Ok(())
    }

    pub fn reset(&mut self) -> io::Result<()> {
        self.reset_top_hits()
    }

    pub fn reset_top_hits(&mut self) -> io::Result<()> {
        self.hits = TopHits::new();
        Ok(())
    }

    pub fn summarize(&mut self) -> io::Result<()> {
        self.hits.sort_by_sortkey();
        self.hits.threshold_sequence_search(&mut self.pipeline);
        Ok(())
    }

    pub fn write_tabular(&mut self, path: &Path, format: HmmerTableFormat) -> io::Result<()> {
        let mut file = BufWriter::new(File::create(path)?);
        let name = &self.model.model.name;
        let accession = self.model.model.acc.as_deref();
        let z = self.pipeline.z;
        let domz = self.pipeline.domz;
        match format {
            HmmerTableFormat::Targets => {
                report::write_tblout(&mut file, name, accession, &self.hits, z, true)
            }
            HmmerTableFormat::Domains => report::write_domtblout(
                &mut file,
                name,
                accession,
                self.model.length(),
                &self.hits,
                z,
                domz,
                true,
            ),
            HmmerTableFormat::Xfam => report::write_pfamtblout_with_pipeline(
                &mut file,
                name,
                accession,
                self.model.length(),
                &self.hits,
                &self.pipeline,
                z,
                domz,
            ),
        }?;
        file.flush()
    }

    pub fn write_debug_stdout(&mut self) -> io::Result<()> {
        let mut stdout = io::stdout().lock();
        let model = &self.model.model;
        report::write_standard_stdout_tables(
            &mut stdout,
            &self.hits,
            &model.name,
            model.acc.as_deref().unwrap_or(""),
            model.m,
            model.cs.as_deref(),
            self.pipeline.z,
            self.pipeline.domz,
            120,
            self.show_accessions,
            !self.show_alignments,
            false,
        )?;
        report::write_search_pipeline_statistics(
            &mut stdout,
            &self.pipeline,
            model.m,
            self.residues,
        )?;
        stdout.flush()
    }

    pub fn hits(&self) -> impl ExactSizeIterator<Item = Hit<'_>> {
        self.hits.hits.iter().map(|raw| Hit {
            raw,
            model_len: self.model.length() as c_int,
            name: CString::new(raw.name.as_bytes()).expect("sequence name is a C string"),
            accession: CString::new(raw.acc.as_bytes()).expect("sequence accession is a C string"),
            description: CString::new(raw.desc.as_bytes())
                .expect("sequence description is a C string"),
        })
    }
}

fn configure_thresholds(pipeline: &mut Pipeline, config: &HmmerConfig, model: &Hmm) {
    pipeline.e_value_threshold = config.e;
    pipeline.dom_e_value_threshold = config.dom_e;
    pipeline.inc_e = config.inc_e;
    pipeline.inc_dome = config.incdom_e;
    pipeline.t = (config.t > 0.0).then_some(config.t);
    pipeline.dom_t = (config.dom_t > 0.0).then_some(config.dom_t);
    pipeline.inc_t = (config.inc_t > 0.0).then_some(config.inc_t);
    pipeline.inc_dom_t = (config.incdom_t > 0.0).then_some(config.incdom_t);
    pipeline.by_e = config.t <= 0.0;
    pipeline.dom_by_e = config.dom_t <= 0.0;
    pipeline.inc_by_e = config.inc_t <= 0.0;
    pipeline.incdom_by_e = config.incdom_t <= 0.0;
    let cutoff = if config.cut_tc != 0 {
        Some((BitCutoff::TC, P7_TC1, P7_TC2))
    } else if config.cut_nc != 0 {
        Some((BitCutoff::NC, P7_NC1, P7_NC2))
    } else if config.cut_ga != 0 {
        Some((BitCutoff::GA, P7_GA1, P7_GA2))
    } else {
        None
    };
    if let Some((kind, target, domain)) = cutoff {
        pipeline.use_bit_cutoffs = kind;
        let cutoffs = &model.model.cutoff;
        // The native bridge keeps the initial zero thresholds when a
        // sequence-built model lacks the requested annotation.
        let (target, domain) = if cutoffs[target] == CUTOFF_UNSET {
            (0.0, 0.0)
        } else {
            (f64::from(cutoffs[target]), f64::from(cutoffs[domain]))
        };
        pipeline.t = Some(target);
        pipeline.inc_t = Some(target);
        pipeline.dom_t = Some(domain);
        pipeline.inc_dom_t = Some(domain);
        pipeline.by_e = false;
        pipeline.dom_by_e = false;
        pipeline.inc_by_e = false;
        pipeline.incdom_by_e = false;
    }
    if config.z > 0 {
        pipeline.z = config.z as f64;
        pipeline.domz = config.z as f64;
        pipeline.z_setby = ZSetBy::Option;
        pipeline.domz_setby = ZSetBy::Option;
    }
    let filter_threshold = |f| if 1.0 < f { 1.0 } else { f };
    pipeline.f1 = filter_threshold(config.f1);
    pipeline.f2 = filter_threshold(config.f2);
    // The pinned bridge assigns F3 from F2.
    pipeline.f3 = pipeline.f2;
    if config.max != 0 {
        pipeline.do_max = true;
        pipeline.do_biasfilter = false;
        pipeline.f1 = 1.0;
        pipeline.f2 = 1.0;
        pipeline.f3 = 1.0;
    }
}

pub struct Hit<'a> {
    raw: &'a HmmHit,
    model_len: c_int,
    name: CString,
    accession: CString,
    description: CString,
}

impl Hit<'_> {
    pub fn name(&self) -> &CStr {
        &self.name
    }

    pub fn acc(&self) -> Option<&CStr> {
        (!self.accession.is_empty()).then_some(self.accession.as_c_str())
    }

    pub fn desc(&self) -> Option<&CStr> {
        (!self.description.is_empty()).then_some(self.description.as_c_str())
    }

    pub fn score(&self) -> f32 {
        self.raw.score
    }
    pub fn ln_p(&self) -> f64 {
        self.raw.lnp
    }
    pub fn ndom(&self) -> usize {
        self.raw.dcl.len()
    }
    pub fn flags(&self) -> u32 {
        // The Rust dependency assigns these two bits in the opposite order.
        (self.raw.flags & !(P7_IS_INCLUDED | P7_IS_REPORTED))
            | u32::from(self.included())
            | (u32::from(self.reported()) << 1)
    }
    pub fn reported(&self) -> bool {
        self.raw.flags & P7_IS_REPORTED != 0
    }
    pub fn included(&self) -> bool {
        self.raw.flags & P7_IS_INCLUDED != 0
    }

    pub fn domains(&self) -> impl ExactSizeIterator<Item = Domain> + '_ {
        self.raw.dcl.iter().map(|raw| {
            let alignment = raw.ad.as_ref().expect("matcher retains domain alignments");
            Domain {
                seq_from: alignment.sqfrom as i64,
                seq_to: alignment.sqto as i64,
                hmm_from: alignment.hmmfrom as c_int,
                hmm_to: alignment.hmmto as c_int,
                reported: c_int::from(raw.is_reported),
                included: c_int::from(raw.is_included),
                bitscore: raw.bitscore,
                oasc: raw.oasc,
                ln_p: raw.lnp,
                env_from: raw.ienv,
                env_to: raw.jenv,
                target_len: self.raw.n as i64,
                model_len: self.model_len,
            }
        })
    }
}

impl Domain {
    pub fn seqpos(&self) -> (i64, i64) {
        (self.seq_from, self.seq_to)
    }
    pub fn hmmpos(&self) -> (i32, i32) {
        (self.hmm_from, self.hmm_to)
    }
    pub fn env(&self) -> (i64, i64) {
        (self.env_from, self.env_to)
    }
    pub fn target_len(&self) -> i64 {
        self.target_len
    }
    pub fn model_len(&self) -> i32 {
        self.model_len
    }
    pub fn reported(&self) -> bool {
        self.reported != 0
    }
    pub fn included(&self) -> bool {
        self.included != 0
    }
    pub fn bitscore(&self) -> f32 {
        self.bitscore
    }
    pub fn oasc(&self) -> f32 {
        self.oasc
    }
    pub fn ln_p(&self) -> f64 {
        self.ln_p
    }
}
