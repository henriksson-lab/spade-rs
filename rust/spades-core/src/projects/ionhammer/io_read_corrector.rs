// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::collections::BTreeSet;

use noodles_sam::{
    Header,
    alignment::{RecordBuf, record::data::field::Tag, record_buf::data::field::Value},
    header::record::value::map::read_group::tag::FLOW_ORDER,
};

use crate::common::io::reads::{
    orientation::ReverseComplement, paired_read::PairedRead, single_read::SingleRead,
};
use crate::common::sequence::sequence::Sequence;

use super::config_struct::HammerConfig;
use super::kmer_data::KmerData;
use super::read_corrector_new::{ReadCorrectionPenaltyFactory, ReadCorrector};
use super::seqeval::base_hypothesis_evaluator::base_hypothesis_evaluator;

pub trait ReadSelectionPredicate: Sync {
    fn matches(&self, read: &SingleRead) -> bool;
}

pub trait DebugOutputPredicate: ReadSelectionPredicate {}
pub trait SelectPredicate: ReadSelectionPredicate {}

pub struct NoDebug;

impl ReadSelectionPredicate for NoDebug {
    fn matches(&self, _: &SingleRead) -> bool {
        false
    }
}

impl DebugOutputPredicate for NoDebug {}

pub struct FullDebug;

impl ReadSelectionPredicate for FullDebug {
    fn matches(&self, _: &SingleRead) -> bool {
        true
    }
}

impl DebugOutputPredicate for FullDebug {}

pub struct DebugIfContains {
    needle: Sequence,
    needle_rc: Sequence,
}

impl DebugIfContains {
    pub fn new(needle: &Sequence) -> Self {
        Self {
            needle: needle.clone(),
            needle_rc: needle.reverse_complement(),
        }
    }
}

impl ReadSelectionPredicate for DebugIfContains {
    fn matches(&self, read: &SingleRead) -> bool {
        let sequence = read.sequence(false);
        sequence.size() >= self.needle.size()
            && (sequence.find(&self.needle, 0) != usize::MAX
                || sequence.find(&self.needle_rc, 0) != usize::MAX)
    }
}

impl DebugOutputPredicate for DebugIfContains {}

pub struct SelectAll;

impl ReadSelectionPredicate for SelectAll {
    fn matches(&self, _: &SingleRead) -> bool {
        true
    }
}

impl SelectPredicate for SelectAll {}

pub struct SelectByName {
    names: BTreeSet<Vec<u8>>,
}

impl SelectByName {
    pub fn new(names: BTreeSet<Vec<u8>>) -> Self {
        Self { names }
    }
}

impl ReadSelectionPredicate for SelectByName {
    fn matches(&self, read: &SingleRead) -> bool {
        self.names.contains(read.name())
    }
}

impl SelectPredicate for SelectByName {}

pub struct SingleReadCorrector<'a, F> {
    config: &'a HammerConfig,
    sam_header: Option<&'a Header>,
    debug_predicate: &'a dyn DebugOutputPredicate,
    select_predicate: &'a dyn SelectPredicate,
    read_corrector: ReadCorrector<'a, F>,
}

impl<'a, F: ReadCorrectionPenaltyFactory> SingleReadCorrector<'a, F> {
    pub fn new(
        kmer_data: &'a KmerData,
        config: &'a HammerConfig,
        penalty_factory: &'a F,
        debug: &'a dyn DebugOutputPredicate,
        select: &'a dyn SelectPredicate,
    ) -> Self {
        Self::with_header(kmer_data, config, penalty_factory, None, debug, select)
    }

    pub fn with_header(
        kmer_data: &'a KmerData,
        config: &'a HammerConfig,
        penalty_factory: &'a F,
        sam_header: Option<&'a Header>,
        debug: &'a dyn DebugOutputPredicate,
        select: &'a dyn SelectPredicate,
    ) -> Self {
        Self {
            config,
            sam_header,
            debug_predicate: debug,
            select_predicate: select,
            read_corrector: ReadCorrector::new(kmer_data, config, penalty_factory),
        }
    }

    pub fn correct(&self, read: &SingleRead) -> Option<SingleRead> {
        if !self.select_predicate.matches(read) {
            return None;
        }
        let debug_mode = self.debug_predicate.matches(read);
        if debug_mode {
            eprintln!(
                "=============================================\n>{}\n{}",
                String::from_utf8_lossy(read.name()),
                String::from_utf8_lossy(read.get_sequence_string())
            );
        }

        let corrected =
            self.read_corrector
                .correct(read, self.config.keep_uncorrected_ends, debug_mode, 0, 1);
        if corrected.is_empty() {
            return None;
        }

        Some(
            SingleRead::with_comment(
                read.name().to_vec(),
                read.comment().to_vec(),
                corrected,
                (0, 0),
                true,
            )
            .expect("corrected reads carry no quality scores"),
        )
    }

    pub fn correct_bam(&self, mut alignment: RecordBuf) -> Option<RecordBuf> {
        let header = self.sam_header.expect("IonHammer BAM read-group header");
        let name = alignment.name().map_or_else(Vec::new, |name| name.to_vec());
        let sequence = alignment.sequence().as_ref().to_vec();
        let mut read = SingleRead::with_name(name, sequence, (0, 0), true)
            .expect("BAM bases without qualities");
        let reverse = alignment.flags().is_reverse_complemented();
        if reverse {
            read = read.reverse_complement();
        }
        let corrected = self.correct(&read)?;
        let Some(Value::String(read_group)) = alignment.data().get(&Tag::new(b'R', b'G')) else {
            return None;
        };
        let flow_order = header
            .read_groups()
            .get(read_group)
            .and_then(|group| group.other_fields().get(&FLOW_ORDER))
            .map_or(&[] as &[u8], AsRef::as_ref);

        let mut hypothesis = corrected.get_sequence_string().to_vec();
        if reverse {
            hypothesis.reverse();
            for base in &mut hypothesis {
                *base = match *base {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    base => base,
                };
            }
        }

        let (delta_score, fit_score) =
            base_hypothesis_evaluator(&alignment, flow_order, &hypothesis, 0);
        let mut scored_name = alignment.name().map_or_else(Vec::new, |name| name.to_vec());
        append_scores(&mut scored_name, delta_score, fit_score);
        *alignment.name_mut() = Some(scored_name.into());
        if f64::from(delta_score) >= self.config.delta_score_threshold {
            return Some(alignment);
        }
        *alignment.sequence_mut() = corrected.get_sequence_string().to_vec().into();
        Some(alignment)
    }
}

fn append_scores(name: &mut Vec<u8>, delta_score: f32, fit_score: f32) {
    // Default C++ stream formatting uses six significant digits.
    let mut buffer = [0_u8; 80];
    // SAFETY: This format consumes two doubles and the output is bounded by the supplied size.
    let len = unsafe {
        libc::snprintf(
            buffer.as_mut_ptr().cast(),
            buffer.len(),
            c"_%g_%g".as_ptr(),
            f64::from(delta_score),
            f64::from(fit_score),
        )
    };
    if let Ok(len) = usize::try_from(len) {
        name.extend_from_slice(&buffer[..len.min(buffer.len() - 1)]);
    }
}

pub struct PairedReadCorrector<'a, F> {
    single: SingleReadCorrector<'a, F>,
}

impl<'a, F: ReadCorrectionPenaltyFactory> PairedReadCorrector<'a, F> {
    pub fn new(
        kmer_data: &'a KmerData,
        config: &'a HammerConfig,
        penalty_factory: &'a F,
        debug: &'a dyn DebugOutputPredicate,
        select: &'a dyn SelectPredicate,
    ) -> Self {
        Self {
            single: SingleReadCorrector::new(kmer_data, config, penalty_factory, debug, select),
        }
    }

    pub fn correct(&self, read: &PairedRead) -> Option<PairedRead> {
        let first = self.single.correct(read.first());
        let second = self.single.correct(read.second());
        first
            .zip(second)
            .map(|(first, second)| PairedRead::new(first, second, 0))
    }
}
