// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::common::io::{
    reads::{
        file_read_flags::FileReadFlags, file_reader::FileReadStream, osequencestream::FastaWriter,
        read_stream::ReadStream, single_read::SingleRead,
    },
    sam::{
        read::{CigarKind, PairedSamRead, SingleSamRead},
        sam_reader::MappedSamStream,
    },
};
use crate::common::library::library_fwd::LibraryType;

use super::config_struct::Strategy;
use super::interesting_pos_processor::InterestingPositionProcessor;
use super::positional_read::{PositionDescription, PositionDescriptionMap};
use super::variants_table::{POS_TO_VAR, Variants, variant_position};

pub type SamFilesType = Vec<(PathBuf, LibraryType)>;

pub struct ContigProcessor {
    sam_files: SamFilesType,
    contig_name: Vec<u8>,
    output_contig_file: PathBuf,
    contig: Vec<u8>,
    charts: Vec<PositionDescription>,
    interesting: InterestingPositionProcessor,
    error_counts: [i32; Self::MAX_ERROR_NUM],
    interesting_weight_cutoff: i32,
    strategy: Strategy,
}

impl ContigProcessor {
    const MAX_ERROR_NUM: usize = 20;

    pub fn new(
        sam_files: &[(PathBuf, LibraryType)],
        contig_file: &Path,
        strategy: Strategy,
    ) -> io::Result<Self> {
        let (contig_name, contig, output_contig_file) = Self::read_contig(contig_file)?;
        let charts = vec![PositionDescription::default(); contig.len()];
        let mut interesting = InterestingPositionProcessor::default();
        interesting.set_contig(&contig);
        Ok(Self {
            sam_files: sam_files.to_vec(),
            contig_name,
            output_contig_file,
            contig,
            charts,
            interesting,
            error_counts: [0; Self::MAX_ERROR_NUM],
            interesting_weight_cutoff: 2,
            strategy,
        })
    }

    fn read_contig(filename: &Path) -> io::Result<(Vec<u8>, Vec<u8>, PathBuf)> {
        let mut reader = ReadStream::new(FileReadStream::new(filename, FileReadFlags::default())?);
        if reader.eof() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{} has no contig", filename.display()),
            ));
        }
        let mut record = SingleRead::default();
        reader.read(&mut record)?;
        if !reader.eof() {
            eprintln!("Multiple sequences in contig file {}", filename.display());
        }
        reader.close()?;
        let mut output_name = filename
            .file_stem()
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "contig filename has no stem")
            })?
            .to_os_string();
        output_name.push(".ref.fasta");
        let sequence = record.get_sequence_string();
        if sequence.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("{} has an empty contig", filename.display()),
            ));
        }
        Ok((
            record.name().to_vec(),
            sequence.to_vec(),
            filename.with_file_name(output_name),
        ))
    }

    pub fn output_contig_file(&self) -> &Path {
        &self.output_contig_file
    }

    fn update_one_read(&mut self, read: &SingleSamRead, stream: &MappedSamStream) {
        if stream.get_contig_name(read.contig_id()) != Some(self.contig_name.as_slice()) {
            return;
        }
        let mut positions = PositionDescriptionMap::new();
        self.count_positions(read, &mut positions);
        let mut errors = 0;
        for (position, description) in positions {
            self.charts[position].update(&description);
            let base = self.contig[position];
            if description.found_optimal(base) != variant_position(base) {
                errors += 1;
            }
        }
        self.error_counts[errors.min(Self::MAX_ERROR_NUM - 1)] += 1;
    }

    fn update_one_base(
        &self,
        position: usize,
        output: &mut Vec<u8>,
        interesting_positions: &PositionDescriptionMap,
    ) -> usize {
        let old = self.contig[position].to_ascii_uppercase();
        let chart = &self.charts[position];
        let mut best = chart.found_optimal(self.contig[position]);
        if let Some(alternative) = interesting_positions.get(&position) {
            let variant = alternative.found_optimal(self.contig[position]);
            if variant != best
                && self.strategy != Strategy::MajorityOnly
                && chart.votes[variant] > self.interesting_weight_cutoff
            {
                best = variant;
            }
        }
        if old == POS_TO_VAR[best] {
            output.push(old);
            return 0;
        }
        if best < Variants::Deletion as usize {
            output.push(POS_TO_VAR[best]);
            return 1;
        }
        if best == Variants::Deletion as usize {
            return 1;
        }
        let mut new_best = variant_position(self.contig[position]);
        for i in 0..Variants::Deletion as usize {
            if chart.votes[i] > chart.votes[new_best] {
                new_best = i;
            }
        }
        output.push(POS_TO_VAR[new_best]);
        let mut best_votes = 0;
        let mut best_insertion: &[u8] = &[];
        for (insertion, &votes) in &chart.insertions {
            if votes > best_votes {
                best_insertion = insertion;
                best_votes = votes;
            }
        }
        output.extend_from_slice(best_insertion);
        best_insertion.len() - usize::from(best_insertion.first() == Some(&old))
    }

    fn count_positions(
        &self,
        read: &SingleSamRead,
        positions: &mut PositionDescriptionMap,
    ) -> bool {
        let Ok(start) = usize::try_from(read.pos()) else {
            return false;
        };
        let cigar = read.cigar_ops();
        if read.contig_id() < 0 || read.map_qual() == 0 || cigar.is_empty() {
            return false;
        }
        let read_len = read.data_len();
        let contig_len = self.contig.len();
        let aligned_len: usize = cigar
            .iter()
            .filter(|op| op.kind() == CigarKind::Match)
            .map(|op| op.len())
            .sum();
        let half_read = read_len as f64 / 2.0;
        if (aligned_len as f64) < (read_len as f64 * 0.4).min(40.0)
            && start as f64 > half_read
            && contig_len as f64 > half_read + start as f64
        {
            return false;
        }

        let mut current = 0;
        let mut shift = 0;
        let mut skipped = 0;
        let mut deleted = 0;
        let mut insertion = Vec::new();
        let sequence = read.seq();
        // Upstream walks exactly the query length, with deletions subtracted
        // from the query index and clipping/insertion subtracted from the contig index.
        for i in 0..read_len {
            if shift + cigar[current].len() <= i {
                shift += cigar[current].len();
                current += 1;
            }
            let Some(op) = cigar.get(current) else { break };
            let kind = op.kind();
            if !insertion.is_empty() && kind != CigarKind::Insertion {
                let Some(position) = (i + start).checked_sub(skipped + 1) else {
                    break;
                };
                if position >= contig_len {
                    break;
                }
                *positions
                    .entry(position)
                    .or_default()
                    .insertions
                    .entry(std::mem::take(&mut insertion))
                    .or_default() += 1;
            }
            match kind {
                CigarKind::Match => {
                    let Some(position) = (i + start).checked_sub(skipped) else {
                        break;
                    };
                    if position < contig_len {
                        let Some(&base) =
                            i.checked_sub(deleted).and_then(|index| sequence.get(index))
                        else {
                            break;
                        };
                        positions.entry(position).or_default().votes[variant_position(base)] += 1;
                    }
                }
                CigarKind::Insertion => {
                    if insertion.is_empty() {
                        let Some(position) = (i + start).checked_sub(skipped + 1) else {
                            break;
                        };
                        if position >= contig_len {
                            break;
                        }
                        positions.entry(position).or_default().votes
                            [Variants::Insertion as usize] += 1;
                    }
                    let Some(&base) = i.checked_sub(deleted).and_then(|index| sequence.get(index))
                    else {
                        break;
                    };
                    insertion.push(base);
                    skipped += 1;
                }
                CigarKind::HardClip | CigarKind::SoftClip => skipped += 1,
                CigarKind::Deletion => {
                    let Some(position) = (i + start).checked_sub(skipped) else {
                        break;
                    };
                    if position >= contig_len {
                        break;
                    }
                    positions.entry(position).or_default().votes[Variants::Deletion as usize] += 1;
                    deleted += 1;
                }
                _ => {}
            }
        }
        if !insertion.is_empty()
            && cigar
                .get(current)
                .is_some_and(|op| op.kind() != CigarKind::Insertion)
        {
            if let Some(position) = (read_len + start)
                .checked_sub(skipped + 1)
                .filter(|&position| position < contig_len)
            {
                *positions
                    .entry(position)
                    .or_default()
                    .insertions
                    .entry(insertion)
                    .or_default() += 1;
            }
        }
        true
    }

    fn count_paired_positions(
        &self,
        read: &PairedSamRead,
        positions: &mut PositionDescriptionMap,
    ) -> bool {
        let left = self.count_positions(read.left(), positions);
        let mut right_positions = PositionDescriptionMap::new();
        let right = self.count_positions(read.right(), &mut right_positions);
        if positions.is_empty() || right_positions.is_empty() {
            positions.clear();
            return false;
        }
        for (position, description) in right_positions {
            positions.entry(position).or_insert(description);
        }
        left && right
    }

    pub fn process_multiple_sam_files(&mut self) -> io::Result<usize> {
        for (file, _) in self.sam_files.clone() {
            let mut stream = MappedSamStream::new(file)?;
            while let Some(read) = stream.read()? {
                self.update_one_read(&read, &stream);
            }
            stream.close();
        }
        let contig_len = self.contig.len();
        let total_coverage: usize = self
            .charts
            .iter()
            .map(PositionDescription::total_mapped)
            .sum();
        let average = total_coverage / contig_len;
        let different_coverage = self
            .charts
            .iter()
            .filter(|description| {
                let coverage = description.total_mapped();
                coverage < average / 2 || coverage > average * 3 / 2
            })
            .count();
        if different_coverage < contig_len * 3 / 10 {
            self.interesting_weight_cutoff = (average / 2) as i32;
        }
        self.interesting.fill_interesting_positions(&self.charts);
        for (file, kind) in &self.sam_files {
            let mut stream = MappedSamStream::new(file)?;
            if *kind == LibraryType::PairedEnd {
                while let Some(read) = stream.read_pair()? {
                    let mut positions = PositionDescriptionMap::new();
                    self.count_paired_positions(&read, &mut positions);
                    self.interesting.update_interesting_read(&positions);
                }
            } else {
                while let Some(read) = stream.read()? {
                    let mut positions = PositionDescriptionMap::new();
                    self.count_positions(&read, &mut positions);
                    self.interesting.update_interesting_read(&positions);
                }
            }
            stream.close();
        }
        self.interesting.update_interesting_positions(self.strategy);
        let interesting = self.interesting.get_weights();
        let mut sequence = Vec::with_capacity(contig_len);
        let total_changes = (0..contig_len)
            .map(|i| self.update_one_base(i, &mut sequence, &interesting))
            .sum();
        let mut parts: Vec<_> = self
            .contig_name
            .split(|&byte| byte == b'_')
            .map(<[u8]>::to_vec)
            .collect();
        if let Some(i) = parts
            .iter()
            .take(parts.len() - 1)
            .position(|part| part.as_slice() == b"length")
        {
            parts[i + 1] = (sequence.len() as i32).to_string().into_bytes();
        }
        let name = parts.join(&b'_');
        let mut stream = BufWriter::new(File::create(&self.output_contig_file)?);
        FastaWriter::write_named(&mut stream, &name, &sequence)?;
        stream.flush()?;
        Ok(total_changes)
    }
}
