// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs::{self, File},
    io::{self, BufWriter, Write},
    path::Path,
};

use crate::common::alignment::pacbio::{g_aligner::OneReadMapping, gap_filler::PathRange};
use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::io::{reads::single_read::SingleRead, utils::edge_namer::CanonicalEdgeHelper};
use crate::common::sequence::{
    range::Range, sequence::Sequence, sequence_tools::global_alignment_cigar,
};

pub struct MappingPrinter<'a, 'n> {
    graph: &'a Graph,
    edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
    output_file: BufWriter<File>,
}

impl<'a, 'n> MappingPrinter<'a, 'n> {
    fn new(
        graph: &'a Graph,
        edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
        output_dir: &Path,
        filename: &str,
    ) -> io::Result<Self> {
        fs::create_dir_all(output_dir)?;
        Ok(Self {
            graph,
            edge_namer,
            output_file: BufWriter::new(File::create(output_dir.join(filename))?),
        })
    }

    fn str_id(&self, edge: EdgeId) -> String {
        self.edge_namer.edge_orientation_string(edge, "")
    }

    fn edge_range(&self, path: &[EdgeId], i: usize, range: &PathRange) -> Range {
        let start = if i == 0 { range.path_start.edge_pos } else { 0 };
        let end = if i + 1 == path.len() {
            range.path_end.edge_pos
        } else {
            self.graph.edge_length(path[i])
        };
        Range::new(start, end)
    }
}

pub struct MappingPrinterTsv<'a, 'n> {
    printer: MappingPrinter<'a, 'n>,
}

impl<'a, 'n> MappingPrinterTsv<'a, 'n> {
    pub fn new(
        graph: &'a Graph,
        edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
        output_dir: &Path,
    ) -> io::Result<Self> {
        Ok(Self {
            printer: MappingPrinter::new(graph, edge_namer, output_dir, "alignment.tsv")?,
        })
    }

    pub fn save_mapping(&mut self, mapping: &OneReadMapping, read: &SingleRead) -> io::Result<()> {
        let mut path_ids = Vec::new();
        let mut path_lengths = Vec::new();
        let mut path_sequences = Vec::new();
        let mut seq_starts = Vec::new();
        let mut seq_ends = Vec::new();
        let mut edge_starts = Vec::new();
        let mut edge_ends = Vec::new();
        for (path, range) in mapping.edge_paths.iter().zip(&mapping.read_ranges) {
            let mut ids = Vec::new();
            let mut lengths = Vec::new();
            let mut sequence = String::new();
            for (i, &edge) in path.iter().enumerate() {
                let edge_range = self.printer.edge_range(path, i, range);
                ids.push(self.printer.str_id(edge));
                lengths.push(edge_range.size().to_string());
                sequence.push_str(
                    &self
                        .printer
                        .graph
                        .edge_nucls(edge)
                        .subseq(edge_range.start_pos, edge_range.end_pos)
                        .str(),
                );
            }
            path_ids.push(ids.join(","));
            path_lengths.push(lengths.join(","));
            path_sequences.push(sequence);
            seq_starts.push(range.path_start.seq_pos.to_string());
            seq_ends.push(range.path_end.seq_pos.to_string());
            edge_starts.push(range.path_start.edge_pos.to_string());
            edge_ends.push(range.path_end.edge_pos.to_string());
        }
        let output = &mut self.printer.output_file;
        output.write_all(read.name())?;
        writeln!(
            output,
            "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            seq_starts.join(","),
            seq_ends.join(","),
            edge_starts.join(","),
            edge_ends.join(","),
            read.get_sequence_string().len(),
            path_ids.join(";"),
            path_lengths.join(";"),
            path_sequences.join(";"),
        )
    }
}

pub struct MappingPrinterFasta<'a, 'n> {
    printer: MappingPrinter<'a, 'n>,
}

impl<'a, 'n> MappingPrinterFasta<'a, 'n> {
    pub fn new(
        graph: &'a Graph,
        edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
        output_dir: &Path,
    ) -> io::Result<Self> {
        Ok(Self {
            printer: MappingPrinter::new(graph, edge_namer, output_dir, "alignment.fasta")?,
        })
    }

    pub fn save_mapping(&mut self, mapping: &OneReadMapping, read: &SingleRead) -> io::Result<()> {
        for (path, range) in mapping.edge_paths.iter().zip(&mapping.read_ranges) {
            let mut ids = Vec::new();
            let mut sequence = String::new();
            for (i, &edge) in path.iter().enumerate() {
                let edge_range = self.printer.edge_range(path, i, range);
                ids.push(self.printer.str_id(edge));
                sequence.push_str(
                    &self
                        .printer
                        .graph
                        .edge_nucls(edge)
                        .subseq(edge_range.start_pos, edge_range.end_pos)
                        .str(),
                );
            }
            let output = &mut self.printer.output_file;
            output.write_all(b">")?;
            output.write_all(read.name())?;
            writeln!(
                output,
                "|Edges={}|start_g={}|end_g={}|start_s={}|end_s={}\n{sequence}",
                ids.join("_"),
                range.path_start.edge_pos,
                range.path_end.edge_pos,
                range.path_start.seq_pos,
                range.path_end.seq_pos,
            )?;
        }
        Ok(())
    }
}

pub struct MappingPrinterGpa<'a, 'n> {
    printer: MappingPrinter<'a, 'n>,
}

impl<'a, 'n> MappingPrinterGpa<'a, 'n> {
    pub fn new(
        graph: &'a Graph,
        edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
        output_dir: &Path,
    ) -> io::Result<Self> {
        let mut printer = MappingPrinter::new(graph, edge_namer, output_dir, "alignment.gpa")?;
        printer.output_file.write_all(b"H\n")?;
        Ok(Self { printer })
    }

    pub fn print(fields: [&[u8]; 13], output: &mut Vec<u8>) {
        for field in fields {
            output.extend_from_slice(field);
            output.push(b'\t');
        }
    }

    pub fn form_cigar(read: &[u8], aligned: &[u8]) -> Option<String> {
        let d = i32::try_from(read.len()).ok()?.max(20);
        global_alignment_cigar(aligned, read, d)
    }

    pub fn form_edge_cigar(
        subread: &[u8],
        path_seq: &[u8],
        edge_blocks: &[usize],
    ) -> io::Result<(Vec<String>, Vec<Range>)> {
        let cigar = Self::form_cigar(subread, path_seq).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "no global alignment for GPA path",
            )
        })?;
        let mut edge_cigar = Vec::with_capacity(edge_blocks.len());
        let mut edge_ranges = Vec::with_capacity(edge_blocks.len());
        let mut number_start = 0;
        let mut current_block = 0;
        let mut seq_start = 0;
        let mut seq_end = 0;
        let mut current_cigar = String::new();
        let mut path_position = 0;
        for (i, op) in cigar.bytes().enumerate() {
            if op.is_ascii_digit() {
                continue;
            }

            let mut n: usize = cigar[number_start..i]
                .parse()
                .map_err(|err| io::Error::new(io::ErrorKind::InvalidData, err))?;
            number_start = i + 1;
            let op = char::from(op);
            if matches!(op, '=' | 'I' | 'X' | 'M') {
                loop {
                    let end = *edge_blocks.get(current_block).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "GPA alignment extends beyond path",
                        )
                    })?;
                    if path_position + n <= end {
                        break;
                    }
                    let remaining = end - path_position;
                    n -= remaining;
                    if op != 'I' {
                        seq_end += remaining;
                    }
                    edge_ranges.push(Range::new(seq_start, seq_end));
                    edge_cigar.push(current_cigar + &format!("{remaining}{op}"));
                    path_position = end;
                    seq_start = seq_end;
                    current_cigar = String::new();
                    current_block += 1;
                }
                path_position += n;
            }
            if op != 'I' {
                seq_end += n;
            }
            current_cigar.push_str(&format!("{n}{op}"));
        }
        if !current_cigar.is_empty() {
            edge_cigar.push(current_cigar);
            edge_ranges.push(Range::new(seq_start, seq_end));
        }
        if edge_cigar.len() != edge_blocks.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "GPA alignment does not cover every path edge",
            ));
        }
        Ok((edge_cigar, edge_ranges))
    }

    pub fn generate_path(&self, path: &[EdgeId], range: &PathRange) -> (String, Vec<usize>) {
        let mut sequence = String::new();
        let mut edge_blocks = Vec::with_capacity(path.len());
        for (i, &edge) in path.iter().enumerate() {
            let edge_range = self.printer.edge_range(path, i, range);
            sequence.push_str(
                &self
                    .printer
                    .graph
                    .edge_nucls(edge)
                    .subseq(edge_range.start_pos, edge_range.end_pos)
                    .str(),
            );
            edge_blocks.push(sequence.len());
        }
        (sequence, edge_blocks)
    }

    pub fn generate_subread(read: &Sequence, range: &PathRange) -> String {
        read.subseq(range.path_start.seq_pos, range.path_end.seq_pos)
            .str()
    }

    pub fn form_gpa_output(
        &self,
        read: &SingleRead,
        path: &[EdgeId],
        edge_cigar: &[String],
        edge_ranges: &[Range],
        name_index: &mut usize,
        range: &PathRange,
    ) -> Vec<u8> {
        let mut result = Vec::new();
        let mut previous = b"-".to_vec();
        for (i, &edge) in path.iter().enumerate() {
            let edge_range = self.printer.edge_range(path, i, range);
            let name = indexed_read_name(read.name(), *name_index);
            let next = if i + 1 == path.len() {
                b"-".to_vec()
            } else {
                indexed_read_name(read.name(), *name_index + 1)
            };
            let seq_start = (range.path_start.seq_pos + edge_ranges[i].start_pos).to_string();
            Self::print(
                [
                    b"A",
                    &name,
                    read.name(),
                    seq_start.as_bytes(),
                    edge_ranges[i].size().to_string().as_bytes(),
                    b"+",
                    self.printer.str_id(edge).as_bytes(),
                    edge_range.start_pos.to_string().as_bytes(),
                    edge_range.size().to_string().as_bytes(),
                    b"+",
                    edge_cigar[i].as_bytes(),
                    &previous,
                    &next,
                ],
                &mut result,
            );
            result.push(b'\n');
            previous = name;
            *name_index += 1;
        }
        result
    }

    pub fn save_mapping(&mut self, mapping: &OneReadMapping, read: &SingleRead) -> io::Result<()> {
        let mut name_index = 0;
        let sequence = read.sequence(false);
        for (path, range) in mapping.edge_paths.iter().zip(&mapping.read_ranges) {
            let (path_sequence, edge_blocks) = self.generate_path(path, range);
            let subread = Self::generate_subread(&sequence, range);
            let (edge_cigar, edge_ranges) =
                Self::form_edge_cigar(subread.as_bytes(), path_sequence.as_bytes(), &edge_blocks)?;
            let line = self.form_gpa_output(
                read,
                path,
                &edge_cigar,
                &edge_ranges,
                &mut name_index,
                range,
            );
            self.printer.output_file.write_all(&line)?;
        }
        Ok(())
    }
}

fn indexed_read_name(name: &[u8], index: usize) -> Vec<u8> {
    let mut name = name.to_vec();
    name.push(b'_');
    name.extend_from_slice(index.to_string().as_bytes());
    name
}

pub struct MappingPrinterHub<'a, 'n> {
    tsv: Option<MappingPrinterTsv<'a, 'n>>,
    gpa: Option<MappingPrinterGpa<'a, 'n>>,
    fasta: Option<MappingPrinterFasta<'a, 'n>>,
}

impl<'a, 'n> MappingPrinterHub<'a, 'n> {
    pub fn new(
        graph: &'a Graph,
        edge_namer: &'a CanonicalEdgeHelper<'a, 'n>,
        output_dir: &Path,
        formats: &str,
    ) -> io::Result<Self> {
        Ok(Self {
            tsv: formats
                .contains("tsv")
                .then(|| MappingPrinterTsv::new(graph, edge_namer, output_dir))
                .transpose()?,
            gpa: formats
                .contains("gpa")
                .then(|| MappingPrinterGpa::new(graph, edge_namer, output_dir))
                .transpose()?,
            fasta: formats
                .contains("fasta")
                .then(|| MappingPrinterFasta::new(graph, edge_namer, output_dir))
                .transpose()?,
        })
    }

    pub fn save_mapping(&mut self, mapping: &OneReadMapping, read: &SingleRead) -> io::Result<()> {
        if mapping.edge_paths.len() != mapping.read_ranges.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "alignment path and coordinate counts differ",
            ));
        }
        if let Some(tsv) = &mut self.tsv {
            tsv.save_mapping(mapping, read)?;
        }
        if let Some(gpa) = &mut self.gpa {
            gpa.save_mapping(mapping, read)?;
        }
        if let Some(fasta) = &mut self.fasta {
            fasta.save_mapping(mapping, read)?;
        }
        Ok(())
    }

    pub fn close(mut self) -> io::Result<()> {
        if let Some(tsv) = &mut self.tsv {
            tsv.printer.output_file.flush()?;
        }
        if let Some(gpa) = &mut self.gpa {
            gpa.printer.output_file.flush()?;
        }
        if let Some(fasta) = &mut self.fasta {
            fasta.printer.output_file.flush()?;
        }
        Ok(())
    }
}
