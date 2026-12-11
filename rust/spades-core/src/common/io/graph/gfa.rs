// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Write};

pub use super::cigar::{CigarOp, CigarString, Tag, get_tag, get_tag_value};
use super::cigar::{parse_cigar_string, parse_full_tag, signed_decimal_prefix};

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Header {
    pub tags: Vec<Tag>,
}

impl Header {
    pub fn new(tags: Vec<Tag>) -> Self {
        Self { tags }
    }

    pub fn print<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        stream.write_all(b"H")?;
        print_tags(stream, &self.tags)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Segment<'a> {
    pub name: &'a str,
    pub seq: &'a str,
    pub tags: Vec<Tag>,
}

impl<'a> Segment<'a> {
    pub fn new(name: &'a str, tags: Vec<Tag>) -> Self {
        Self::with_sequence(name, "", tags)
    }

    pub fn with_sequence(name: &'a str, seq: &'a str, tags: Vec<Tag>) -> Self {
        Self { name, seq, tags }
    }

    pub fn print<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        let sequence = if self.seq.is_empty() { "*" } else { self.seq };
        write!(stream, "S\t{}\t{sequence}", self.name)?;
        print_tags(stream, &self.tags)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Link<'a> {
    pub lhs: &'a str,
    pub lhs_revcomp: bool,
    pub rhs: &'a str,
    pub rhs_revcomp: bool,
    pub overlap: CigarString,
    pub tags: Vec<Tag>,
}

impl<'a> Link<'a> {
    pub fn new(
        lhs: &'a str,
        lhs_revcomp: bool,
        rhs: &'a str,
        rhs_revcomp: bool,
        tags: Vec<Tag>,
    ) -> Self {
        Self::with_overlap(lhs, lhs_revcomp, rhs, rhs_revcomp, Vec::new(), tags)
    }

    pub fn with_overlap(
        lhs: &'a str,
        lhs_revcomp: bool,
        rhs: &'a str,
        rhs_revcomp: bool,
        overlap: CigarString,
        tags: Vec<Tag>,
    ) -> Self {
        Self {
            lhs,
            lhs_revcomp,
            rhs,
            rhs_revcomp,
            overlap,
            tags,
        }
    }

    pub fn print<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        write!(
            stream,
            "L\t{}\t{}\t{}\t{}\t",
            self.lhs,
            orientation(self.lhs_revcomp),
            self.rhs,
            orientation(self.rhs_revcomp)
        )?;
        if self.overlap.is_empty() {
            stream.write_all(b"*")?;
        } else {
            for operation in &self.overlap {
                operation.print(stream)?;
            }
        }
        print_tags(stream, &self.tags)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct GapLink<'a> {
    pub lhs: &'a str,
    pub lhs_revcomp: bool,
    pub rhs: &'a str,
    pub rhs_revcomp: bool,
    pub distance: i64,
    pub tags: Vec<Tag>,
}

impl<'a> GapLink<'a> {
    pub fn with_distance(
        lhs: &'a str,
        lhs_revcomp: bool,
        rhs: &'a str,
        rhs_revcomp: bool,
        distance: i64,
        tags: Vec<Tag>,
    ) -> Self {
        Self {
            lhs,
            lhs_revcomp,
            rhs,
            rhs_revcomp,
            distance,
            tags,
        }
    }

    pub fn new(
        lhs: &'a str,
        lhs_revcomp: bool,
        rhs: &'a str,
        rhs_revcomp: bool,
        tags: Vec<Tag>,
    ) -> Self {
        Self::with_distance(lhs, lhs_revcomp, rhs, rhs_revcomp, i64::MIN, tags)
    }

    pub fn print<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        write!(
            stream,
            "J\t{}\t{}\t{}\t{}\t{}",
            self.lhs,
            orientation(self.lhs_revcomp),
            self.rhs,
            orientation(self.rhs_revcomp),
            self.distance
        )?;
        print_tags(stream, &self.tags)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Path<'a> {
    pub name: &'a str,
    pub segments: Vec<&'a str>,
    pub overlaps: Vec<CigarString>,
    pub tags: Vec<Tag>,
}

impl<'a> Path<'a> {
    pub fn new(name: &'a str, segments: Vec<&'a str>, tags: Vec<Tag>) -> Self {
        Self::with_overlaps(name, segments, Vec::new(), tags)
    }

    pub fn with_overlaps(
        name: &'a str,
        segments: Vec<&'a str>,
        overlaps: Vec<CigarString>,
        tags: Vec<Tag>,
    ) -> Self {
        Self {
            name,
            segments,
            overlaps,
            tags,
        }
    }

    pub fn print<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        write!(stream, "P\t{}\t", self.name)?;
        for (index, segment) in self.segments.iter().enumerate() {
            if index != 0 {
                stream.write_all(b",")?;
            }
            stream.write_all(segment.as_bytes())?;
        }
        stream.write_all(b"\t")?;
        if self.overlaps.is_empty() {
            stream.write_all(b"*")?;
        } else {
            for (index, overlap) in self.overlaps.iter().enumerate() {
                if index != 0 {
                    stream.write_all(b",")?;
                }
                for operation in overlap {
                    operation.print(stream)?;
                }
            }
        }
        print_tags(stream, &self.tags)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Walk<'a> {
    pub sample_id: &'a str,
    pub hap_index: u32,
    pub seq_id: &'a str,
    pub seq_start: Option<u64>,
    pub seq_end: Option<u64>,
    pub walk: Vec<&'a str>,
    pub tags: Vec<Tag>,
}

impl<'a> Walk<'a> {
    pub fn new(
        sample_id: &'a str,
        hap_index: u32,
        seq_id: &'a str,
        seq_start: Option<u64>,
        seq_end: Option<u64>,
        walk: Vec<&'a str>,
        tags: Vec<Tag>,
    ) -> Self {
        Self {
            sample_id,
            hap_index,
            seq_id,
            seq_start,
            seq_end,
            walk,
            tags,
        }
    }

    pub fn print<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        write!(
            stream,
            "W\t{}\t{}\t{}\t",
            self.sample_id, self.hap_index, self.seq_id
        )?;
        print_position(stream, self.seq_start)?;
        stream.write_all(b"\t")?;
        print_position(stream, self.seq_end)?;
        stream.write_all(b"\t")?;
        if self.walk.is_empty() {
            stream.write_all(b"*")?;
        } else {
            for segment in &self.walk {
                stream.write_all(segment.as_bytes())?;
            }
        }
        print_tags(stream, &self.tags)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Record<'a> {
    Header(Header),
    Segment(Segment<'a>),
    Link(Link<'a>),
    GapLink(GapLink<'a>),
    Path(Path<'a>),
    Walk(Walk<'a>),
}

pub fn parse_record(line: &str) -> Option<Record<'_>> {
    let mut fields = line.split('\t');
    match fields.next()? {
        "H" => Some(Record::Header(Header::new(parse_opt_tags(fields)?))),
        "S" => {
            let name = parse_segment_name(fields.next()?)?;
            let sequence = fields.next()?;
            let tags = parse_opt_tags(fields)?;
            if sequence == "*" {
                Some(Record::Segment(Segment::new(name, tags)))
            } else if !sequence.is_empty()
                && sequence.bytes().all(|byte| byte.is_ascii_alphabetic())
            {
                Some(Record::Segment(Segment::with_sequence(
                    name, sequence, tags,
                )))
            } else {
                None
            }
        }
        "L" => {
            let (lhs, lhs_revcomp, rhs, rhs_revcomp) = parse_link_endpoints(&mut fields)?;
            let overlap = fields.next()?;
            let tags = parse_opt_tags(fields)?;
            let link = if overlap == "*" {
                Link::new(lhs, lhs_revcomp, rhs, rhs_revcomp, tags)
            } else {
                Link::with_overlap(
                    lhs,
                    lhs_revcomp,
                    rhs,
                    rhs_revcomp,
                    parse_cigar_string(overlap)?,
                    tags,
                )
            };
            Some(Record::Link(link))
        }
        "J" => {
            let (lhs, lhs_revcomp, rhs, rhs_revcomp) = parse_link_endpoints(&mut fields)?;
            let distance = fields.next()?;
            let tags = parse_opt_tags(fields)?;
            let link = if distance == "*" {
                GapLink::new(lhs, lhs_revcomp, rhs, rhs_revcomp, tags)
            } else {
                GapLink::with_distance(
                    lhs,
                    lhs_revcomp,
                    rhs,
                    rhs_revcomp,
                    parse_segment_distance(distance)?,
                    tags,
                )
            };
            Some(Record::GapLink(link))
        }
        "P" => {
            let name = parse_segment_name(fields.next()?)?;
            let segments = fields
                .next()?
                .split([',', ';'])
                .map(parse_segment_name)
                .collect::<Option<Vec<_>>>()?;
            let overlaps = fields.next()?;
            let tags = parse_opt_tags(fields)?;
            let path = if overlaps == "*" {
                Path::new(name, segments, tags)
            } else {
                let overlaps = overlaps
                    .split(',')
                    .map(parse_cigar_string)
                    .collect::<Option<Vec<_>>>()?;
                Path::with_overlaps(name, segments, overlaps, tags)
            };
            Some(Record::Path(path))
        }
        "W" => {
            let sample_id = parse_segment_name(fields.next()?)?;
            let hap_index = parse_unsigned(fields.next()?)?;
            let seq_id = parse_segment_name(fields.next()?)?;
            let seq_start = parse_position(fields.next()?)?;
            let seq_end = parse_position(fields.next()?)?;
            let walk = parse_walk(fields.next()?)?;
            let tags = parse_opt_tags(fields)?;
            Some(Record::Walk(Walk::new(
                sample_id, hap_index, seq_id, seq_start, seq_end, walk, tags,
            )))
        }
        record_type if record_type.starts_with('#') => Some(Record::Header(Header::default())),
        record_type
            if record_type.len() == 1
                && record_type.as_bytes()[0].is_ascii_alphabetic()
                && fields.next().is_some() =>
        {
            Some(Record::Header(Header::default()))
        }
        _ => None,
    }
}

fn orientation(reverse: bool) -> char {
    if reverse { '-' } else { '+' }
}

fn print_tags<W: Write + ?Sized>(stream: &mut W, tags: &[Tag]) -> io::Result<()> {
    for tag in tags {
        stream.write_all(b"\t")?;
        tag.print(stream)?;
    }
    Ok(())
}

fn print_position<W: Write + ?Sized>(stream: &mut W, position: Option<u64>) -> io::Result<()> {
    match position {
        Some(position) => write!(stream, "{position}"),
        None => stream.write_all(b"*"),
    }
}

fn parse_segment_name(input: &str) -> Option<&str> {
    (segment_name_len(input)? == input.len()).then_some(input)
}

fn segment_name_len(input: &str) -> Option<usize> {
    let mut bytes = input.bytes();
    let first = bytes.next()?;
    if !first.is_ascii_graphic() || b"=*,;".contains(&first) {
        return None;
    }
    Some(
        1 + bytes
            .take_while(|byte| byte.is_ascii_graphic() && !b",;<>".contains(byte))
            .count(),
    )
}

fn parse_segment_orientation(input: &str) -> Option<bool> {
    match input {
        "+" => Some(false),
        "-" => Some(true),
        _ => None,
    }
}

fn parse_segment_distance(input: &str) -> Option<i64> {
    if signed_decimal_prefix(input.as_bytes(), true)? != input.len() {
        return None;
    }
    input.parse().ok()
}

fn parse_link_endpoints<'a>(
    fields: &mut impl Iterator<Item = &'a str>,
) -> Option<(&'a str, bool, &'a str, bool)> {
    Some((
        parse_segment_name(fields.next()?)?,
        parse_segment_orientation(fields.next()?)?,
        parse_segment_name(fields.next()?)?,
        parse_segment_orientation(fields.next()?)?,
    ))
}

fn parse_opt_tags<'a>(fields: impl Iterator<Item = &'a str>) -> Option<Vec<Tag>> {
    let mut fields = fields.peekable();
    let mut tags = Vec::new();
    while let Some(field) = fields.next() {
        if field.is_empty() && !tags.is_empty() && fields.peek().is_none() {
            break;
        }
        tags.push(parse_full_tag(field)?);
    }
    Some(tags)
}

fn parse_position(input: &str) -> Option<Option<u64>> {
    if input == "*" {
        Some(None)
    } else {
        Some(Some(parse_unsigned(input)?))
    }
}

fn parse_unsigned<T: std::str::FromStr>(input: &str) -> Option<T> {
    if !input.is_empty() && input.bytes().all(|byte| byte.is_ascii_digit()) {
        input.parse().ok()
    } else {
        None
    }
}

fn parse_walk(mut input: &str) -> Option<Vec<&str>> {
    let mut walk = Vec::new();
    while !input.is_empty() {
        let size = segment_name_len(input)?;
        let (segment, rest) = input.split_at(size);
        walk.push(segment);
        input = rest;
    }
    (!walk.is_empty()).then_some(walk)
}
