// Copyright (c) 2023-2024 SPAdes team
// All Rights Reserved
// See file LICENSE for details.

use std::fmt;
use std::io::{self, Write};

#[derive(Clone, Debug, PartialEq)]
pub enum TagValue {
    Integer(i64),
    String(String),
    Float(f32),
}

impl fmt::Display for TagValue {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Integer(value) => fmt::Display::fmt(value, formatter),
            Self::String(value) => fmt::Display::fmt(value, formatter),
            Self::Float(value) => formatter.write_str(&format_gfa_float(*value)),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Tag {
    pub name: [u8; 2],
    pub kind: u8,
    pub val: TagValue,
}

impl Tag {
    pub fn new(name: [u8; 2], kind: u8, val: TagValue) -> Self {
        Self { name, kind, val }
    }

    pub fn print<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        stream.write_all(&self.name)?;
        stream.write_all(&[b':', self.kind, b':'])?;
        write!(stream, "{}", self.val)
    }
}

impl fmt::Display for Tag {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "{}{}:{}",
            char::from(self.name[0]),
            char::from(self.name[1]),
            self.val
        )
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CigarOp {
    pub count: u32,
    pub op: u8,
}

impl CigarOp {
    pub fn new(count: u32, op: u8) -> Self {
        Self {
            count: count & 0x00ff_ffff,
            op,
        }
    }

    pub fn print<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        write!(stream, "{}", self.count)?;
        stream.write_all(&[self.op])
    }
}

pub type CigarString = Vec<CigarOp>;

pub fn get_tag(name: &[u8; 2], tags: &[Tag]) -> Option<Tag> {
    tags.iter().find(|tag| &tag.name == name).cloned()
}

pub trait FromTagValue: Sized {
    fn from_tag_value(value: &TagValue) -> Option<Self>;
}

impl FromTagValue for i64 {
    fn from_tag_value(value: &TagValue) -> Option<Self> {
        if let TagValue::Integer(value) = value {
            Some(*value)
        } else {
            None
        }
    }
}

impl FromTagValue for String {
    fn from_tag_value(value: &TagValue) -> Option<Self> {
        if let TagValue::String(value) = value {
            Some(value.clone())
        } else {
            None
        }
    }
}

impl FromTagValue for f32 {
    fn from_tag_value(value: &TagValue) -> Option<Self> {
        if let TagValue::Float(value) = value {
            Some(*value)
        } else {
            None
        }
    }
}

pub fn get_tag_value<T: FromTagValue>(name: &[u8; 2], tags: &[Tag]) -> Option<T> {
    T::from_tag_value(&tags.iter().find(|tag| &tag.name == name)?.val)
}

pub fn parse_tag(input: &str) -> Option<Tag> {
    parse_tag_prefix(input).map(|(tag, _)| tag)
}

pub(super) fn parse_full_tag(input: &str) -> Option<Tag> {
    let (tag, used) = parse_tag_prefix(input)?;
    (used == input.len()).then_some(tag)
}

fn parse_tag_prefix(input: &str) -> Option<(Tag, usize)> {
    let [first, second, b':', kind, b':', value @ ..] = input.as_bytes() else {
        return None;
    };
    if !first.is_ascii_alphabetic() || !second.is_ascii_alphanumeric() {
        return None;
    }

    let tail = &input[5..];
    let (val, used) = match kind {
        b'A' if value.first()?.is_ascii_alphanumeric() => {
            (TagValue::String(tail[..1].to_owned()), 1)
        }
        b'i' => {
            let used = signed_decimal_prefix(value, false)?;
            (TagValue::Integer(tail[..used].parse().ok()?), used)
        }
        b'f' => {
            let used = float_prefix(value)?;
            let value = tail[..used].parse::<f64>().ok()?;
            (TagValue::Float(value as f32), used)
        }
        b'Z' | b'J' | b'H' | b'B' => {
            let used = value
                .iter()
                .take_while(|&&byte| (b' '..=b'~').contains(&byte))
                .count();
            if used == 0 {
                return None;
            }
            (TagValue::String(tail[..used].to_owned()), used)
        }
        _ => return None,
    };
    Some((Tag::new([*first, *second], *kind, val), used + 5))
}

pub(super) fn signed_decimal_prefix(input: &[u8], allow_plus: bool) -> Option<usize> {
    let start =
        usize::from(input.first() == Some(&b'-') || (allow_plus && input.first() == Some(&b'+')));
    let digits = count_digits(&input[start..]);
    if digits == 0 || (digits > 1 && input[start] == b'0') {
        return None;
    }
    Some(start + digits)
}

fn count_digits(input: &[u8]) -> usize {
    input
        .iter()
        .take_while(|byte| byte.is_ascii_digit())
        .count()
}

fn float_prefix(input: &[u8]) -> Option<usize> {
    let mut end = signed_decimal_prefix(input, false)?;
    if input.get(end) == Some(&b'.') {
        let digits = count_digits(&input[end + 1..]);
        if digits == 0 {
            return None;
        }
        end += 1 + digits;
    }
    if matches!(input.get(end), Some(b'e' | b'E')) {
        if !matches!(input.get(end + 1), Some(b'+' | b'-')) {
            return None;
        }
        let digits = count_digits(&input[end + 2..]);
        if digits == 0 {
            return None;
        }
        end += 2 + digits;
    }
    Some(end)
}

pub fn parse_cigar_string(mut input: &str) -> Option<CigarString> {
    let mut operations = Vec::new();
    while !input.is_empty() {
        if let Some(rest) = input.strip_prefix('.') {
            operations.push(CigarOp::default());
            input = rest;
        } else {
            let count_len = count_digits(input.as_bytes());
            let opcode = *input.as_bytes().get(count_len)?;
            if !b"MIDNSHPX=J".contains(&opcode) {
                return None;
            }
            let count = input[..count_len].parse().ok()?;
            operations.push(CigarOp::new(count, opcode));
            input = &input[count_len + 1..];
        }
    }
    (!operations.is_empty()).then_some(operations)
}

pub(crate) fn format_gfa_float(value: f32) -> String {
    format_default_float(f64::from(value))
}

pub(crate) fn format_default_float(value: f64) -> String {
    crate::common::io::format_general_float(f64::from(value))
}
