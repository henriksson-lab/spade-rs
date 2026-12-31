/* The MIT License

   Copyright (c) 2008, 2009, 2011 Attractive Chaos <attractor@live.co.uk>

   Permission is hereby granted, free of charge, to any person obtaining
   a copy of this software and associated documentation files (the
   "Software"), to deal in the Software without restriction, including
   without limitation the rights to use, copy, modify, merge, publish,
   distribute, sublicense, and/or sell copies of the Software, and to
   permit persons to whom the Software is furnished to do so, subject to
   the following conditions:

   The above copyright notice and this permission notice shall be
   included in all copies or substantial portions of the Software.

   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
   EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
   NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
   BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
   ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
   CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
   SOFTWARE.
*/

//! The record decoder used by SPAdes from `ext/include/kseq/kseq.h`.

use std::io::{self, BufRead};

pub(crate) const BUFFER_SIZE: usize = 16_384;

#[derive(Default)]
pub(crate) struct KseqRecord {
    pub name: Vec<u8>,
    pub comment: Option<Vec<u8>>,
    pub sequence: Vec<u8>,
    pub quality: Option<Vec<u8>>,
}

pub(crate) enum KseqRead {
    Record,
    Eof,
    TruncatedQuality,
}

pub(crate) struct Kseq<R> {
    stream: R,
    pending_header: bool,
    /// Whether the last record had qualities. Those in `record` can be from an earlier one.
    is_fastq: bool,
    record: KseqRecord,
    comment_buffer: Vec<u8>,
}

impl<R: BufRead> Kseq<R> {
    pub(crate) fn new(stream: R) -> Self {
        Self {
            stream,
            pending_header: false,
            is_fastq: false,
            record: KseqRecord::default(),
            comment_buffer: Vec::new(),
        }
    }

    pub(crate) fn record(&self) -> &KseqRecord {
        &self.record
    }

    #[cfg(feature = "modern-aligners")]
    pub(crate) fn is_fastq(&self) -> bool {
        self.is_fastq
    }

    pub(crate) fn read(&mut self) -> io::Result<KseqRead> {
        if !self.pending_header && !skip_to(&mut self.stream, |c| c == b'>' || c == b'@')? {
            return Ok(KseqRead::Eof);
        }
        self.pending_header = false;
        self.is_fastq = false;

        self.record.name.clear();
        let delimiter = get_until_space(&mut self.stream, &mut self.record.name)?;
        if delimiter.is_none() && self.record.name.is_empty() {
            return Ok(KseqRead::Eof);
        }
        // The C++ consumer reads KSEQ's C string. When the delimiter is a newline,
        // KSEQ leaves the previous contents of the comment buffer in place.
        if delimiter != Some(b'\n') {
            self.comment_buffer.clear();
            if get_until_line(&mut self.stream, &mut self.comment_buffer)? {
                let comment = self.record.comment.get_or_insert_with(Vec::new);
                std::mem::swap(comment, &mut self.comment_buffer);
            }
        }

        let sequence = &mut self.record.sequence;
        sequence.clear();
        loop {
            match getc(&mut self.stream)? {
                Some(b'\n') => continue,
                Some(b'>' | b'@') => {
                    self.pending_header = true;
                    return Ok(KseqRead::Record);
                }
                Some(b'+') => break,
                Some(byte) => {
                    let start = sequence.len();
                    sequence.push(byte);
                    get_until_line(&mut self.stream, sequence)?;
                    sequence[start..].make_ascii_uppercase();
                }
                None => return Ok(KseqRead::Record),
            }
        }

        // The '+' line identifies a FASTQ record. The quality can span multiple lines.
        if !skip_to(&mut self.stream, |c| c == b'\n')? {
            return Ok(KseqRead::TruncatedQuality);
        }
        let quality = self.record.quality.get_or_insert_with(Vec::new);
        quality.clear();
        while get_until_line(&mut self.stream, quality)? && quality.len() < sequence.len() {}
        if quality.len() != sequence.len() {
            return Ok(KseqRead::TruncatedQuality);
        }
        self.is_fastq = true;
        Ok(KseqRead::Record)
    }
}

fn getc<R: BufRead>(reader: &mut R) -> io::Result<Option<u8>> {
    let byte = reader.fill_buf()?.first().copied();
    if byte.is_some() {
        reader.consume(1);
    }
    Ok(byte)
}

fn skip_to<R: BufRead>(reader: &mut R, matches: impl Fn(u8) -> bool) -> io::Result<bool> {
    loop {
        let buffer = reader.fill_buf()?;
        if buffer.is_empty() {
            return Ok(false);
        }
        let position = buffer.iter().copied().position(&matches);
        let count = position.map_or(buffer.len(), |index| index + 1);
        reader.consume(count);
        if position.is_some() {
            return Ok(true);
        }
    }
}

fn get_until_space<R: BufRead>(reader: &mut R, token: &mut Vec<u8>) -> io::Result<Option<u8>> {
    loop {
        let buffer = reader.fill_buf()?;
        if buffer.is_empty() {
            return Ok(None);
        }
        if let Some(position) = buffer
            .iter()
            .copied()
            .position(|byte| matches!(byte, b' ' | b'\t' | b'\n' | b'\r' | 0x0b | 0x0c,))
        {
            let delimiter = buffer[position];
            token.extend_from_slice(&buffer[..position]);
            reader.consume(position + 1);
            return Ok(Some(delimiter));
        }
        token.extend_from_slice(buffer);
        let count = buffer.len();
        reader.consume(count);
    }
}

fn get_until_line<R: BufRead>(reader: &mut R, token: &mut Vec<u8>) -> io::Result<bool> {
    if reader.read_until(b'\n', token)? == 0 {
        return Ok(false);
    }
    if token.last() == Some(&b'\n') {
        token.pop();
    }
    if token.len() > 1 && token.last() == Some(&b'\r') {
        token.pop();
    }
    Ok(true)
}
