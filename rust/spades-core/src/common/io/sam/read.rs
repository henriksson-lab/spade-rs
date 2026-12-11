// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fmt::Write as _;
use std::io;

use noodles_sam as sam;
use noodles_sam::alignment::RecordBuf;
use noodles_sam::alignment::record::Flags;
pub use noodles_sam::alignment::record::cigar::{Op as CigarOp, op::Kind as CigarKind};

#[derive(Clone, Debug, Default)]
pub struct SingleSamRead {
    data: Option<RecordBuf>,
}

impl SingleSamRead {
    pub fn from_sam_record(source: &sam::Record, header: &sam::Header) -> io::Result<Self> {
        let mut data = RecordBuf::default();
        *data.name_mut() = source.name().map(ToOwned::to_owned);
        *data.flags_mut() = source.flags()?;
        // Per-contig SAM files only list the contig being processed. A mate
        // or supplementary alignment can still name a different contig.
        *data.reference_sequence_id_mut() =
            source.reference_sequence_id(header).and_then(Result::ok);
        *data.alignment_start_mut() = source.alignment_start().transpose()?;
        *data.mapping_quality_mut() = source.mapping_quality().transpose()?;
        *data.cigar_mut() = source
            .cigar()
            .iter()
            .collect::<Result<_, _>>()
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
        *data.sequence_mut() = source.sequence().into();
        Ok(Self::from_record(data))
    }

    pub fn from_record(data: RecordBuf) -> Self {
        let mut read = Self::default();
        read.set_data(data);
        read
    }

    pub fn set_data(&mut self, mut data: RecordBuf) {
        for base in data.sequence_mut().as_mut() {
            *base = match base.to_ascii_uppercase() {
                b'0' => b'A',
                b'1' => b'C',
                b'2' => b'G',
                b'3' => b'T',
                base @ (b'=' | b'A' | b'C' | b'M' | b'G' | b'R' | b'S' | b'V' | b'T' | b'W'
                | b'Y' | b'H' | b'K' | b'D' | b'B') => base,
                _ => b'N',
            };
        }
        self.data = Some(data);
    }

    pub fn data_len(&self) -> usize {
        self.seq().len()
    }

    pub fn cigar_len(&self) -> usize {
        self.cigar_ops().len()
    }

    pub fn contig_id(&self) -> i32 {
        self.data
            .as_ref()
            .and_then(RecordBuf::reference_sequence_id)
            .and_then(|id| i32::try_from(id).ok())
            .unwrap_or(-1)
    }

    fn flags(&self) -> Flags {
        self.data
            .as_ref()
            .map_or_else(Flags::empty, RecordBuf::flags)
    }

    pub fn is_aligned(&self) -> bool {
        !self.flags().contains(Flags::UNMAPPED)
    }

    pub fn is_main_alignment(&self) -> bool {
        !self
            .flags()
            .intersects(Flags::SECONDARY | Flags::SUPPLEMENTARY)
    }

    pub fn is_properly_aligned(&self) -> bool {
        self.is_aligned() && self.is_main_alignment() && self.map_qual() != 0
    }

    pub fn strand(&self) -> bool {
        !self.flags().contains(Flags::REVERSE_COMPLEMENTED)
    }

    pub fn map_qual(&self) -> u8 {
        self.data.as_ref().map_or(0, |data| {
            data.mapping_quality()
                .map_or(u8::MAX, |quality| quality.get())
        })
    }

    /// Zero-based position with `-1` for an unmapped alignment.
    pub fn pos(&self) -> i32 {
        self.data
            .as_ref()
            .and_then(RecordBuf::alignment_start)
            .and_then(|position| i32::try_from(usize::from(position) - 1).ok())
            .unwrap_or(-1)
    }

    pub fn cigar_ops(&self) -> &[CigarOp] {
        self.data.as_ref().map_or(&[], |data| data.cigar().as_ref())
    }

    pub fn cigar(&self) -> String {
        let mut output = String::new();
        for &op in self.cigar_ops() {
            let kind = match op.kind() {
                CigarKind::Match => 'M',
                CigarKind::Insertion => 'I',
                CigarKind::Deletion => 'D',
                CigarKind::Skip => 'N',
                CigarKind::SoftClip => 'S',
                CigarKind::HardClip => 'H',
                CigarKind::Pad => 'P',
                CigarKind::SequenceMatch => '=',
                CigarKind::SequenceMismatch => 'X',
            };
            write!(output, "{}{kind}", op.len()).expect("writing to String cannot fail");
        }
        output
    }

    pub fn name(&self) -> &[u8] {
        self.data
            .as_ref()
            .and_then(RecordBuf::name)
            .map_or(&[], |name| name.as_ref())
    }

    /// Sequence in the orientation recorded in the alignment.
    pub fn seq(&self) -> &[u8] {
        self.data
            .as_ref()
            .map_or(&[], |data| data.sequence().as_ref())
    }
}

#[derive(Clone, Debug, Default)]
pub struct PairedSamRead {
    left: SingleSamRead,
    right: SingleSamRead,
}

impl PairedSamRead {
    pub fn new(left: SingleSamRead, right: SingleSamRead) -> Self {
        Self { left, right }
    }

    pub fn left(&self) -> &SingleSamRead {
        &self.left
    }

    pub fn right(&self) -> &SingleSamRead {
        &self.right
    }
}
