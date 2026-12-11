// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2016-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::{c_char, c_int, c_void};
use std::io;
use std::mem::MaybeUninit;
use std::ptr::NonNull;

use crate::common::assembly_graph::core::graph::EdgeId;
use crate::common::assembly_graph::index::edge_position_index::PositionGraph;
use crate::common::assembly_graph::paths::mapping_path::{MappingPath, MappingRange};
use crate::common::sequence::range::Range;
use crate::common::sequence::sequence::Sequence;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum AlignmentMode {
    #[default]
    Default,
    Illumina,
    IntraCtg,
    PacBio,
    Ont2D,
    HiC,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum RetainAlignments {
    #[default]
    Default,
    All,
    OnlyPrimary,
    QualityPrimary,
}

#[repr(C)]
struct Options {
    a: c_int,
    b: c_int,
    o_del: c_int,
    e_del: c_int,
    o_ins: c_int,
    e_ins: c_int,
    pen_clip5: c_int,
    pen_clip3: c_int,
    threshold: c_int,
    flag: c_int,
    min_seed_len: c_int,
    min_chain_weight: c_int,
    split_factor: f32,
    mask_level: f32,
    drop_ratio: f32,
}

#[repr(C)]
struct Alignment {
    ref_begin: i64,
    ref_end: i64,
    query_begin: c_int,
    query_end: c_int,
    reference_id: c_int,
    score: c_int,
    secondary: c_int,
}

unsafe extern "C" {
    fn is_bwt(sequence: *mut u8, length: c_int) -> c_int;
    fn spades_bwa_rope_bwt(sequence: *mut u8, length: i64) -> i64;
    fn spades_bwa_new_options(values: *mut Options) -> *mut c_void;
    fn spades_bwa_set_options(options: *mut c_void, values: *const Options);
    fn spades_bwa_new_index(
        reference_len: i64,
        reference_pac: *const u8,
        n_references: c_int,
        reference_lengths: *const c_int,
        primary: u64,
        cumulative: *const u64,
        packed_bwt: *const u32,
    ) -> *mut c_void;
    fn bwa_idx_destroy(index: *mut c_void);
    fn spades_bwa_align(
        options: *const c_void,
        index: *const c_void,
        read_len: c_int,
        read: *mut c_char,
        count: *mut usize,
    ) -> *mut c_void;
    fn spades_bwa_alignment_at(regions: *const c_void, index: usize) -> Alignment;
    fn spades_bwa_mapping_quality(
        options: *const c_void,
        regions: *const c_void,
        index: usize,
    ) -> c_int;
}

struct NativeOptions(NonNull<c_void>);

impl Drop for NativeOptions {
    fn drop(&mut self) {
        // SAFETY: BWA allocated this option structure with calloc.
        unsafe { libc::free(self.0.as_ptr()) };
    }
}

// SAFETY: The options are configured before publication and read through const
// pointers by the single-read alignment and MAPQ routines.
unsafe impl Send for NativeOptions {}
unsafe impl Sync for NativeOptions {}

struct NativeIndex(NonNull<c_void>);

impl Drop for NativeIndex {
    fn drop(&mut self) {
        // SAFETY: This handle is owned, unique and created by spades_bwa_new_index.
        unsafe { bwa_idx_destroy(self.0.as_ptr()) };
    }
}

// SAFETY: Single-read alignment only reads the finalized BWT, annotations and
// packed reference. The query buffer and native result allocation are per call.
unsafe impl Send for NativeIndex {}
unsafe impl Sync for NativeIndex {}

struct Regions {
    pointer: *mut c_void,
    count: usize,
}

impl Regions {
    fn get(&self, index: usize) -> Alignment {
        assert!(index < self.count);
        // SAFETY: The native result owns count consecutive alignment regions.
        unsafe { spades_bwa_alignment_at(self.pointer, index) }
    }

    fn mapping_quality(&self, options: &NativeOptions, index: usize) -> c_int {
        assert!(index < self.count);
        // SAFETY: Both native handles remain live for this indexed read.
        unsafe { spades_bwa_mapping_quality(options.0.as_ptr(), self.pointer, index) }
    }
}

impl Drop for Regions {
    fn drop(&mut self) {
        // SAFETY: BWA allocated the array or returned null for an empty result.
        unsafe { libc::free(self.pointer) };
    }
}

fn set_pac(pac: &mut [u8], position: usize, code: u8) {
    pac[position / 4] |= code << (2 * (3 - position % 4));
}

fn get_pac(pac: &[u8], position: usize) -> u8 {
    (pac[position / 4] >> (2 * (3 - position % 4))) & 3
}

fn seqlib_add1(sequence: &Sequence, pac: &mut [u8], length: &mut usize) {
    for index in 0..sequence.size() {
        set_pac(pac, *length, sequence.get(index));
        *length += 1;
    }
}

fn seqlib_make_pac(
    graph: &PositionGraph,
    ids: &[EdgeId],
    total_length: usize,
    forward_only: bool,
) -> Vec<u8> {
    let length = if forward_only {
        total_length
    } else {
        total_length * 2
    };
    let mut pac = vec![0; length.div_ceil(4)];
    let mut offset = 0;
    for &edge in ids {
        seqlib_add1(graph.edge_data(edge).nucls(), &mut pac, &mut offset);
    }

    if !forward_only {
        for position in (0..total_length).rev() {
            let code = 3 - get_pac(&pac, position);
            set_pac(&mut pac, offset, code);
            offset += 1;
        }
    }
    debug_assert_eq!(offset, length);
    pac
}

struct Bwt {
    primary: u64,
    cumulative: [u64; 5],
    packed: Vec<u32>,
}

fn seqlib_bwt_pac2bwt(pac: &[u8], length: usize) -> io::Result<Bwt> {
    let mut buffer = vec![0; length + 1];
    let mut cumulative = [0; 5];
    for (position, base) in buffer[..length].iter_mut().enumerate() {
        *base = get_pac(pac, position);
        cumulative[1 + usize::from(*base)] += 1;
    }
    for i in 2..=4 {
        cumulative[i] += cumulative[i - 1];
    }

    // SAFETY: The buffer is writable, consists of numeric bases and includes
    // the padding byte needed by the vendored algorithms.
    let primary = unsafe {
        if length < 50_000_000 {
            i64::from(is_bwt(buffer.as_mut_ptr(), length as c_int))
        } else {
            spades_bwa_rope_bwt(buffer.as_mut_ptr(), length as i64)
        }
    };
    let primary = u64::try_from(primary).map_err(|_| io::Error::other("BWA transform failed"))?;

    let mut packed = vec![0; length.div_ceil(16)];
    for (position, &base) in buffer[..length].iter().enumerate() {
        packed[position / 16] |= u32::from(base) << (2 * (15 - position % 16));
    }
    Ok(Bwt {
        primary,
        cumulative,
        packed,
    })
}

fn mostly_in_vertex(ref_begin: usize, ref_end: usize, edge_len: usize, k: usize) -> bool {
    (ref_begin < k && 2 * k > ref_end + ref_begin)
        || (ref_end > edge_len && ref_end + ref_begin > 2 * edge_len)
}

pub struct BwaIndex<'a> {
    graph: &'a PositionGraph,
    memopt: NativeOptions,
    score_threshold: c_int,
    index: Option<NativeIndex>,
    ids: Vec<EdgeId>,
    offsets: Vec<usize>,
    total_length: usize,
    retain: RetainAlignments,
}

impl<'a> BwaIndex<'a> {
    pub fn new(
        graph: &'a PositionGraph,
        mode: AlignmentMode,
        mut retain: RetainAlignments,
    ) -> io::Result<Self> {
        const MEM_F_SOFTCLIP: c_int = 0x200;
        const MEM_F_NO_MULTI: c_int = 0x10;
        const MEM_F_PRIMARY5: c_int = 0x800;

        let mut settings = MaybeUninit::uninit();
        // SAFETY: The bridge writes all fields before returning a non-null options handle.
        let pointer = unsafe { spades_bwa_new_options(settings.as_mut_ptr()) };
        let memopt = NativeOptions(
            NonNull::new(pointer).ok_or_else(|| io::Error::other("allocate BWA options"))?,
        );
        // SAFETY: The native handle is non-null and options fields are initialized.
        let mut settings = unsafe { settings.assume_init() };
        settings.flag |= MEM_F_SOFTCLIP;
        match mode {
            AlignmentMode::Default | AlignmentMode::Illumina => {}
            AlignmentMode::IntraCtg => {
                settings.o_del = 16;
                settings.o_ins = 16;
                settings.b = 9;
                settings.pen_clip5 = 5;
                settings.pen_clip3 = 5;
            }
            AlignmentMode::PacBio | AlignmentMode::Ont2D => {
                settings.o_del = 1;
                settings.e_del = 1;
                settings.o_ins = 1;
                settings.e_ins = 1;
                settings.b = 1;
                settings.split_factor = 10.0;
                settings.pen_clip5 = 0;
                settings.pen_clip3 = 0;
                settings.min_seed_len = 14;
                settings.mask_level = 20.0;
                settings.drop_ratio = 20.0;
                settings.min_chain_weight = 40;
                if retain == RetainAlignments::Default {
                    retain = RetainAlignments::All;
                }
            }
            AlignmentMode::HiC => {
                settings.flag |= MEM_F_NO_MULTI | MEM_F_PRIMARY5;
                settings.pen_clip5 = 0;
                settings.pen_clip3 = 0;
            }
        }
        if retain == RetainAlignments::Default {
            retain = RetainAlignments::OnlyPrimary;
        }
        // SAFETY: Rust still has exclusive ownership of the BWA options.
        unsafe { spades_bwa_set_options(memopt.0.as_ptr(), &settings) };

        let mut index = Self {
            graph,
            memopt,
            score_threshold: settings.threshold,
            index: None,
            ids: Vec::new(),
            offsets: Vec::new(),
            total_length: 0,
            retain,
        };
        index.init()?;
        Ok(index)
    }

    fn init(&mut self) -> io::Result<()> {
        self.ids.extend(self.graph.canonical_edges());
        if self.ids.is_empty() {
            return Ok(());
        }

        let n_references = c_int::try_from(self.ids.len()).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidInput, "too many references for BWA")
        })?;
        let mut lengths = Vec::with_capacity(self.ids.len());
        self.offsets.reserve(self.ids.len());
        for &edge in &self.ids {
            let length = self.graph.edge_data(edge).nucls().size();
            lengths.push(c_int::try_from(length).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "reference edge exceeds BWA length limit",
                )
            })?);
            self.offsets.push(self.total_length);
            self.total_length = self
                .total_length
                .checked_add(length)
                .filter(|&total| {
                    total <= (i64::MAX as usize - 1) / 2 && total <= (usize::MAX - 1) / 2
                })
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "graph reference exceeds BWA length limit",
                    )
                })?;
        }

        let forward_pac = seqlib_make_pac(self.graph, &self.ids, self.total_length, true);
        let full_pac = seqlib_make_pac(self.graph, &self.ids, self.total_length, false);
        let bwt = seqlib_bwt_pac2bwt(&full_pac, self.total_length * 2)?;
        drop(full_pac);

        // SAFETY: The bridge copies the packed strings and complete annotation
        // arrays at their checked lengths before returning an owned handle.
        let pointer = unsafe {
            spades_bwa_new_index(
                self.total_length as i64,
                forward_pac.as_ptr(),
                n_references,
                lengths.as_ptr(),
                bwt.primary,
                bwt.cumulative.as_ptr(),
                bwt.packed.as_ptr(),
            )
        };
        self.index = Some(NativeIndex(
            NonNull::new(pointer).ok_or_else(|| io::Error::other("allocate BWA index"))?,
        ));
        Ok(())
    }

    fn get_mapping_path(
        &self,
        regions: &Regions,
        sequence: &Sequence,
        only_simple: bool,
    ) -> MappingPath<EdgeId> {
        let mut result = MappingPath::default();
        let k = self.graph.master().k() as usize;
        let seq_len = sequence.size();
        let is_short = seq_len <= k;

        for index in 0..regions.count {
            let alignment = regions.get(index);
            if alignment.score < self.score_threshold
                || (self.retain != RetainAlignments::All && alignment.secondary >= 0)
            {
                continue;
            }

            let query_len = (alignment.query_end - alignment.query_begin) as usize;
            let ref_len = (alignment.ref_end - alignment.ref_begin) as usize;
            if is_short {
                if query_len * 2 <= seq_len || ref_len * 2 <= seq_len {
                    continue;
                }
            } else if query_len <= k || ref_len <= k {
                continue;
            }

            let ref_id = alignment.reference_id as usize;
            let edge = self.ids[ref_id];
            let edge_len = self.graph.edge_length(edge);
            let ref_begin = alignment.ref_begin as usize;
            let is_reverse = ref_begin >= self.total_length;
            let position = if is_reverse {
                self.total_length * 2 - alignment.ref_end as usize
            } else {
                ref_begin
            } - self.offsets[ref_id];

            let query_begin = alignment.query_begin as usize;
            let (initial_end, mapped_end) = if is_short {
                if position + 1 > edge_len {
                    continue;
                }
                (query_begin + 1, position + 1)
            } else {
                (alignment.query_end as usize - k, position + ref_len - k)
            };

            if mostly_in_vertex(position, position + ref_len, edge_len, k) {
                continue;
            }
            if self.retain == RetainAlignments::QualityPrimary
                && regions.mapping_quality(&self.memopt, index) < 20
            {
                continue;
            }

            let initial = Range::new(query_begin, initial_end);
            let mapped = Range::new(position, mapped_end);
            let quality = f64::from(alignment.score) / query_len as f64;
            let (edge, mapped) = if is_reverse {
                (self.graph.conjugate_edge(edge), mapped.invert(edge_len))
            } else {
                (edge, mapped)
            };
            result.push_back(edge, MappingRange::with_quality(initial, mapped, quality));
            if only_simple && result.size() > 1 {
                return MappingPath::default();
            }
        }
        result
    }

    pub fn align_sequence(&self, sequence: &Sequence, only_simple: bool) -> MappingPath<EdgeId> {
        let Some(index) = &self.index else {
            return MappingPath::default();
        };
        if sequence.size() == 0 {
            return MappingPath::default();
        }

        let read_len = c_int::try_from(sequence.size()).expect("query exceeds BWA length limit");
        let mut query: Vec<u8> = (0..sequence.size()).map(|i| sequence.get(i)).collect();
        let mut count = 0;
        // SAFETY: Inputs remain live, the query is a writable numeric-base buffer,
        // and the library initializes count before returning the region array.
        let pointer = unsafe {
            spades_bwa_align(
                self.memopt.0.as_ptr(),
                index.0.as_ptr(),
                read_len,
                query.as_mut_ptr().cast(),
                &mut count,
            )
        };
        self.get_mapping_path(&Regions { pointer, count }, sequence, only_simple)
    }
}
