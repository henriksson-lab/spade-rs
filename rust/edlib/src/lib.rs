//! Alignment routines from the Edlib fork vendored by SPAdes.

#![forbid(unsafe_code)]

mod edlib;

pub use edlib::{
    AlignConfig, AlignError, AlignMode, AlignResult, AlignTask, EditOp, edlib_align,
    edlib_alignment_to_cigar,
};
