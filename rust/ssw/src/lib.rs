//! Rust translation of the vendored SSW routines used by SPAdes.

#![deny(unsafe_code)]

mod ssw;
mod ssw_cpp;

pub use ssw_cpp::{Aligner, Alignment};
