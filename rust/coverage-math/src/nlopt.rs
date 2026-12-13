// Copyright (c) 2007-2012 Massachusetts Institute of Technology
// See LICENSE-NLopt for details.

mod nldrmd;
mod options;
mod stop;

pub use nldrmd::{NelderMead, OptimizeError, Outcome, Termination, nldrmd_minimize};
