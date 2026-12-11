// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use crate::common::library::library_fwd::LibraryOrientation;

pub fn get_rc_flags(orientation: LibraryOrientation) -> (bool, bool) {
    match orientation {
        LibraryOrientation::Rr => (true, true),
        LibraryOrientation::Fr => (false, true),
        LibraryOrientation::Rf => (true, false),
        _ => (false, false),
    }
}

pub trait ReverseComplement: Sized {
    fn reverse_complement(&self) -> Self;
}

pub trait PairedReadParts {
    type Read: ReverseComplement;

    fn first_mut(&mut self) -> &mut Self::Read;
    fn second_mut(&mut self) -> &mut Self::Read;
}

#[derive(Clone, Copy, Debug)]
pub struct OrientationChanger {
    rc_left: bool,
    rc_right: bool,
}

impl OrientationChanger {
    pub fn new(orientation: LibraryOrientation) -> Self {
        let (rc_left, rc_right) = get_rc_flags(orientation);
        Self { rc_left, rc_right }
    }

    pub fn apply<T: PairedReadParts>(&self, read: &mut T) {
        if self.rc_left {
            let first = read.first_mut();
            *first = first.reverse_complement();
        }
        if self.rc_right {
            let second = read.second_mut();
            *second = second.reverse_complement();
        }
    }
}
