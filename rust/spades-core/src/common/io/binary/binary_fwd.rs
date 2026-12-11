// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2021-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};

/// A value with a SPAdes binary representation.
pub trait Serializer: Sized {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()>;
    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self>;

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        *self = Self::read(stream)?;
        Ok(())
    }
}
