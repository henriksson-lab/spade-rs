// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};

use super::super::{Serializer, bin_read, bin_write};

impl<T: Serializer> Serializer for Option<T> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        if let Some(value) = self {
            bin_write(stream, &true)?;
            bin_write(stream, value)
        } else {
            bin_write(stream, &false)
        }
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        if bin_read::<bool, _>(stream)? {
            Ok(Some(bin_read(stream)?))
        } else {
            Ok(None)
        }
    }
}
