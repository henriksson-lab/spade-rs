// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};
use std::path::PathBuf;

use super::super::Serializer;

impl Serializer for PathBuf {
    #[cfg(unix)]
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        use std::os::unix::ffi::OsStrExt;

        super::super::binary::write_string_bytes(stream, self.as_os_str().as_bytes())
    }

    #[cfg(unix)]
    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        use std::ffi::OsString;
        use std::os::unix::ffi::OsStringExt;

        Ok(OsString::from_vec(super::super::binary::read_string_bytes(stream)?).into())
    }

    #[cfg(not(unix))]
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        let path = self.to_str().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "path cannot be encoded as UTF-8",
            )
        })?;
        super::super::binary::write_string_bytes(stream, path.as_bytes())
    }

    #[cfg(not(unix))]
    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        super::super::bin_read::<String, _>(stream).map(PathBuf::from)
    }
}
