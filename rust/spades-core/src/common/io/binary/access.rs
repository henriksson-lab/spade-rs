// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};

use super::{StreamArchiveReader, StreamArchiveWriter};

/// The two instantiations of a C++ `BinArchive` method.
pub trait BinArchive {
    fn bin_archive_write<W: Write + ?Sized>(
        &self,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()>;

    fn bin_archive_read<R: Read + ?Sized>(
        &mut self,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()>;
}

pub trait BinArchiveSaveLoad {
    fn bin_archive_load<R: Read + ?Sized>(
        &mut self,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()>;

    fn bin_archive_save<W: Write + ?Sized>(
        &self,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()>;
}

pub struct Access;

impl Access {
    pub fn bin_archive_write<T: BinArchive, W: Write + ?Sized>(
        value: &T,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()> {
        value.bin_archive_write(archive)
    }

    pub fn bin_archive_read<T: BinArchive, R: Read + ?Sized>(
        value: &mut T,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()> {
        value.bin_archive_read(archive)
    }

    pub fn bin_archive_load<T: BinArchiveSaveLoad, R: Read + ?Sized>(
        value: &mut T,
        archive: &mut StreamArchiveReader<'_, R>,
    ) -> io::Result<()> {
        value.bin_archive_load(archive)
    }

    pub fn bin_archive_save<T: BinArchiveSaveLoad, W: Write + ?Sized>(
        value: &T,
        archive: &mut StreamArchiveWriter<'_, W>,
    ) -> io::Result<()> {
        value.bin_archive_save(archive)
    }
}
