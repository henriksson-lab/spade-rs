// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::{self, File};
use std::io::{self, Read};
#[cfg(not(unix))]
use std::io::{Seek, SeekFrom};
use std::marker::PhantomData;
use std::mem::size_of;
use std::path::{Path, PathBuf};

use bytemuck::{Pod, cast_slice, cast_slice_mut, try_cast_slice};
use memmap2::{Mmap, MmapMut, MmapOptions};

pub const DEFAULT_BLOCK_SIZE: usize = 64 * 1024 * 1024;

pub fn get_page_size() -> usize {
    page_size::get()
}

/// Maps one block at a time when used as a stream. The owned constructor
/// copies each block into anonymous memory and accepts externally owned files.
pub struct MmappedReader {
    file: File,
    unlink_path: Option<PathBuf>,
    map: Option<Mmap>,
    file_offset: u64,
    file_size: usize,
    block_size: usize,
    block_offset: usize,
    bytes_read: usize,
    file_backed: bool,
}

impl MmappedReader {
    /// Maps a file window without copying into an anonymous buffer.
    ///
    /// # Safety
    /// The mapped file window must stay unmodified and must not be truncated,
    /// including by other processes, while this reader or a clone exists.
    pub unsafe fn new(
        path: &Path,
        unlink: bool,
        block_size: usize,
        off: u64,
        sz: usize,
    ) -> io::Result<Self> {
        Self::open(path, unlink, block_size, off, sz, true)
    }

    pub fn read_owned(
        path: &Path,
        unlink: bool,
        block_size: usize,
        off: u64,
        sz: usize,
    ) -> io::Result<Self> {
        Self::open(path, unlink, block_size, off, sz, false)
    }

    fn open(
        path: &Path,
        unlink: bool,
        block_size: usize,
        off: u64,
        sz: usize,
        file_backed: bool,
    ) -> io::Result<Self> {
        let file = File::open(path)?;
        let available = file.metadata()?.len().checked_sub(off).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "mapping starts past end of file",
            )
        })?;
        let file_size = if sz == 0 {
            usize::try_from(available).map_err(invalid_mapping)?
        } else if sz as u64 <= available {
            sz
        } else {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "mapping extends past end of file",
            ));
        };
        let page_size = get_page_size();
        let block_size = if block_size < file_size {
            (block_size / page_size * page_size)
                .max(page_size)
                .min(file_size)
        } else {
            file_size
        };
        let mut reader = Self {
            file,
            unlink_path: None,
            map: None,
            file_offset: off,
            file_size,
            block_size,
            block_offset: 0,
            bytes_read: 0,
            file_backed,
        };
        reader.map_current_block()?;
        if unlink {
            reader.unlink_path = Some(path.to_owned());
        }
        Ok(reader)
    }

    pub fn try_clone(&self) -> io::Result<Self> {
        if self.unlink_path.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "cannot clone a mapping that owns cleanup",
            ));
        }
        let mut reader = Self {
            file: self.file.try_clone()?,
            unlink_path: None,
            map: None,
            file_offset: self.file_offset,
            file_size: self.file_size,
            block_size: self.block_size,
            block_offset: self.block_offset,
            bytes_read: self.bytes_read,
            file_backed: self.file_backed,
        };
        reader.map_current_block()?;
        Ok(reader)
    }

    fn map_current_block(&mut self) -> io::Result<()> {
        let length = self.block_size.min(self.file_size - self.block_offset);
        if length == 0 {
            self.map = None;
            return Ok(());
        }
        let offset = self.file_offset + self.block_offset as u64;
        let map = if self.file_backed {
            // SAFETY: File-backed readers can only be obtained under the
            // immutable-window contract of `new`, which also covers remapping.
            unsafe {
                MmapOptions::new()
                    .offset(offset)
                    .len(length)
                    .map(&self.file)
            }?
        } else {
            let mut map = MmapMut::map_anon(length)?;
            #[cfg(unix)]
            {
                use std::os::unix::fs::FileExt;
                self.file.read_exact_at(&mut map, offset)?;
            }
            #[cfg(not(unix))]
            {
                // Native Windows reads use a handle cursor rather than pread.
                let mut file = &self.file;
                file.seek(SeekFrom::Start(offset))?;
                file.read_exact(&mut map)?;
            }
            map.make_read_only()?
        };
        self.map = Some(map);
        Ok(())
    }

    fn remap(&mut self) -> io::Result<()> {
        let old_offset = self.block_offset;
        self.block_offset += self.data().len();
        if let Err(error) = self.map_current_block() {
            self.block_offset = old_offset;
            return Err(error);
        }
        Ok(())
    }

    /// Reads the next contiguous bytes and advances the stream. Like `skip`
    /// in the native reader, a borrowed slice cannot cross a block boundary.
    pub fn skip(&mut self, amount: usize) -> io::Result<&[u8]> {
        if amount > self.file_size - self.bytes_read {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "record extends past end of file",
            ));
        }
        if amount > 0 && self.cdata().is_empty() {
            self.remap()?;
        }
        let start = self.bytes_read - self.block_offset;
        if amount > self.data().len() - start {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "borrowed record crosses a mapping block",
            ));
        }
        self.bytes_read += amount;
        Ok(&self.data()[start..start + amount])
    }

    pub fn good(&self) -> bool {
        self.bytes_read < self.file_size
    }
    pub fn size(&self) -> usize {
        self.file_size
    }
    pub fn data_size(&self) -> usize {
        self.file_size
    }
    pub fn data(&self) -> &[u8] {
        self.map.as_deref().unwrap_or(&[])
    }
    pub fn cdata(&self) -> &[u8] {
        &self.data()[self.bytes_read - self.block_offset..]
    }
}

impl Read for MmappedReader {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() || !self.good() {
            return Ok(0);
        }
        if self.cdata().is_empty() {
            self.remap()?;
        }
        let count = self.cdata().len().min(output.len());
        output[..count].copy_from_slice(self.skip(count)?);
        Ok(count)
    }
}

impl Drop for MmappedReader {
    fn drop(&mut self) {
        self.map.take();
        if let Some(path) = self.unlink_path.take() {
            let _ = fs::remove_file(path);
        }
    }
}

fn invalid_mapping(error: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error.to_string())
}

fn record_width<T: Pod>(elcnt: usize) -> io::Result<usize> {
    size_of::<T>()
        .checked_mul(elcnt)
        .filter(|&width| width != 0)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid mapped record width"))
}

fn verify_records<T: Pod>(reader: &MmappedReader, elcnt: usize) -> io::Result<()> {
    if !reader.size().is_multiple_of(record_width::<T>(elcnt)?) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "mapping ends inside a record",
        ));
    }
    if !reader.data().is_empty() {
        try_cast_slice::<u8, T>(reader.data()).map_err(invalid_mapping)?;
    }
    Ok(())
}

pub struct MmappedRecordReader<T: Pod> {
    reader: MmappedReader,
    word: PhantomData<T>,
}

impl<T: Pod> MmappedRecordReader<T> {
    /// # Safety
    /// The file must satisfy the immutable-window contract of `MmappedReader::new`.
    pub unsafe fn new(
        path: &Path,
        unlink: bool,
        blocksize: usize,
        off: u64,
        sz: usize,
    ) -> io::Result<Self> {
        // SAFETY: Delegated to the caller of this constructor.
        Self::from_reader(unsafe { MmappedReader::new(path, unlink, blocksize, off, sz) }?)
    }

    pub fn read_owned(
        path: &Path,
        unlink: bool,
        blocksize: usize,
        off: u64,
        sz: usize,
    ) -> io::Result<Self> {
        Self::from_reader(MmappedReader::read_owned(path, unlink, blocksize, off, sz)?)
    }

    fn from_reader(reader: MmappedReader) -> io::Result<Self> {
        verify_records::<T>(&reader, 1)?;
        Ok(Self {
            reader,
            word: PhantomData,
        })
    }

    pub fn read(&mut self, output: &mut [T]) -> io::Result<()> {
        self.reader.read_exact(cast_slice_mut(output))
    }
    pub fn size(&self) -> usize {
        self.reader.size() / size_of::<T>()
    }
    pub fn data_size(&self) -> usize {
        self.reader.data_size()
    }
    pub fn good(&self) -> bool {
        self.reader.good()
    }
    /// Returns the currently mapped block.
    pub fn data(&self) -> &[T] {
        let data = self.reader.data();
        if data.is_empty() {
            &[]
        } else {
            cast_slice(data)
        }
    }
}

pub struct MmappedFileRecordIterator<T: Pod> {
    reader: MmappedRecordReader<T>,
    failed: bool,
}

impl<T: Pod> MmappedFileRecordIterator<T> {
    pub fn new(reader: MmappedRecordReader<T>) -> Self {
        Self {
            reader,
            failed: false,
        }
    }
    pub fn good(&self) -> bool {
        !self.failed && self.reader.good()
    }
}

impl<T: Pod> Iterator for MmappedFileRecordIterator<T> {
    type Item = io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        if !self.good() {
            return None;
        }
        let mut value = T::zeroed();
        match self.reader.read(std::slice::from_mut(&mut value)) {
            Ok(()) => Some(Ok(value)),
            Err(error) => {
                self.failed = true;
                Some(Err(error))
            }
        }
    }
}

impl<T: Pod> std::iter::FusedIterator for MmappedFileRecordIterator<T> {}

pub struct MmappedRecordArrayReader<T: Pod> {
    reader: MmappedReader,
    elcnt: usize,
    word: PhantomData<T>,
}

impl<T: Pod> MmappedRecordArrayReader<T> {
    /// Opens an explicitly empty archive payload. A seek to page alignment
    /// writes no padding when the payload contains zero records.
    pub fn empty_archive(path: &Path, elcnt: usize, off: u64) -> io::Result<Self> {
        Self::from_reader(
            MmappedReader {
                file: File::open(path)?,
                unlink_path: None,
                map: None,
                file_offset: off,
                file_size: 0,
                block_size: 0,
                block_offset: 0,
                bytes_read: 0,
                file_backed: false,
            },
            elcnt,
        )
    }
    /// # Safety
    /// The file must satisfy the immutable-window contract of `MmappedReader::new`.
    pub unsafe fn new(
        path: &Path,
        elcnt: usize,
        unlink: bool,
        off: u64,
        sz: usize,
    ) -> io::Result<Self> {
        // SAFETY: Delegated to the caller of this constructor.
        Self::from_reader(
            unsafe { MmappedReader::new(path, unlink, usize::MAX, off, sz) }?,
            elcnt,
        )
    }

    pub fn read_owned(
        path: &Path,
        elcnt: usize,
        unlink: bool,
        off: u64,
        sz: usize,
    ) -> io::Result<Self> {
        Self::from_reader(
            MmappedReader::read_owned(path, unlink, usize::MAX, off, sz)?,
            elcnt,
        )
    }

    fn from_reader(reader: MmappedReader, elcnt: usize) -> io::Result<Self> {
        verify_records::<T>(&reader, elcnt)?;
        Ok(Self {
            reader,
            elcnt,
            word: PhantomData,
        })
    }

    pub fn read(&mut self, output: &mut [T]) -> io::Result<()> {
        if !output.len().is_multiple_of(self.elcnt) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "destination ends inside a record",
            ));
        }
        self.reader.read_exact(cast_slice_mut(output))
    }

    pub fn size(&self) -> usize {
        self.data().len() / self.elcnt
    }
    pub fn data_size(&self) -> usize {
        self.reader.data_size()
    }
    pub fn elcnt(&self) -> usize {
        self.elcnt
    }
    pub fn data(&self) -> &[T] {
        let data = self.reader.data();
        if data.is_empty() {
            &[]
        } else {
            cast_slice(data)
        }
    }
    pub fn iter(&self) -> std::slice::ChunksExact<'_, T> {
        self.data().chunks_exact(self.elcnt)
    }
}

pub fn round_up(value: usize, boundary: usize) -> usize {
    value.div_ceil(boundary) * boundary
}

/// A lending iterator over records that fit within individual mapping blocks.
pub struct MmappedFileRecordArrayIterator<T: Pod> {
    reader: MmappedReader,
    width: usize,
    word: PhantomData<T>,
}

impl<T: Pod> MmappedFileRecordArrayIterator<T> {
    pub fn new(reader: MmappedReader, elcnt: usize) -> io::Result<Self> {
        verify_records::<T>(&reader, elcnt)?;
        let width = record_width::<T>(elcnt)?;
        if reader.block_size < reader.file_size && !reader.block_size.is_multiple_of(width) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "mapping block splits records",
            ));
        }
        Ok(Self {
            reader,
            width,
            word: PhantomData,
        })
    }

    pub fn good(&self) -> bool {
        self.reader.good()
    }
    pub fn reader(&self) -> &MmappedReader {
        &self.reader
    }

    pub fn next_record(&mut self) -> io::Result<Option<&[T]>> {
        if !self.good() {
            return Ok(None);
        }
        let record = self.reader.skip(self.width)?;
        try_cast_slice(record).map(Some).map_err(invalid_mapping)
    }
}
