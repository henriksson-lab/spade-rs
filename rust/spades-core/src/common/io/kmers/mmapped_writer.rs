// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::{File, OpenOptions};
use std::io::{self, Seek, SeekFrom, Write};
use std::marker::PhantomData;
use std::mem::size_of;
use std::path::Path;

use bytemuck::{Pod, cast_slice, cast_slice_mut};
use memmap2::{MmapMut, MmapOptions};

pub struct MmappedWriter {
    file: File,
    map: Option<MmapMut>,
    bytes_written: usize,
    file_offset: u64,
    file_backed: bool,
}

impl MmappedWriter {
    /// Truncates the output and maps reserved windows directly into it.
    ///
    /// # Safety
    /// The caller must prevent all other access to mapped regions and prevent
    /// truncation/replacement of the file until this writer is finished.
    pub unsafe fn new(path: &Path) -> io::Result<Self> {
        Self::open(path, true)
    }

    /// Truncates the output and buffers each reserved window in a private map.
    pub fn buffered(path: &Path) -> io::Result<Self> {
        Self::open(path, false)
    }

    fn open(path: &Path, file_backed: bool) -> io::Result<Self> {
        let mut options = OpenOptions::new();
        options.read(true).write(true).create(true).truncate(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o660);
        }
        Ok(Self {
            file: options.open(path)?,
            map: None,
            bytes_written: 0,
            file_offset: 0,
            file_backed,
        })
    }

    fn flush_map(&mut self) -> io::Result<()> {
        let Some(map) = self.map.as_ref() else {
            return Ok(());
        };
        if self.file_backed {
            map.flush()?;
        } else {
            self.file.seek(SeekFrom::Start(self.file_offset))?;
            self.file.write_all(map)?;
        }
        Ok(())
    }

    pub fn reserve(&mut self, amount: usize) -> io::Result<()> {
        let next_offset = self
            .file_offset
            .checked_add(self.bytes_written as u64)
            .ok_or_else(|| io::Error::other("mapped writer offset overflow"))?;
        self.flush_map()?;
        self.map = None;
        self.file_offset = next_offset;
        self.bytes_written = 0;
        if amount == 0 {
            return Ok(());
        }
        let length = self
            .file_offset
            .checked_add(amount as u64)
            .ok_or_else(|| io::Error::other("mapped writer length overflow"))?;
        if self.file.metadata()?.len() < length {
            self.file.set_len(length)?;
        }
        let map = if self.file_backed {
            // SAFETY: Direct writers are created only under the exclusive-file
            // contract. The file was extended to include the full map above.
            unsafe {
                MmapOptions::new()
                    .offset(self.file_offset)
                    .len(amount)
                    .map_mut(&self.file)
            }?
        } else {
            let mut map = MmapMut::map_anon(amount)?;
            // Preserve any overlap with an earlier reserved but unwritten window.
            self.file.seek(SeekFrom::Start(self.file_offset))?;
            std::io::Read::read_exact(&mut self.file, &mut map)?;
            map
        };
        self.map = Some(map);
        Ok(())
    }

    pub fn good(&self) -> bool {
        self.bytes_written < self.size()
    }
    pub fn size(&self) -> usize {
        self.data().len()
    }
    pub fn data(&self) -> &[u8] {
        self.map.as_deref().unwrap_or(&[])
    }
    pub fn data_mut(&mut self) -> &mut [u8] {
        self.map.as_deref_mut().unwrap_or(&mut [])
    }

    /// Commits output and reports errors from flushing before closing the file.
    pub fn finish(mut self) -> io::Result<()> {
        self.flush()?;
        self.map.take();
        Ok(())
    }
}

impl Write for MmappedWriter {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let start = self.bytes_written;
        let count = bytes.len().min(self.size() - start);
        self.data_mut()[start..start + count].copy_from_slice(&bytes[..count]);
        self.bytes_written += count;
        Ok(count)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flush_map()
    }
}

impl Drop for MmappedWriter {
    fn drop(&mut self) {
        let _ = self.flush_map();
    }
}

fn record_width<T: Pod>(elcnt: usize) -> io::Result<usize> {
    size_of::<T>()
        .checked_mul(elcnt)
        .filter(|&value| value != 0)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid mapped record width"))
}

pub struct MmappedRecordArrayWriter<T: Pod> {
    writer: MmappedWriter,
    elcnt: usize,
    word: PhantomData<T>,
}

impl<T: Pod> MmappedRecordArrayWriter<T> {
    /// # Safety
    /// The output must satisfy the exclusive-file contract of `MmappedWriter::new`.
    pub unsafe fn new(path: &Path, elcnt: usize) -> io::Result<Self> {
        record_width::<T>(elcnt)?;
        // SAFETY: Delegated to the caller of this constructor.
        Ok(Self {
            writer: unsafe { MmappedWriter::new(path) }?,
            elcnt,
            word: PhantomData,
        })
    }

    pub fn buffered(path: &Path, elcnt: usize) -> io::Result<Self> {
        record_width::<T>(elcnt)?;
        Ok(Self {
            writer: MmappedWriter::buffered(path)?,
            elcnt,
            word: PhantomData,
        })
    }

    pub fn write(&mut self, words: &[T]) -> io::Result<()> {
        if !words.len().is_multiple_of(self.elcnt) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "input ends inside a record",
            ));
        }
        self.writer.write_all(cast_slice(words))
    }

    pub fn reserve(&mut self, amount: usize) -> io::Result<()> {
        let bytes = record_width::<T>(self.elcnt)?
            .checked_mul(amount)
            .ok_or_else(|| io::Error::other("mapped record reservation overflow"))?;
        self.writer.reserve(bytes)
    }

    pub fn resize(&mut self, amount: usize) -> io::Result<()> {
        self.reserve(amount)
    }
    pub fn size(&self) -> usize {
        self.data().len() / self.elcnt
    }
    pub fn data(&self) -> &[T] {
        let data = self.writer.data();
        if data.is_empty() {
            &[]
        } else {
            cast_slice(data)
        }
    }

    pub fn data_mut(&mut self) -> &mut [T] {
        let data = self.writer.data_mut();
        if data.is_empty() {
            &mut []
        } else {
            cast_slice_mut(data)
        }
    }
    pub fn iter(&self) -> std::slice::ChunksExact<'_, T> {
        self.data().chunks_exact(self.elcnt)
    }
    pub fn iter_mut(&mut self) -> std::slice::ChunksExactMut<'_, T> {
        let elcnt = self.elcnt;
        self.data_mut().chunks_exact_mut(elcnt)
    }
    pub fn finish(self) -> io::Result<()> {
        self.writer.finish()
    }
}

pub struct MmappedRecordWriter<T: Pod>(MmappedRecordArrayWriter<T>);

impl<T: Pod> MmappedRecordWriter<T> {
    /// # Safety
    /// The output must satisfy the exclusive-file contract of `MmappedWriter::new`.
    pub unsafe fn new(path: &Path) -> io::Result<Self> {
        // SAFETY: Delegated to the caller of this constructor.
        unsafe { MmappedRecordArrayWriter::new(path, 1) }.map(Self)
    }

    pub fn buffered(path: &Path) -> io::Result<Self> {
        MmappedRecordArrayWriter::buffered(path, 1).map(Self)
    }
    pub fn write(&mut self, words: &[T]) -> io::Result<()> {
        self.0.write(words)
    }
    pub fn reserve(&mut self, amount: usize) -> io::Result<()> {
        self.0.reserve(amount)
    }
    pub fn resize(&mut self, amount: usize) -> io::Result<()> {
        self.0.resize(amount)
    }
    pub fn size(&self) -> usize {
        self.0.size()
    }
    pub fn data(&self) -> &[T] {
        self.0.data()
    }
    pub fn data_mut(&mut self) -> &mut [T] {
        self.0.data_mut()
    }
    pub fn iter(&self) -> std::slice::Iter<'_, T> {
        self.data().iter()
    }
    pub fn iter_mut(&mut self) -> std::slice::IterMut<'_, T> {
        self.data_mut().iter_mut()
    }
    pub fn finish(self) -> io::Result<()> {
        self.0.finish()
    }
}
