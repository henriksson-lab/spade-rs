// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

use crate::common::io::append_suffix;

use super::{BinIStream, BinOStream, Serializer};

pub trait IoBase<T: ?Sized> {
    fn save(&mut self, basename: &Path, value: &T) -> io::Result<()>;
    fn load(&mut self, basename: &Path, value: &mut T) -> io::Result<bool>;
}

pub trait IoTraits: Sized {
    type Io: Default + IoBase<Self>;
}

pub fn save<T: IoTraits>(basename: &Path, value: &T) -> io::Result<()> {
    T::Io::default().save(basename, value)
}

pub fn load<T: IoTraits>(basename: &Path, value: &mut T) -> io::Result<bool> {
    T::Io::default().load(basename, value)
}

pub trait IoStream<T: ?Sized>: IoBase<T> {
    fn write<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        value: &T,
    ) -> io::Result<()>;
    fn read<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        value: &mut T,
    ) -> io::Result<bool>;
}

pub fn write<T, W>(stream: &mut W, value: &T) -> io::Result<()>
where
    T: IoTraits,
    T::Io: IoStream<T>,
    W: Write + ?Sized,
{
    T::Io::default().write(&mut BinOStream::new(stream), value)
}

pub fn read<T, R>(stream: &mut R, value: &mut T) -> io::Result<bool>
where
    T: IoTraits,
    T::Io: IoStream<T>,
    R: Read + ?Sized,
{
    T::Io::default().read(&mut BinIStream::new(stream), value)
}

pub trait IoSingleCodec<T: ?Sized> {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        value: &T,
    ) -> io::Result<()>;
    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        value: &mut T,
    ) -> io::Result<()>;
}

pub struct IoSingle<C> {
    name: &'static str,
    ext: &'static str,
    codec: C,
}

impl<C> IoSingle<C> {
    pub fn new(name: &'static str, ext: &'static str, codec: C) -> Self {
        Self { name, ext, codec }
    }

    pub fn name(&self) -> &'static str {
        self.name
    }

    pub fn save_empty(&self, basename: &Path) -> io::Result<()> {
        File::create(append_suffix(basename, self.ext))?;
        Ok(())
    }

    pub fn bin_read<T: ?Sized, R: Read + ?Sized>(
        &mut self,
        stream: &mut R,
        value: &mut T,
    ) -> io::Result<bool>
    where
        C: IoSingleCodec<T>,
    {
        self.read(&mut BinIStream::new(stream), value)
    }

    pub fn bin_write<T: ?Sized, W: Write + ?Sized>(
        &mut self,
        stream: &mut W,
        value: &T,
    ) -> io::Result<()>
    where
        C: IoSingleCodec<T>,
    {
        self.write(&mut BinOStream::new(stream), value)
    }

    pub fn bin_write_empty<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        BinOStream::new(stream).write(&false)?;
        Ok(())
    }
}

impl<T: ?Sized, C: IoSingleCodec<T>> IoBase<T> for IoSingle<C> {
    fn save(&mut self, basename: &Path, value: &T) -> io::Result<()> {
        let file = File::create(append_suffix(basename, self.ext))?;
        let mut writer = BufWriter::new(file);
        self.codec
            .save_impl(&mut BinOStream::new(&mut writer), value)?;
        writer.flush()
    }

    fn load(&mut self, basename: &Path, value: &mut T) -> io::Result<bool> {
        let file = File::open(append_suffix(basename, self.ext))?;
        let mut reader = BufReader::new(file);
        if reader.fill_buf()?.is_empty() {
            return Ok(false);
        }
        self.codec
            .load_impl(&mut BinIStream::new(&mut reader), value)?;
        Ok(true)
    }
}

impl<T: ?Sized, C: IoSingleCodec<T>> IoStream<T> for IoSingle<C> {
    fn write<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        value: &T,
    ) -> io::Result<()> {
        stream.write(&true)?;
        self.codec.save_impl(stream, value)
    }

    fn read<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        value: &mut T,
    ) -> io::Result<bool> {
        let present = stream.read::<bool>()?;
        if present {
            self.codec.load_impl(stream, value)?;
        }
        Ok(present)
    }
}

pub struct SerializerCodec;

impl<T: Serializer> IoSingleCodec<T> for SerializerCodec {
    fn save_impl<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        value: &T,
    ) -> io::Result<()> {
        stream.write(value)?;
        Ok(())
    }

    fn load_impl<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        value: &mut T,
    ) -> io::Result<()> {
        stream.read_into(value)?;
        Ok(())
    }
}

pub type IoSingleDefault = IoSingle<SerializerCodec>;

impl IoSingleDefault {
    pub fn from_serializer(name: &'static str, ext: &'static str) -> Self {
        Self::new(name, ext, SerializerCodec)
    }
}

pub struct IoCollection<C> {
    io: C,
}

impl<C> IoCollection<C> {
    pub fn new(io: C) -> Self {
        Self { io }
    }
}

impl<T, C: IoBase<T>> IoBase<[T]> for IoCollection<C> {
    fn save(&mut self, basename: &Path, values: &[T]) -> io::Result<()> {
        for (index, value) in values.iter().enumerate() {
            self.io
                .save(&append_suffix(basename, &format!("_{index}")), value)?;
        }
        Ok(())
    }

    fn load(&mut self, basename: &Path, values: &mut [T]) -> io::Result<bool> {
        let mut loaded = true;
        for (index, value) in values.iter_mut().enumerate() {
            loaded &= self
                .io
                .load(&append_suffix(basename, &format!("_{index}")), value)?;
        }
        Ok(loaded)
    }
}

impl<T, C: IoStream<T>> IoStream<[T]> for IoCollection<C> {
    fn write<W: Write + ?Sized>(
        &mut self,
        stream: &mut BinOStream<'_, W>,
        values: &[T],
    ) -> io::Result<()> {
        for value in values {
            self.io.write(stream, value)?;
        }
        Ok(())
    }

    fn read<R: Read + ?Sized>(
        &mut self,
        stream: &mut BinIStream<'_, R>,
        values: &mut [T],
    ) -> io::Result<bool> {
        let mut loaded = true;
        for value in values {
            loaded &= self.io.read(stream, value)?;
        }
        Ok(loaded)
    }
}
