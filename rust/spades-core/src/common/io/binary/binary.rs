// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::collections::{BTreeMap, HashMap};
use std::hash::{BuildHasher, Hash};
use std::io::{self, Read, Write};

use super::binary_fwd::Serializer;

const LEB_BUFFER_SIZE: usize = 10;

pub fn bin_write<T: Serializer, W: Write + ?Sized>(stream: &mut W, value: &T) -> io::Result<()> {
    value.write(stream)
}

pub fn bin_read<T: Serializer, R: Read + ?Sized>(stream: &mut R) -> io::Result<T> {
    T::read(stream)
}

pub fn bin_read_into<T: Serializer, R: Read + ?Sized>(
    stream: &mut R,
    value: &mut T,
) -> io::Result<()> {
    value.read_into(stream)
}

/// Writes an unsigned integer in the SPAdes ULEB128 representation.
pub fn encode_uleb128<W: Write + ?Sized>(mut value: u64, stream: &mut W) -> io::Result<()> {
    let mut buffer = [0; LEB_BUFFER_SIZE];
    let mut count = 0;
    loop {
        let mut byte = (value & 0x7f) as u8;
        value >>= 7;
        if value != 0 {
            byte |= 0x80;
        }
        buffer[count] = byte;
        count += 1;
        if value == 0 {
            return stream.write_all(&buffer[..count]);
        }
    }
}

pub fn decode_uleb128<R: Read + ?Sized>(stream: &mut R) -> io::Result<u64> {
    let mut value = 0;
    for shift in (0..64).step_by(7) {
        let byte = u8::read_raw(stream)?;
        if shift == 63 && byte > 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "ULEB128 overflow",
            ));
        }
        value |= u64::from(byte & 0x7f) << shift;
        if byte & 0x80 == 0 {
            return Ok(value);
        }
    }
    unreachable!("the final ULEB128 byte cannot continue")
}

/// Writes a signed integer in the SPAdes SLEB128 representation.
pub fn encode_sleb128<W: Write + ?Sized>(mut value: i64, stream: &mut W) -> io::Result<()> {
    let mut buffer = [0; LEB_BUFFER_SIZE];
    let mut count = 0;
    loop {
        let mut byte = (value & 0x7f) as u8;
        value >>= 7;
        let done = (value == 0 && byte & 0x40 == 0) || (value == -1 && byte & 0x40 != 0);
        if !done {
            byte |= 0x80;
        }
        buffer[count] = byte;
        count += 1;
        if done {
            return stream.write_all(&buffer[..count]);
        }
    }
}

pub fn decode_sleb128<R: Read + ?Sized>(stream: &mut R) -> io::Result<i64> {
    let mut value = 0;
    for shift in (0..64).step_by(7) {
        let byte = u8::read_raw(stream)?;
        if shift == 63 && byte != 0 && byte != 0x7f {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "SLEB128 overflow",
            ));
        }
        value |= u64::from(byte & 0x7f) << shift;
        if byte & 0x80 == 0 {
            if byte & 0x40 != 0 && shift + 7 < 64 {
                value |= u64::MAX << (shift + 7);
            }
            return Ok(value as i64);
        }
    }
    unreachable!("the final SLEB128 byte cannot continue")
}

/// Scalar or composite data with a defined native byte layout for raw archive access.
pub trait NativeValue: Sized {
    fn write_raw<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()>;
    fn read_raw<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self>;
}

macro_rules! native_value {
    ($($ty:ty),+ $(,)?) => {$ (
        impl NativeValue for $ty {
            fn write_raw<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
                stream.write_all(&self.to_ne_bytes())
            }

            fn read_raw<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
                let mut bytes = [0; std::mem::size_of::<Self>()];
                stream.read_exact(&mut bytes)?;
                Ok(Self::from_ne_bytes(bytes))
            }
        }
    )+};
}

native_value!(u8, i8, u16, i16, u32, i32, u64, i64, usize, isize, f32, f64);

impl NativeValue for bool {
    fn write_raw<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        u8::from(*self).write_raw(stream)
    }

    fn read_raw<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(u8::read_raw(stream)? != 0)
    }
}

macro_rules! raw_serializer {
    ($($ty:ty),+ $(,)?) => {$ (
        impl Serializer for $ty {
            fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
                self.write_raw(stream)
            }

            fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
                Self::read_raw(stream)
            }
        }
    )+};
}

raw_serializer!(u8, i8, f32, f64, bool);

macro_rules! leb_serializer {
    ($encoded:ty, $encode:ident, $decode:ident, $($ty:ty),+ $(,)?) => {$ (
        impl Serializer for $ty {
            fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
                $encode(*self as $encoded, stream)
            }

            fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
                Ok($decode(stream)? as Self)
            }
        }
    )+};
}

leb_serializer!(u64, encode_uleb128, decode_uleb128, u16, u32, u64, usize);
leb_serializer!(i64, encode_sleb128, decode_sleb128, i16, i32, i64, isize);

pub struct StreamArchiveWriter<'a, W: ?Sized> {
    stream: &'a mut W,
}

impl<'a, W: Write + ?Sized> StreamArchiveWriter<'a, W> {
    pub fn new(stream: &'a mut W) -> Self {
        Self { stream }
    }

    pub fn write<T: Serializer>(&mut self, value: &T) -> io::Result<()> {
        bin_write(self.stream, value)
    }

    pub fn raw<T: NativeValue>(&mut self, value: &T) -> io::Result<()> {
        value.write_raw(self.stream)
    }

    pub fn raw_array<T: NativeValue>(&mut self, values: &[T]) -> io::Result<()> {
        for value in values {
            self.raw(value)?;
        }
        Ok(())
    }

    pub fn stream(&mut self) -> &mut W {
        self.stream
    }
}

pub struct StreamArchiveReader<'a, R: ?Sized> {
    stream: &'a mut R,
}

impl<'a, R: Read + ?Sized> StreamArchiveReader<'a, R> {
    pub fn new(stream: &'a mut R) -> Self {
        Self { stream }
    }

    pub fn read<T: Serializer>(&mut self, value: &mut T) -> io::Result<()> {
        bin_read_into(self.stream, value)
    }

    pub fn raw<T: NativeValue>(&mut self, value: &mut T) -> io::Result<()> {
        *value = T::read_raw(self.stream)?;
        Ok(())
    }

    pub fn raw_array<T: NativeValue>(&mut self, values: &mut [T]) -> io::Result<()> {
        for value in values {
            self.raw(value)?;
        }
        Ok(())
    }

    pub fn stream(&mut self) -> &mut R {
        self.stream
    }

    pub fn get<T: Serializer>(&mut self) -> io::Result<T> {
        bin_read(self.stream)
    }
}

impl<T: Serializer, const N: usize> Serializer for [T; N] {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        for value in self {
            bin_write(stream, value)?;
        }
        Ok(())
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let values = (0..N)
            .map(|_| bin_read(stream))
            .collect::<io::Result<Vec<T>>>()?;
        Ok(values
            .try_into()
            .unwrap_or_else(|_| unreachable!("one value per array slot")))
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        for value in self {
            bin_read_into(stream, value)?;
        }
        Ok(())
    }
}

pub(super) fn write_string_bytes<W: Write + ?Sized>(
    stream: &mut W,
    bytes: &[u8],
) -> io::Result<()> {
    bin_write(stream, &bytes.len())?;
    stream.write_all(bytes)
}

pub(super) fn read_string_bytes<R: Read + ?Sized>(stream: &mut R) -> io::Result<Vec<u8>> {
    let size: usize = bin_read(stream)?;
    let mut bytes = Vec::new();
    stream.take(size as u64).read_to_end(&mut bytes)?;
    if bytes.len() != size {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "truncated binary string",
        ));
    }
    Ok(bytes)
}

impl Serializer for String {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        write_string_bytes(stream, self.as_bytes())
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        String::from_utf8(read_string_bytes(stream)?)
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))
    }
}

impl<T: Serializer> Serializer for Vec<T> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, &self.len())?;
        for value in self {
            bin_write(stream, value)?;
        }
        Ok(())
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let size: usize = bin_read(stream)?;
        let mut values = Vec::new();
        for _ in 0..size {
            values.push(bin_read(stream)?);
        }
        Ok(values)
    }
}

impl<T: Serializer> Serializer for Box<T> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        bin_write(stream, self.as_ref())
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        Ok(Box::new(bin_read(stream)?))
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        bin_read_into(stream, self.as_mut())
    }
}

pub struct MapSerializer;

impl MapSerializer {
    pub fn write<'a, K: Serializer + 'a, V: Serializer + 'a, W: Write + ?Sized>(
        stream: &mut W,
        size: usize,
        entries: impl Iterator<Item = (&'a K, &'a V)>,
    ) -> io::Result<()> {
        bin_write(stream, &size)?;
        for (key, value) in entries {
            bin_write(stream, key)?;
            bin_write(stream, value)?;
        }
        Ok(())
    }

    pub fn read<K: Serializer, V: Serializer, R: Read + ?Sized>(
        stream: &mut R,
        mut insert: impl FnMut(K, V),
    ) -> io::Result<()> {
        let size: usize = bin_read(stream)?;
        for _ in 0..size {
            let key = bin_read(stream)?;
            let value = bin_read(stream)?;
            insert(key, value);
        }
        Ok(())
    }
}

impl<K: Serializer + Ord, V: Serializer> Serializer for BTreeMap<K, V> {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        MapSerializer::write(stream, self.len(), self.iter())
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let mut map = Self::new();
        map.read_into(stream)?;
        Ok(map)
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.clear();
        MapSerializer::read(stream, |key, value| {
            self.entry(key).or_insert(value);
        })
    }
}

impl<K: Serializer + Eq + Hash, V: Serializer, S: BuildHasher + Default> Serializer
    for HashMap<K, V, S>
{
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        MapSerializer::write(stream, self.len(), self.iter())
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let mut map = Self::default();
        map.read_into(stream)?;
        Ok(map)
    }

    fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
        self.clear();
        MapSerializer::read(stream, |key, value| {
            self.entry(key).or_insert(value);
        })
    }
}

pub struct BinOStream<'a, W: ?Sized> {
    stream: &'a mut W,
}

impl<'a, W: Write + ?Sized> BinOStream<'a, W> {
    pub fn new(stream: &'a mut W) -> Self {
        Self { stream }
    }

    pub fn write<T: Serializer>(&mut self, value: &T) -> io::Result<&mut Self> {
        bin_write(self.stream, value)?;
        Ok(self)
    }

    pub fn stream(&mut self) -> &mut W {
        self.stream
    }
}

pub struct BinIStream<'a, R: ?Sized> {
    stream: &'a mut R,
}

impl<'a, R: Read + ?Sized> BinIStream<'a, R> {
    pub fn new(stream: &'a mut R) -> Self {
        Self { stream }
    }

    pub fn read_into<T: Serializer>(&mut self, value: &mut T) -> io::Result<&mut Self> {
        bin_read_into(self.stream, value)?;
        Ok(self)
    }

    pub fn read<T: Serializer>(&mut self) -> io::Result<T> {
        bin_read(self.stream)
    }

    pub fn stream(&mut self) -> &mut R {
        self.stream
    }
}
