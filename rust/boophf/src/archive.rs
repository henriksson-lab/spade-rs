use std::io::{self, Read, Write};

pub(crate) fn read_array<const N: usize>(source: &mut (impl Read + ?Sized)) -> io::Result<[u8; N]> {
    let mut bytes = [0; N];
    source.read_exact(&mut bytes)?;
    Ok(bytes)
}

pub(crate) fn read_u64(source: &mut (impl Read + ?Sized)) -> io::Result<u64> {
    Ok(u64::from_ne_bytes(read_array(source)?))
}

pub(crate) fn read_usize(source: &mut (impl Read + ?Sized)) -> io::Result<usize> {
    Ok(usize::from_ne_bytes(read_array(source)?))
}

pub(crate) fn read_words<T>(
    source: &mut (impl Read + ?Sized),
    count: usize,
    convert: impl Fn(u64) -> T,
) -> io::Result<Vec<T>> {
    let mut result = Vec::new();
    let mut bytes = [0; 8192];
    let mut remaining = count;
    while remaining > 0 {
        let words = remaining.min(bytes.len() / 8);
        let chunk = &mut bytes[..words * 8];
        source.read_exact(chunk)?;
        result.try_reserve(words).map_err(allocation_error)?;
        result.extend(
            chunk
                .chunks_exact(8)
                .map(|word| convert(u64::from_ne_bytes(word.try_into().expect("8-byte word")))),
        );
        remaining -= words;
    }
    Ok(result)
}

pub(crate) fn write_words(
    target: &mut (impl Write + ?Sized),
    words: impl Iterator<Item = u64>,
) -> io::Result<()> {
    let mut bytes = [0; 8192];
    let mut filled = 0;
    for word in words {
        bytes[filled..filled + 8].copy_from_slice(&word.to_ne_bytes());
        filled += 8;
        if filled == bytes.len() {
            target.write_all(&bytes)?;
            filled = 0;
        }
    }
    target.write_all(&bytes[..filled])
}

pub(crate) fn invalid_archive(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

pub(crate) fn allocation_error(error: std::collections::TryReserveError) -> io::Error {
    io::Error::new(io::ErrorKind::OutOfMemory, error)
}
