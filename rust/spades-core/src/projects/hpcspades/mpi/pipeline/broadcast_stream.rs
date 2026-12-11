// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Read, Write};

use super::partask_mpi::World;

const BUFFER_SIZE: usize = 1 << 20;
const STREAM_TAG: i32 = 401;

#[derive(Clone, Copy)]
enum Endpoint {
    Broadcast(usize),
    Rank(usize),
}

pub enum Peer {
    SendTo(usize),
    ReceiveFrom(usize),
    Idle,
}

pub struct StreamWriter<'a> {
    world: &'a World,
    endpoint: Endpoint,
    buffer: Vec<u8>,
}

impl<'a> StreamWriter<'a> {
    fn new(world: &'a World, endpoint: Endpoint, buffer: Vec<u8>) -> Self {
        Self {
            world,
            endpoint,
            buffer,
        }
    }

    fn send_length(&self, length: usize) -> io::Result<()> {
        send(
            self.world,
            self.endpoint,
            &mut (length as u32).to_le_bytes(),
        )
    }

    fn finish(mut self) -> io::Result<()> {
        self.flush()?;
        self.send_length(0)
    }
}

impl Write for StreamWriter<'_> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        if self.buffer.len() == BUFFER_SIZE {
            self.flush()?;
        }
        let count = data.len().min(BUFFER_SIZE - self.buffer.len());
        self.buffer.extend_from_slice(&data[..count]);
        Ok(count)
    }

    fn flush(&mut self) -> io::Result<()> {
        if !self.buffer.is_empty() {
            self.send_length(self.buffer.len())?;
            send(self.world, self.endpoint, &mut self.buffer)?;
            self.buffer.clear();
        }
        Ok(())
    }
}

pub struct StreamReader<'a> {
    world: &'a World,
    endpoint: Endpoint,
    position: usize,
    buffer: Vec<u8>,
    eof: bool,
}

impl<'a> StreamReader<'a> {
    fn new(world: &'a World, endpoint: Endpoint, buffer: Vec<u8>) -> Self {
        Self {
            world,
            endpoint,
            position: 0,
            buffer,
            eof: false,
        }
    }

    fn next_block(&mut self) -> io::Result<()> {
        let mut length = [0; size_of::<u32>()];
        receive(self.world, self.endpoint, &mut length)?;
        let length = u32::from_le_bytes(length) as usize;
        if length > BUFFER_SIZE {
            self.eof = true;
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid MPI stream block length",
            ));
        }
        self.position = 0;
        self.buffer.resize(length, 0);
        self.eof = length == 0;
        if !self.eof {
            receive(self.world, self.endpoint, &mut self.buffer)?;
        }
        Ok(())
    }

    fn finish(&mut self) -> io::Result<()> {
        io::copy(self, &mut io::sink()).map(|_| ())
    }
}

impl Read for StreamReader<'_> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() || self.eof {
            return Ok(0);
        }
        if self.position == self.buffer.len() {
            self.next_block()?;
        }
        let count = output.len().min(self.buffer.len() - self.position);
        output[..count].copy_from_slice(&self.buffer[self.position..self.position + count]);
        self.position += count;
        Ok(count)
    }
}

pub type BroadcastWriter<'a> = StreamWriter<'a>;
pub type BroadcastReader<'a> = StreamReader<'a>;

fn send(world: &World, endpoint: Endpoint, bytes: &mut [u8]) -> io::Result<()> {
    match endpoint {
        Endpoint::Broadcast(root) => world.membroadcast(bytes, root),
        Endpoint::Rank(rank) => world.memsend(bytes, rank, STREAM_TAG),
    }
}

fn receive(world: &World, endpoint: Endpoint, bytes: &mut [u8]) -> io::Result<()> {
    match endpoint {
        Endpoint::Broadcast(root) => world.membroadcast(bytes, root),
        Endpoint::Rank(rank) => world.memrecv(bytes, rank, Some(STREAM_TAG)),
    }
}

fn stream_buffer() -> io::Result<Vec<u8>> {
    let mut buffer = Vec::new();
    buffer
        .try_reserve_exact(BUFFER_SIZE)
        .map_err(io::Error::other)?;
    Ok(buffer)
}

/// Transfers one reduction level. Ranks participate in disjoint sender/receiver pairs.
pub fn exchange(
    world: &World,
    peer: Peer,
    encode: impl FnOnce(&mut StreamWriter<'_>) -> io::Result<()>,
    decode: impl FnOnce(&mut StreamReader<'_>) -> io::Result<()>,
) -> io::Result<()> {
    let buffer = world.agree(match peer {
        Peer::Idle => Ok(Vec::new()),
        Peer::SendTo(_) | Peer::ReceiveFrom(_) => stream_buffer(),
    })?;
    let result = match peer {
        Peer::SendTo(rank) => {
            let mut output = StreamWriter::new(world, Endpoint::Rank(rank), buffer);
            let result = encode(&mut output);
            result.and(output.finish())
        }
        Peer::ReceiveFrom(rank) => {
            let mut input = StreamReader::new(world, Endpoint::Rank(rank), buffer);
            let result = decode(&mut input);
            result.and(input.finish())
        }
        Peer::Idle => Ok(()),
    };
    world.agree(result)
}

/// Streams bytes from one rank into all peers with bounded scratch memory.
/// Non-root ranks consume any trailing blocks even if their decoder fails.
pub fn transfer(
    world: &World,
    root: usize,
    encode: impl FnOnce(&mut BroadcastWriter<'_>) -> io::Result<()>,
    decode: impl FnOnce(&mut BroadcastReader<'_>) -> io::Result<()>,
) -> io::Result<()> {
    transfer_with(
        world,
        root,
        &mut (),
        |_, output| encode(output),
        |_, input| decode(input),
    )
}

pub fn transfer_with<T>(
    world: &World,
    root: usize,
    value: &mut T,
    encode: impl FnOnce(&T, &mut BroadcastWriter<'_>) -> io::Result<()>,
    decode: impl FnOnce(&mut T, &mut BroadcastReader<'_>) -> io::Result<()>,
) -> io::Result<()> {
    if root >= world.world_size() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid MPI stream root",
        ));
    }

    let buffer = world.agree(stream_buffer())?;
    let endpoint = Endpoint::Broadcast(root);
    let (result, finish) = if world.world_rank() == root {
        let mut output = BroadcastWriter::new(world, endpoint, buffer);
        let result = encode(value, &mut output);
        (result, output.finish())
    } else {
        let mut input = BroadcastReader::new(world, endpoint, buffer);
        let result = decode(value, &mut input);
        (result, input.finish())
    };
    world.agree(result.and(finish))
}
