// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved
// See file LICENSE for details.

use std::io;

use super::read_stream::ReadStreamSource;

pub struct VectorReadStream<T> {
    data: Vec<T>,
    pos: usize,
    closed: bool,
}

impl<T> VectorReadStream<T> {
    pub fn new(data: Vec<T>) -> Self {
        Self {
            data,
            pos: 0,
            closed: false,
        }
    }

    pub fn from_item(item: T) -> Self {
        Self::new(vec![item])
    }
}

impl<T: Clone + Send> ReadStreamSource<T> for VectorReadStream<T> {
    fn eof(&mut self) -> bool {
        self.pos == self.data.len()
    }

    fn read(&mut self, value: &mut T) -> io::Result<()> {
        let next = self.data.get(self.pos).ok_or_else(|| {
            io::Error::new(io::ErrorKind::UnexpectedEof, "vector read stream exhausted")
        })?;
        value.clone_from(next);
        self.pos += 1;
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        self.closed = true;
        Ok(())
    }

    fn is_open(&self) -> bool {
        !self.closed
    }

    fn reset(&mut self) -> io::Result<()> {
        self.pos = 0;
        Ok(())
    }
}
