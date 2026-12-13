// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2019-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::sync_channel;
use std::thread;

use crate::common::utils::logger::workflow::inherit;

use super::read_stream::ReadStream;

/// Prefetch ordered batches from an exclusively borrowed stream for one consumer.
pub(super) fn read_batches<R: Default + Send>(
    stream: &mut ReadStream<'_, R>,
    batch_size: usize,
    mut consume: impl FnMut(&R) -> io::Result<()>,
) -> io::Result<()> {
    debug_assert!(batch_size > 0);
    let cancelled = AtomicBool::new(false);
    thread::scope(|scope| {
        let (ready, batches) = sync_channel::<Vec<R>>(0);
        let (recycle, spare) = sync_channel::<Vec<R>>(1);
        // The feeder starts with one buffer and borrows the other at its first handoff.
        recycle
            .send(Vec::with_capacity(batch_size))
            .expect("new recycle queue");
        let cancelled = &cancelled;
        let feeder = thread::Builder::new()
            .name("spades-read-prefetch".into())
            .spawn_scoped(
                scope,
                inherit(move || -> io::Result<()> {
                    let mut batch = Vec::with_capacity(batch_size);
                    loop {
                        while batch.len() < batch_size {
                            if cancelled.load(Ordering::Relaxed) {
                                return Ok(());
                            }
                            if stream.eof() {
                                if !batch.is_empty() {
                                    let _ = ready.send(batch);
                                }
                                return Ok(());
                            }
                            let mut record = R::default();
                            stream.read(&mut record)?;
                            batch.push(record);
                        }
                        if ready.send(batch).is_err() {
                            return Ok(());
                        }
                        let Ok(next) = spare.recv() else {
                            return Ok(());
                        };
                        batch = next;
                    }
                }),
            )?;

        let output = (|| {
            for mut batch in &batches {
                for record in &batch {
                    consume(record)?;
                }
                batch.clear();
                let _ = recycle.send(batch);
            }
            Ok(())
        })();

        // Closing both queues wakes the feeder on either handoff, even after an output error.
        cancelled.store(true, Ordering::Relaxed);
        drop(batches);
        drop(recycle);
        let input = feeder
            .join()
            .unwrap_or_else(|_| Err(io::Error::other("binary read prefetch worker panicked")));
        output.and(input)
    })
}
