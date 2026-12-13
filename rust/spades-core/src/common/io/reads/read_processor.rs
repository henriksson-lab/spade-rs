// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, sync_channel};
use std::sync::{Arc, Mutex};
use std::thread;

use crate::common::utils::logger::workflow::inherit;

use super::read_stream::ReadStreamSource;

pub struct ReadProcessor {
    nthreads: usize,
    read: usize,
    processed: usize,
}

impl ReadProcessor {
    pub fn new(nthreads: usize) -> Self {
        Self {
            nthreads,
            read: 0,
            processed: 0,
        }
    }

    pub fn read(&self) -> usize {
        self.read
    }

    pub fn processed(&self) -> usize {
        self.processed
    }

    fn run_single<T: Default>(
        &mut self,
        reader: &mut impl ReadStreamSource<T>,
        operation: impl Fn(T) -> bool,
    ) -> io::Result<bool> {
        while !reader.eof() {
            let mut read = T::default();
            reader.read(&mut read)?;
            self.read += 1;
            self.processed += 1;
            if operation(read) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn run_single_with_writer<T: Default, U>(
        &mut self,
        reader: &mut impl ReadStreamSource<T>,
        operation: impl Fn(T) -> Option<U>,
        mut writer: impl FnMut(U) -> io::Result<()>,
    ) -> io::Result<()> {
        while !reader.eof() {
            let mut read = T::default();
            reader.read(&mut read)?;
            self.read += 1;
            let result = operation(read);
            self.processed += 1;
            if let Some(result) = result {
                writer(result)?;
            }
        }
        Ok(())
    }

    pub fn run<T: Default + Send>(
        &mut self,
        reader: &mut impl ReadStreamSource<T>,
        operation: impl Fn(T) -> bool + Sync,
    ) -> io::Result<bool> {
        if self.nthreads < 2 {
            return self.run_single(reader, operation);
        }

        let stop = AtomicBool::new(false);
        let capacity = 2 * self.nthreads.next_power_of_two();
        thread::scope(|scope| {
            let (sender, receiver) = sync_channel(capacity);
            let receiver = Arc::new(Mutex::new(receiver));
            let stop = &stop;
            let operation = &operation;
            let mut workers = Vec::with_capacity(self.nthreads - 1);
            for _ in 1..self.nthreads {
                let receiver = Arc::clone(&receiver);
                workers.push(scope.spawn(inherit(move || {
                    let mut processed = 0;
                    while let Some(read) = receive(&receiver) {
                        processed += 1;
                        if operation(read) {
                            stop.store(true, Ordering::Release);
                        }
                    }
                    processed
                })));
            }
            drop(receiver);

            let result = (|| -> io::Result<()> {
                while !reader.eof() {
                    let mut read = T::default();
                    reader.read(&mut read)?;
                    self.read += 1;
                    if sender.send(read).is_err() || stop.load(Ordering::Acquire) {
                        break;
                    }
                }
                Ok(())
            })();
            drop(sender);
            for worker in workers {
                self.processed += worker
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            }
            result.map(|_| stop.load(Ordering::Acquire))
        })
    }

    pub fn run_with_writer<T: Default + Send, U: Send>(
        &mut self,
        reader: &mut impl ReadStreamSource<T>,
        operation: impl Fn(T) -> Option<U> + Sync,
        mut writer: impl FnMut(U) -> io::Result<()>,
    ) -> io::Result<()> {
        if self.nthreads < 2 {
            return self.run_single_with_writer(reader, operation, writer);
        }

        let capacity = self.nthreads.next_power_of_two();
        thread::scope(|scope| {
            let (input_sender, input_receiver) = sync_channel(capacity);
            let (output_sender, output_receiver) = sync_channel(2 * capacity);
            let input_receiver = Arc::new(Mutex::new(input_receiver));
            let operation = &operation;
            let nthreads = self.nthreads;
            let count = &mut self.read;
            let feeder = scope.spawn(inherit(move || -> io::Result<()> {
                while !reader.eof() {
                    let mut read = T::default();
                    reader.read(&mut read)?;
                    *count += 1;
                    if input_sender.send(read).is_err() {
                        break;
                    }
                }
                Ok(())
            }));
            let mut workers = Vec::with_capacity(nthreads - 1);
            for _ in 1..nthreads {
                let input_receiver = Arc::clone(&input_receiver);
                let output_sender = output_sender.clone();
                workers.push(scope.spawn(inherit(move || {
                    let mut processed = 0;
                    while let Some(read) = receive(&input_receiver) {
                        processed += 1;
                        if let Some(result) = operation(read) {
                            if output_sender.send(result).is_err() {
                                break;
                            }
                        }
                    }
                    processed
                })));
            }
            drop(input_receiver);
            drop(output_sender);

            let mut output_result = Ok(());
            for result in output_receiver {
                // Drain pending output even if a writer fails so feeder and workers can finish.
                if output_result.is_ok() {
                    output_result = writer(result);
                }
            }
            for worker in workers {
                self.processed += worker
                    .join()
                    .unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            }
            feeder
                .join()
                .unwrap_or_else(|panic| std::panic::resume_unwind(panic))?;
            output_result
        })
    }
}

fn receive<T>(receiver: &Mutex<Receiver<T>>) -> Option<T> {
    receiver.lock().expect("read processor input").recv().ok()
}
