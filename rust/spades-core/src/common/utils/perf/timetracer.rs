// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    cell::RefCell,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    rc::Rc,
    time::{Duration, Instant},
};

use serde::Serialize;

#[derive(Serialize)]
struct TraceEvent {
    name: String,
    ph: &'static str,
    ts: u128,
    dur: u128,
    pid: u32,
    tid: u32,
    args: TraceArgs,
}

#[derive(Serialize)]
struct TraceArgs {
    detail: String,
}

#[derive(Serialize)]
struct Trace<'a> {
    #[serde(rename = "traceEvents")]
    events: &'a [TraceEvent],
}

pub struct TimeTraceProfiler {
    start: Instant,
    granularity: Duration,
    events: RefCell<Vec<TraceEvent>>,
}

impl TimeTraceProfiler {
    pub fn new(granularity: u64) -> Self {
        Self {
            start: Instant::now(),
            granularity: Duration::from_micros(granularity),
            events: RefCell::new(Vec::new()),
        }
    }

    pub fn write(&self, path: &Path) -> io::Result<()> {
        let events = self.events.borrow();
        let mut output = BufWriter::new(File::create(path)?);
        serde_json::to_writer(&mut output, &Trace { events: &events }).map_err(io::Error::other)?;
        output.flush()
    }
}

#[must_use]
pub struct TimeTraceScope<'a> {
    active: Option<(Rc<TimeTraceProfiler>, Instant)>,
    name: &'a str,
    detail: &'a str,
}

impl<'a> TimeTraceScope<'a> {
    pub fn new(profiler: Option<Rc<TimeTraceProfiler>>, name: &'a str, detail: &'a str) -> Self {
        Self {
            active: profiler.map(|profiler| (profiler, Instant::now())),
            name,
            detail,
        }
    }
}

impl Drop for TimeTraceScope<'_> {
    fn drop(&mut self) {
        if let Some((profiler, start)) = &self.active {
            let duration = start.elapsed();
            if duration >= profiler.granularity {
                profiler.events.borrow_mut().push(TraceEvent {
                    name: self.name.into(),
                    ph: "X",
                    ts: start.duration_since(profiler.start).as_micros(),
                    dur: duration.as_micros(),
                    pid: std::process::id(),
                    tid: 0,
                    args: TraceArgs {
                        detail: self.detail.into(),
                    },
                });
            }
        }
    }
}
