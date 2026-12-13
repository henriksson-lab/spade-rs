// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use crate::common::utils::logger::workflow::eprintln;

use std::{cell::RefCell, io, path::PathBuf, rc::Rc};

use crate::common::{
    configs::{config_common::InfoTree, launch_info::LaunchInfo},
    io::append_suffix,
};

use super::timetracer::{TimeTraceProfiler, TimeTraceScope};

thread_local! {
    static ACTIVE: RefCell<Option<Rc<TimeTraceProfiler>>> = const { RefCell::new(None) };
}

pub struct SerialTimeTrace {
    output: Option<PathBuf>,
    granularity: u64,
}

impl SerialTimeTrace {
    pub fn from_info(
        launch: &LaunchInfo,
        base: &InfoTree,
        overlays: &[InfoTree],
    ) -> io::Result<Self> {
        let mut enabled = false;
        let mut granularity = 500;
        for tree in std::iter::once(base).chain(overlays) {
            if let Some(value) = tree.get_optional("time_tracer.time_tracer_enabled")? {
                enabled = value;
            }
            if let Some(value) = tree.get_optional("time_tracer.granularity")? {
                granularity = value;
            }
        }
        let output = (enabled || launch.developer_mode).then(|| {
            append_suffix(
                &launch.output_dir,
                &format!("spades_time_trace_{}.json", launch.k),
            )
        });
        Ok(Self {
            output,
            granularity,
        })
    }

    pub fn run<T>(self, assemble: impl FnOnce() -> T) -> T {
        let output = self.output.map(|path| {
            eprintln!("Time tracing is enabled");
            (path, Rc::new(TimeTraceProfiler::new(self.granularity)))
        });
        // A disabled nested assembly must also hide its caller's profiler.
        let profiler = output.as_ref().map(|(_, profiler)| Rc::clone(profiler));
        let previous = ACTIVE.replace(profiler);
        let _session = ActiveTrace { previous, output };
        let _root = scope("spades", "");
        assemble()
    }
}

pub(super) struct ActiveTrace {
    previous: Option<Rc<TimeTraceProfiler>>,
    output: Option<(PathBuf, Rc<TimeTraceProfiler>)>,
}

impl Drop for ActiveTrace {
    fn drop(&mut self) {
        ACTIVE.replace(self.previous.take());
        if let Some((destination, profiler)) = &self.output {
            match profiler.write(destination) {
                Ok(()) => eprintln!("Time trace is written to: {}", destination.display()),
                Err(error) => eprintln!("{}: {error}", destination.display()),
            }
        }
    }
}

pub(crate) fn scope<'a>(name: &'a str, detail: &'a str) -> TimeTraceScope<'a> {
    TimeTraceScope::new(ACTIVE.with_borrow(Clone::clone), name, detail)
}
