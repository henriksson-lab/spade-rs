use std::{
    any::Any,
    cell::RefCell,
    fmt,
    io::{self, Write},
    sync::mpsc::{self, SyncSender},
    thread,
};

thread_local! {
    static STAGE_LOG: RefCell<Option<SyncSender<Vec<u8>>>> = const { RefCell::new(None) };
}

struct RestoreLog(Option<SyncSender<Vec<u8>>>);

impl Drop for RestoreLog {
    fn drop(&mut self) {
        STAGE_LOG.with(|slot| {
            slot.replace(self.0.take());
        });
    }
}

fn with_log<T>(sender: Option<SyncSender<Vec<u8>>>, run: impl FnOnce() -> T) -> T {
    let _restore = RestoreLog(STAGE_LOG.with(|slot| slot.replace(sender)));
    run()
}

/// Let a worker report to the same workflow as its parent.
pub(crate) fn inherit<T>(run: impl FnOnce() -> T) -> impl FnOnce() -> T {
    let sender = STAGE_LOG.with(|slot| slot.borrow().clone());
    move || with_log(sender, run)
}

struct ChannelWriter(SyncSender<Vec<u8>>);

impl Write for ChannelWriter {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.0
            .send(data.to_vec())
            .map_err(|_| io::ErrorKind::BrokenPipe)?;
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

pub(crate) fn write_line(stderr: bool, args: fmt::Arguments<'_>) {
    if let Some(sender) = STAGE_LOG.with(|slot| slot.borrow().clone()) {
        let _ = sender.send(format!("{args}\n").into_bytes());
    } else if stderr {
        std::eprintln!("{args}");
    } else {
        std::println!("{args}");
    }
}

enum Output {
    Captured {
        writer: ChannelWriter,
        buffer: Vec<u8>,
    },
    Terminal(io::StdoutLock<'static>),
}

impl Write for Output {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        match self {
            Self::Captured { buffer, .. } => buffer.write(data),
            Self::Terminal(stdout) => stdout.write(data),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Captured { writer, buffer } if !buffer.is_empty() => writer
                .0
                .send(std::mem::take(buffer))
                .map_err(|_| io::ErrorKind::BrokenPipe.into()),
            Self::Captured { .. } => Ok(()),
            Self::Terminal(stdout) => stdout.flush(),
        }
    }
}

impl Drop for Output {
    fn drop(&mut self) {
        if matches!(self, Self::Captured { .. }) {
            let _ = self.flush();
        }
    }
}

pub(crate) fn stdout() -> impl Write {
    match STAGE_LOG.with(|slot| slot.borrow().clone()) {
        Some(sender) => Output::Captured {
            writer: ChannelWriter(sender),
            buffer: Vec::new(),
        },
        None => Output::Terminal(io::stdout().lock()),
    }
}

macro_rules! eprintln {
    () => { $crate::common::utils::logger::workflow::write_line(true, format_args!("")) };
    ($($arg:tt)*) => { $crate::common::utils::logger::workflow::write_line(true, format_args!($($arg)*)) };
}
pub(crate) use eprintln;

macro_rules! println {
    () => { $crate::common::utils::logger::workflow::write_line(false, format_args!("")) };
    ($($arg:tt)*) => { $crate::common::utils::logger::workflow::write_line(false, format_args!($($arg)*)) };
}
pub(crate) use println;

/// An in-process stage panicked. Standalone Rust stages exit with status 101.
#[derive(Debug)]
pub struct StagePanicked(String);

impl StagePanicked {
    pub const EXIT_CODE: u8 = 101;

    fn new(payload: Box<dyn Any + Send>) -> Self {
        if let Some(message) = payload.downcast_ref::<String>() {
            Self(message.clone())
        } else if let Some(message) = payload.downcast_ref::<&str>() {
            Self((*message).to_owned())
        } else {
            Self("unknown panic payload".into())
        }
    }
}

impl fmt::Display for StagePanicked {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(out, "workflow stage panicked: {}", self.0)
    }
}

impl std::error::Error for StagePanicked {}

/// The caller owns its writer and uses it from its original thread.
pub(crate) fn run_stage(
    log: &mut dyn Write,
    run: impl FnOnce(&mut dyn Write) -> io::Result<()> + Send,
) -> io::Result<()> {
    thread::scope(|scope| {
        let (sender, receiver) = mpsc::sync_channel(64);
        let stage = thread::Builder::new()
            .name("spades-stage".into())
            .stack_size(8 * 1024 * 1024)
            .spawn_scoped(scope, move || {
                let mut writer = ChannelWriter(sender.clone());
                with_log(Some(sender), || run(&mut writer))
            })?;
        let output = receiver.iter().try_for_each(|line| log.write_all(&line));
        drop(receiver);
        let result = stage
            .join()
            .map_err(|payload| io::Error::other(StagePanicked::new(payload)));
        output?;
        result?
    })
}
