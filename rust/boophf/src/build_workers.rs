use std::sync::mpsc::{self, Receiver, SyncSender};
use std::thread;

struct Worker<R> {
    wake: SyncSender<()>,
    result: Receiver<R>,
}

/// Reuses one scoped team for a build. Lane zero runs on the caller.
pub(crate) struct BuildWorkers<R> {
    workers: Vec<Option<Worker<R>>>,
}

impl<R: Send> BuildWorkers<R> {
    pub(crate) fn scoped<T>(
        lanes: usize,
        work: &(impl Fn(usize) -> R + Sync),
        run: impl FnOnce(Self) -> T,
    ) -> T {
        if lanes == 1 {
            return run(Self {
                workers: Vec::new(),
            });
        }
        thread::scope(|scope| {
            let workers = (1..lanes)
                .map(|lane| {
                    let (wake, requests) = mpsc::sync_channel(1);
                    let (reply, result) = mpsc::sync_channel(1);
                    thread::Builder::new()
                        .spawn_scoped(scope, move || {
                            while requests.recv().is_ok() {
                                if reply.send(work(lane)).is_err() {
                                    break;
                                }
                            }
                        })
                        .ok()
                        .map(|_| Worker { wake, result })
                })
                .collect();
            run(Self { workers })
        })
    }

    pub(crate) fn dispatch(&self, work: &impl Fn(usize) -> R) -> Vec<R> {
        for worker in self.workers.iter().flatten() {
            worker.wake.send(()).expect("BooPHF worker stopped");
        }

        let mut results = Vec::with_capacity(self.workers.len() + 1);
        results.push(work(0));
        for (index, worker) in self.workers.iter().enumerate() {
            results.push(match worker {
                Some(worker) => worker.result.recv().expect("BooPHF worker stopped"),
                // Failure to create a worker keeps its partition on the caller.
                None => work(index + 1),
            });
        }
        results
    }
}

pub(crate) fn lane_slice<T>(items: &[T], lanes: usize, lane: usize) -> &[T] {
    let size = items.len() / lanes;
    let extra = items.len() % lanes;
    let start = size * lane + extra.min(lane);
    let len = size + usize::from(lane < extra);
    &items[start..start + len]
}
