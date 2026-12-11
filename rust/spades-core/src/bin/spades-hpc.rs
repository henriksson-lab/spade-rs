use std::{env, path::PathBuf, process::ExitCode, rc::Rc};

use spades_core::projects::hpcspades::{main_mpi, mpi::pipeline::partask_mpi::World};

fn main() -> ExitCode {
    let world = match World::initialize() {
        Ok(world) => Rc::new(world),
        Err(error) => {
            eprintln!("hpcSPAdes: {error}");
            return ExitCode::from(libc::EINTR as u8);
        }
    };
    let paths: Vec<_> = env::args_os().skip(1).map(PathBuf::from).collect();
    if let Err(error) = main_mpi::run(Rc::clone(&world), &paths) {
        eprintln!("hpcSPAdes rank {}: {error}", world.world_rank());
        world.abort(libc::EINTR);
    }
    ExitCode::SUCCESS
}
