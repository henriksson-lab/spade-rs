use std::{env, io, path::PathBuf, process::ExitCode};

use spades_core::{
    common::utils::memory_limit::limit_memory,
    projects::ionhammer::{config_struct::HammerConfig, main as ionhammer},
};

fn run() -> io::Result<()> {
    let config_file = env::args_os()
        .nth(1)
        .map_or_else(|| PathBuf::from("hammer-it.cfg"), PathBuf::from);
    eprintln!("IonHammer");
    eprintln!("Loading config from {}", config_file.display());
    let mut config = HammerConfig::from_path(&config_file)?;
    eprintln!("Maximum # of threads to use: {}", config.max_nthreads);
    let memory_limit = (config.hard_memory_limit as usize).wrapping_mul(1 << 30);
    if let Err(error) = limit_memory(memory_limit) {
        eprintln!("Failed to set virtual memory limit: {error}");
    }
    ionhammer::run(&mut config)
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("IonHammer: {error}");
            ExitCode::from(libc::EINTR as u8)
        }
    }
}
