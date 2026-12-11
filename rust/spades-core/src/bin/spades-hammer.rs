use std::{env, io, path::PathBuf, process::ExitCode};

use spades_core::{
    common::utils::memory_limit::limit_memory,
    projects::hammer::{config_struct_hammer::HammerConfig, main as hammer},
};

fn run() -> io::Result<()> {
    let config_file = env::args_os().nth(1).map(PathBuf::from).unwrap_or_else(|| {
        PathBuf::from("/home/snikolenko/algorithmic-biology/assembler/src/hammer/config.inp")
    });
    eprintln!("BayesHammer");
    eprintln!("Loading config from {}", config_file.display());
    let mut config = HammerConfig::from_path(&config_file)?;
    let memory_limit = (config.general_hard_memory_limit as usize).wrapping_mul(1 << 30);
    if let Err(error) = limit_memory(memory_limit) {
        eprintln!("Failed to set virtual memory limit: {error}");
    }
    hammer::run(&mut config)
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("BayesHammer: {error}");
            ExitCode::from(libc::EINTR as u8)
        }
    }
}
