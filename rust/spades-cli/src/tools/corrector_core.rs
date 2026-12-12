// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use spades_core::projects::corrector::{
    config_struct::CorrectorConfig, dataset_processor::DatasetProcessor,
};

fn run(config: PathBuf, assembly: PathBuf) -> io::Result<()> {
    let started = Instant::now();
    let config = CorrectorConfig::load(config)?;
    eprintln!(
        "SPAdes mismatch corrector using {} threads",
        config.max_nthreads.max(1)
    );
    let mut processor = DatasetProcessor::new(assembly, &config);
    processor.process_dataset()?;
    let elapsed = started.elapsed().as_secs();
    eprintln!(
        "Correcting time: {} hours {} minutes {} seconds",
        elapsed / 3600,
        elapsed / 60 % 60,
        elapsed % 60
    );
    Ok(())
}

pub(super) fn dispatch(mut args: super::ToolArgs) -> ExitCode {
    if super::is_help(&args) {
        println!("Usage: spades corrector-core <corrector.info> <assembly.fasta>");
        return ExitCode::SUCCESS;
    }
    let (Some(config), Some(assembly), None) = (args.next(), args.next(), args.next()) else {
        eprintln!("Usage: spades corrector-core <corrector.info> <assembly.fasta>");
        return ExitCode::from(1);
    };
    match run(config.into(), assembly.into()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("SPAdes mismatch corrector: {error}");
            ExitCode::from(libc::EINTR as u8)
        }
    }
}
