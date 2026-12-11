// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs,
    io::{self, Write},
    path::Path,
};

use crate::projects::corrector::{
    config_struct::CorrectorConfig, dataset_processor::DatasetProcessor,
};

use super::copy_files;

#[derive(Clone, Copy)]
pub enum AssemblyType {
    Contigs,
    Scaffolds,
}

impl AssemblyType {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Contigs => "contigs",
            Self::Scaffolds => "scaffolds",
        }
    }
}

pub fn main(
    corrected: &Path,
    assembled: &Path,
    assembly_type: AssemblyType,
    output_dir: &Path,
    log: &mut dyn Write,
) -> io::Result<()> {
    if corrected.is_file() {
        match fs::rename(corrected, assembled) {
            Ok(()) => (),
            Err(error) if error.kind() == io::ErrorKind::CrossesDevices => {
                copy_files::main([(corrected, assembled)])?;
                fs::remove_file(corrected)?;
            }
            Err(error) => return Err(error),
        }
    }
    let kind = assembly_type.as_str();
    if !assembled.is_file() || fs::metadata(assembled)?.len() == 0 {
        writeln!(log, "\n== Skipping processing of {kind} (empty file)\n")?;
        return Ok(());
    }
    writeln!(log, "\n== Processing of {kind}\n")?;
    let work_dir = output_dir.join("mismatch_corrector").join(kind);
    let config_file = work_dir.join("configs/corrector.info");
    let result_file = work_dir.join("corrected_contigs.fasta");
    writeln!(
        log,
        "\n== Dataset description file was created: {}\n",
        config_file.display()
    )?;
    let config = CorrectorConfig::load(&config_file)?;
    DatasetProcessor::new(assembled.to_path_buf(), &config).process_dataset()?;
    if !result_file.is_file() {
        writeln!(
            log,
            "mismatch correction finished abnormally: {} not found!",
            result_file.display()
        )?;
    }
    copy_files::main([(result_file.as_path(), corrected)])
}
