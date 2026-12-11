// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{fs, io, path::Path};

use crate::common::{
    configs::launch_info::LaunchInfo,
    io::{
        dataset_support::read_converter::convert_if_needed_with_threads,
        reads::file_read_flags::FileReadFlags,
    },
    pipeline::stage::{AssemblyStage, SavesPolicy, StageContext, checkpoint_name},
};

pub trait ReadConversionContext: StageContext {
    fn launch_info(&self) -> &LaunchInfo;
    fn launch_info_mut(&mut self) -> &mut LaunchInfo;
}

pub struct ReadConversion;

impl ReadConversion {
    const ID: &str = "read_conversion";

    fn convert<C: ReadConversionContext>(context: &mut C) -> io::Result<()> {
        let launch = context.launch_info_mut();
        convert_if_needed_with_threads(
            &mut launch.dataset.reads,
            FileReadFlags::default(),
            None,
            launch.max_threads,
        )
    }
}

impl<C: ReadConversionContext> AssemblyStage<C> for ReadConversion {
    fn name(&self) -> &str {
        "Binary Read Conversion"
    }

    fn id(&self) -> &str {
        Self::ID
    }

    fn run(&mut self, context: &mut C, _: Option<&str>, _: &SavesPolicy) -> io::Result<()> {
        Self::convert(context)
    }

    fn load(&mut self, context: &mut C, from: &Path, prefix: Option<&str>) -> io::Result<()> {
        let path = from.join(checkpoint_name(prefix.unwrap_or(Self::ID))?);
        context.launch_info_mut().dataset.load_lib_data(&path)?;
        Self::convert(context)
    }

    fn save(&self, context: &C, to: &Path, prefix: Option<&str>) -> io::Result<()> {
        let path = to.join(checkpoint_name(prefix.unwrap_or(Self::ID))?);
        fs::create_dir_all(to)?;
        context.launch_info().dataset.write_lib_data(&path)
    }

    fn run_on_load(&self) -> bool {
        true
    }
}
