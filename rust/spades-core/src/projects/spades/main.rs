// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fs, io,
    path::{Path, PathBuf},
};

use crate::{
    common::{
        configs::{
            config_common::InfoTree,
            launch_info::{Dataset, LaunchInfo},
        },
        pipeline::assembly_context::AssemblyContext,
        stages::{construction::ConstructionConfig, ss_edge_split::SsEdgeSplit},
        utils::logger::logger_impl::Properties,
    },
    include::k_range::{MAX_K, MIN_K},
};

pub struct IterationConfig {
    pub base: InfoTree,
    pub overlays: Vec<InfoTree>,
    pub launch: LaunchInfo,
}

impl IterationConfig {
    pub fn load(config_files: &[PathBuf]) -> io::Result<Self> {
        Self::load_with(config_files, LaunchInfo::load_launch_info)
    }

    pub(crate) fn load_with_dataset(
        config_files: &[PathBuf],
        dataset: Dataset,
    ) -> io::Result<Self> {
        Self::load_with(config_files, |base| {
            LaunchInfo::load_with_dataset(base, |_, _| Ok(dataset))
        })
    }

    fn load_with(
        config_files: &[PathBuf],
        load_launch: impl FnOnce(&InfoTree) -> io::Result<LaunchInfo>,
    ) -> io::Result<Self> {
        let (first, rest) = config_files.split_first().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected a base INFO configuration",
            )
        })?;
        let base = InfoTree::from_path(first)?;
        let mut launch = load_launch(&base)?;
        let overlays = rest
            .iter()
            .map(InfoTree::from_path)
            .collect::<io::Result<Vec<_>>>()?;
        for overlay in &overlays {
            launch.apply_mode_overlay(overlay)?;
        }
        let filename = &launch.log_filename;
        let candidate = if filename.try_exists()? {
            filename.clone()
        } else {
            first
                .parent()
                .unwrap_or_else(|| Path::new(""))
                .join(filename)
        };
        if candidate.is_file() {
            launch.log_properties = Properties::from_path(&candidate)?;
        }
        let k = launch.k as usize;
        if !(MIN_K..MAX_K).contains(&k) || k % 2 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid assembly k-mer length {k}"),
            ));
        }
        Ok(Self {
            base,
            overlays,
            launch,
        })
    }

    pub fn create_context(self) -> io::Result<(AssemblyContext, InfoTree, Vec<InfoTree>)> {
        let Self {
            base,
            overlays,
            launch,
        } = self;
        let mut construction = ConstructionConfig::load(&base)?;
        let mut correct_mismatches: bool = base.get("correct_mismatches")?;
        for overlay in &overlays {
            construction.apply_overlay(overlay)?;
            if let Some(value) = overlay.get_optional("correct_mismatches")? {
                correct_mismatches = value;
            }
        }
        let strand_split = SsEdgeSplit::from_info(&base, &overlays)?;
        let need_mapping = launch.developer_mode
            || (!launch.frugal
                && (correct_mismatches
                    || construction.gap_closer_enable
                    || launch.rr_enable
                    || strand_split.is_enabled_for(launch.main_iteration)));
        fs::create_dir_all(&launch.output_dir)?;
        fs::create_dir_all(&launch.tmp_dir)?;
        fs::create_dir_all(&launch.temp_bin_reads_path)?;
        let context = AssemblyContext::from_info(launch, &base, &overlays, need_mapping)?;
        Ok((context, base, overlays))
    }
}
