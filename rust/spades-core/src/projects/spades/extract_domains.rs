// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use crate::common::{
    configs::config_common::InfoTree,
    pipeline::{
        assembly_context::AssemblyContext,
        stage::{AssemblyStage, SavesPolicy},
    },
};

use super::domain_matcher::DomainMatcher;

#[derive(Clone, Debug)]
pub struct HmmMatchingConfig {
    pub hmm_set: String,
    pub component_size_part: usize,
    pub start_only_from_tips: bool,
    pub set_copynumber: bool,
}

impl HmmMatchingConfig {
    pub fn from_info(tree: &InfoTree) -> io::Result<Self> {
        let component_size_part = tree.get_optional("component_size_part")?.unwrap_or(1);
        if component_size_part == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "component_size_part must be positive",
            ));
        }
        Ok(Self {
            hmm_set: tree.get("set_of_hmms")?,
            component_size_part,
            start_only_from_tips: tree.get_optional("start_only_from_tips")?.unwrap_or(true),
            set_copynumber: tree.get_optional("set_copynumber")?.unwrap_or(true),
        })
    }

    pub fn load(base: &InfoTree, overlays: &[InfoTree]) -> io::Result<Option<Self>> {
        std::iter::once(base)
            .chain(overlays)
            .filter_map(|tree| tree.child("hmm_match"))
            .map(Self::from_info)
            .try_fold(None, |_, config| config.map(Some))
    }
}

pub struct ExtractDomains {
    config: HmmMatchingConfig,
}

impl ExtractDomains {
    pub fn new(config: HmmMatchingConfig) -> Self {
        Self { config }
    }
}

impl AssemblyStage<AssemblyContext> for ExtractDomains {
    fn name(&self) -> &str {
        "Extract Domains"
    }

    fn id(&self) -> &str {
        "extract_domains"
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        DomainMatcher.match_domains(
            &context.pack,
            &self.config.hmm_set,
            &context.launch.output_dir,
        )?;
        Ok(())
    }
}
