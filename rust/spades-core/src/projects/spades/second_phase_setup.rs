// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{fs, io};

use crate::common::{
    library::{
        library::SequencingLibrary,
        library_fwd::{LibraryOrientation, LibraryType},
    },
    pipeline::{
        assembly_context::AssemblyContext,
        graph_pack_helpers::clear_rr_indices_and_paths,
        stage::{AssemblyStage, SavesPolicy},
    },
};

pub struct SecondPhaseSetup {
    contigs_name: String,
}

impl SecondPhaseSetup {
    pub fn new(contigs_name: String) -> Self {
        Self { contigs_name }
    }

    pub fn execute(&self, context: &mut AssemblyContext) -> io::Result<()> {
        let launch = &mut context.launch;
        if launch.use_single_reads {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "second phase requires preliminary repeat resolution without single reads",
            ));
        }
        if launch.dataset.reads.lib_count() >= context.pack.options().library_count {
            return Err(io::Error::other(
                "graph pack has no reserved library for preliminary contigs",
            ));
        }
        let old_contigs = launch
            .output_dir
            .join(format!("{}.fasta", self.contigs_name));
        let new_contigs = launch.output_dir.join("first_pe_contigs.fasta");
        fs::rename(old_contigs, &new_contigs)?;
        clear_rr_indices_and_paths(&mut context.pack);

        let mut contigs = SequencingLibrary::default();
        contigs.push_back_single(new_contigs);
        contigs.set_type(LibraryType::PathExtendContigs);
        contigs.set_orientation(LibraryOrientation::Undefined);
        launch.dataset.reads.push_back(contigs);
        Ok(())
    }
}

impl AssemblyStage<AssemblyContext> for SecondPhaseSetup {
    fn name(&self) -> &str {
        "Second Phase Setup"
    }

    fn id(&self) -> &str {
        "second_phase_setup"
    }

    fn run(
        &mut self,
        context: &mut AssemblyContext,
        _: Option<&str>,
        _: &SavesPolicy,
    ) -> io::Result<()> {
        self.execute(context)
    }
}
