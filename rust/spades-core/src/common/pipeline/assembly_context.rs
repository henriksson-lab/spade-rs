use std::{io, path::Path};

use crate::common::{
    assembly_graph::stats::picture_dump::{DetailInfoPrinter, InfoPrinterPos},
    configs::{
        config_common::InfoTree,
        launch_info::{Dataset, LaunchInfo},
    },
    io::{
        binary::{graph_pack::FullPackIo, io_base::IoBase},
        reads::io_helper::BinarySingleStreams,
    },
    stages::{
        construction::{ConstructionConfig, ConstructionContext, construction},
        read_conversion::{ReadConversion, ReadConversionContext},
    },
};

use super::{
    graph_pack::{GraphPack, GraphPackOptions},
    graph_pack_helpers::prepare_for_stage,
    stage::{StageContext, StageManager},
};

/// Per-k launch data and graph owned by the assembly stages.
pub struct AssemblyContext {
    pub launch: LaunchInfo,
    pub pack: GraphPack,
    pub(crate) additional_contigs: Option<BinarySingleStreams>,
    detail_info_printer: DetailInfoPrinter,
}

impl AssemblyContext {
    pub fn new(launch: LaunchInfo, options: GraphPackOptions, need_mapping: bool) -> Self {
        let mut pack = GraphPack::new(
            launch.k,
            &launch.tmp_dir,
            &launch.dataset.reference_genome,
            options,
            true,
        );
        pack.set_attached(pack.kmer_mapper_handler(), need_mapping);
        Self {
            launch,
            pack,
            additional_contigs: None,
            detail_info_printer: DetailInfoPrinter::default(),
        }
    }

    pub fn from_info(
        launch: LaunchInfo,
        base: &InfoTree,
        overlays: &[InfoTree],
        need_mapping: bool,
    ) -> io::Result<Self> {
        let mut flanking_range = base.get("flanking_range")?;
        let mut max_mapping_gap: usize = base.get("pos.max_mapping_gap")?;
        let mut max_gap_diff = base.get("pos.max_gap_diff")?;
        let mut two_step_rr: bool = base.get("two_step_rr")?;
        for overlay in overlays {
            if let Some(value) = overlay.get_optional("flanking_range")? {
                flanking_range = value;
            }
            if let Some(value) = overlay.get_optional("pos.max_mapping_gap")? {
                max_mapping_gap = value;
            }
            if let Some(value) = overlay.get_optional("pos.max_gap_diff")? {
                max_gap_diff = value;
            }
            if let Some(value) = overlay.get_optional("two_step_rr")? {
                two_step_rr = value;
            }
        }
        max_mapping_gap
            .checked_add(launch.k as usize)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "mapping gap overflow"))?;
        let options = GraphPackOptions {
            library_count: launch.dataset.reads.lib_count()
                + usize::from(two_step_rr && launch.rr_enable),
            flanking_range,
            max_mapping_gap,
            max_gap_diff,
            nthreads: launch.max_threads,
        };
        let detail_info_printer = DetailInfoPrinter::from_info(base, overlays)?;
        let mut context = Self::new(launch, options, need_mapping);
        context.detail_info_printer = detail_info_printer;
        Ok(context)
    }

    pub fn print_detail(&mut self, position: InfoPrinterPos) -> io::Result<()> {
        self.detail_info_printer
            .print(&mut self.pack, &self.launch, position, "")
    }

    pub fn prepare_for_drawing(&mut self) -> io::Result<()> {
        self.detail_info_printer.prepare_for_drawing(&mut self.pack)
    }

    pub fn construction_stages(&self, params: ConstructionConfig) -> StageManager<Self> {
        let mut manager = StageManager::new(self.launch.saves_policy());
        manager.add(ReadConversion);
        manager.add(construction(params, self.launch.mode));
        manager
    }
}

impl StageContext for AssemblyContext {
    fn prepare_for_stage(&mut self, stage: Option<&str>) -> io::Result<()> {
        prepare_for_stage(&mut self.pack, stage);
        Ok(())
    }

    fn load_checkpoint(&mut self, prefix: &Path) -> io::Result<()> {
        let mut pack = GraphPack::new(
            self.pack.k(),
            self.pack.workdir(),
            &self.launch.dataset.reference_genome,
            self.pack.options(),
            true,
        );
        let mut dataset = Dataset::default();
        FullPackIo::default().load(prefix, &mut pack)?;
        dataset.load_lib_data(prefix)?;
        dataset.reference_genome = std::mem::take(&mut self.launch.dataset.reference_genome);
        self.pack = pack;
        self.launch.dataset = dataset;
        Ok(())
    }

    fn save_checkpoint(&self, prefix: &Path) -> io::Result<()> {
        FullPackIo::default().save(prefix, &self.pack)?;
        self.launch.dataset.write_lib_data(prefix)
    }
}

impl ReadConversionContext for AssemblyContext {
    fn launch_info(&self) -> &LaunchInfo {
        &self.launch
    }

    fn launch_info_mut(&mut self) -> &mut LaunchInfo {
        &mut self.launch
    }
}

impl ConstructionContext for AssemblyContext {
    fn graph_pack(&self) -> &GraphPack {
        &self.pack
    }

    fn graph_pack_mut(&mut self) -> &mut GraphPack {
        &mut self.pack
    }

    fn take_additional_contigs(&mut self) -> Option<BinarySingleStreams> {
        self.additional_contigs.take()
    }

    fn print_detail(&mut self, position: InfoPrinterPos) -> io::Result<()> {
        Self::print_detail(self, position)
    }
}
