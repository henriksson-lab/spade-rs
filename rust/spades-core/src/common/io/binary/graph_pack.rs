// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io::{self, Read, Write};
use std::path::Path;

use crate::common::{io::append_suffix, pipeline::graph_pack::GraphPack};

use super::{
    Serializer, basic::BasicGraphIo, coverage::FlankingCoverageIo, edge_index::EdgeIndexIo,
    io_base::IoBase, kmer_mapper::KmerMapperIo, positions::EdgePositionsIo,
};
use super::{io_base, paired_index::PairedIndicesIo};

#[derive(Default)]
pub struct BasePackIo {
    graph_io: BasicGraphIo,
}

impl BasePackIo {
    fn attachments(pack: &GraphPack) -> [bool; 4] {
        [
            pack.is_attached(pack.edge_positions_handler()),
            pack.is_attached(pack.edge_index_handler()),
            pack.is_attached(pack.kmer_mapper_handler()),
            pack.is_attached(pack.flanking_coverage_handler()),
        ]
    }

    fn detach_for_load(pack: &mut GraphPack) {
        pack.detach_all();
        pack.set_attached(pack.flanking_coverage_handler(), false);
    }

    fn restore_attachments(pack: &mut GraphPack, flags: [bool; 4]) {
        let [positions, edge_index, mapper, flanking] = flags;
        pack.set_attached(pack.edge_positions_handler(), positions);
        pack.set_attached(pack.edge_index_handler(), edge_index);
        pack.set_attached(pack.kmer_mapper_handler(), mapper);
        pack.set_attached(pack.flanking_coverage_handler(), flanking);
    }

    pub fn bin_write<W: Write + ?Sized>(
        &mut self,
        stream: &mut W,
        pack: &GraphPack,
    ) -> io::Result<()> {
        self.graph_io.bin_write(stream, &pack.graph)?;
        let [positions, edge_index, mapper, flanking] = Self::attachments(pack);
        positions.write(stream)?;
        if positions {
            EdgePositionsIo::for_graph(&pack.graph).bin_write(stream, &pack.edge_positions)?;
        }
        edge_index.write(stream)?;
        if edge_index {
            EdgeIndexIo::for_graph(&pack.graph).bin_write(stream, &pack.edge_index)?;
        }
        mapper.write(stream)?;
        if mapper {
            KmerMapperIo::default().bin_write(stream, &pack.kmer_mapper)?;
        }
        flanking.write(stream)?;
        if flanking {
            FlankingCoverageIo::from_flanking_index(pack.flanking_coverage)
                .bin_write(stream, &pack.graph)?;
        }
        Ok(())
    }

    pub fn bin_read<R: Read + ?Sized>(
        &mut self,
        stream: &mut R,
        pack: &mut GraphPack,
    ) -> io::Result<bool> {
        Self::detach_for_load(pack);
        self.graph_io.bin_read(stream, &mut pack.graph)?;
        let positions = bool::read(stream)?;
        if positions {
            require_component(
                EdgePositionsIo::for_graph(&pack.graph)
                    .bin_read(stream, &mut pack.edge_positions)?,
                "edge positions",
            )?;
        }
        let edge_index = bool::read(stream)?;
        if edge_index {
            require_component(
                EdgeIndexIo::for_graph(&pack.graph).bin_read(stream, &mut pack.edge_index)?,
                "edge index",
            )?;
        }
        let mapper = bool::read(stream)?;
        if mapper {
            require_component(
                KmerMapperIo::default().bin_read(stream, &mut pack.kmer_mapper)?,
                "k-mer mapper",
            )?;
        }
        let flanking = bool::read(stream)?;
        if flanking {
            require_component(
                FlankingCoverageIo::from_flanking_index(pack.flanking_coverage)
                    .bin_read(stream, &mut pack.graph)?,
                "flanking coverage",
            )?;
        }
        Self::restore_attachments(pack, [positions, edge_index, mapper, flanking]);
        Ok(true)
    }
}

impl IoBase<GraphPack> for BasePackIo {
    fn save(&mut self, basename: &Path, pack: &GraphPack) -> io::Result<()> {
        self.graph_io.save(basename, &pack.graph)?;
        let flags @ [positions, edge_index, mapper, flanking] = Self::attachments(pack);
        if positions {
            EdgePositionsIo::for_graph(&pack.graph).save(basename, &pack.edge_positions)?;
        }
        if edge_index {
            EdgeIndexIo::for_graph(&pack.graph).save(basename, &pack.edge_index)?;
        }
        if mapper {
            KmerMapperIo::default().save(basename, &pack.kmer_mapper)?;
        }
        if flanking {
            FlankingCoverageIo::from_flanking_index(pack.flanking_coverage)
                .save(basename, &pack.graph)?;
        }
        File::create(append_suffix(basename, ".att"))?.write_all(&flags.map(u8::from))
    }

    fn load(&mut self, basename: &Path, pack: &mut GraphPack) -> io::Result<bool> {
        let mut flags = File::open(append_suffix(basename, ".att"))?;
        let positions = bool::read(&mut flags)?;
        let edge_index = bool::read(&mut flags)?;
        let mapper = bool::read(&mut flags)?;
        let flanking = bool::read(&mut flags)?;

        Self::detach_for_load(pack);
        self.graph_io.load(basename, &mut pack.graph)?;
        if positions {
            require_component(
                EdgePositionsIo::for_graph(&pack.graph).load(basename, &mut pack.edge_positions)?,
                "edge positions",
            )?;
        }
        if edge_index {
            require_component(
                EdgeIndexIo::for_graph(&pack.graph).load(basename, &mut pack.edge_index)?,
                "edge index",
            )?;
        }
        if mapper {
            require_component(
                KmerMapperIo::default().load(basename, &mut pack.kmer_mapper)?,
                "k-mer mapper",
            )?;
        }
        if flanking {
            require_component(
                FlankingCoverageIo::from_flanking_index(pack.flanking_coverage)
                    .load(basename, &mut pack.graph)?,
                "flanking coverage",
            )?;
        }
        Self::restore_attachments(pack, [positions, edge_index, mapper, flanking]);
        Ok(true)
    }
}

#[derive(Default)]
pub struct FullPackIo {
    base: BasePackIo,
}

impl FullPackIo {
    pub fn bin_write<W: Write + ?Sized>(
        &mut self,
        stream: &mut W,
        pack: &GraphPack,
    ) -> io::Result<()> {
        self.base.bin_write(stream, pack)?;
        let mut indices = PairedIndicesIo::for_graph(&pack.graph);
        indices.bin_write(stream, &pack.unclustered_indices)?;
        indices.bin_write(stream, &pack.clustered_indices)?;
        indices.bin_write(stream, &pack.scaffolding_indices)?;
        io_base::write(stream, &pack.long_reads)?;
        pack.genomic_info.bin_write(stream)?;
        io_base::write(stream, &pack.ss_coverage)
    }

    pub fn bin_read<R: Read + ?Sized>(
        &mut self,
        stream: &mut R,
        pack: &mut GraphPack,
    ) -> io::Result<bool> {
        self.base.bin_read(stream, pack)?;
        let mut indices = PairedIndicesIo::for_graph(&pack.graph);
        indices.bin_read(stream, &mut pack.unclustered_indices)?;
        indices.bin_read(stream, &mut pack.clustered_indices)?;
        indices.bin_read(stream, &mut pack.scaffolding_indices)?;
        io_base::read(stream, &mut pack.long_reads)?;
        pack.genomic_info.bin_read(stream)?;
        io_base::read(stream, &mut pack.ss_coverage)?;
        Ok(true)
    }
}

impl IoBase<GraphPack> for FullPackIo {
    fn save(&mut self, basename: &Path, pack: &GraphPack) -> io::Result<()> {
        self.base.save(basename, pack)?;
        let mut indices = PairedIndicesIo::for_graph(&pack.graph);
        indices.save(basename, &pack.unclustered_indices)?;
        indices.save(&append_suffix(basename, "_cl"), &pack.clustered_indices)?;
        indices.save(&append_suffix(basename, "_scf"), &pack.scaffolding_indices)?;
        io_base::save(basename, &pack.long_reads)?;
        pack.genomic_info.save(&append_suffix(basename, ".ginfo"))?;
        io_base::save(basename, &pack.ss_coverage)?;
        io_base::save(basename, &pack.trusted_paths)
    }

    fn load(&mut self, basename: &Path, pack: &mut GraphPack) -> io::Result<bool> {
        self.base.load(basename, pack)?;
        let mut indices = PairedIndicesIo::for_graph(&pack.graph);
        indices.load(basename, &mut pack.unclustered_indices)?;
        indices.load(&append_suffix(basename, "_cl"), &mut pack.clustered_indices)?;
        indices.load(
            &append_suffix(basename, "_scf"),
            &mut pack.scaffolding_indices,
        )?;
        io_base::load(basename, &mut pack.long_reads)?;
        pack.genomic_info.load(&append_suffix(basename, ".ginfo"))?;
        io_base::load(basename, &mut pack.ss_coverage)?;
        io_base::load(basename, &mut pack.trusted_paths)?;
        Ok(true)
    }
}

fn require_component(present: bool, name: &str) -> io::Result<()> {
    if present {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("missing checkpoint {name} component"),
        ))
    }
}
