// Copyright (c) 2021 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{io, path::PathBuf};

use crate::common::{
    io::kmers::kmer_iterator::RawKmerWord,
    kmer_index::{
        kmer_mph::{boophf::Boophf, kmer_index::KmerIndex, kmer_index_builder::KmerDiskStorage},
        ph_map::{
            kmer_maps::{KeyIteratingMap, KeyStoringMap},
            perfect_hash_map::PerfectHashMap,
        },
    },
    utils::filesystem::temporary::acquire_temp_file,
};

use crate::projects::hpcspades::mpi::{
    kmer_index::kmer_mph::kmer_index_builder_mpi::KmerIndexBuilderMpi, pipeline::partask_mpi::World,
};

pub struct PerfectHashMapBuilderMpi<'a> {
    world: &'a World,
    phm_builder: KmerIndexBuilderMpi<'a>,
}

impl<'a> PerfectHashMapBuilderMpi<'a> {
    pub fn new(world: &'a World, threads: usize) -> Self {
        Self {
            world,
            phm_builder: KmerIndexBuilderMpi::new(world, threads),
        }
    }

    pub fn build_index_mpi<K: RawKmerWord, V: Default, S>(
        &self,
        output: &mut PerfectHashMap<K, V, Boophf, S>,
        storage: &mut KmerDiskStorage<K>,
        save_final: bool,
    ) -> io::Result<()> {
        let mut index = KmerIndex::new();
        self.phm_builder
            .build_index_mpi(&mut index, storage, save_final)?;
        output.install_index(index);
        Ok(())
    }

    pub fn build_key_storing_index_mpi<K: RawKmerWord, V: Default, S>(
        &self,
        output: &mut KeyStoringMap<K, V, Boophf, S>,
        storage: &mut KmerDiskStorage<K>,
        save_final: bool,
    ) -> io::Result<()> {
        let mut pending = KeyStoringMap::new(output.k());
        self.build_index_mpi(pending.base_mut(), storage, save_final)?;
        self.world.agree(if self.world.master() {
            pending.install_from_storage(storage)
        } else {
            Ok(())
        })?;
        *output = pending;
        Ok(())
    }

    pub fn build_key_iterating_index_mpi<K: RawKmerWord, V: Default, S>(
        &self,
        output: &mut KeyIteratingMap<K, V, Boophf, S>,
        storage: &mut KmerDiskStorage<K>,
        save_final: bool,
    ) -> io::Result<()> {
        let mut pending = KeyIteratingMap::new(output.k());
        self.build_index_mpi(pending.base_mut(), storage, save_final)?;
        let mut path = self.world.agree(if self.world.master() {
            storage
                .final_kmers()
                .and_then(|file| std::path::absolute(file.path()))
        } else {
            Ok(PathBuf::new())
        })?;
        self.world.broadcast(&mut path, 0)?;
        self.world.agree(if self.world.master() {
            pending.install_from_storage(storage)
        } else {
            acquire_temp_file(path, None).and_then(|file| {
                file.release()?;
                pending.install_kmers_file(file);
                Ok(())
            })
        })?;
        *output = pending;
        Ok(())
    }
}
