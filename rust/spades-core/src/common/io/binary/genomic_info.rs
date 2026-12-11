// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::Path;

use super::Serializer;
use crate::common::pipeline::genomic_info::GenomicInfo;
use crate::common::utils::filesystem::file_opener::open_file;

impl GenomicInfo {
    pub fn load(&mut self, path: &Path) -> io::Result<()> {
        self.bin_read(&mut BufReader::new(open_file(path)?))
    }

    pub fn save(&self, path: &Path) -> io::Result<()> {
        let mut writer = BufWriter::new(File::create(path)?);
        self.bin_write(&mut writer)?;
        writer.flush()
    }

    pub fn bin_write(&self, output: &mut (impl Write + ?Sized)) -> io::Result<()> {
        self.write(output)
    }

    pub fn bin_read(&mut self, input: &mut (impl Read + ?Sized)) -> io::Result<()> {
        *self = Self::read(input)?;
        Ok(())
    }
}

impl Serializer for GenomicInfo {
    fn write<W: Write + ?Sized>(&self, output: &mut W) -> io::Result<()> {
        let yaml = serde_yaml::to_string(self).map_err(invalid_yaml)?;
        yaml.write(output)
    }

    fn read<R: Read + ?Sized>(input: &mut R) -> io::Result<Self> {
        let yaml = String::read(input)?;
        serde_yaml::from_str(&yaml).map_err(invalid_yaml)
    }
}

fn invalid_yaml(error: serde_yaml::Error) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, error)
}
