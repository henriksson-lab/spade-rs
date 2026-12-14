// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

use crate::common::assembly_graph::core::graph::{EdgeId, Graph};
use crate::common::assembly_graph::paths::bidirectional_path::BidirectionalPath;
use crate::common::assembly_graph::paths::bidirectional_path_container::PathContainer;
use crate::common::io::graph::fastg_writer::FastgWriter;
use crate::common::io::graph::gfa_reader::GfaPath;
use crate::common::io::graph::gfa_writer::{GfaComponent, GfaWriter};
use crate::common::io::reads::osequencestream::FastaWriter;
use crate::common::io::utils::edge_namer::{
    CanonicalEdgeHelper, EdgeNamingF, basic_naming_f, id_naming_f,
};
use crate::common::math::xmath;
use crate::common::utils::sort::libstdcxx_sort_by;

use super::io_support::{
    ContigNameGenerator, ScaffoldInfo, ScaffoldSequenceMaker, ScaffoldStorage,
};

pub struct PathWriter<'g> {
    graph: &'g Graph,
    short_namer: CanonicalEdgeHelper<'g, 'static>,
}

impl<'g> PathWriter<'g> {
    pub fn new(graph: &'g Graph) -> Self {
        Self {
            graph,
            short_namer: CanonicalEdgeHelper::new(graph, id_naming_f("")),
        }
    }

    pub fn to_path_string(&self, path: &BidirectionalPath) -> String {
        let path = path.simple_path();
        if path.is_empty() {
            return String::new();
        }
        let mut result = self.short_namer.edge_orientation_string(path.front(), "");
        for i in 1..path.size() {
            if self.graph.edge_end(path[i - 1]) != self.graph.edge_start(path[i])
                || path.gap_at(i).gap > 0
            {
                result.push_str(";\n");
            } else {
                result.push(',');
            }
            result.push_str(&self.short_namer.edge_orientation_string(path[i], ""));
        }
        result
    }
}

pub struct FastgPathWriter<'g, 'n> {
    fastg_writer: FastgWriter<'g, 'n>,
    path_writer: PathWriter<'g>,
}

impl<'g> FastgPathWriter<'g, 'static> {
    pub fn new(graph: &'g Graph, filename: impl AsRef<Path>) -> Self {
        Self::with_naming(graph, filename, basic_naming_f("EDGE"))
    }
}

impl<'g, 'n> FastgPathWriter<'g, 'n> {
    pub fn with_naming(
        graph: &'g Graph,
        filename: impl AsRef<Path>,
        naming: EdgeNamingF<'n>,
    ) -> Self {
        Self {
            fastg_writer: FastgWriter::with_naming(graph, filename, naming),
            path_writer: PathWriter::new(graph),
        }
    }

    pub fn write_segments_and_links(&self) -> io::Result<()> {
        self.fastg_writer.write_segments_and_links()
    }

    pub fn write_paths(
        &self,
        storage: &[ScaffoldInfo<'_>],
        filename: impl AsRef<Path>,
    ) -> io::Result<()> {
        let mut stream = BufWriter::new(File::create(filename)?);
        for scaffold in storage {
            let conjugate = scaffold.path.get_conj_path().ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "FASTG path has no live conjugate",
                )
            })?;
            writeln!(
                stream,
                "{}\n{}\n{}'\n{}",
                scaffold.name,
                self.path_writer.to_path_string(scaffold.path),
                scaffold.name,
                self.path_writer.to_path_string(&conjugate)
            )?;
        }
        stream.flush()
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Version {
    GfaV11,
    #[default]
    GfaV12,
}

pub type JumpLinks = BTreeSet<(EdgeId, EdgeId)>;

pub struct GfaPathWriter<'g, 'n, 'w, W: ?Sized> {
    writer: GfaWriter<'g, 'n, 'w, W>,
    version: Version,
}

impl<'g, 'w, W: Write + ?Sized> GfaPathWriter<'g, 'static, 'w, W> {
    pub fn new(graph: &'g Graph, stream: &'w mut W, version: Version) -> Self {
        Self::with_naming(graph, stream, id_naming_f(""), version)
    }
}

impl<'g, 'n, 'w, W: Write + ?Sized> GfaPathWriter<'g, 'n, 'w, W> {
    pub fn with_naming(
        graph: &'g Graph,
        stream: &'w mut W,
        naming: EdgeNamingF<'n>,
        version: Version,
    ) -> Self {
        Self {
            writer: GfaWriter::with_naming(graph, stream, naming),
            version,
        }
    }

    pub fn write_header(&mut self, flavour: &str, package: &str) -> io::Result<()> {
        let version = match self.version {
            Version::GfaV11 => "1.1",
            Version::GfaV12 => "1.2",
        };
        writeln!(
            self.writer.stream,
            "H\tVN:Z:{version}\tsp:Z:{flavour}-{package}"
        )
    }

    pub fn write_segments_and_links(&mut self, flavour: &str, package: &str) -> io::Result<()> {
        self.write_header(flavour, package)?;
        self.writer.write_segments()?;
        self.writer.write_links()
    }

    pub fn write_segments_and_links_component(
        &mut self,
        component: &impl GfaComponent,
        flavour: &str,
        package: &str,
    ) -> io::Result<()> {
        self.write_header(flavour, package)?;
        self.writer.write_segments_component(component)?;
        self.writer.write_links_component(component)
    }

    fn write_path(&mut self, name: &str, edge_strings: &[String], flags: &str) -> io::Result<()> {
        write!(
            self.writer.stream,
            "P\t{name}\t{}\t*",
            edge_strings.join(",")
        )?;
        self.finish_path(flags)
    }

    fn write_path_segment(
        &mut self,
        name: &str,
        segment_id: usize,
        edge_strings: &[String],
        flags: &str,
    ) -> io::Result<()> {
        self.write_path(&format!("{name}_{segment_id}"), edge_strings, flags)
    }

    fn finish_path(&mut self, flags: &str) -> io::Result<()> {
        if !flags.is_empty() {
            write!(self.writer.stream, "\t{flags}")?;
        }
        writeln!(self.writer.stream)
    }

    fn write_paths11(&mut self, edges: &[EdgeId], name: &str, flags: &str) -> io::Result<()> {
        let Some((&last, _)) = edges.split_last() else {
            return Ok(());
        };
        let mut segment = Vec::new();
        let mut segment_id = 1;
        for pair in edges.windows(2) {
            segment.push(self.writer.edge_namer.edge_orientation_string(pair[0], ""));
            if self.writer.graph.edge_end(pair[0]) != self.writer.graph.edge_start(pair[1]) {
                self.write_path_segment(name, segment_id, &segment, flags)?;
                segment_id += 1;
                segment.clear();
            }
        }
        segment.push(self.writer.edge_namer.edge_orientation_string(last, ""));
        self.write_path_segment(name, segment_id, &segment, flags)
    }

    fn write_jump_links(&mut self, links: &JumpLinks) -> io::Result<()> {
        for &(from, to) in links {
            writeln!(
                self.writer.stream,
                "J\t{}\t{}\t*\tSC:i:1",
                self.writer.edge_namer.edge_orientation_string(from, "\t"),
                self.writer.edge_namer.edge_orientation_string(to, "\t")
            )?;
        }
        Ok(())
    }

    fn write_path_with_jumps(
        &mut self,
        edges: &[EdgeId],
        name: &str,
        flags: &str,
    ) -> io::Result<()> {
        let Some((&first, rest)) = edges.split_first() else {
            return Ok(());
        };
        write!(
            self.writer.stream,
            "P\t{name}\t{}",
            self.writer.edge_namer.edge_orientation_string(first, "")
        )?;
        let mut previous = first;
        for &edge in rest {
            let delimiter =
                if self.writer.graph.edge_end(previous) == self.writer.graph.edge_start(edge) {
                    ','
                } else {
                    ';'
                };
            write!(
                self.writer.stream,
                "{delimiter}{}",
                self.writer.edge_namer.edge_orientation_string(edge, "")
            )?;
            previous = edge;
        }
        write!(self.writer.stream, "\t*")?;
        self.finish_path(flags)
    }

    fn write_paths12(&mut self, edges: &[EdgeId], name: &str, flags: &str) -> io::Result<()> {
        let links = edges
            .windows(2)
            .filter(|pair| {
                self.writer.graph.edge_end(pair[0]) != self.writer.graph.edge_start(pair[1])
            })
            .map(|pair| (pair[0], pair[1]))
            .collect();
        self.write_jump_links(&links)?;
        self.write_path_with_jumps(edges, name, flags)
    }

    pub fn write_paths(&mut self, edges: &[EdgeId], name: &str, flags: &str) -> io::Result<()> {
        match self.version {
            Version::GfaV11 => self.write_paths11(edges, name, flags),
            Version::GfaV12 => self.write_paths12(edges, name, flags),
        }
    }

    pub fn write_scaffold_paths(&mut self, storage: &[ScaffoldInfo<'_>]) -> io::Result<()> {
        match self.version {
            Version::GfaV11 => self.write_scaffold_paths11(storage),
            Version::GfaV12 => self.write_scaffold_paths12(storage),
        }
    }

    pub fn write_gfa_path(&mut self, path: &GfaPath, flags: &str) -> io::Result<()> {
        let segment: Vec<_> = path
            .edges
            .iter()
            .map(|&edge| self.writer.edge_namer.edge_orientation_string(edge, ""))
            .collect();
        self.write_path(&path.name, &segment, flags)
    }

    fn write_scaffold_paths12(&mut self, storage: &[ScaffoldInfo<'_>]) -> io::Result<()> {
        let mut links = JumpLinks::new();
        for scaffold in storage {
            let path = scaffold.path.simple_path();
            for i in 1..path.size() {
                if self.writer.graph.edge_end(path[i - 1]) != self.writer.graph.edge_start(path[i])
                    || path.gap_at(i).gap > 0
                {
                    links.insert((path[i - 1], path[i]));
                }
            }
        }
        self.write_jump_links(&links)?;
        for scaffold in storage {
            let flags = if scaffold.path.is_circular(self.writer.graph) {
                "TP:Z:circular"
            } else {
                ""
            };
            let edges: Vec<_> = scaffold.path.iter().collect();
            self.write_path_with_jumps(&edges, &scaffold.name, flags)?;
        }
        Ok(())
    }

    fn write_scaffold_paths11(&mut self, storage: &[ScaffoldInfo<'_>]) -> io::Result<()> {
        for scaffold in storage {
            let path = scaffold.path.simple_path();
            if path.is_empty() {
                continue;
            }
            let mut segment = Vec::new();
            let mut segment_id = 1;
            for i in 1..path.size() {
                let prev = path[i - 1];
                segment.push(self.writer.edge_namer.edge_orientation_string(prev, ""));
                if self.writer.graph.edge_end(prev) != self.writer.graph.edge_start(path[i])
                    || path.gap_at(i).gap > 0
                {
                    self.write_path_segment(&scaffold.name, segment_id, &segment, "")?;
                    segment_id += 1;
                    segment.clear();
                }
            }
            segment.push(
                self.writer
                    .edge_namer
                    .edge_orientation_string(path.back(), ""),
            );
            let flags = if segment_id == 1 && scaffold.path.is_circular(self.writer.graph) {
                "TP:Z:circular"
            } else {
                ""
            };
            self.write_path_segment(&scaffold.name, segment_id, &segment, flags)?;
        }
        Ok(())
    }
}

pub type PathsWriterT<'a> = dyn FnMut(&[ScaffoldInfo<'_>]) -> io::Result<()> + 'a;

pub struct ContigWriter<'g, 'n> {
    graph: &'g Graph,
    name_generator: Box<dyn ContigNameGenerator + 'n>,
}

impl<'g, 'n> ContigWriter<'g, 'n> {
    pub fn new(graph: &'g Graph, name_generator: impl ContigNameGenerator + 'n) -> Self {
        Self::with_name_generator(graph, Box::new(name_generator))
    }

    pub fn with_name_generator(
        graph: &'g Graph,
        name_generator: Box<dyn ContigNameGenerator + 'n>,
    ) -> Self {
        Self {
            graph,
            name_generator,
        }
    }

    pub fn write_scaffolds(
        storage: &[ScaffoldInfo<'_>],
        filename: impl AsRef<Path>,
    ) -> io::Result<()> {
        let mut stream = BufWriter::new(File::create(filename)?);
        for scaffold in storage {
            FastaWriter::write_named(&mut stream, scaffold.name.as_bytes(), &scaffold.sequence)?;
        }
        stream.flush()
    }

    pub fn basic_fasta_writer(
        filename: impl Into<std::path::PathBuf>,
    ) -> impl FnMut(&[ScaffoldInfo<'_>]) -> io::Result<()> {
        let filename = filename.into();
        move |storage| Self::write_scaffolds(storage, &filename)
    }

    pub fn output_paths(
        &mut self,
        paths: &PathContainer,
        writers: &mut [&mut PathsWriterT<'_>],
    ) -> io::Result<()> {
        let storage = self.collect_paths(paths);
        for writer in writers {
            writer(&storage)?;
        }
        Ok(())
    }

    pub(crate) fn collect_paths<'p>(&mut self, paths: &'p PathContainer) -> ScaffoldStorage<'p> {
        let maker = ScaffoldSequenceMaker::new(self.graph);
        let mut storage = ScaffoldStorage::new();
        for (path, _) in paths {
            if path.length() == 0 {
                continue;
            }
            let sequence = maker.make_sequence(path);
            if sequence.len() >= self.graph.k() as usize {
                storage.push(ScaffoldInfo::new(sequence, path));
            }
        }
        // Contig IDs determine which reference a tied BWA alignment receives.
        libstdcxx_sort_by(&mut storage, |a, b| {
            if a.length() == b.length() {
                xmath::gr(a.coverage(self.graph), b.coverage(self.graph))
            } else {
                a.length() > b.length()
            }
        });
        self.name_generator.preprocess(self.graph, paths);
        for (i, scaffold) in storage.iter_mut().enumerate() {
            scaffold.name = self
                .name_generator
                .make_contig_name(self.graph, i + 1, scaffold);
        }
        storage
    }

    pub fn output_paths_with_writer(
        &mut self,
        paths: &PathContainer,
        mut writer: impl FnMut(&[ScaffoldInfo<'_>]) -> io::Result<()>,
    ) -> io::Result<()> {
        self.output_paths(paths, &mut [&mut writer])
    }

    pub fn output_paths_to_file(
        &mut self,
        paths: &PathContainer,
        filename: impl Into<std::path::PathBuf>,
    ) -> io::Result<()> {
        self.output_paths_with_writer(paths, Self::basic_fasta_writer(filename))
    }

    pub fn print_stats(&self, mut emit: impl FnMut(&str)) {
        self.name_generator.print_stats(&mut emit);
    }
}
