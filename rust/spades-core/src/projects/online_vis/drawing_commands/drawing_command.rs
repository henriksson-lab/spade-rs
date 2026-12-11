// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::collections::BTreeSet;
use std::fs::create_dir_all;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::process::{Command as Process, Stdio};

use crate::common::alignment::sequence_mapper_fwd::SequenceMapper;
use crate::common::assembly_graph::{
    components::{
        component_filters::{ComponentSizeFilter, SmallComponentFilter},
        splitters::{
            CollectingSplitterWrapper, CondensingSplitterWrapper, JsIterator,
            PathNeighbourhoodFinder, connected_splitter, reliable_splitter_along_path,
            vertex_neighborhood,
        },
    },
    core::graph::{EdgeId, Graph, VertexId},
};
use crate::common::io::{append_suffix, reads::single_read::SingleRead};
use crate::common::visualization::visualization_utils::{
    write_component, write_component_with_style,
};

use super::super::debruijn_environment::DebruijnEnvironment;

pub fn draw_picture(
    env: &mut DebruijnEnvironment,
    vertex: VertexId,
    label: &str,
    out: &mut dyn Write,
) -> io::Result<PathBuf> {
    create_dir_all(env.folder())?;
    let filename = env.folder().join(format!(
        "{}_{}_{label}_.dot",
        env.get_formatted_picture_counter(),
        env.file_name(),
    ));
    let component = vertex_neighborhood(
        env.graph(),
        vertex,
        env.max_vertices(),
        env.edge_length_bound(),
    );
    write_component(
        &component,
        &filename,
        |edge| env.edge_color(edge).to_owned(),
        Some(env.labeler()),
    )?;
    writeln!(out, "The picture is written to {:?}", filename)?;
    env.inc_pic_counter();
    Ok(filename)
}

pub fn draw_pictures_along_path(
    env: &mut DebruijnEnvironment,
    path: &[EdgeId],
    label: &str,
    length: usize,
    out: &mut dyn Write,
) -> io::Result<()> {
    let directory = env.folder().join(format!(
        "{}_edges_{}_length_{length}_{}",
        env.get_formatted_picture_counter(),
        path.len(),
        env.file_name(),
    ));
    create_dir_all(&directory)?;
    let prefix = append_suffix(&directory, &format!("{label}_"));
    write_path_components(env, path, &prefix)?;
    writeln!(out, "The pictures is written to {:?}", directory)?;
    env.inc_pic_counter();
    Ok(())
}

pub fn write_path_components(
    env: &DebruijnEnvironment,
    path: &[EdgeId],
    prefix: &Path,
) -> io::Result<()> {
    let members: BTreeSet<_> = path.iter().copied().collect();
    let inner = reliable_splitter_along_path(
        env.graph(),
        path,
        PathNeighbourhoodFinder::<Graph>::DEFAULT_EDGE_LENGTH_BOUND,
        PathNeighbourhoodFinder::<Graph>::DEFAULT_MAX_SIZE,
        PathNeighbourhoodFinder::<Graph>::DEFAULT_MAX_DEPTH,
    );
    let combined = CondensingSplitterWrapper::new(inner, SmallComponentFilter::new(3));
    let mut splitter = CollectingSplitterWrapper::new(combined, SmallComponentFilter::new(3));
    let mut count = 0;
    while count <= 100 && splitter.has_next() {
        count += 1;
        let component = splitter.next();
        let name = component.name();
        let suffix = if name.is_empty() {
            format!("{count}.dot")
        } else {
            format!("{count}graph_{name}.dot")
        };
        let filename = append_suffix(prefix, &suffix);
        write_component(
            &component,
            &filename,
            |edge| path_color(env.edge_color(edge), members.contains(&edge)),
            Some(env.labeler()),
        )?;
    }
    Ok(())
}

fn path_color(original: &str, on_path: bool) -> String {
    match (original, on_path) {
        ("black", true) => "green".to_owned(),
        (value, true) => format!("{value}:green"),
        (value, false) => value.to_owned(),
    }
}

pub fn draw_pictures_along_contig(
    env: &mut DebruijnEnvironment,
    contig: &SingleRead,
    out: &mut dyn Write,
) -> io::Result<()> {
    let label = String::from_utf8_lossy(contig.name());
    let path = env.mapper().map_read(contig, false);
    draw_pictures_along_path(env, path.simple_path(), &label, contig.size(), out)?;
    writeln!(out, "Contig {label} has been drawn")
}

pub fn draw_connected_components(
    env: &mut DebruijnEnvironment,
    min_size: usize,
    max_size: usize,
    label: &str,
    out: &mut dyn Write,
) -> io::Result<()> {
    let directory = env.folder().join(format!(
        "{}_{}",
        env.get_formatted_picture_counter(),
        env.file_name()
    ));
    create_dir_all(&directory)?;
    let prefix = append_suffix(&directory, label);
    create_dir_all(&prefix)?;
    let inner = connected_splitter(env.graph(), 1_000_000, 1_000_000);
    let mut splitter = CollectingSplitterWrapper::new(
        inner,
        ComponentSizeFilter::new(1_000_000_000, min_size, max_size),
    );
    let mut count = 0;
    while count <= 10_000_000 && splitter.has_next() {
        count += 1;
        let component = splitter.next();
        let name = component.name();
        let suffix = if name.is_empty() {
            format!("{count}.dot")
        } else {
            format!("{count}graph_{name}.dot")
        };
        write_component_with_style(
            &component,
            &append_suffix(&prefix, &suffix),
            false,
            |vertex| {
                if component.is_border(vertex) {
                    "yellow"
                } else {
                    "white"
                }
            },
            |edge| env.edge_color(edge).to_owned(),
            Some(env.labeler()),
        )?;
    }
    drop(splitter);
    writeln!(out, "The pictures is written to {:?}", prefix)?;
    env.inc_pic_counter();
    Ok(())
}

pub fn show_picture(
    env: &mut DebruijnEnvironment,
    vertex: VertexId,
    label: &str,
    out: &mut dyn Write,
) -> io::Result<()> {
    let path = draw_picture(env, vertex, label, out)?;
    let mut viewer = Process::new("xdg-open")
        .arg(&path)
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()?;
    std::thread::spawn(move || viewer.wait());
    Ok(())
}

pub fn draw_vertex(
    env: &mut DebruijnEnvironment,
    vertex: VertexId,
    label: &str,
    out: &mut dyn Write,
) -> io::Result<()> {
    draw_picture(env, vertex, label, out).map(|_| ())
}
