// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};
use std::path::Path;

use crate::common::assembly_graph::core::graph::{EdgeId, Graph, VertexId};
use crate::common::io::append_suffix;
use crate::include::k_range::{MAX_K, MIN_K};

use super::vis_utils::is_number;

pub fn fire_generic_error(out: &mut dyn Write, message: impl std::fmt::Display) -> io::Result<()> {
    writeln!(out, "{message}\nPlease try again")
}

pub fn fire_edge_does_not_exist(out: &mut dyn Write, edge: EdgeId) -> io::Result<()> {
    fire_generic_error(
        out,
        format_args!("Ignoring the request. The edge {edge} does not exist"),
    )
}

pub fn fire_vertex_does_not_exist(out: &mut dyn Write, vertex: VertexId) -> io::Result<()> {
    fire_generic_error(
        out,
        format_args!("Ignoring the request. The vertex {vertex} does not exist"),
    )
}

pub fn fire_no_corresponding_graph_location(out: &mut dyn Write, location: &str) -> io::Result<()> {
    writeln!(out, "No corresponding graph location {location}")
}

pub fn fire_not_enough_arguments(out: &mut dyn Write) -> io::Result<()> {
    fire_generic_error(out, "Not enough arguments")
}

pub fn fire_file_does_not_exist(out: &mut dyn Write, file: &Path) -> io::Result<()> {
    fire_generic_error(out, format_args!("File {:?} does not exist.", file))
}

pub fn fire_bad_argument(out: &mut dyn Write, argument: &str) -> io::Result<()> {
    fire_generic_error(out, format_args!("Bad word specifier: `{argument}'"))
}

pub fn fire_number_out_of_bounds(out: &mut dyn Write, number: usize) -> io::Result<()> {
    fire_generic_error(
        out,
        format_args!(
            "The command number parameter {number} must be positive and not exceed the size of history"
        ),
    )
}

pub fn check_file_exists(out: &mut dyn Write, file: &Path) -> io::Result<bool> {
    let exists = file.is_file();
    if !exists {
        fire_file_does_not_exist(out, file)?;
    }
    Ok(exists)
}

pub fn check_position_bounds(
    out: &mut dyn Write,
    position: usize,
    total_size: usize,
    k: usize,
) -> io::Result<bool> {
    let fits = total_size
        .checked_sub(k + 1)
        .is_some_and(|last| position <= last);
    if !fits {
        fire_generic_error(
            out,
            format_args!(
                "Ignoring the request. Position is out of range : required position is {position} while length of the sequence is {total_size}",
            ),
        )?;
    }
    Ok(fits)
}

pub fn check_is_number(out: &mut dyn Write, value: &str) -> io::Result<bool> {
    let valid = is_number(value);
    if !valid {
        fire_generic_error(out, format_args!("The argument `{value}' is not a number"))?;
    }
    Ok(valid)
}

pub fn check_env_is_correct(out: &mut dyn Write, path: &Path, k: u32) -> io::Result<bool> {
    if !check_file_exists(out, &append_suffix(path, ".grseq"))? {
        return Ok(false);
    }
    if !(MIN_K..MAX_K).contains(&(k as usize)) {
        writeln!(out, "K {k} is out of bounds")?;
        return Ok(false);
    }
    if k % 2 == 0 {
        writeln!(out, "K must be odd")?;
        return Ok(false);
    }
    Ok(true)
}

pub fn check_vertex_exists(
    out: &mut dyn Write,
    graph: &Graph,
    vertex: VertexId,
) -> io::Result<bool> {
    let exists = graph.contains_vertex(vertex);
    if !exists {
        fire_vertex_does_not_exist(out, vertex)?;
    }
    Ok(exists)
}

pub fn check_edge_exists(out: &mut dyn Write, graph: &Graph, edge: EdgeId) -> io::Result<bool> {
    let exists = graph.contains_edge(edge);
    if !exists {
        fire_edge_does_not_exist(out, edge)?;
    }
    Ok(exists)
}
