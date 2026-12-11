// All Rights Reserved. See upstream LICENSE for details.

use std::io::{self, Write};
use std::path::Path;

use crate::common::io::reads::{
    file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStreamSource,
    single_read::SingleRead,
};

use super::super::{
    argument_list::ArgumentList, command::Command, debruijn_environment::DebruijnEnvironment,
    errors::check_file_exists,
};
use super::drawing_command::draw_pictures_along_contig;

pub const DRAW_CONTIG: Command = Command::local(
    "draw_contig",
    "draw_contig <name_of_contig> <contigs_file>\nDraw pictures along a matching contig.",
    2,
    draw_contig,
);

pub const DRAW_CONTIGS: Command = Command::local(
    "draw_contigs",
    "draw_contigs <contigs_file>\nDraw pictures along each contig in the file.",
    1,
    draw_contigs,
);

fn draw_contigs_matching(
    env: &mut DebruijnEnvironment,
    path: &Path,
    matches: impl Fn(&str) -> bool,
    out: &mut dyn Write,
) -> io::Result<()> {
    if !check_file_exists(out, path)? {
        return Ok(());
    }
    let mut reader = FileReadStream::new(path, FileReadFlags::default())?;
    let mut contig = SingleRead::default();
    while !reader.eof() {
        reader.read(&mut contig)?;
        if matches(&String::from_utf8_lossy(contig.name())) {
            draw_pictures_along_contig(env, &contig, out)?;
        }
    }
    reader.close()
}

fn draw_contig(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let args = arguments.get_all_arguments();
    let name = &args[1];
    writeln!(out, "Trying to draw contig {name}")?;
    draw_contigs_matching(
        env,
        Path::new(&args[2]),
        |label| {
            name.strip_suffix('*')
                .map_or_else(|| label == name, |substring| label.contains(substring))
        },
        out,
    )
}

fn draw_contigs(
    env: &mut DebruijnEnvironment,
    arguments: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let file = &arguments.get_all_arguments()[1];
    writeln!(out, "Drawing contigs from {file}")?;
    draw_contigs_matching(env, Path::new(file), |_| true, out)
}
