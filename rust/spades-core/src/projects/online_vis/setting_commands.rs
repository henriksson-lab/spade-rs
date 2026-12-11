// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::fs::create_dir_all;
use std::io::{self, Write};
use std::path::Path;

use crate::common::io::reads::{
    file_read_flags::FileReadFlags, file_reader::FileReadStream, read_stream::ReadStream,
    single_read::SingleRead, wrapper_collection::FixingWrapper,
};

use super::{
    argument_list::ArgumentList,
    command::Command,
    debruijn_environment::DebruijnEnvironment,
    errors::{check_file_exists, fire_generic_error},
};

pub const COMMANDS: &[Command] = &[
    Command::local(
        "load_genome",
        "load_genome <path_to_genome>\nReplace the current reference genome.",
        1,
        load_genome,
    ),
    Command::local(
        "set_max_vertices",
        "set_max_vertices <max_vertices>\nSet the vertex limit for pictures.",
        1,
        set_max_vert,
    ),
    Command::local(
        "set_folder",
        "set_folder <folder_name>\nSet the output folder for pictures.",
        1,
        set_folder,
    ),
    Command::local(
        "set_file_name",
        "set_file_name <file_base_name>\nSet the base name for pictures.",
        1,
        set_file_name,
    ),
];

fn load_genome(
    env: &mut DebruijnEnvironment,
    args: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let path = Path::new(&args.get_all_arguments()[1]);
    if !check_file_exists(out, path)? {
        return Ok(());
    }
    let source = ReadStream::new(FileReadStream::new(path, FileReadFlags::default())?);
    let mut reader = ReadStream::new(FixingWrapper::new(source));
    if reader.eof() {
        return fire_generic_error(out, "The reference genome file is empty");
    }
    let mut genome = SingleRead::default();
    reader.read(&mut genome)?;
    reader.close()?;
    env.load_new_genome(&genome.sequence(false))
}

fn set_max_vert(
    env: &mut DebruijnEnvironment,
    args: &ArgumentList,
    out: &mut dyn Write,
) -> io::Result<()> {
    let value = &args.get_all_arguments()[1];
    match value.parse::<usize>() {
        Ok(limit) if limit > 0 => env.set_max_vertices(limit),
        _ => {
            return fire_generic_error(
                out,
                format_args!("Expected a positive vertex limit instead of {value}"),
            );
        }
    }
    Ok(())
}

fn set_folder(
    env: &mut DebruijnEnvironment,
    args: &ArgumentList,
    _: &mut dyn Write,
) -> io::Result<()> {
    let folder = Path::new(&args.get_all_arguments()[1]);
    create_dir_all(folder)?;
    env.set_folder(folder.to_path_buf());
    Ok(())
}

fn set_file_name(
    env: &mut DebruijnEnvironment,
    args: &ArgumentList,
    _: &mut dyn Write,
) -> io::Result<()> {
    env.set_file_name(args.get_all_arguments()[1].clone());
    Ok(())
}
