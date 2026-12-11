// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    env, fs,
    io::{self, Write},
    path::{self, Path, PathBuf},
};

use tempfile::NamedTempFile;

use super::options_storage::{BIOSYNTHETICSPADES_HMMS, CORONASPADES_HMMS, WorkflowOptions};

macro_rules! asset {
    ($directory:literal, $name:literal) => {
        (
            $name,
            include_bytes!(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/../../spades/src/projects/spades/",
                $directory,
                "/",
                $name
            )) as &[u8],
        )
    };
}

// Preserve the source checkout's directory order for the embedded files.
const BIOSYNTHETIC_HMMS: &[(&str, &[u8])] = &[
    asset!("biosynthetic_spades_hmms", "TE.hmm.gz"),
    asset!("biosynthetic_spades_hmms", "AT.hmm.gz"),
    asset!("biosynthetic_spades_hmms", "KS.hmm.gz"),
    asset!("biosynthetic_spades_hmms", "AMP.hmm.gz"),
    asset!("biosynthetic_spades_hmms", "KR.hmm.gz"),
    asset!("biosynthetic_spades_hmms", "CStart.hmm.gz"),
];
const CORONA_HMMS: &[(&str, &[u8])] = &[
    asset!("coronaspades_hmms", "Phan-CoV.hmm.gz"),
    asset!("coronaspades_hmms", "Pfam-A.SARS-CoV-2.hmm.gz"),
];
const SEWAGE_MATRIX: (&str, &[u8]) = asset!("sewage", "usher_barcodes.csv");

pub struct RuntimeResources {
    pub hmm_paths: Vec<PathBuf>,
    pub sewage_matrix: Option<PathBuf>,
    pub bwa: Option<PathBuf>,
    pub mpi: Option<PathBuf>,
    pub binary_dir: PathBuf,
}

impl RuntimeResources {
    pub fn resolve(
        options: &WorkflowOptions,
        assets_root: Option<&Path>,
        executable_dir: &Path,
    ) -> io::Result<Self> {
        let binary_dir = path::absolute(executable_dir)?;
        let installed = binary_dir
            .parent()
            .map(|prefix| prefix.join("share").join("spades"));
        let staged = path::absolute(&options.output_dir)?.join("resources");

        let hmm_paths = if let Some(custom) = &options.assembly.custom_hmms {
            find_hmms(&path::absolute(custom)?)?
        } else if let Some(directory) = options.mode.bundled_hmms() {
            let installed = installed.as_ref().map(|root| root.join(directory));
            if let Some(root) = assets_root {
                find_hmms(&path::absolute(root.join(directory))?)?
            } else if let Some(directory) = installed.filter(|path| path.is_dir()) {
                find_hmms(&directory)?
            } else {
                let files = match directory {
                    BIOSYNTHETICSPADES_HMMS => BIOSYNTHETIC_HMMS,
                    CORONASPADES_HMMS => CORONA_HMMS,
                    _ => return Err(missing_resource("built-in HMM profile set", directory)),
                };
                let output = staged.join(directory);
                files
                    .iter()
                    .map(|&file| materialize(&output, file))
                    .collect::<io::Result<_>>()?
            }
        } else {
            Vec::new()
        };
        for path in &hmm_paths {
            if path.to_str().is_none_or(|name| name.contains([',', ';'])) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "HMM paths must be UTF-8 and free of commas and semicolons: {}",
                        path.display()
                    ),
                ));
            }
        }

        let sewage_matrix = if options.mode.is_sewage() {
            let filename = Path::new("sewage").join(SEWAGE_MATRIX.0);
            let installed = installed.map(|root| root.join(&filename));
            let matrix = if let Some(root) = assets_root {
                let matrix = path::absolute(root.join(filename))?;
                if !matrix.is_file() {
                    return Err(missing_resource("sewage matrix", matrix.display()));
                }
                matrix
            } else if let Some(matrix) = installed.filter(|path| path.is_file()) {
                matrix
            } else {
                materialize(&staged.join("sewage"), SEWAGE_MATRIX)?
            };
            Some(matrix)
        } else {
            None
        };

        Ok(Self {
            hmm_paths,
            sewage_matrix,
            bwa: find_companion(&binary_dir, "spades-bwa"),
            mpi: find_companion(&binary_dir, "spades-hpc"),
            binary_dir,
        })
    }

    pub fn require_bwa(&self) -> io::Result<&Path> {
        self.bwa.as_deref().ok_or_else(|| {
            missing_resource(
                "companion executable (looked beside SPAdes and on PATH)",
                "spades-bwa",
            )
        })
    }

    pub fn require_mpi(&self) -> io::Result<&Path> {
        self.mpi.as_deref().ok_or_else(|| {
            missing_resource(
                "companion executable (looked beside SPAdes and on PATH)",
                "spades-hpc",
            )
        })
    }
}

fn missing_resource(kind: &str, path: impl std::fmt::Display) -> io::Error {
    io::Error::new(io::ErrorKind::NotFound, format!("Missing {kind} {path}"))
}

fn is_hmm_file(path: &Path) -> bool {
    const SUFFIXES: &[&str] = &[
        "hmm", "hmm.gz", "aa", "aa.gz", "fa", "fa.gz", "fna", "fna.gz",
    ];
    path.is_file()
        && path
            .file_name()
            .and_then(|name| name.to_str())
            .is_some_and(|name| SUFFIXES.iter().any(|suffix| name.ends_with(suffix)))
}

fn find_hmms(path: &Path) -> io::Result<Vec<PathBuf>> {
    let mut files = Vec::new();
    if path.is_dir() {
        for entry in fs::read_dir(path)? {
            let candidate = entry?.path();
            if is_hmm_file(&candidate) {
                files.push(candidate);
            }
        }
    } else if is_hmm_file(path) {
        files.push(path.to_path_buf());
    }
    if files.is_empty() {
        return Err(missing_resource("HMM profiles in", path.display()));
    }
    Ok(files)
}

fn materialize(directory: &Path, (name, bytes): (&str, &[u8])) -> io::Result<PathBuf> {
    let path = directory.join(name);
    if fs::read(&path).is_ok_and(|contents| contents == bytes) {
        return Ok(path);
    }
    fs::create_dir_all(directory)?;
    let mut temporary = NamedTempFile::new_in(directory)?;
    temporary.write_all(bytes)?;
    temporary.persist(&path).map_err(|error| error.error)?;
    Ok(path)
}

fn find_companion(directory: &Path, name: &str) -> Option<PathBuf> {
    let name = format!("{name}{}", env::consts::EXE_SUFFIX);
    let sibling = directory.join(&name);
    if is_executable(&sibling) {
        return Some(sibling);
    }
    env::split_paths(&env::var_os("PATH")?)
        .map(|directory| directory.join(&name))
        .find(|path| is_executable(path))
        .and_then(|path| path::absolute(path).ok())
}

fn is_executable(path: &Path) -> bool {
    let Ok(metadata) = path.metadata() else {
        return false;
    };
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        if metadata.permissions().mode() & 0o111 == 0 {
            return false;
        }
    }
    metadata.is_file()
}
