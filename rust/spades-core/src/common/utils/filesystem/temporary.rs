// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2017-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::ffi::OsString;
use std::fs::{self, File, OpenOptions};
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

use crate::common::io::binary::Serializer;

fn mark_released(flag: &AtomicBool) -> io::Result<()> {
    if flag.swap(true, Ordering::AcqRel) {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "temporary path is already released",
        ));
    }
    Ok(())
}

struct TmpDirInner {
    path: PathBuf,
    released: AtomicBool,
}

impl Drop for TmpDirInner {
    fn drop(&mut self) {
        if !*self.released.get_mut() {
            let _ = fs::remove_dir_all(&self.path);
        }
    }
}

/// Shared ownership of a directory removed when its last owner is dropped.
#[derive(Clone)]
pub struct TmpDir(Arc<TmpDirInner>);

impl TmpDir {
    pub fn path(&self) -> &Path {
        &self.0.path
    }
    pub fn dir(&self) -> &Path {
        self.path()
    }

    pub fn tmp_file(&self, prefix: &str) -> io::Result<TmpFile> {
        make_temp_file(prefix, Some(self.clone()))
    }

    pub fn release(&self) -> io::Result<&Path> {
        mark_released(&self.0.released)?;
        Ok(self.path())
    }
}

pub fn make_temp_dir(parent: &Path, suffix: &str) -> io::Result<TmpDir> {
    let path = tempfile::Builder::new()
        .prefix(&format!("{suffix}_"))
        .rand_bytes(6)
        .tempdir_in(parent)?
        .keep();
    Ok(acquire_temp_dir(path))
}

pub fn acquire_temp_dir(path: impl Into<PathBuf>) -> TmpDir {
    TmpDir(Arc::new(TmpDirInner {
        path: path.into(),
        released: AtomicBool::new(false),
    }))
}

struct TmpFileInner {
    path: PathBuf,
    _parent: Option<TmpDir>,
    file: Mutex<Option<File>>,
    released: AtomicBool,
}

impl Drop for TmpFileInner {
    fn drop(&mut self) {
        self.file
            .get_mut()
            .unwrap_or_else(|error| error.into_inner())
            .take();
        if !*self.released.get_mut() {
            let _ = fs::remove_file(&self.path);
        }
    }
}

/// Shared ownership of a temporary file and, when supplied, its parent directory.
#[derive(Clone)]
pub struct TmpFile(Arc<TmpFileInner>);

impl TmpFile {
    fn new(path: PathBuf, file: File, parent: Option<TmpDir>) -> Self {
        Self(Arc::new(TmpFileInner {
            path,
            _parent: parent,
            file: Mutex::new(Some(file)),
            released: AtomicBool::new(false),
        }))
    }

    pub fn path(&self) -> &Path {
        &self.0.path
    }

    /// Duplicates the backing handle so it can be used after the shared handle closes.
    pub fn try_clone_file(&self) -> io::Result<File> {
        let file = self
            .0
            .file
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        file.as_ref()
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotConnected, "temporary file is closed"))?
            .try_clone()
    }

    pub fn close(&self) {
        self.0
            .file
            .lock()
            .unwrap_or_else(|error| error.into_inner())
            .take();
    }

    pub fn create_dep(&self, suffix: &str) -> DependentTmpFile {
        let mut path = OsString::from(self.path());
        path.push(".");
        path.push(suffix);
        acquire_dependent_temp_file(PathBuf::from(path), Some(self.clone()))
    }

    pub fn release(&self) -> io::Result<&Path> {
        mark_released(&self.0.released)?;
        Ok(self.path())
    }
}

pub fn make_temp_file(prefix: &str, parent: Option<TmpDir>) -> io::Result<TmpFile> {
    let dir = parent.as_ref().map_or_else(|| Path::new("."), TmpDir::path);
    let (file, path) = tempfile::Builder::new()
        .prefix(&format!("{prefix}_"))
        .rand_bytes(6)
        .tempfile_in(dir)?
        .keep()
        .map_err(|error| error.error)?;
    Ok(TmpFile::new(path, file, parent))
}

pub fn acquire_temp_file(path: impl Into<PathBuf>, parent: Option<TmpDir>) -> io::Result<TmpFile> {
    let path = path.into();
    let mut options = OpenOptions::new();
    options.read(true).write(true).create(true).truncate(false);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    let file = options.open(&path)?;
    Ok(TmpFile::new(path, file, parent))
}

struct DependentTmpFileInner {
    path: PathBuf,
    _parent: Option<TmpFile>,
    released: AtomicBool,
}

impl Drop for DependentTmpFileInner {
    fn drop(&mut self) {
        if !*self.released.get_mut() {
            let _ = fs::remove_file(&self.path);
        }
    }
}

#[derive(Clone)]
pub struct DependentTmpFile(Arc<DependentTmpFileInner>);

impl DependentTmpFile {
    pub fn path(&self) -> &Path {
        &self.0.path
    }

    pub fn release(&self) -> io::Result<&Path> {
        mark_released(&self.0.released)?;
        Ok(self.path())
    }
}

pub fn acquire_dependent_temp_file(
    path: impl Into<PathBuf>,
    parent: Option<TmpFile>,
) -> DependentTmpFile {
    DependentTmpFile(Arc::new(DependentTmpFileInner {
        path: path.into(),
        _parent: parent,
        released: AtomicBool::new(false),
    }))
}

// The archive's initialized flag is represented by Option<TmpDir>,
// Option<TmpFile>, or Option<DependentTmpFile> at the serialization boundary.
impl Serializer for TmpDir {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.0.path.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let dir = acquire_temp_dir(PathBuf::read(stream)?);
        dir.release()?;
        Ok(dir)
    }
}

impl Serializer for TmpFile {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.0.path.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let file = acquire_temp_file(PathBuf::read(stream)?, None)?;
        file.release()?;
        Ok(file)
    }
}

impl Serializer for DependentTmpFile {
    fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
        self.0.path.write(stream)
    }

    fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
        let file = acquire_dependent_temp_file(PathBuf::read(stream)?, None);
        file.release()?;
        Ok(file)
    }
}
