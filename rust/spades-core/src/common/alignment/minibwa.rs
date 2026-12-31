use std::{
    fs::File,
    io,
    path::{Path, absolute},
};

use minibwa_rs::{
    bwt::mb_bwt_cache,
    format::mb_fmt_sam_hdr,
    index::mb_bwt_libsais,
    kommon::kstring_t,
    l2bit::l2b_import,
    map_algo::{mb_idx_load, mb_idx_t},
    map_main::{mb_map_file, mb_map_file_with_pool},
    options::{MB_F_PE, MB_F_WRITE_MD, mb_opt_init, mb_opt_t},
};

/// A loaded reference that can be shared across mapping calls for different read sets.
pub struct ReferenceIndex {
    index: mb_idx_t,
    pool: Option<rayon::ThreadPool>,
}

impl ReferenceIndex {
    /// Builds the default nucleotide index in memory.
    pub fn build(reference: &Path, threads: usize) -> io::Result<Self> {
        let nthreads = thread_count(threads)?;
        let reference = absolute(reference)?;
        File::open(&reference)?;
        let pool = if threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .map_err(io::Error::other)?,
            )
        } else {
            None
        };
        let l2b = l2b_import(&reference, 11)
            .filter(|reference| reference.tot_len > 0)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "empty or unreadable minibwa reference",
                )
            })?;
        let build = || mb_bwt_libsais(&l2b, 4, 1, 0, nthreads);
        let mut bwt = if let Some(pool) = &pool {
            pool.install(build)
        } else {
            build()
        }?;
        mb_bwt_cache(&mut bwt, 10);
        Ok(Self {
            index: mb_idx_t {
                is_meth: 0,
                l2b,
                bwt,
            },
            pool,
        })
    }

    pub fn open(prefix: &Path) -> io::Result<Self> {
        mb_idx_load(utf8_path(prefix)?, 0)
            .map(|index| Self { index, pool: None })
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("could not load minibwa index {}", prefix.display()),
                )
            })
    }

    /// Writes SAM from one single-end or interlaced input, or two mate files.
    pub fn map_files(
        &self,
        reads: &[&Path],
        interlaced: bool,
        threads: usize,
        output: &Path,
    ) -> io::Result<()> {
        if !(1..=2).contains(&reads.len()) || (interlaced && reads.len() != 1) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid minibwa read set",
            ));
        }
        if reads.contains(&output) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the minibwa output path is also a read input",
            ));
        }
        let nthreads = thread_count(threads)?;
        let reads: Vec<_> = reads
            .iter()
            .map(|path| utf8_path(path))
            .collect::<io::Result<_>>()?;
        let mut options = mb_opt_t::default();
        mb_opt_init(&mut options);
        options.n_thread = nthreads;
        options.flag |= MB_F_WRITE_MD;
        if interlaced || reads.len() == 2 {
            options.flag |= MB_F_PE;
        } else {
            options.flag &= !MB_F_PE;
        }
        let mut header = kstring_t::default();
        if mb_fmt_sam_hdr(&mut header, Some(&self.index.l2b), None, None, &[]) < 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid minibwa SAM header",
            ));
        }
        let header = std::str::from_utf8(&header.s[..header.l])
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
        let parent = output.parent().filter(|path| !path.as_os_str().is_empty());
        let temp = tempfile::NamedTempFile::new_in(parent.unwrap_or_else(|| Path::new(".")))?
            .into_temp_path();
        let destination = Some(utf8_path(&temp)?);
        let count = reads.len() as i32;
        let (status, _) = match self
            .pool
            .as_ref()
            .filter(|pool| pool.current_num_threads() == threads)
        {
            Some(pool) => mb_map_file_with_pool(
                &options,
                &self.index,
                count,
                &reads,
                destination,
                Some(header),
                Some(pool),
            ),
            None => mb_map_file(
                &options,
                &self.index,
                count,
                &reads,
                destination,
                Some(header),
            ),
        };
        if status != 0 {
            return Err(io::Error::other(format!(
                "minibwa mapping failed with status {status}"
            )));
        }
        temp.persist(output).map_err(|error| error.error)
    }
}

fn thread_count(threads: usize) -> io::Result<i32> {
    i32::try_from(threads)
        .ok()
        .filter(|&n| n > 0)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid minibwa thread count"))
}

fn utf8_path(path: &Path) -> io::Result<&str> {
    path.to_str()
        .filter(|name| !name.contains('\0'))
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid minibwa path {}", path.display()),
            )
        })
}
