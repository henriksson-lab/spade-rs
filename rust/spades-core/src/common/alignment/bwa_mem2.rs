use std::{
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    panic::{self, AssertUnwindSafe},
    path::{Path, absolute},
};

use bwa_mem2_pure_rs::bwa_mem2::{
    bntseq::bns_fasta2bntseq,
    bwa::{bseq_classify, bseq_read_orig, bseq1_t},
    bwamem::{MEM_F_PE, mem_opt_init, mem_opt_t, mem_process_seqs, worker_t},
    fastmap::{ktp_aux_t, memory_alloc},
    fmi_search::FMI_search,
    kseq::kseq_t,
};
use flate2::bufread::MultiGzDecoder;

/// A loaded BWA-MEM2 reference and its reusable mapping workspace.
pub struct ReferenceIndex {
    worker: worker_t,
    _scratch: Option<tempfile::TempDir>,
}

impl ReferenceIndex {
    /// Builds and loads the stock BWA-MEM2 nucleotide index in private scratch.
    pub fn build(reference: &Path, threads: usize) -> io::Result<Self> {
        thread_count(threads)?;
        let reference = absolute(reference)?;
        let scratch = tempfile::Builder::new()
            .prefix("spades-bwa-mem2-")
            .tempdir()?;
        let index_path = scratch.path().join("reference");
        let prefix = utf8_path(&index_path)?;
        let mut input = BufReader::new(File::open(&reference)?);
        let gzip = input.fill_buf()?.starts_with(&[0x1f, 0x8b]);
        let input: Box<dyn BufRead> = if gzip {
            Box::new(BufReader::new(MultiGzDecoder::new(input)))
        } else {
            Box::new(input)
        };
        let length = index_operation("packing the reference", || {
            bns_fasta2bntseq(input, prefix, 1)
        })?;
        if length == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty BWA-MEM2 reference",
            ));
        }
        let status = index_operation("building the index", || {
            let mut reference = FMI_search::ctor(prefix);
            reference.build_index()
        })?;
        if status != 0 {
            return Err(io::Error::other(format!(
                "BWA-MEM2 index failed with status {status}"
            )));
        }
        let mut index = Self::open(&index_path)?;
        // The loaded BNT table retains an open PAC file. Keep the directory
        // until the worker is dropped, including on Windows.
        index._scratch = Some(scratch);
        Ok(index)
    }

    /// Loads a previously built BWA-MEM2 index.
    pub fn open(prefix: &Path) -> io::Result<Self> {
        let prefix = utf8_path(prefix)?;
        for suffix in [".bwt.2bit.64", ".ann", ".amb", ".pac"] {
            File::open(format!("{prefix}{suffix}"))?;
        }
        let reference = index_operation("loading the index", || {
            let mut reference = FMI_search::ctor(prefix);
            reference.load_index();
            reference
        })?;
        if reference.base.idx.bns.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BWA-MEM2 index",
            ));
        }
        Ok(Self {
            worker: worker_t {
                fmi: Some(reference),
                ..Default::default()
            },
            _scratch: None,
        })
    }

    /// Writes SAM for one single-end or interlaced file, or two mate files.
    pub fn map_files(
        &mut self,
        reads: &[&Path],
        interlaced: bool,
        threads: usize,
        output: &Path,
    ) -> io::Result<()> {
        let (first, second) = match reads {
            [first] => (*first, None),
            [first, second] if !interlaced => (*first, Some(*second)),
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid BWA-MEM2 read set",
                ));
            }
        };
        if reads.contains(&output) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "the BWA-MEM2 output path is also a read input",
            ));
        }
        let mut first = kseq_t::from_path(utf8_path(first)?)?;
        let mut second = second
            .map(|path| kseq_t::from_path(utf8_path(path)?))
            .transpose()?;
        let mut options = *mem_opt_init();
        options.n_threads = thread_count(threads)?;
        if second.is_some() {
            options.flag |= MEM_F_PE;
        }
        let chunk_size = options.chunk_size * i64::from(options.n_threads);
        let parent = output.parent().filter(|path| !path.as_os_str().is_empty());
        let mut temp = tempfile::NamedTempFile::new_in(parent.unwrap_or_else(|| Path::new(".")))?;
        {
            let mut writer = BufWriter::with_capacity(1 << 20, temp.as_file_mut());
            self.write_header(&mut writer)?;
            // Same initial workspace and batch boundary as fastmap::process.
            if self.worker.nthreads != options.n_threads as i16 || self.worker.mmc.lim.is_empty() {
                let expected_reads = i32::try_from(chunk_size / 151 + 10)
                    .map_err(|error| io::Error::new(io::ErrorKind::InvalidInput, error))?;
                let aux = ktp_aux_t {
                    opt: Some(Box::new(options.clone())),
                    ..Default::default()
                };
                memory_alloc(&aux, &mut self.worker, expected_reads, options.n_threads);
            }
            let mut processed = 0;
            loop {
                let mut count = 0;
                let mut bases = 0;
                let mut records = bseq_read_orig(
                    chunk_size,
                    &mut count,
                    &mut first,
                    second.as_mut(),
                    &mut bases,
                );
                if records.is_empty() {
                    break;
                }
                for read in &mut records {
                    read.comment = None;
                }
                if interlaced {
                    self.map_interlaced(&options, processed, count, &mut records, &mut writer)?;
                } else {
                    mem_process_seqs(
                        &mut options,
                        processed,
                        count,
                        &mut records,
                        None,
                        &mut self.worker,
                    );
                    write_records(records, &mut writer)?;
                }
                processed += i64::from(count);
            }
            writer.flush()?;
        }
        temp.persist(output)
            .map(|_| ())
            .map_err(|error| error.error)
    }

    fn write_header(&self, writer: &mut impl Write) -> io::Result<()> {
        let reference = self
            .worker
            .fmi
            .as_ref()
            .and_then(|fmi| fmi.base.idx.bns.as_ref())
            .ok_or_else(|| io::Error::other("BWA-MEM2 index is not loaded"))?;
        for contig in &reference.anns {
            let alt = if contig.is_alt != 0 { "\tAH:*" } else { "" };
            writeln!(writer, "@SQ\tSN:{}\tLN:{}{alt}", contig.name, contig.len)?;
        }
        writeln!(writer, "@PG\tID:bwa-mem2\tPN:bwa-mem2")
    }

    fn map_interlaced(
        &mut self,
        options: &mem_opt_t,
        processed: i64,
        count: i32,
        records: &mut Vec<bseq1_t>,
        writer: &mut impl Write,
    ) -> io::Result<()> {
        let mut options = options.clone();
        if records.len().is_multiple_of(2)
            && records
                .chunks_exact(2)
                .all(|pair| pair[0].name == pair[1].name)
        {
            options.flag |= MEM_F_PE;
            mem_process_seqs(
                &mut options,
                processed,
                count,
                records,
                None,
                &mut self.worker,
            );
            return write_records(records.drain(..), writer);
        }

        // The BWA-MEM2 smart-pairing pipeline processes each subset separately,
        // then restores input order via the original bseq ID.
        let mut counts = [0; 2];
        let mut groups = [Vec::new(), Vec::new()];
        bseq_classify(count, records, &mut counts, &mut groups);
        let mut sam_by_id = vec![None; count as usize];
        for (group, reads) in groups.iter_mut().enumerate() {
            if reads.is_empty() {
                continue;
            }
            let offset = if group == 0 {
                options.flag &= !MEM_F_PE;
                processed
            } else {
                options.flag |= MEM_F_PE;
                processed + i64::from(counts[0])
            };
            mem_process_seqs(
                &mut options,
                offset,
                counts[group],
                reads,
                None,
                &mut self.worker,
            );
            for record in reads {
                sam_by_id[record.id as usize] = record.sam.take();
            }
        }
        for sam in sam_by_id.into_iter().flatten() {
            writer.write_all(sam.as_bytes())?;
        }
        Ok(())
    }
}

fn write_records(
    reads: impl IntoIterator<Item = bseq1_t>,
    writer: &mut impl Write,
) -> io::Result<()> {
    for read in reads {
        if let Some(sam) = read.sam {
            writer.write_all(sam.as_bytes())?;
        }
    }
    Ok(())
}

fn thread_count(threads: usize) -> io::Result<i32> {
    i16::try_from(threads)
        .ok()
        .filter(|&n| n > 0)
        .map(i32::from)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "invalid BWA-MEM2 thread count"))
}

fn utf8_path(path: &Path) -> io::Result<&str> {
    path.to_str()
        .filter(|name| !name.contains('\0'))
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid BWA-MEM2 path {}", path.display()),
            )
        })
}

fn index_operation<T>(action: &str, run: impl FnOnce() -> T) -> io::Result<T> {
    panic::catch_unwind(AssertUnwindSafe(run)).map_err(|reason| {
        let message = reason
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| reason.downcast_ref::<&str>().copied())
            .unwrap_or("unknown error");
        io::Error::other(format!("BWA-MEM2 failed while {action}: {message}"))
    })
}
