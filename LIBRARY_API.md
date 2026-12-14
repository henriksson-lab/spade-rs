# Rust library API

Use `spades_core::assembly` for local short-read assembly. The current API supports isolate and metaSPAdes assembly with paired FASTQ files or custom batched reads. It returns contigs and scaffolds as owned records or passes borrowed records to a sink. [Full workflow API](PORTING_PLAN.md#calling-assembly-from-rust)

## Entry points

```rust,ignore
pub fn assemble(
    options: &AssemblyOptions,
    reads: ReadDataset<'_>,
) -> Result<Assembly, AssemblyError>;

pub fn assemble_into(
    options: &AssemblyOptions,
    reads: ReadDataset<'_>,
    sink: impl FnMut(AssemblyRecordRef<'_>) -> std::io::Result<()>,
) -> Result<AssemblySummary, AssemblyError>;

pub trait ReadSource: Send {
    fn fill_batch(&mut self, batch: &mut ReadBatch) -> std::io::Result<()>;
}
```

| Type | Contract |
| --- | --- |
| `ReadDataset<'a>` | Ordered input libraries with paths or a custom source. A source may borrow data for the duration of a run. |
| `Library<'a>` | Paired FASTQ, paired custom reads, or single custom reads. MetaSPAdes takes one paired-end library. |
| `ReadBatch` | Reused buffer. Submit up to `target_records()` records per fill. One paired record includes both mates. An empty successful fill ends the stream. |
| `AssemblyOptions` | Isolate or metaSPAdes, k-mer schedule, thread budget, memory estimate, graph aligner, scratch parent, and requested sequence products. |
| `Assembly` | Owned contigs and scaffolds with names, sequence bytes, and coverage, plus a summary. |
| `AssemblyRecordRef<'a>` | Product, name, sequence, and coverage borrowed for one sink call. The sink runs serially on the caller's thread and may return an I/O error. |

Custom reads accept ASCII IUPAC bases and optional numeric Phred qualities. Invalid records carry the library index and record position. The assembly-only path normalizes reads through the existing pipeline and stores packed bases for replay. Use the full workflow for read correction, polishing, checkpoints, and additional assembly modes.

## Examples

### Paired FASTQ files to owned contigs and scaffolds

```rust
use spades_core::assembly::{
    AssemblyError, AssemblyOptions, Library, Orientation, ReadDataset, assemble,
};

fn main() -> Result<(), AssemblyError> {
    let reads = ReadDataset::new().with_library(Library::paired_fastq(
        Orientation::Fr,
        "reads_1.fastq.gz",
        "reads_2.fastq.gz",
    ));
    let options = AssemblyOptions::isolate().with_threads(8);
    let result = assemble(&options, reads)?;

    for contig in result.contigs() {
        println!("{}\t{} bases", contig.name(), contig.sequence().len());
    }
    Ok(())
}
```

Use `AssemblyOptions::meta()` for metaSPAdes with one paired-end library. You can set an explicit schedule with `.with_k_mers([21, 33])` and select `GraphAligner::Minibwa` or `GraphAligner::Bwa` with `.with_graph_aligner(...)`. The BWA choice requires `legacy-bwa`.

### Assemble reads from an existing vector

```rust
use spades_core::assembly::{
    Assembly, AssemblyError, AssemblyOptions, Library, Orientation, ReadDataset, assemble,
};

fn assemble_reads(reads: Vec<Vec<u8>>) -> Result<Assembly, AssemblyError> {
    let dataset = ReadDataset::new().with_library(Library::single_end_from_iter(reads));
    assemble(&AssemblyOptions::isolate().with_threads(8), dataset)
}

fn assemble_metagenome(pairs: Vec<(Vec<u8>, Vec<u8>)>) -> Result<Assembly, AssemblyError> {
    let dataset = ReadDataset::new().with_library(Library::paired_end_from_iter(
        Orientation::Fr,
        pairs,
    ));
    assemble(&AssemblyOptions::meta().with_threads(8), dataset)
}
```

A vector is convenient for small inputs. If the read set is large, pass an iterator or stream it in batches so the full source need not stay resident during packing.

### Supply custom read batches and receive records through a sink

```rust
use std::io;

use spades_core::assembly::{
    AssemblyError, AssemblyOptions, AssemblyProducts, AssemblyRecordRef,
    AssemblySummary, Library, Orientation, ReadBatch, ReadDataset, ReadSource, assemble_into,
};

struct ReadPairs<I>(I);

impl<I> ReadSource for ReadPairs<I>
where
    I: Iterator<Item = io::Result<(Vec<u8>, Vec<u8>)>> + Send,
{
    fn fill_batch(&mut self, batch: &mut ReadBatch) -> io::Result<()> {
        for pair in self.0.by_ref().take(batch.target_records()) {
            let (left, right) = pair?;
            batch.push_pair(&left, None, &right, None)?;
        }
        Ok(())
    }
}

fn assemble_from_cursor<I>(
    cursor: I,
    sink: impl FnMut(AssemblyRecordRef<'_>) -> io::Result<()>,
) -> Result<AssemblySummary, AssemblyError>
where
    I: Iterator<Item = io::Result<(Vec<u8>, Vec<u8>)>> + Send,
{
    let reads =
        ReadDataset::new().with_library(Library::paired_end(Orientation::Fr, ReadPairs(cursor)));
    let options = AssemblyOptions::isolate()
        .with_threads(8)
        .with_products(AssemblyProducts::Contigs);
    assemble_into(&options, reads, sink)
}
```

The cursor can be backed by a database or any format that supplies read pairs. A source can fill batches directly from borrowed buffers to avoid the temporary vectors in this example. The sink can write or process each record as it arrives.

## Reuse a reference index

Use `PolishingIndex` to build a reference once and align several samples against it. The default backend is `Minibwa`. Enable `legacy-bwa` for the upstream-compatible `Bwa` backend or `modern-aligners` for `BwaMem2`. Each alignment takes a thread budget and accepts single-end, two-file paired, or interlaced reads.

```rust,ignore
use std::{io, path::Path};
use spades_core::projects::corrector::{
    config_struct::PolishingAligner,
    polishing_index::{PolishingIndex, ReadFiles},
};

fn map_samples() -> io::Result<()> {
    let mut reference = PolishingIndex::build(
        PolishingAligner::Minibwa,
        Path::new("reference.fa"),
        8,
    )?;
    for (first, second, sam) in [
        ("a_1.fq.gz", "a_2.fq.gz", "a.sam"),
        ("b_1.fq.gz", "b_2.fq.gz", "b.sam"),
    ] {
        let reads = ReadFiles::Paired {
            left: Path::new(first),
            right: Path::new(second),
        };
        reference.map(reads, 8, Path::new(sam))?;
    }
    Ok(())
}
```

The handle supports sequential jobs. Post-assembly polishing builds one index for each assembly reference and uses it across that reference's read libraries. The adapter writes SAM to a file, and BWA-MEM2 uses private scratch storage for index construction. Some aligner diagnostics still go to the host's stderr.

## Scratch and output storage

The assembly API creates an automatically cleaned scratch directory. Use
`.with_scratch_parent(path)` to choose an existing directory on a specific
volume. Graph construction uses disk-backed packed reads and k-mer
counting. Between k-mer iterations, simplified contigs pass directly back
into the pipeline in memory. Final contigs and scaffolds go to the requested
output interface. Some internal stages still write files within private scratch.

`assemble_into` lets callers process output without holding a second
assembly-sized collection. Request just the products you need with
`.with_products(...)` to skip rendering the others.
