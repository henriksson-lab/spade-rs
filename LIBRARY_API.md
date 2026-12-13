# Proposed Rust assembly API

Expose a small `spades_core::assembly` module for applications that supply their own reads and consume assembly results directly. The examples below describe the proposed interface. The current library exposes internal stages and an assembly entry point that takes a preconfigured `AssemblyContext`.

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
| `ReadDataset<'a>` | An ordered collection of input libraries. A library declares its kind and, for paired reads, its orientation. Library constructors accept existing FASTQ paths or a custom `ReadSource + 'a`. The source can borrow caller-owned data for the duration of a run. |
| `ReadBatch` | A reusable buffer, empty on entry to `fill_batch`. An empty successful fill ends the stream. `push_single` and `push_pair` accept ASCII bases and optional numeric Phred qualities as borrowed slices. `push_pair` takes both mates together. A recommended batch size is exposed through `target_records()`. The library reports invalid bases, quality lengths, or record kinds with the library and record index. Standard ambiguous bases follow the same rules as file input. |
| `AssemblyOptions` | Typed options for mode, k-mer schedule, thread limit, memory budget, scratch policy, and requested products. Begin with the existing short-read isolate and metagenomic assembly paths, including multi-k runs. Support both automatic and explicit k schedules. Read correction that uses qualities becomes a separate option once it has the same typed input contract. |
| `Assembly` | An owned result with `contigs()` and `scaffolds()` accessors and a summary. Records carry the SPAdes name, sequence bytes, and available coverage. Outputs keep the order and names of the equivalent CLI products. An optional `write_fasta` method takes an `io::Write` for applications that choose FASTA. |
| `AssemblyRecordRef<'a>` | A record borrowed for one sink call, with product kind, name, sequence bytes, and available coverage. The sink runs serially in output order after assembly reaches the output phase. An error aborts delivery and returns `AssemblyError::Output`. Records already delivered remain owned by the recipient. |

The entry points return typed errors for invalid options, input failures, unsupported combinations, resource limits, and output failures. Carry the underlying I/O error and the relevant library, record, or stage where available. Route optional stage diagnostics through a caller-provided observer. Each run owns its settings and respects its thread limit.

## Examples

### Start with a `Vec` of reads

The convenience adapters accept sequences implementing `AsRef<[u8]>`, such as `Vec<u8>` and `&[u8]`. They turn an iterator of sequences or intact pairs into batches and assume qualities are absent. They can borrow an existing collection or consume it. A flat vector is a single-end library. Use a vector of pairs when mate identity is available.

```rust,ignore
use spades_core::assembly::{
    Assembly, AssemblyError, AssemblyOptions, Library, Orientation, ReadDataset, assemble,
};

fn assemble_reads(reads: Vec<Vec<u8>>) -> Result<Assembly, AssemblyError> {
    let dataset = ReadDataset::new().with_library(Library::single_end_from_iter(reads));
    assemble(&AssemblyOptions::isolate().with_threads(8), dataset)
}

fn assemble_metagenome(
    pairs: Vec<(Vec<u8>, Vec<u8>)>,
) -> Result<Assembly, AssemblyError> {
    let dataset = ReadDataset::new().with_library(Library::paired_end_from_iter(
        Orientation::Fr,
        pairs,
    ));
    assemble(&AssemblyOptions::meta().with_threads(8), dataset)
}
```

An existing vector is convenient for small inputs. Holding the whole read set as individually allocated vectors can increase peak RSS while SPAdes builds its packed replay store. For larger inputs, use the FASTQ adapter or fill batches from a streaming source. Both use the same assembly stages as the vector adapter.

### Paired FASTQ files in, contigs in memory

```rust,ignore
use spades_core::assembly::{
    Assembly, AssemblyError, AssemblyOptions, Library, Orientation, ReadDataset, assemble,
};

fn assemble_files() -> Result<Assembly, AssemblyError> {
    let reads = ReadDataset::new().with_library(Library::paired_fastq(
        Orientation::Fr,
        "reads_1.fastq.gz",
        "reads_2.fastq.gz",
    ));
    let options = AssemblyOptions::isolate().with_threads(8);
    let assembly = assemble(&options, reads)?;

    for contig in assembly.contigs() {
        println!("{}\t{} bases", contig.name(), contig.sequence().len());
    }
    Ok(assembly)
}
```

### Read pairs from a database cursor, results sent to an application sink

In this example, the caller's cursor yields a pair of owned base buffers. A columnar reader can fill the same batch directly from borrowed column data.

```rust,ignore
use std::io;
use spades_core::assembly::{
    AssemblyError, AssemblyOptions, AssemblyRecordRef, AssemblySummary, Library,
    Orientation, ReadBatch, ReadDataset, ReadSource, assemble_into,
};

struct CursorPairs<I>(I);

impl<I> ReadSource for CursorPairs<I>
where
    I: Iterator<Item = io::Result<(Vec<u8>, Vec<u8>)>> + Send,
{
    fn fill_batch(&mut self, batch: &mut ReadBatch) -> io::Result<()> {
        for row in self.0.by_ref().take(batch.target_records()) {
            let (left, right) = row?;
            batch.push_pair(&left, None, &right, None)?;
        }
        Ok(())
    }
}

fn assemble_cursor(
    rows: impl Iterator<Item = io::Result<(Vec<u8>, Vec<u8>)>> + Send,
    save_record: impl FnMut(AssemblyRecordRef<'_>) -> io::Result<()>,
) -> Result<AssemblySummary, AssemblyError> {
    let reads = ReadDataset::new().with_library(Library::paired_end(
        Orientation::Fr,
        CursorPairs(rows),
    ));
    let options = AssemblyOptions::isolate().with_threads(8);
    assemble_into(&options, reads, save_record)
}
```

## SPAdes modes

Use the same typed mode selection, configuration overlays, k-mer scheduling, input validation, and stage planning in the library and the CLI. `AssemblyOptions::meta()` selects the metaSPAdes preset associated with `--meta`. It works with the same input adapters and output sink as `AssemblyOptions::isolate()`. The first compatibility target for each is the matching CLI assembly-only run at 1 and 8 threads. Add read correction separately and compare it as part of end-to-end runs once exposed.

| Mode | Proposed library coverage |
| --- | --- |
| Isolate and metaSPAdes | First presets. Start with short-read inputs, including paired-end reads for metaSPAdes. Return contigs and scaffolds in CLI order. Expose additional supported library kinds as their input adapters and parity checks land. |
| Standard SPAdes, single-cell, large-genome | Reuse the same input and output types. Enable each preset after checking its schedule, settings, and output against the corresponding CLI workflow. |
| rnaSPAdes | Add typed transcript products, including the filtered sets, with existing transcript names and ordering. The caller can select the products it needs. |
| plasmidSPAdes, metaplasmidSPAdes, metaviralSPAdes, rnaviralSPAdes | Reuse the assembly entry points and add the mode-specific product kinds where needed. Keep the upstream selection rules, including circular and linear outputs where applicable. |
| biosyntheticSPAdes, coronaSPAdes, sewage and combined modes | Expose the mode-specific inputs and products explicitly, such as profile sets, lineage matrices, domain results, and lineage reports. These may require additional output types beyond sequence records. |

Validate the mode, library composition, and requested products before consuming a one-shot source. Return an explicit unsupported error for modes, library kinds, or products that have yet to be exposed through the library. Existing CLI support and parity results are the reference for each addition. [Mode parity results](PORTING_STATUS.md)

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

`assemble` and `assemble_into` require no output directory. Final records are returned or delivered directly. A multi-k run keeps the simplified contigs in memory for handoff to the next iteration. A caller that wants files can use the existing file-output adapter or serialize records from the sink. A later API can expose the final graph as an opt-in typed view over its existing storage, with GFA export to any `io::Write`.

The initial scratch policy uses an automatically cleaned temporary directory, with a way to choose its parent volume. Graph construction still uses packed replayable reads and disk-backed k-mer counting. A one-shot cursor is consumed once and staged into that replayable representation, because multiple stages and k values need to revisit the same reads. Scratch files can contain read or graph data. A strict `Scratch::MemoryOnly` policy can be added when all required backends support it. Until then, applications that prohibit all disk writes need a separate in-memory implementation of those scratch paths.

## Keeping native performance

1. Keep file input on the existing parser, normalization, packing, and chunked reader path. For custom sources, validate and pack reusable batches into the existing read representation. Bound the number and size of batches in flight. Reopen chunks independently for parallel mapping. Avoid FASTQ re-encoding, extra full-read copies, per-read dynamic dispatch, and a synchronized iterator in assembly workers.
2. Plan each k iteration through the existing stage construction. Keep worker counts, scheduling, and graph ordering. Reuse typed k-mer schedules and mode settings alongside the CLI. Replace file-mediated iteration handoff at the producer and consumer, using the existing contig selection and order.
3. Use the existing sequence construction, sorting, and naming in `ContigWriter`. Give the sink borrowed output and let the owned result take the existing sequence buffers. Skip rendering unrequested products before sequence materialization. The sink avoids keeping a second assembly-sized collection. The current global sorting and naming still require an output working set.
4. Compare the library FASTQ path with the Rust CLI and pinned C++ on identical assembly work, including ingest and rendering, at **1 and 8 threads**. The target is to match or beat upstream wall time at both thread counts and preserve the Rust CLI's throughput for equivalent work. Compare the custom batched source with the file-backed path using the same read records. Check exact requested artifacts, wall and CPU time, and peak RSS. An unexpectedly large decrease also warrants checking for skipped work. Treat caller-side input fetching and sink writes as separate measurements. Compare the owned and sink variants with equivalent output ownership expectations.

The first implementation slice is `assemble_into` for local short-read assembly with the existing scratch backend, paired FASTQ and custom batches, and final contigs and scaffolds. Implement `assemble` over the same internal output path so it can move sequence buffers directly into the result. Convert these examples into compiled Cargo examples once the API exists.
