# spade-rs

A Rust port of [SPAdes](https://github.com/ablab/spades) `4.4.0-dev`, a genome assembler with isolate, metagenomic, RNA, plasmid, viral, and biosynthetic gene cluster workflows. The port tracks upstream revision `76a8a75d7d50ac8b6b462483b95f630a0d417a7f`.

- Local workflows and all three polishing aligners run in process. Callers can reuse a loaded alignment index across samples.
- HMMER and Easel run in Rust. PathRacer and biosynthetic gene cluster workflows have been checked against the pinned implementation.
- The build matrix covers Linux, Apple Silicon macOS, Intel macOS, and 64-bit Windows.

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## About this translation

This LLM-assisted port aims to reproduce the pinned SPAdes outputs. The source layout and function names follow upstream where practical so changes can be audited against the original. The Rust library lets applications call stages directly, capture their logs, and reuse loaded indexes. See the [SPAdes manual](https://ablab.github.io/spades/) for assembly guidance and report port-specific bugs in the [spade-rs issue tracker](https://github.com/henriksson-lab/spade-rs/issues).

The default build uses minibwa for read-to-graph alignment and polishing. The `legacy-bwa` feature restores the pinned BWA C implementation for compatibility runs. [Compatibility and known differences](COMPATIBILITY.md)

## Installation

Build the launcher from a checkout.

```sh
git submodule update --init spades
cargo build --manifest-path rust/Cargo.toml --release --locked --features spades-cli/cli --bin spades
```

The executable is `rust/target/release/spades`. See the [build and packaging instructions](PORTING_PLAN.md#building-the-rust-launcher) for system dependencies and release notices.

| Cargo feature | Enables |
| --- | --- |
| `legacy-bwa` | Pinned BWA for graph mapping and default polishing, plus the `spades bwa` tool. Requires a C toolchain and zlib. |
| `modern-aligners` | Optional BWA-MEM2 backend for post-assembly polishing |
| `mpi` | Native MPI support and the `spades hpc` subcommand |
| `sra` | Reading local `.sra` archives on Unix through an installed NCBI VDB/NGS shared library |

## Usage

```sh
spades -1 reads_1.fastq.gz -2 reads_2.fastq.gz -o assembly
spades --meta -1 reads_1.fastq.gz -2 reads_2.fastq.gz -o metagenome
spades --rna -1 reads_1.fastq.gz -2 reads_2.fastq.gz -o transcriptome
```

Use `--careful` to enable polishing. Select `--polishing-aligner bwa-mem2` with `modern-aligners`, or `--polishing-aligner bwa` with `legacy-bwa`. Alignment and polishing results can differ between backends. [minibwa-rs](https://github.com/henriksson-lab/minibwa-rs) · [bwa-mem2-pure-rs](https://github.com/henriksson-lab/bwa-mem2-pure-rs)

### Choosing an aligner

`--graph-aligner` selects the backend for BWA-based read-to-graph mapping. `--polishing-aligner` selects the backend for `--careful`. The two options are independent. A standard build uses minibwa for both. A build with `legacy-bwa` defaults to pinned BWA for both and can also select minibwa.

```sh
spades --graph-aligner minibwa --careful --polishing-aligner minibwa -1 reads_1.fastq.gz -2 reads_2.fastq.gz -o assembly
spades --graph-aligner bwa --careful --polishing-aligner bwa -1 reads_1.fastq.gz -2 reads_2.fastq.gz -o legacy-assembly
```

Use the pinned BWA choices for comparisons that require reproducing upstream mapping and polishing. For a new analysis, the minibwa combination is the default starting point. Record both choices with the SPAdes revision. [Backend comparisons](PORTING_STATUS.md#real-data-backend-comparison)

Run `spades --help` for assembly options and standalone tools such as `spades hammer`, `spades kmercount`, and `spades minibwa`. Former tool names work as subcommand aliases where the spelling changed. Assembly outputs include contig and scaffold FASTAs and assembly graphs. Consult the [upstream output documentation](https://ablab.github.io/spades/output.html) for the files from each mode.

## Library API

Assemble reads from paired FASTQ files and consume the resulting contigs directly.

```rust
use spades_core::assembly::{
    AssemblyError, AssemblyOptions, Library, Orientation, ReadDataset, assemble,
};

fn main() -> Result<(), AssemblyError> {
    let reads = ReadDataset::new().with_library(Library::paired_fastq(
        Orientation::Fr, "reads_1.fastq.gz", "reads_2.fastq.gz",
    ));
    let result = assemble(&AssemblyOptions::isolate().with_threads(8), reads)?;
    for contig in result.contigs() {
        println!("{}: {} bases", contig.name(), contig.sequence().len());
    }
    Ok(())
}
```

The [library API guide](LIBRARY_API.md) includes metaSPAdes, vectors and custom read batches, and a sink for receiving records as they are written.

### Reuse a polishing reference

A loaded `PolishingIndex` can align several samples against one reference. Each mapping call takes a thread budget.

```rust
use std::{io, path::Path};
use spades_core::projects::corrector::{
    config_struct::PolishingAligner,
    polishing_index::{PolishingIndex, ReadFiles},
};

fn map_samples() -> io::Result<()> {
    let mut index = PolishingIndex::build(PolishingAligner::Minibwa, Path::new("reference.fa"), 8)?;
    for (reads, sam) in [("sample_a.fq.gz", "sample_a.sam"), ("sample_b.fq.gz", "sample_b.sam")] {
        index.map(ReadFiles::Single(Path::new(reads)), 8, Path::new(sam))?;
    }
    Ok(())
}
```

See the [library API guide](LIBRARY_API.md#reuse-a-reference-index) for paired and interlaced mapping. The [porting plan](PORTING_PLAN.md#calling-assembly-from-rust) documents the full typed workflow.

## Architecture

| Path | Role |
| --- | --- |
| [`rust/spades-cli`](rust/spades-cli) | Clap launcher and standalone subcommands |
| [`rust/spades-core`](rust/spades-core) | Assembly, read correction, polishing, workflows, and shared library code |
| [`rust/vendor/hmmer-pure-rs`](rust/vendor/hmmer-pure-rs/SPADES.md) | Pinned HMMER and Easel code for PathRacer and BGC |
| [`rust/`](rust) | Rust ports of [BooPHF](rust/boophf/SOURCES.md), [GQF](rust/gqf/SOURCE.md), [Edlib](rust/edlib), [SSW](rust/ssw/SOURCES.md), and the [NLopt and Boost.Math routines](rust/coverage-math/SOURCES.md) used by SPAdes |
| [`spades/`](spades) | Pinned upstream source, native BWA, and bundled assets |

Hybrid gap consensus uses the Rust SPOA implementation from `spoars`. [Compatibility details](COMPATIBILITY.md)

## Verification

[Tests and upstream comparisons](VERIFICATION.md)

## Performance

A release comparison on 200,000 BMock12 read pairs at eight threads using legacy BWA reproduced all 17 checked files. The reported upstream time is the refreshed run on the same host.

| Build | Wall time | Peak RSS |
| --- | ---: | ---: |
| Pinned SPAdes | 1m52s | 1,332 MiB |
| Rust port | 1m31s | 1,132 MiB |

See the [assembly benchmarks](PORTING_STATUS.md#bmock12-one--and-eight-thread-benchmark) and [polishing benchmarks](PORTING_STATUS.md#in-process-polishing) for 1- and 8-thread results and memory use.

## Remaining work

- [ ] Keep optional host integrations explicit. MPI and Slurm use system launchers.

WebAssembly support is deferred.

## License

[GNU General Public License v2.0](https://spdx.org/licenses/GPL-2.0-only.html). See the [build instructions](PORTING_PLAN.md#building-the-rust-launcher) for third-party notices.

## Citing

Cite the [SPAdes publication](https://doi.org/10.1002/cpbi.102) and record the spade-rs Git revision you used. See the [SPAdes citation guide](https://ablab.github.io/spades/citation.html) for papers on specific assembly modes.
