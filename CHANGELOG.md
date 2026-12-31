# Changelog

## 0.1.0 (unreleased)

First version: a Rust port of SPAdes 4.4.0-dev, upstream revision
`76a8a75d7d50ac8b6b462483b95f630a0d417a7f`. `COMPATIBILITY.md` lists the
differences from upstream.

### 2026-12-31

- Polishing with bwa-mem2 (feature `modern-aligners`) uses bwa-mem2-pure-rs 0.3.
  Mapping the reads is 25 to 30% faster in our tests, with the same alignments
  as before, and the index is built in memory.
- minibwa-rs is updated. Failures while building its index are reported as
  errors.
- `spades minibwa` prints file names that are not UTF-8 unchanged.

### 2026-12-25

- The `spades` program needs the feature `cli`:
  `cargo build --release --features spades-cli/cli --bin spades`. Library users
  no longer build the argument parser.

### 2026-12-14

- Library API for whole assemblies, from FASTQ files or reads in memory. See
  `LIBRARY_API.md`.
- `--graph-aligner` selects the aligner for mapping reads to the graph,
  independently of `--polishing-aligner`.

### 2026-12-13

- minibwa is the default aligner for graph mapping and polishing. This can
  change assemblies. The original BWA is behind the feature `legacy-bwa`, and
  needs a C compiler.
- Local workflows run within one process.

### 2026-12-12

- All tools are subcommands of one program, `spades`.
- `--stage-diagnostics` logs a summary of the stages.
- Simplification keeps to the given number of threads.
- Path order and the paired-info cache follow upstream again.
