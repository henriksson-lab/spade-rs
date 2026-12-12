# SPAdes in Rust

This repository ports SPAdes `4.4.0-dev` from upstream revision `76a8a75d7d50ac8b6b462483b95f630a0d417a7f`. The `spades` command uses clap and calls the reusable `spades-core` library. See the [porting plan](PORTING_PLAN.md) for the source mapping and build instructions and the [porting status](PORTING_STATUS.md) for parity results.

The [proposed library API](LIBRARY_API.md) includes Rust examples for file-backed and custom read sources, in-memory results, and caller-provided output sinks.

## Command line

The workspace builds one executable, `spades`. Assembly uses the existing options, such as `spades --meta`. Standalone tools are subcommands, such as `spades hammer`, `spades kmercount`, and `spades bwa`. Run `spades --help` for the list. Former standalone names also work as subcommand aliases where the spelling changed. Build with Cargo's `mpi` feature to enable `spades hpc` in the same executable.

## TODO for self-contained execution and WebAssembly

The goal is a self-contained SPAdes executable and a WebAssembly build of the assembly library. Packaging all tools in `spades` is the first step. Local runs still launch subprocesses of the same executable, and several algorithms still use native code.

- [ ] **Run local stages in process.** Route local `--internal-stage` subprocesses through the existing library dispatcher. This covers read correction with BayesHammer or IonHammer, assembly, compression, file preparation, and output processing. Keep memory limits and errors scoped to the run.
- [ ] **Replace the BWA command boundary and native BWA dependency.** Mismatch polishing launches `spades bwa index` and `spades bwa mem`. Other mapping paths also use BWA through FFI. Provide in-process Rust operations for both uses, preserve alignment and polishing behavior, and keep `spades bwa` as a CLI front end. This also removes the target zlib dependency used by vendored BWA.
- [ ] **Port the remaining C and C++ helpers.** The current build links Edlib, BooPHF, GQF, NLopt, Boost Math, SPOA, SSW, and HMMER/Easel. Replace each dependency with a Rust implementation and check output and performance parity. Replace BooPHF’s GCC/OpenMP execution with Rust threading. [Native build inventory](rust/spades-core/build.rs)
- [ ] **Give optional host integrations explicit boundaries.** Distributed runs use the native MPI runtime and `mpiexec` or Slurm’s `sbatch` and `srun`. Grid profiling can launch Valgrind. SRA input can load the system NCBI NGS library. Keep these capabilities optional and return an error when the selected target lacks the needed integration. Provide a portable SRA reader before offering SRA input in WebAssembly.
- [ ] **Make scratch and execution portable.** Replace direct assumptions about temporary files, memory mapping, native threads, and process memory limits with explicit backends. Provide a single-threaded WebAssembly path and in-memory input, scratch, and output for browsers. A WASI CLI can also use directories supplied by the host. Read bundled configurations and profiles directly from memory where their consumers support it.

Verify a local WebAssembly assembly run against pinned upstream outputs. Keep the 1- and 8-thread native performance checks as platform-specific implementations are replaced.

See [compatibility with upstream](COMPATIBILITY.md) for parity results, optional stage diagnostics, and known behavior differences.
