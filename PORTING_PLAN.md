# SPAdes Rust port

## Source and deliverables

The upstream reference is `spades/` at `76a8a75d7d50ac8b6b462483b95f630a0d417a7f` (`4.4.0-dev`). `git -C spades pull --ff-only` updated `main` before any translation. Pin this revision for source comparisons and reference runs. Refresh it deliberately between batches, then review the upstream diff against files already translated.

The first runnable milestone replaces `spades-core` with a Rust executable under the existing Python driver. It calls a Rust library containing the translated implementation. Keep the existing Python workflow while translating the remaining first-party C++ executables. In the final phase, translate Python orchestration into Rust and ship a `clap` CLI that calls the same library. Remove Python from the runtime after that cutover passes end-to-end checks.

- Start with a sibling Cargo workspace under `rust/`. Put the library at `rust/spades-core/src/lib.rs`. Mirror upstream `src/common/` and `src/projects/` as `common/` and `projects/` under the library source root. Add the executable as a thin adapter around the library. Keep the `clap` CLI in its own package in the final phase so library consumers can use the core without CLI dependencies.
- Expose typed entry points for assembly and the core operations callers need. Accept configuration and inputs explicitly, return results and errors, and keep argument parsing, exit codes, and console rendering in the executable. Carry per-run state in the library so callers can invoke it repeatedly in one process.
- Inventory first-party C++ targets from the upstream build. Start with `spades-core` and its transitive dependencies, then cover read correction, mismatch correction, specialized tools, and MPI. Record vendored C/C++ dependencies separately. Choose per dependency whether to retain a binding, use a compatible Rust crate, or translate it. Record any native requirements that remain in the final distribution and retain applicable license notices.

## File and symbol mapping

| Source | Rust placement or spelling |
| --- | --- |
| `src/common/stages/construction.cpp` and `construction.hpp` | `rust/spades-core/src/common/stages/construction.rs` |
| `src/projects/ionhammer/HSeq.hpp` | `rust/spades-core/src/projects/ionhammer/h_seq.rs` |
| `AddConstructionStages` | `add_construction_stages` |
| `assemble_genome` | `assemble_genome` |
| Types, traits, enum variants | `UpperCamelCase` |
| Functions, methods, fields, variables, modules, file stems | `snake_case` |
| Constants and statics | `SCREAMING_SNAKE_CASE` |

- Keep upstream directory boundaries and the original stem wherever it maps cleanly. Translate header-only files to their own modules. Treat a same-directory, same-stem header and implementation as one batch when they declare and define the same module. Record both source paths. Resolve normalized stem collisions with the shortest meaningful qualifier from the source and record the exception.
- Split mixed-case and acronym boundaries consistently, then normalize separators to underscores. Use `r#` for eligible Rust keyword identifiers and a descriptive suffix where raw identifiers are unavailable. Keep external spellings for CLI flags, config keys, file names the pipeline consumes, and serialized fields.
- Give each upstream function in scope its own Rust counterpart by default, with the corresponding snake_case name in the corresponding file. Preserve branches, constants, call structure, arithmetic semantics, traversal order, and observable behavior. Keep C++ overloads separate using descriptive qualifiers when Rust requires distinct names. Map constructors, operators, and destructors to the corresponding Rust methods or traits where practical. A discretionary exception must improve the code and have reproducible evidence of equivalent behavior and equivalent or better performance on the affected path. Record the upstream identity, Rust location, reason, and evidence for each exception. Preserve upstream copyright and license notices.
- The clap argument-parsing layer is exempt from function-by-function correspondence. Workflow and pipeline functions called by that layer still follow the mapping rule.
- Return errors from library entry points for invalid input, unsupported operations, and recoverable failures. Translate upstream process termination on these paths into an error the library caller can handle.
- Carry over upstream performance choices, including parallel loops, SIMD dispatch, and buffering. Once a parity baseline exists, use a measured alternative when it improves performance and preserves the outputs and supported checkpoint formats.
- Track each file or header/implementation pair by upstream path and commit, Rust path, owner, dependencies, and status. Identify functions by qualified name and signature within the upstream file. Use comparator mappings for ambiguous matches and record support functions and language-specific adaptations in the same inventory.

## Bottom-up translation and parallel work

1. Establish the initial Cargo module tree, naming rules, and file inventory. Use the comparator's call order, then check includes, type dependencies, and actual target membership against the source and CMake configuration. Group results into whole-file batches. Keep closely coupled files or verified recursive groups together. Take independent ready files out of order whenever that keeps a worker productive.
2. Start with three parallel ownership lanes where dependencies permit. Assign sequence, k-mer primitives, and foundational containers to one worker. Assign I/O, library descriptors, and configuration to another. Assign graph core and its supporting structures to a third, starting with graph files whose sequence dependencies are ready. The integrator owns Cargo manifests, shared module declarations, cross-lane type decisions, and merges. Reassign work by dependency as these lanes converge.
3. Give each worker exclusive file ownership. Use branches or isolated worktrees when available, or disjoint paths in the shared workspace. Assign each worker several related whole files or header/implementation pairs per batch, with Rust paths and the upstream revision. Workers translate the full files and note ambiguous mappings and blockers. The integrator wires in completed batches in dependency order and runs a workspace check after a coherent dependency group lands, or earlier when compiler feedback would unblock the group. Record dependency blockers until the relevant files land.
4. Work upward through k-mer indexing, graph construction, graph modules, simplification, paired information and repeat resolution, output, and stage orchestration. Keep shared interfaces narrow and agree on them before dependent batches start. Hold a file open until its source bodies and required configurations are accounted for. A placeholder does not complete a file.

## Complexity comparator workflow

Use the local `code-complexity-comparator` checkout at `/home/mahogny/github/claude/code-complexity-comparator`. Its `target/release/ccc-rs` binary was checked against the pinned SPAdes tree. The broad `src/` scan recognized 9,882 C++ function definitions and reported 13,670 ambiguous and 10,768 unresolved call sites. Run the first production inventory against the actual target closure. The broad scan includes tests and ancillary projects, and this comparator build skips `.h` in recursive C++ scans. Explicit file analysis with `-l cpp` works for `.h` files containing C++.

Example commands from the workspace root, once the Rust source exists.

```bash
ccc=/home/mahogny/github/claude/code-complexity-comparator/target/release/ccc-rs
reports=$(mktemp -d /tmp/spades-port.XXXXXX)
"$ccc" analyze spades/src -l cpp --recurse -o "$reports/cpp.json"
"$ccc" order "$reports/cpp.json" -o "$reports/order.csv"
"$ccc" analyze rust/spades-core/src -l rust --recurse -o "$reports/rust.json"
"$ccc" order-annotate "$reports/order.csv" --source "$reports/cpp.json" \
  --rust "$reports/rust.json" --mapping ccc_mapping.toml -o "$reports/annotated.csv"
"$ccc" missing "$reports/rust.json" "$reports/cpp.json" --mapping ccc_mapping.toml
"$ccc" compare "$reports/rust.json" "$reports/cpp.json" --mapping ccc_mapping.toml --top 25
```

Use `order` to surface likely callees and recursive groups. Confirm surprising edges from the source, particularly around overloads, templates, and repeated method names. Use `missing` and `compare` to spot omissions and surprising changes. Run `constants-diff` or `call-graph-diff` on suspicious batches as needed. Add `--mapping` with the maintained TOML mapping when automatic matches are ambiguous. Pin by paths and enclosing types first and use line selectors for otherwise indistinguishable overloads. Review the source and Rust implementation before accepting a flagged deviation. Keep generated reports outside the source tree and use the file inventory to record completion.

## Integration and validation

1. **During translation.** Batch formatting and source review by assignment. Run `cargo check` at integration checkpoints, with one shared build cache and one integrator coordinating builds. Reserve release builds for runnable milestones and real-data comparisons. Keep new unit tests for specific failures uncovered on real data. Save the pinned upstream binary and exact invocation as the comparison baseline before switching executables.
2. **First replacement.** Run the Rust `spades-core` through the Python driver, starting with local paired-end short reads and `--only-assembler`. Preserve the config-file argument list, dataset and inter-iteration files, output layout, and exit behavior. Use the bundled `--test` as an integration smoke check with the existing correction binaries, then compare upstream and Rust on real paired-end isolate data. Include a multi-k run to exercise the artifact handoff. Check restart behavior for the replacement's supported scope. Track cross-version checkpoint compatibility explicitly if either executable must consume the other's saves.
3. **Native coverage and real-data validation.** Use the same bottom-up process for the remaining C++ targets, then validate each supported mode on representative real data. Hold inputs, settings, thread counts, and workflow phases constant. Compare output names and formats, sequence content, graph and path topology, coverage, wall time, CPU time, and peak RSS. Normalize representation differences such as equivalent graph IDs when comparing. Treat large increases or decreases in time or RSS as reasons to inspect stage coverage and outputs. Use a matched replay to investigate outliers when host load or timing boundaries could affect the result. Add small regression tests when a discovered failure benefits from a focused reproducer.
4. **Final CLI and Python retirement.** Translate Python workflow files and supplementary scripts after native replacement. Implement argument parsing with `clap` and put orchestration behind a library entry point. Preserve supported flags, defaults, input validation, mode entry points, restart behavior, output layout, and exit codes. Repeat real-data comparisons through the public CLI and verify packaging and execution in an environment without Python. Confirm a Rust caller can invoke core functions directly through the library.

## Building the Rust launcher

After cloning the port, initialize the upstream source submodule with `git submodule update --init spades`. The checked-in submodule revision provides the vendored code and bundled assets used by Cargo.

GitHub Actions builds the release library and binaries on Linux, Apple Silicon macOS, Intel macOS, and 64-bit Windows. The Windows job uses the Rust GNU toolchain and MinGW. BWA loads indexes from disk on Windows. The matrix uses the default Cargo features.

Build the public launcher and its polishing companion from the workspace. The build uses the pinned `spades/` checkout for vendored native code and bundled assets. The release build was verified with Rust 1.98.1, and its locked dependencies require Rust 1.88 or later on Linux. Install a C and C++17 toolchain, CMake 3.18 or later with a build tool such as Make or Ninja, and zlib development headers. Cargo builds the vendored Edlib, BooPHF, GQF, NLopt, BWA, SSW, SPOA, HMMER, and Easel code and uses vendored Boost Math headers.

```bash
cargo build --manifest-path rust/Cargo.toml --release --locked --bin spades --bin spades-bwa
install -d "$spades_prefix/bin" "$spades_prefix/share/spades"
install -m 755 rust/target/release/spades rust/target/release/spades-bwa "$spades_prefix/bin/"
install -m 644 spades/LICENSE spades/GPLv2.txt spades/VERSION "$spades_prefix/share/spades/"
```

With the default Linux build, the launcher links the host C++ runtime and `spades-bwa` links the host zlib runtime. Linux GNU builds that find GCC's OpenMP runtime also link `libgomp.so.1` for parallel BooPHF construction. Include these libraries in stripped-down runtime images.

Run the notice stager from the build checkout when preparing a binary package. It uses `jq`, the exact build's Rust toolchain, and the locked Cargo sources already cached by the build. It collects the upstream, vendored, Cargo, and static Rust library notices under `share/spades/licenses`. For a cross-build, pass the Cargo target as the second argument. The stager reports any missing source texts. [Supplemental notice provenance](rust/release-notices/SOURCES.md)

```bash
rust/stage-notices.sh "$spades_prefix"
```

To install the standalone tools and the positional assembly and correction commands shipped by the upstream build, build them in one Cargo invocation.

```bash
tools=(spades-core spades-hammer spades-ionhammer spades-corrector-core
       spades-convert-bin-to-fasta spades-gbuilder spades-gmapper spades-gsimplifier
       spades-kmercount spades-read-filter spades-kmer-estimating spades-gfa-split
       binspreader cds-subgraphs cds-mapping-stats mag-improve pathracer
       pathracer-seq-fs spaligner splitter)
build_args=()
for tool in "${tools[@]}"; do build_args+=(--bin "$tool"); done
cargo build --manifest-path rust/Cargo.toml --release --locked -p spades-core "${build_args[@]}"
for tool in "${tools[@]}"; do
    install -m 755 "rust/target/release/$tool" "$spades_prefix/bin/"
done
install -d "$spades_prefix/share/spaligner"
install -m 644 spades/src/projects/spaligner/spaligner_config.yaml "$spades_prefix/share/spaligner/"
```

Pass `$spades_prefix/share/spaligner/spaligner_config.yaml` as the positional configuration argument to the installed `spaligner`.

To make the upstream templates available at their customary standalone paths, install them under `share/spades/configs`. For runnable configurations with dataset paths and options filled in, use `spades --only-generate-config`.

```bash
projects=spades/src/projects
configs="$spades_prefix/share/spades/configs"
install -d "$configs"/{debruijn,hammer,ionhammer,corrector}
install -m 644 "$projects"/spades/configs/*.info "$configs/debruijn/"
install -m 644 "$projects"/hammer/configs/*.info "$configs/hammer/"
install -m 644 "$projects"/ionhammer/configs/*.cfg "$configs/ionhammer/"
install -m 644 "$projects"/corrector/configs/*.info "$configs/corrector/"
```

For MPI, build and install `spades-hpc` beside `spades`. Building that companion requires an MPI C compiler wrapper, and launching it uses the host MPI runtime.

```bash
cargo build --manifest-path rust/Cargo.toml --release --locked -p spades-core --features mpi --bin spades-hpc
install -m 755 rust/target/release/spades-hpc "$spades_prefix/bin/"
```

The Slurm executor calls `sbatch` and uses `srun` for MPI stages. Configure Slurm's default MPI plugin to match the runtime used to build `spades-hpc`, and make the inputs, output directory, and installed binaries available to all scheduled nodes.

Use `--grid-engine save_yaml` to export serial commands without running them, or `--grid-engine save_mpi_sh` to export commands for `spades-hpc`. Both write `run_spades.sh`, `run_spades.yaml`, and `run_spades_on_cluster.sh`. With `save_yaml --only-generate-config`, the primary script and YAML name `spades-hpc` and the cluster script retains the serial commands, matching upstream. Place the launcher and any native companions at the paths used in the exported commands before executing them.

Mode flags such as `--meta` and `--rna` select the workflow directly. Install mode launcher names as relative symlinks to `spades` if you use them in existing scripts.

```bash
for launcher in metaspades plasmidspades rnaspades metaviralspades metaplasmidspades rnaviralspades coronaspades biosyntheticspades; do
    ln -s spades "$spades_prefix/bin/$launcher"
done
```

The upstream launcher names ending in `.py` can also point directly to the Rust executable for scripts that invoke them as commands. The Rust launcher uses the filename stem to select the mode.

```bash
for launcher in spades metaspades plasmidspades rnaspades metaviralspades metaplasmidspades rnaviralspades coronaspades; do
    ln -s spades "$spades_prefix/bin/$launcher.py"
done
```

The staged binaries can run outside the checkout. The launcher extracts bundled test reads and needed mode assets into the output directory. Set `SPADES_RESOURCE_DIR` to use an installed HMM and sewage asset tree, `--custom-hmms` to supply model files directly, or `--configs-dir` to use alternate configuration templates. On Unix, optional `.sra` input uses a host NCBI VDB/NGS shared library that provides the NGS version-1 ABI. The reader opens local archives directly. FASTA, FASTQ, and BAM inputs require no NCBI runtime.

For a custom native build, set `SPADES_MIN_K` and `SPADES_MAX_K` in the Cargo build environment. The defaults are 1 inclusive and 128 exclusive. The bounds also set packed sequence capacity, so build libraries and native companions together. The public workflow keeps the original launcher's odd k range of 1 through 127. Use the positional `spades-core` or `spades-hpc` command with an INFO configuration for larger k values.

## Calling assembly from Rust

Add `rust/spades-core` as a Cargo path dependency. Keep the pinned `spades/` tree at the workspace location above. To run one assembly iteration, pass its base INFO file first, followed by any mode overlays. The public CLI can generate these files with `--only-generate-config`.

```rust
use std::{io, path::PathBuf};

use spades_core::projects::spades::{main::IterationConfig, pipeline::assemble_genome};

fn assemble(config_paths: &[PathBuf]) -> io::Result<()> {
    let (mut context, base, overlays) = IterationConfig::load(config_paths)?.create_context()?;
    assemble_genome(&mut context, &base, &overlays)
}
```

For the full workflow, call `projects::spades::pipeline::spades::run` with typed `WorkflowOptions`, a `Runtime`, and a `Write` log sink. Set `Runtime::executable` to `None` to dispatch local stages in process. Set `Runtime::bwa` to the installed `spades-bwa` path if mismatch correction is enabled. Exported and scheduled workflows need the launcher path to dispatch isolated stages. Relative option paths use the caller's working directory, and relative read paths inside a dataset YAML use that file's directory. The workflow sends its orchestration log to the supplied sink. Individual assembly and correction stages can also write diagnostics to standard output or standard error. The local workflow applies the configured process memory limit while running an assembly iteration and restores it afterwards.
