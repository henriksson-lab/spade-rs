# Compatibility with upstream

The compatibility target is the pinned upstream assembly behavior, including output ordering. Each upstream function normally has a corresponding Rust function and source file. The clap argument parser is a structural exception. It uses Rust’s CLI library while preserving upstream flags, defaults, and workflow entry points. The [real-data checks](tests/real-data/README.md) describe the fixtures and exact artifacts compared.

Different C++ and Rust library implementations may require different representations. For example, Rust graph ID storage uses `Vec<Option<T>>` to represent empty slots safely. That changes allocation and storage layout while preserving ID assignment and lookups of valid graph IDs. Where container or sort order affects results, the order is part of the behavior to preserve. Bounded path search and equal-length bridge selection reproduce the Linux libstdc++ sort’s tie order because it affects which candidates SPAdes can select. That implementation matched native `std::sort` on 1,204 input sets with tied keys. Other C++ standard libraries may choose a different order for equal keys.

After restoring that tie order and the upstream paired-info cache key, the Linux eight-thread BMock12 run matched all 17 checked artifacts byte for byte against the pinned upstream run.

Library entry points should return errors for invalid input, unsupported operations, and recoverable failures so callers can handle them in their own process.

## Optional stage diagnostics

Pass `--stage-diagnostics` to log the corrected-nucleotide count, the simplification summary, gaps remaining after path polishing, and RNA gene and isoform totals. Each report is emitted when its stage runs. The option is off by default and can also be enabled with `stage_diagnostics true` in a standalone assembly config.

## Known behavior differences

| Area | Difference | Reason or status |
| --- | --- | --- |
| Stage diagnostics | Upstream emits stage summaries according to its logger settings. The Rust CLI makes the restored reports opt-in with `--stage-diagnostics`. | Keeps the default CLI output concise and makes the additional stage details available on demand. |
| Interactive graph output | The `online-vis` command `show_position` writes a DOT file and prints its path. | The file can be opened in a viewer of the caller's choice, including when SPAdes runs on a headless machine. |
| Distributed debugging | The launcher omits the former `--grid-valgrind` option. On restart or continue it ignores the flag in older `params.txt` files. | Removes the built-in wrapper around distributed commands. |
| SRA input | The Unix SRA reader is enabled with the `sra` Cargo feature and uses the installed NCBI VDB/NGS shared library. | Keeps the host NCBI integration out of default builds. |
| Alignment backends | The default build uses minibwa for BWA-based graph mapping and polishing. It can select different graph alignments and produce different corrections. minibwa and the optional BWA-MEM2 polisher use primary SAM alignments and verify mate names. | Build with `legacy-bwa` to enable pinned MEM1. Choose graph mapping and polishing independently with `--graph-aligner` and `--polishing-aligner`. New CLI workflows save both effective choices, and older checkpoints can still use the defaults of the build that resumes them. [Backend comparison](PORTING_STATUS.md#real-data-backend-comparison) |
| Local execution | Local stages use the caller's process and report panics as workflow errors. The configured memory budget bounds stage estimates, and the host's address-space and descriptor limits are retained. | Embedding a run must preserve its caller's process-wide resource limits. Exported stage invocations retain process-level limits. |
| External BWA override | Standalone corrector configs and library callers can select a bundled polishing backend. External BWA executable overrides return an error. | Typed alignment calls eliminate the dependency on a separately launched BWA process. Old bundled-backend checkpoint configs remain readable, and regenerated configs omit the launcher keys. |
| Polishing intermediates | Polishing leaves no index sidecars next to the assembly. SAM generated through the library omits the executable command line from its program header. | The workflow builds a reusable index in memory or private scratch and calls the mapper directly. The standalone aligner subcommands still produce their normal files and headers. |
| HMM model metadata | HMM text requires UTF-8. Non-UTF-8 sequence names and descriptions are lossily converted when passed through the matcher API. | The Rust HMMER implementation stores this metadata in Rust strings. Sequence scoring and supported model formats were compared against the pinned native build. |
| Hybrid gap consensus | `spoars` follows SPOA 4.1.5. Upstream SPAdes vendors SPOA 4.0.9. | The Rust backend uses the newer alignment and consensus engine with the original SPAdes scoring, input order, and end trimming. [Verification results](PORTING_STATUS.md) |
| Coverage fitting and IonHammer | Rust evaluates the Boost.Math routines with `f64`. Native Boost can use `long double` intermediates. | Comparisons use the same numerical branches and check the resulting assembly and corrected reads. [Source mapping](rust/coverage-math/SOURCES.md) |
| Direct graph indexing | Rust materializes packed k-mers for BooPHF. Upstream regenerates keys from a lazy graph iterator. | Packed slices let the Rust BooPHF implementation borrow complete records across parallel build passes. They also add scratch memory proportional to the keys. The isolated runtime and peak-memory tradeoff remains unverified. [Rust](rust/spades-core/src/common/assembly_graph/index/edge_index_builders.rs) · [Upstream](spades/src/common/assembly_graph/index/edge_index_builders.hpp) |

Document future behavior changes here with the affected inputs or interfaces, the upstream behavior, the reason for the change, and the evidence available. A discretionary implementation change requires equivalent behavior and equal or better measured performance on the affected path. Keep unresolved differences visible until they are restored or explicitly accepted.
