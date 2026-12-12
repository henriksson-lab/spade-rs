# SPAdes in Rust

This repository ports SPAdes `4.4.0-dev` from upstream revision `76a8a75d7d50ac8b6b462483b95f630a0d417a7f`. The `spades` command uses clap and calls the reusable `spades-core` library. See the [porting plan](PORTING_PLAN.md) for the source mapping and build instructions and the [porting status](PORTING_STATUS.md) for parity results.

The [proposed library API](LIBRARY_API.md) includes Rust examples for file-backed and custom read sources, in-memory results, and caller-provided output sinks.

## Compatibility with upstream

The compatibility target is the pinned upstream assembly behavior, including output ordering. Each upstream function normally has a corresponding Rust function and source file. The clap argument parser is a structural exception. It uses Rust’s CLI library while preserving upstream flags, defaults, and workflow entry points. The [real-data checks](tests/real-data/README.md) describe the fixtures and exact artifacts compared.

Different C++ and Rust library implementations may require different representations. For example, Rust graph ID storage uses `Vec<Option<T>>` to represent empty slots safely. That changes allocation and storage layout while preserving ID assignment and lookups of valid graph IDs. Where container or sort order affects results, the order is part of the behavior to preserve. Bounded path search and equal-length bridge selection reproduce the Linux libstdc++ sort’s tie order because it affects which candidates SPAdes can select. That implementation matched native `std::sort` on 1,204 input sets with tied keys. Other C++ standard libraries may choose a different order for equal keys.

After restoring that tie order and the upstream paired-info cache key, the Linux eight-thread BMock12 run matched all 17 checked artifacts byte for byte against the pinned upstream run.

Library entry points should return errors for invalid input, unsupported operations, and recoverable failures so callers can handle them in their own process.

### Optional stage diagnostics

Pass `--stage-diagnostics` to log the corrected-nucleotide count, the simplification summary, gaps remaining after path polishing, and RNA gene and isoform totals. Each report is emitted when its stage runs. The option is off by default and can also be enabled with `stage_diagnostics true` in a standalone assembly config.

### Known behavior differences

| Area | Difference | Reason or status |
| --- | --- | --- |
| Stage diagnostics | Upstream emits stage summaries according to its logger settings. The Rust CLI makes the restored reports opt-in with `--stage-diagnostics`. | Keeps the default CLI output concise and makes the additional stage details available on demand. |
| Direct graph indexing | Rust materializes packed k-mers for BooPHF. Upstream regenerates keys from a lazy graph iterator. | Packed slices give the Rust-to-C++ adapter stable input ranges without passing Rust graph iterators across the boundary. They also add scratch memory proportional to the keys. The isolated runtime and peak-memory tradeoff remains unverified. [Rust](rust/spades-core/src/common/assembly_graph/index/edge_index_builders.rs) · [Upstream](spades/src/common/assembly_graph/index/edge_index_builders.hpp) |

Document future behavior changes here with the affected inputs or interfaces, the upstream behavior, the reason for the change, and the evidence available. A discretionary implementation change requires equivalent behavior and equal or better measured performance on the affected path. Keep unresolved differences visible until they are restored or explicitly accepted.
