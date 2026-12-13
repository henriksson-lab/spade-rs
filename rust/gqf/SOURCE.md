# GQF source mapping

This crate ports the GQF source vendored by [SPAdes at 76a8a75d7](https://github.com/ablab/spades/tree/76a8a75d7), with the original BSD-3-Clause notice in [LICENSE](LICENSE). The working tree stores the upstream source under `spades/ext/src/gqf/gqf.c` and `spades/ext/include/gqf/gqf.h`.

| Upstream source | Rust counterpart |
| --- | --- |
| `qfblock`, `qfmetadata`, `QF`, `qf_init`, `qf_copy`, `qf_reset` | `lib.rs`: `Blocks`, `Metadata`, `QuotientFilter`, `new`, `copy`, `reset`. Each 17-byte block header is followed by 64 packed remainders. |
| `popcnt`, `popcntv`, `bitrank`, `bitselect`, `bitselectv`, `kSelectInByte` | `slots.rs`: `count_ones`, masks, `bitrank`, `bitselect`, the generated `SELECT_IN_BYTE` table. |
| `get_block`, `is_runend`, `is_occupied`, `get_slot`, `set_slot`, `block_offset_add`, `block_offset`, `run_end` | `slots.rs`: indexed block offsets, explicit little-endian reads, bit and slot accessors, saturating offsets, rank/select traversal. |
| `offset_lower_bound`, `is_empty`, `find_first_empty_slot`, `shift_into_b`, `shift_remainders`, `shift_slots`, `shift_runends` | `slots.rs`: equivalent functions. Shift helpers use exclusive upper bounds for slot spans. `shift_into_b2` exposes the corrected operation declared by the header. |
| `encode_counter`, `decode_counter`, `next_slot` | `counter.rs`: packed variable-length counters. The unused `next_slot` helper is superseded by traversing the decoded end of a counter. |
| `insert1_nolock`, `insert_nolock`, `qf_insert`, `qf_insert_capped`, `insert_replace_slots_and_shift_remainders_and_runends_and_offsets`, `find_next_n_empty_slots`, `count_key_value_nolock`, `qf_count_key_value` | `operations.rs`: `insert_one`, `insert_many`, `insert`, `insert_capped`, `insert_replace_slots` with preflight search for blank slots, `count_key_value`. |
| `qf_iterator`, `qfi_get`, `qfi_next`, `qfi_end`, `qf_merge`, `qf_multi_merge`, `qf_inner_product`, `qf_magnitude` | `cursor.rs`: `iterator_at`, `Qfi::{get,advance,end}`, `merge`, `multi_merge`, `inner_product`, `magnitude`. `iter` is the passive Rust iterator. |
| `qf_serialize`, `qf_deserialize`, `qf_read`, `qf_close`, `qf_destroy`, `qf_dump`, `qf_dump_block` | `archive.rs`: `serialize`, `deserialize`, `read_mapped`, `close`, RAII destruction, and `dump`. Streaming forms are `write_to` and `read_from`. |
| `qf_remove`, `qf_delete_key_value`, `qf_delete_key`, `qf_replace`, `qf_query`, `qf_count_key` | These header declarations have no active implementation in the pinned C file. `removal.rs` fills in removal and deletion, and `operations.rs` supplies query and count. Replacement is a no-op because the active native insertion and query code ignore the value. |
| `spades-core/native/gqf.c` | `QuotientFilter::new`, the metadata accessor, RAII cleanup, and `merge_from`. |
| `spades-core/native/gqf_slots.inc`, `gqf_shift.inc` and the GQF substitutions in the build script | Packed byte-span access, runtime-width word shifts, corrected run-end masks and exclusive bounds in `slots.rs`, with bounded iterator advances in `cursor.rs`. |

## Interface and compatibility

- The format uses the 112-byte native little-endian metadata header followed by the packed blocks. It does not include spin locks or any optional native timing or cluster logging. File mapping uses the correct byte offset for the first block and requires exclusive file ownership for its lifetime.
- Rust borrows the filter exclusively for mutations. Rust callers that need concurrent access use an external lock. The disabled diagnostic paths and raw pthread lock-range interface are not part of this crate.
- `Qfi::get` preserves the native accounting side effect, even when called twice at the same position. `merge_from` preserves the native adapter's partial-write semantics on capacity failure. The ordered two- and multi-way merges consume live cursors only, and the passive iterator does not change counters.
- Out-of-range prehashed keys are rejected and invalid geometries return errors. Zero insertion counts are treated as no change, and counter overflow is rejected. This avoids undefined indexing and counter encodings in the C routines.
