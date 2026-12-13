# Source mapping

This crate ports the MIT-licensed BooPHF header vendored at
`spades/ext/include/boomphf/BooPHF.h` in SPAdes commit
`76a8a75d7d50ac8b6b462483b95f630a0d417a7f`. The original software
is copyright (c) 2015 Guillaume Rizk. The xorshift recurrence was written by
Sebastiano Vigna and dedicated to the public domain.

| Vendored interface | Rust counterpart |
| --- | --- |
| `popcount_64`, `fastrange64` | `popcount_64`, `fast_range64` |
| `hash_pair_t`, `internal_hash_t`, `InternalHasher` | `HashPair`, `InternalHash`, `internal_hash` |
| `XorshiftHashFunctors::hashpair128`, `next` | Caller-supplied key-to-hash function, prehashed `HashPair`, `next_hash` |
| `iter_range`, `range` | Rust cloneable ranges and iterators |
| `bitVector` | `BitVector` in `src/bit_vector.rs` |
| `level` | `Level` |
| `mphf::ConflictPolicy`, constructors, `init` | `ConflictPolicy`, `BuildOptions`, `Mphf::default`, `new`, `init` |
| `mphf::setup`, `iterate_hash`, `getLevel` | `setup` and `level_domain`, `iterate_hash`, `get_level` |
| `mphf::build`, `processLevel`, `processHash`, `insertIntoLevel` | `Mphf::build`, `build_ranges`, `BuildWorkers`, and the bitmap- and final-level insertion paths |
| `mphf::lookup`, `NOT_FOUND`, `size`, `mem_size`, `prob_collision`, `last_level_size` | `Mphf::lookup`, `lookup_hash`, and the corresponding accessors and constant |
| `mphf::save`, `load` | `Mphf::save`, `load`, `src/archive.rs`, `src/final_hash.rs` |

`BuildOptions::default` reproduces the header defaults. `BuildOptions::spades`
reproduces the SPAdes adapter defaults. `Mphf::build_packed` is the adapter
entry point for borrowed packed records. Parallel construction reuses a
scoped worker team across levels. Bitmap collisions are atomic and final-level
slot assignment follows input order.
Bounded fast-mode capture falls back to rescanning input when it fills. This
also follows the deterministic changes SPAdes Rust applied to its former
C++ bridge.

Archives use the native byte order and native `size_t` width. They retain
the native bitmap padding word and rank samples. Archives can read final-map
entries in any order. When saving, Rust reproduces the final-map iteration
order of the pinned Linux libstdc++ build. Other C++ standard libraries may
write the same entries in a different order.

The Rust interface returns an error for `ConflictPolicy::Error` on duplicate
128-bit hashes, where C++ aborts. Empty indexes use the explicitly initialized
archive and lookup behavior of the former SPAdes bridge. The loader checks
archive sizes before reading. The 42-byte-per-final-entry memory estimate
is retained from the header.
