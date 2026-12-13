# Source mapping

The reference is SPAdes revision `76a8a75d7`.

| Vendored source | Rust |
| --- | --- |
| `spades/ext/src/nlopt/neldermead/nldrmd.c` | `src/nlopt/nldrmd.rs` |
| `spades/ext/src/nlopt/api/options.c` | `src/nlopt/options.rs` |
| `spades/ext/src/nlopt/util/stop.c` | `src/nlopt/stop.rs` |
| `spades/ext/include/boost/math` | `src/boost_math.rs` and `src/boost_math/` |

The SPAdes coverage fit calls Nelder–Mead with six unconstrained variables.
The Rust routine also retains bound clipping for the simplex operations.
The objective callback reports errors directly, which replaces NLopt's forced
stop flag. The Rust simplex orders indices by score and slot to retain the
native red-black tree's tie-breaking. It uses a small insertion sort for the
seven vertices. Time limits, Subplex and the general NLopt dispatch are outside
this crate's scope.
