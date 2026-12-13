# Source mapping

The reference is the SSW import at SPAdes revision `76a8a75d7`. This crate
implements the scores, primary alignment coordinates, and extended CIGARs used
by SPAdes.

| Vendored source | Rust |
| --- | --- |
| `spades/ext/src/ssw/ssw.c` | `src/ssw.rs` and `src/ssw/banded_sw.rs` |
| SSE2 intrinsics and the `sse2neon` substitutions | `src/ssw/lanes.rs` |
| `spades/ext/src/ssw/ssw_cpp.cpp` | `src/ssw_cpp.rs` |

Both striped passes retain the byte saturation fallback to word scores and use
the same lazy gap propagation. The traceback rotates two score rows to retain
the same recurrence without a row copy. A full exact canonical match can use
the first occurrence directly when positive penalties and the unsaturated
score bound guarantee the same native endpoints. The lane operations use SSE2 on x86-64, NEON
where available on AArch64, and the same striped layout in the scalar fallback.
The crate omits the second-best alignment and filter modes because SPAdes only
requests the full primary alignment. The result stores the CIGAR as integers.
Rust reports invalid traceback through an I/O error.
