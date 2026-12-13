# SPAdes Edlib port

This crate translates the alignment routines SPAdes calls from the version
vendored at SPAdes revision `76a8a75d7`. The corresponding C++ functions are in
[`edlib.cpp`](../../spades/ext/src/edlib/edlib.cpp). The Rust entry points and
shared helpers live in [`edlib.rs`](src/edlib.rs), with the global traceback
routines in [`global.rs`](src/edlib/global.rs) and both prefix distance modes in
[`semi_global.rs`](src/edlib/semi_global.rs).

The port covers NW distance and path recovery, SHW and SHW_EXTENDED distance,
and extended CIGAR encoding. SPAdes has no callers for HW, custom equality
pairs, location-only alignment, semi-global traceback, or standard CIGAR
encoding, so those options are omitted. The two SHW modes share the band update
from the original duplicated loops. The NW solver evaluates the shared
diagonal offset once per column using widened arithmetic. Both solvers update
block scores within the bound implied by the input length. Rust owns the
resulting buffers and returns explicit errors for empty inputs, unsupported
tasks, and traceback failures. SPAdes handles empty input in its sequence
tools before calling Edlib. Traceback uses the direct routine for a one-column
matrix because it cannot split that matrix into two smaller subproblems. The
profile enumerates all 256 possible byte values using a wider loop index to
avoid wraparound in the C++ implementation.

The SPAdes Edlib import commit `f845c8900` omits the exact upstream Edlib
revision. The bundled license comes from the contemporaneous upstream release.
[Edlib v1.2.0 license](https://github.com/Martinsos/edlib/blob/v1.2.0/LICENSE)
