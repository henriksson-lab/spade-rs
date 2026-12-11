#![no_main]

// Link the shared BWA archive. Its vendored main receives the original argv
// directly from the C runtime, including paths that are not UTF-8.
extern crate spades_core as _;
