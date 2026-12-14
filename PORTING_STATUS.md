# SPAdes port status

Upstream reference `76a8a75d7d50ac8b6b462483b95f630a0d417a7f`.

## First integration batch

Paths in the table are relative to `spades/src/` and `rust/spades-core/src/`, respectively. Each listed stem is a whole source file unless several paths are shown separately.

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/sequence` | `common/sequence` | `aa`, `levenshtein`, `nucl`, `quality`, `range`, `seq_common` (`.hpp` to `.rs`) | Sequence |
| `common/adt` | `common/adt` | `bag`, `chained_iterator`, `filter_iterator`, `hll`, `iterator_range`, `lemiere_mod_reduce`, `loser_tree` (`.hpp` to `.rs`) | Containers |
| `common/io/binary` | `common/io/binary` | `access`, `binary`, `binary_fwd`, `types/fs`, `types/optional`, `types/phmap`, `types/tuple` (`.hpp` to `.rs`) | I/O |
| `common/math` | `common/math` | `log.hpp` → `log.rs`, `smooth.hpp` → `smooth.rs`, `xmath.h` → `xmath.rs` | Integration |
| `common/assembly_graph/core` | `common/assembly_graph/core` | `id_distributor.hpp` and `id_distributor.cpp` → `id_distributor.rs` | Integration |
| `include` | `include` | `k_range.hpp.in` → `k_range.rs` | Integration |

- The first k-mer bounds module uses upstream CMake defaults. Track configurable bounds when the port reaches build compatibility.
- Sequence APIs operate on bytes. C++ overloads use qualified Rust names, and language operators map to traits where applicable.
- Container iterator sentinels map to Rust iterator state. Check iteration-order assumptions in callers as graph and pipeline code lands. Verify the HLL archive bridge against the binary I/O module when wiring checkpoint support.
- Math uses typed IEEE bit conversions for `xmath`, a `const fn` for the template logarithm, and explicit wrapping for unsigned smoothing arithmetic.
- The graph ID allocator uses a packed bitmap, and mutation takes an exclusive borrow. The graph storage port must preserve synchronization at concurrent callers. Allocation from a zero-size bitmap grows to one slot.
- First batched `cargo check --workspace --all-features --offline` passed. No unit or dataset tests were run.

## Second integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/sequence` | `common/sequence` | `seq`, `simple_seq` (`.hpp` to `.rs`) | Sequence |
| `common/adt` | `common/adt` | `bf.hpp` → `bf.rs`, `cyclichash.hpp` → `cyclic_hash.rs` | Containers |
| `common/io` | `common/io` | `binary/io_base`, `reads/file_read_flags`, `reads/header_naming`, `utils/id_mapper` (`.hpp` to `.rs`) | I/O |
| `common/assembly_graph/core` | `common/assembly_graph/core` | `directions`, `id_storage` (`.hpp` to `.rs`) | Integration |

- Packed sequences use inline word arrays with explicit length parameters on stable Rust. `bytemuck` provides byte views of the arrays, and `xxhash-rust` provides seeded XXH3. The native word layout and hash behavior need parity checks when callers are connected.
- Binary I/O uses `Read`, `Write`, and `Result`. It keeps native-endian raw scalars and LEB128. `HashMap` serialization retains the wire format but can change the order of entries. Use byte vectors where upstream stores arbitrary bytes in strings. Check compound archives and checkpoint compatibility as callers land.
- Graph storage uses owned `Option<T>` slots and exclusive mutation. Coordinate reserved graph insertion at concurrent call sites. Compare graph memory after native construction is runnable.
- Second batched `cargo check --workspace --all-features --offline` passed. No unit or dataset tests were run.

## Third integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/sequence` | `common/sequence` | `rtseq.hpp` → `rtseq.rs` | Sequence |
| `common/adt` | `common/adt` | `small_pod_vector.hpp` → `small_pod_vector.rs` | Containers |
| `common/io/reads` | `common/io/reads` | `read_stream`, `read_stream_vector`, `vector_reader`, `delegating_reader_wrapper`, `multifile_reader`, `orientation`, `rc_reader_wrapper` (`.hpp` to `.rs`) | I/O |
| `common/assembly_graph/core` | `common/assembly_graph/core` | `basic_graph_stats.hpp` → `basic_graph_stats.rs` | Integration |
| `common/func` | `common/func` | `pred.hpp` → `pred.rs` | Integration |
| `common/library` | `common/library` | `library_fwd.hpp` → `library_fwd.rs` | Integration |
| `common/utils` | `common/utils` | `filesystem/file_opener`, `logger/error_codes` (`.hpp` to `.rs`) | Integration |

- Runtime-sized packed k-mers retain inline storage. Rust treats a shift on a zero-length sequence as a no-op and compares different logical lengths symmetrically.
- Read-stream wrappers use a fallible, type-erased API. A scoped multifile reader restores borrowed readers to their caller when dropped. Legacy `ireadstream.hpp` still needs its read records and gzip parser.
- The inline vector initializes newly grown slots. Its public slice and indexed insert/erase methods are available to graph core.
- Third batched `cargo check --workspace --all-features --offline` passed. No unit or dataset tests were run. The workspace currently contains library components. There is no runnable Rust assembly pipeline yet.

## Fourth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/sequence` | `common/sequence` | `sequence.hpp` → `sequence.rs`, `sequence_tools.hpp` and `sequence_tools.cpp` → `sequence_tools.rs` | Sequence |
| `common/adt` | `common/adt` | `flat_map`, `flat_set`, `queue_iterator` (`.hpp` to `.rs`) | Containers |
| `common/io/reads` | `common/io/reads` | `fasta_fastq_gz_parser`, `single_read` (`.hpp` to `.rs`) | I/O |
| `spades/ext/include/kseq` (checkout-relative) | `common/io/reads` | `kseq.h` record scanner → `kseq.rs` | I/O |
| `common/assembly_graph/core` | `common/assembly_graph/core` | `graph_core`, `action_handlers`, `observable_graph`, `construction_helper` (`.hpp` to `.rs`) | Integration |

- Sequence retains the 60-base inline cutoff, native word archive representation, and constant-time long substring and reverse-complement views. Measure the `Arc<[u64]>` representation against upstream memory use on real datasets.
- This batch initially used the pinned Edlib C ABI. Sequence tools now call the [Rust Edlib port](rust/edlib), including the SPAdes-specific extended SHW mode.
- FASTA/FASTQ loading uses the translated byte scanner and `flate2` for gzip, including concatenated gzip streams. Parser dispatch still needs integration with BAM and conditional SRA support.
- Graph event handlers are owned registrations. They receive the live core at callback time and preserve forward delivery except for reverse-order deletion, as in C++. Smart iterators and concurrent graph callers still need to be ported on top of this registration API. Construction helpers copy both actual endpoints of a component and check the returned conjugate IDs.
- Fourth batched `cargo check --workspace --all-features --offline` passed. No unit or dataset tests were run.

## Fifth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/sequence` | `common/sequence` | `genome_storage.hpp` → `genome_storage.rs` | Sequence |
| `common/adt` | `common/adt` | `pack`, `pointer_iterator`, `array_vector`, `kmer_vector` (`.hpp` to `.rs`), HLL archive hookup | Containers |
| `common/io/reads` | `common/io/reads` | `paired_read`, `longest_valid_wrapper`, `splitting_wrapper` (`.hpp` to `.rs`) | I/O |
| `common/assembly_graph/core` | `common/assembly_graph/core` | `debruijn_data`, `coverage`, `graph`, `kmer_iterator` (`.hpp` to `.rs`) | Integration and sequence |

- The first-party native sequence directory is translated. Sequence tools use the Rust Edlib subcrate.
- The concrete de Bruijn graph includes conjugate vertices and edges, overlap links, and event-driven coverage. Path merges read old conjugate IDs before deleting the old edges, so links can be updated afterwards. Verify link behavior on actual graph construction and simplification runs once available.
- Paired reads keep the upstream binary read order, caller-supplied insert size, and TellSeq auxiliary record behavior. The fallible split stream stages errors encountered during lookahead for the next read.
- The k-mer iterator uses Rust exhaustion and skips short sequences. The HLL archive now uses binary serialization for its register count and bytes. Known iteration-order and memory-layout adaptations remain candidates for real-data checks.
- Fifth batched `cargo check --workspace --all-features --offline` passed. No unit or dataset tests were run.

## Sixth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/library` | `common/library` | `library.hpp`, `library.cpp`, `library.inl` → `library.rs`, `library_data.hpp` and `library_data.cpp` → `library_data.rs`, YAML enum spellings in `library_fwd.rs` | Integration |
| `common/kmer_index` | `common/kmer_index` | `extension_index/inout_mask.hpp`, `ph_map/storing_traits.hpp`, `kmer_mph/kmer_buckets.hpp` and `.cpp` | Sequence |
| `common/io/reads` | `common/io/reads` | `filtering_reader_wrapper`, `converting_reader_wrapper`, `wrapper_collection` (`.hpp` to `.rs`) | I/O |
| `common/adt` | `common/adt` | `concurrent_dsu.hpp` and `.cpp` → `concurrent_dsu.rs` | Containers |

- Dataset loading validates upstream library type and orientation rules, then resolves read paths relative to the YAML file. Output uses the upstream YAML keys and enum values with `serde_yaml` emitter formatting. Archive interoperability is still pending real-data validation.
- Extension masks keep byte-sized atomic updates, and k-mer buckets preserve the upstream hash and bucket policies. DSU operations remain concurrent. Cluster export uses serial buffered I/O.
- Sixth batched `cargo check --workspace --all-features --offline` passed. No unit or dataset tests were run.

## Seventh integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/io/reads` | `common/io/reads` | `binary_converter` and `binary_streams` (each `.hpp` and `.cpp` to `.rs`) | I/O |
| `common/io/kmers` and `common/utils/filesystem` | Same | `mmapped_reader.hpp`, `mmapped_writer.hpp`, `temporary.hpp` and `.cpp` | Integration |
| `common/assembly_graph/core` | `common/assembly_graph/core` | `graph_iterators.hpp` → `graph_iterators.rs`, ObservableGraph smart iterator hookup | Containers and integration |
| `common/kmer_index` | `common/kmer_index` | `ph_map/key_with_hash`, `kmer_mph/kmer_index_traits`, `kmer_mph/kmer_index` (`.hpp` to `.rs`) | Sequence |

- Binary readers and writers retain native records, statistics, and offset tables, including the 100-record offset interval. Conversion is serial and buffered pending real-data performance comparison.
- Internal file-backed mapped readers and writers require an explicit immutable or exclusive file contract. Owned anonymous map variants keep external input safe against modification, at the cost of copying. Temporary objects preserve path-based archives and release ownership for paths restored from checkpoints.
- Smart graph queues use weak registrations and the existing dynamic queue. Graph-aware priority values are computed on insertion. Vertex ranges start from the occupied-ID bitmap offset, and edge ranges retain vertex adjacency order.
- K-mer index archive helpers and the segmented index unpack raw words and delegate the minimal perfect hash format to a backend. The exact upstream BooPHF backend is in progress. No substitute hash implementation is used.
- Seventh batched `cargo check --workspace --all-features --offline` passed. No unit or dataset tests were run.

## Eighth and ninth integration batches

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/io/reads` and `common/io/sam` | Same | `parser.hpp` and `.cpp`, `file_reader.hpp`, `bam_parser.hpp` and `.cpp` | I/O |
| `common/io/kmers` and `common/kmer_index/extension_index` | Same | `kmer_iterator.hpp`, `kmer_extension_index.hpp` | Integration |
| `common/assembly_graph/graph_support` | Same | `detail_coverage.hpp` and `coverage_filling.hpp` | Containers |
| `common/assembly_graph/construction` | Same | `debruijn_graph_constructor.hpp` | Integration |
| `spades/ext/include/boomphf` (checkout-relative) | `common/kmer_index/kmer_mph` and `rust/spades-core/native` | Native header through the BooPHF C ABI adapter | Sequence and integration |

- BAM dispatch uses `noodles-bam`; FASTA/FASTQ fallback matches the default upstream build. Optional NCBI SRA support remains queued.
- The packed-record extension index preserves canonical orientation in its masks and delegates hash assignments to the exact vendored BooPHF implementation. The adapter streams native archive bytes. The current native build does not enable OpenMP inside BooPHF, so its multi-range build runs serially within a segment.
- Graph construction follows the upstream path and perfect-loop extraction, conjugate edge linking, and deterministic edge and vertex IDs. Extraction, ordering, and graph linking currently run serially while they share exclusive graph writes. The worker-thread implementation for coverage computes safe bounded chunks and applies mutations after each batch.
- The eighth and ninth batched `cargo check --workspace --all-features --offline` checks passed. No unit or dataset tests were run. The graph constructor now compiles against the built extension-index type; production reads still need the index builder and stage wiring.

## Tenth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/kmer_index/kmer_mph` | Same | `kmer_splitter`, `kmer_splitters`, `kmer_index_builder` (`.hpp` to `.rs`) | Sequence and integration |
| `common/kmer_index/extension_index` and `common/modules` | Same | `kmer_extension_index_builder`, `graph_construction` (`.hpp` to `.rs`) | Integration |
| `common/kmer_index/ph_map` | Same | `perfect_hash_map` and `coverage_hash_map_builder` (`.hpp` to `.rs`) | Containers and integration |
| `common/assembly_graph/construction` | Same | `early_simplification.hpp` → `early_simplification.rs` | Containers |
| `common/io/graph` and `common/io/utils` | Same | `cigar.hpp`/`.cpp`/`.inl`, `gfa.hpp`/`.cpp`, `gfa_writer.hpp`/`.cpp`, `edge_namer.hpp` | I/O |
| `common/utils` | Same | `filesystem/file_limit.hpp` and `memory_limit.hpp`/`.cpp` | Integration |

- Disk splitting writes sorted deduplicated runs with native offset counts. Disk counting merges runs using the loser tree before exact BooPHF indexing. The index builder retains the upstream segment offset layout, including its terminal entry.
- The library graph construction entry point counts packed k-mers, builds the extension index, optionally clips tips, condenses paths and loops, and can fill raw and flanking coverage. The legacy graph-with-index entry points accept a trait for the mapping index pending its concrete translation.
- Tenth batched `cargo check --workspace --all-features --offline` passed. A standalone Rust library probe read both bundled `ecoli_1K` FASTQ files as separate streams at `k = 21`, without early tip clipping and with perfect-loop collection enabled. It counted 887 distinct 22-mers, built 172 oriented vertices and 88 oriented edges, and wrote 44 canonical GFA segments and two links. Total oriented raw coverage was 272,194.

## First matched construction comparison

- Built `spades-core` from `76a8a75d7` in a temporary CMake Release tree with MPI discovery, mimalloc, and NCBI SRA disabled. The reference harness calls the upstream graph-construction and coverage functions directly and uses the same streams, k, two threads, 1 MiB read-buffer setting, tip clipping setting, and loop collection as the Rust probe.
- Both programs produced the exact counts above. The GFA bodies matched byte for byte with SHA-256 `806c595096d67135868da99280cfb4cd06710701dc7944417ddcbb5f23977029`. The single header line has a different package version. This establishes parity for one construction and coverage configuration on the bundled sample. Simplification, repeat resolution, and Python orchestration are outside this run.
- A separate Rust pipeline probe parsed the upstream INFO template and the paired-library YAML, produced and reopened the native v14 binary cache, and used its two read partitions to construct a graph. It reported 4,108 reads, 986 distinct 22-mers, 12 oriented vertices, and five canonical edges. These counts use paired-reader trimming and reverse-complement wrapping, so they differ from the separate FASTQ streams in the matched comparison.

## Eleventh integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/io/reads` and `common/io/dataset_support` | Same | `paired_readers`, `io_helper`, `dataset_readers`, `read_converter` (each `.hpp` and `.cpp` to `.rs`), `edge_sequences_reader.hpp` | I/O |
| `common/io/graph` | Same | `gfa_reader.hpp` and `.cpp` → `gfa_reader.rs` | I/O |
| `common/assembly_graph/components` | Same | `graph_component.hpp`, `connected_component.hpp` and `.cpp` | Containers |
| `common/kmer_index/ph_map`, `common/assembly_graph/index`, `common/alignment` | Same | `kmer_maps`, `edge_position_index`, `edge_info_updater`, `edge_index_builders`, `edge_index`, `edge_index_refiller` | Sequence |
| `common/pipeline` and `common/io/binary` | Same | `stage.hpp`/`.cpp`, `genomic_info.hpp` and `io/binary/genomic_info.cpp` | Integration |
| `common/configs` | Same | `config_common.hpp`, `config_singl.hpp`, launch and dataset readers from `config_struct.cpp` | Integration |

- Binary conversion publishes the v14 INFO marker atomically and preserves chunk ordering. TellSeq resets all three streams. The GFA reader handles topology, sequence orientation, and coverage; an import error can leave the supplied graph partially populated.
- Edge position indexing preserves stored orientation and compact offset encodings. Direct refills currently materialize packed key ranges before calling native BooPHF, and position updates are serial. Compare their memory and timing with upstream when the mapper is wired.
- Native INFO loading now understands the project includes and scalar options. The stage manager has stage and phase restart logic and checkpoint policies. The concrete pipeline still needs to supply graph-pack archive operations and wire the per-k launch options to its stages.
- The eleventh grouped `cargo check --workspace --all-features --offline` passed. No unit suites ran. The matched construction and binary-cache probes above are the runtime checks for this batch.

## Twelfth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/alignment` and `common/assembly_graph/paths` | Same | `kmer_map`, `kmer_mapper`, `sequence_mapper_fwd`, `sequence_mapper`, `kmer_sequence_mapper`, `sequence_mapper_notifier`, `mapping_path`, `path_processor`, `long_read_storage` | Sequence, containers, and I/O |
| `common/io/binary` and `common/assembly_graph/handlers` | Same | `graph`, `coverage`, `basic`, `edge_index`, `kmer_mapper`, `long_reads`, `positions`, `edges_position_handler`, base graph-pack archives | I/O and integration |
| `common/assembly_graph/graph_support` and `common/pipeline` | Same | `genomic_quality`, graph-pack ownership and assembly context | Containers and integration |
| `common/stages` and `common/configs` | Same | `read_conversion`, `construction` phases, dataset checkpoint YAML | Integration |

- The grouped all-features Cargo check passed after wiring the mapper, paths, binary archives and construction stages. The coverage-filter phase still needs its native counting filter and stream wrapper. The base checkpoint reader currently handles graph topology, coverages, the mapping index, and k-mer replacements. Position and full repeat-resolution checkpoint components are pending.
- The Rust stage manager ran binary read conversion and construction at `k = 21` on the bundled E. coli pair and resumed from its native construction checkpoint. Both runs had 12 oriented vertices, five canonical edges, total oriented raw coverage of 535,364, and a 466-bin coverage histogram over a binary cache with 4,108 reads.
- The upstream `spades-core` executable produced a construction checkpoint for the same paired dataset and configuration. Rust and C++ `.att`, `.grseq`, `.cvr`, `.flcvr`, and `.kmm` files matched byte for byte. Comparing decoded YAML payloads exposed upstream's six-significant-digit float formatting. After applying the same rounding, Rust resumed from both checkpoints with matching canonical edge IDs and sequences, raw coverage totals, coverage histograms, and read-length statistics.
- The upstream executable resumed directly at `ec_threshold_finder` using the Rust checkpoint files and the upstream checkpoint's empty per-library sidecars. It produced byte-identical `final_contigs.fasta` and `scaffolds.fasta` compared with the uninterrupted C++ reference run.
- Library-data checkpoints use atomic replacement and the read-conversion stage reopens or rebuilds the binary cache on resume. The Rust read-conversion stage uses converter-local publication in place of the upstream process-wide filesystem sync.

## Thirteenth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/adt`, `common/kmer_index`, and `common/io/reads` | Same | `cqf.hpp`, `kmer_counting.hpp`, `coverage_filtering_read_wrapper.hpp` | Containers and integration |
| `common/modules/coverage_model`, `common/modules/simplification`, and `common/stages` | Same | `kmer_coverage_model`, `ec_threshold_finder`, `genomic_info_filler`, simplification condition parser, settings, and RNA factories | Containers and integration |
| `common/assembly_graph/graph_support` and `common/modules/simplification` | Same | Edge and vertex conditions, comparators, removal, graph processing, parallel processing, tip clipping, bulge analysis and removal, compressor and cleaner | Sequence |
| `common/alignment/rna`, `common/assembly_graph/paths`, and `common/io/binary` | Same | Strand-specific coverage, bidirectional paths, path container, trusted paths | I/O |
| `common/pipeline` and `common/visualization` | Same | Mapper factory, graph-pack mapping helpers, position filler, position and per-library archive integration | Integration |
| `projects/spades` | Same | Initial assembler stage selection and GFA graph import | Integration |

- The grouped offline all-features Cargo check passed after wiring CQF, coverage-model dependencies, bulge removal, bidirectional path types, and the trusted-path codec. This also compiled the native GQF, NLopt, and Boost probability bridges. The coverage fit keeps SPAdes' EM steps and threshold rules in Rust and delegates the optimization and probability primitives to the upstream libraries.
- The Rust coverage threshold stage matched the upstream E. coli construction run at `k = 21`. It found an erroneous-connection threshold of 170 and an estimated genome size of 751. Estimated mean coverage was 341.8486728650241, which upstream prints as 341.849. A mapping probe refilled the edge index, mapped an assembled edge, and reopened a checkpoint with the index and saved edge positions attached.
- The optional median read filter matched upstream on the same pair with thresholds 25 and 240. At 240, graph topology still had five canonical edges, while total oriented raw coverage fell from 535,364 to 453,124. The five native graph checkpoint files matched C++ byte for byte and Rust loaded the C++ checkpoint with matching graph, coverage histogram, and read-length data.
- The final grouped all-features check passed with the condition parser, erroneous-connection removers, path-pair container, initial stage selection, GFA import stage, and trusted-path slots connected to the graph pack. The parser and new simplification code are ready for their stage wiring. The Python launcher still runs the upstream executable.

## Fourteenth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/paired_info` and `common/io/binary` | Same | Paired points, histograms, buffer and index types, paired mapping and insert-size estimation, native paired archives and full graph-pack I/O | Containers and integration |
| `common/assembly_graph/components`, `common/modules/simplification`, and `common/stages` | Same | Component filters and splitter prerequisites, complex tip and bulge removal, relative coverage, topological and max-flow removal, raw and main simplification and cleanup | Sequence and integration |
| `common/io`, `common/assembly_graph/paths`, and `projects/spades` | Same | FASTG and sequence writers, bidirectional path output, contig output stage, short-gap closing | I/O |
| `projects/spades` | Same | Stage selection through gap closing and graph simplification cleanup | Integration |

- The grouped `cargo check --workspace --all-features --offline` passed. The paired-index archives and all per-library components are now part of Rust stage checkpoints. A nonempty C++ checkpoint at `late_pair_info_count` loaded two paired-index source edges. Rust wrote and reread the populated graph pack in inline form with byte-identical Rust archives after the round trip.
- Starting from the upstream coverage-threshold checkpoint on the bundled E. coli pair at `k = 21`, Rust ran both gap-closing stages, raw and main simplification, and cleanup. The `.att`, `.grseq`, `.cvr`, `.flcvr`, and `.kmm` files matched C++ byte for byte at each of the five stages. Raw simplification reduced 10 oriented edges to two. Cleanup reported mean graph coverage of 273.3718079673136. The upstream dataset yielded zero candidate gaps, so a dataset that exercises bridge insertion is still needed for gap-closing parity.
- C++ resumed at main simplification from the Rust raw-simplification checkpoint using only Rust-written checkpoint files. It produced byte-identical final contigs and scaffolds compared with the uninterrupted C++ reference. Given the same C++ graph, Rust also produced matching `before_rr.fasta` and `assembly_graph.fastg`.
- Optional developer visualization and restricted-edge handling for sewage mode remain to be wired. The initial and graph-simplification stage builders are library entry points. The existing Python launcher continues to invoke the upstream executable.

## Fifteenth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/alignment` and `common/stages` | Same | Long-read mapper, strand-coverage listeners, strand-specific edge splitting, BWA index and mapper | I/O, sequence, and integration |
| `common/assembly_graph/dijkstra` | Same | Search engine, distance queues and helper variants | Sequence |
| `common/paired_info` and `projects/spades` | Same | Paired-library stage, distance estimation, refinement, mismatch correction | Containers, I/O, and integration |
| `projects/spades` | Same | Positional INFO configuration and positional `spades-core` binary, non-final and final output registration | Integration |

- The grouped offline all-features check passed through mismatch correction, paired-library counting, and distance estimation. Resuming at mismatch correction on the bundled E. coli pair at `k = 21`, Rust reproduced the native graph checkpoint files in those stages. The paired archive files matched byte for byte, including the populated 543-byte unclustered index. Rust matched the 64-bin insert-size distribution, with mean 214.66942954656264 and deviation 10.528591085470074.
- Paired-end data shorter than the graph k and standard mate-pair data select the BWA-MEM graph mapper backed by vendored BWA C. The standard paired-library comparison above used the k-mer mapper. Strand-specific splitting is registered under the same main-iteration and strand-specific filters as upstream.
- The all-features `spades-core` binary linked successfully with vendored BWA. A separate library probe indexed the upstream E. coli graph and mapped a sequence from one of its edges back to the expected edge and start offset.
- The unmodified upstream Python launcher ran the Rust positional executable in an isolated test installation using the bundled E. coli pair, two threads, `-k 21,33`, and `--only-assembler --disable-rr`. A separate run used the upstream C++ executable with the same Python launcher and options. The k=21 binary contig handoff, k=33 pre-repeat-resolution FASTA, final contig FASTA, FASTG, and GFA were byte-identical across the two runs. Presence-check guards for three unused executables failed if invoked. The checked-out Python launcher and upstream tree were preserved.

## Sixteenth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `common/modules/path_extend`, `common/auxiliary_graphs/scaffold_graph`, and `projects/spades` | Same | Extender generators, seed and loop extension, overlap removal, uniqueness, scaffold graph construction, polishing, launcher and repeat-resolution stage | Containers, I/O, and integration |
| `common/alignment/pacbio`, `common/assembly_graph/components`, and `projects/spades` | Same | PacBio alignment, finished shared splitters, hybrid gap closure and hybrid library alignment | Sequence and integration |
| `projects/hammer`, `projects/corrector`, and `common/io/sam` | Same | Hammer INFO, quality tables and packed k-mer stats, corrector vote types, text SAM readers | I/O and integration |

- The grouped all-features build and check passed through the standard repeat-resolution and hybrid-alignment stage registrations. SSW and SPOA use the vendored implementations for alignment and consensus primitives. The hybrid stage and optional scaffold graph branch still need representative data verification. Reference-based scaffold labels still depend on the genome consistency checker.
- The unchanged upstream Python driver ran the Rust `spades-core` with `--only-assembler -k 21,33` on bundled E. coli paired reads with repeat resolution enabled. The C++ control run used the same driver, reads, thread count, and k values. Final contigs, scaffolds, both path files, FASTG, and GFA matched byte for byte, as did the k=21 binary contig handoff and k=33 pre-repeat-resolution FASTA. The bundled fixture has a small repeat-resolution graph and does not establish parity on datasets that need bridge insertion or complex scaffolding.
- The upstream built-in Python `--test` passed using the Rust assembler and the upstream correction executables. Its final contigs, scaffolds, path files, FASTG, and GFA matched the all-C++ run. The two controls ran in isolated directories under the same Python source with only the `spades-core` executable substituted.
- The positional Rust executable resumed at repeat resolution from the C++ k=21 distance-estimation checkpoint into a new output directory. With checkpointing enabled, it saved successfully and reproduced all six final sequence, path, and graph files. The assembler now creates its save directory before resuming so constant or externally loaded stages can publish the checkpoint marker.
- The complexity comparator was run over the native path-extender implementation and the Rust translation. The largest automatic differences were logging, overload matching, and moving shared short-loop iteration into a common implementation.

## Seventeenth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `projects/hammer` | Same | K-mer data and index, Hamming graph, radix sort, Bayesian subclustering, solid k-mer expansion, read correction, correction I/O and positional launcher | Containers and integration |
| `projects/corrector` | Same | Corrector configuration, vote and positional-read processing, contig and dataset processing, positional launcher | I/O |
| `projects/ionhammer` and `common/io/reads` | Same | Flow-space and homopolymer primitives, distance and error tables, configuration, consensus, read processor, k-mer data and helpers | Sequence |
| `common/modules` and `projects/spades` | Same | Genome consistency checker, reference-based scaffold graph labels and final path diagnostics | Containers |
| `projects/spades_tools` | Same | Binary read to FASTA converter, GFA splitter, and k-mer cardinality estimator | I/O |

- The complexity comparator matched 87 BayesHammer function pairs. The largest differences included C++ stream insertion counted as shifts, explicit Rust I/O error handling, and the scoped worker batches used for subclustering.
- Bayesian fitting runs across independent clusters in parallel and publishes center changes in cluster-file order. Solid k-mer expansion uses atomic flags to share newly solid k-mers between read-processing workers.
- The grouped offline build linked the Rust assembler and both correction executables. The standalone Rust mismatch corrector matched the C++ FASTA byte for byte on the bundled E. coli contig, the same contig with three introduced substitutions that both executables restored, and a two-contig split that exercised cross-contig mate reads. Both correctors called the same upstream BWA executable.
- With the PHRED offset set to 33, both BayesHammer executables corrected four bases in four reads from the bundled E. coli pair and produced byte-identical FASTQ files, including unpaired and rejected output. Both checkpoints had the same 1,974 k-mer keys, counts, solid flags, and packed per-base qualities. Forty aggregate quality values differed by at most `2.85e-14` in absolute terms.
- The grouped offline all-features build linked the correction executables and the three specialized tools. After matching the empty INFO value and preserving raw qualities during PHRED detection, the automatic-offset BayesHammer run selected 33 and reproduced the same byte-identical FASTQ output. That run had 38 aggregate quality differences within the same bound.
- The unchanged upstream Python driver passed `--test -t 2 -m 8` with Rust `spades-hammer` and Rust `spades-core` in the same run. The two final FASTA files, both path files, FASTG, and GFA were byte-identical to the all-C++ control. The built-in test skips mismatch correction, which was exercised separately with the three direct comparisons above.

## Eighteenth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `projects/spades` and `common/stages` | Same | Second-phase handoff, restricted-edge mapping and simplification callbacks, chromosome-removal scheduling, series-analysis output | Containers and integration |
| `common/modules`, `common/assembly_graph`, and `projects/mts` | Same | Chromosome remover, used-edge state, native k-mer abundance profile reader and estimators | Containers and integration |
| `projects/spades_tools` | Same | Graph mapper, binary k-mer counter, read filter, and graph builder | Containers and I/O |
| `projects/ionhammer` | Same | Sequence hypothesis evaluation, clustering and quality thresholds, read-correction search | Sequence |

- In the unchanged Python launcher, Rust `spades-core` completed `--meta --only-assembler -k 21,33` on the bundled E. coli read pair. The preliminary contigs and strain graph, both final FASTA files, both path files, FASTG, and GFA were byte-identical to the C++ control. The graph pack reserves the extra library slot before the preliminary contigs are appended.
- Rust also completed `--plasmid --only-assembler -k 21,33` through the same Python launcher on the bundled plasmid reads. The final FASTA, path, FASTG and GFA outputs and `before_rr.fasta` matched C++ byte for byte. The run caught an unsigned offset underflow on the first k-mer of a remapped edge. The fix subtracts the starting offset in one operation. This comparison exercised isolated chromosome removal. Metaextrachromosomal cutoff series still need validation.
- Series analysis reads upstream `.kmm` and `.bpr` archives and publishes the configured outputs. The Rust stage uses the normal graph checkpoint codec so the manager can resume after it. Series-analysis parity on a representative native profile archive remains to be verified.
- The grouped compile check and assembler build passed. Later edits for `spades-gsimplifier`, its graph loader and storage helpers, and IonHammer's Gamma-Poisson scoring and correction I/O are queued for the next grouped checkpoint.

## Nineteenth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `projects/ionhammer` and `common/io/sam` | Same | Correction scoring, BAM reader, read correction, checkpoint workflow and positional IonHammer entry point | Sequence |
| `projects/spades` and `common/alignment` | Same | Wastewater lineage reporting, restricted-edge scheduling, and reusable vendor SSW alignment bridge | Integration |
| `common/hmm` and `projects/spades` | Same | HMM model and hit wrappers, HMMER/Easel bindings, BGC domain extraction and graph construction | Containers and integration |
| `projects/spades_tools`, `projects/cds_subgraphs`, and `projects/mts` | Same | Graph simplifier, profile and position storage, KMC1/KMC2 reader, multiplicity and abundance executables | I/O |

- The grouped offline build linked the Rust assembler, IonHammer, graph simplifier, and both MTS executables. The C++ HMMER/Easel, Boost.Math, and SSW libraries provide primitives called through narrow native bridges.
- On the bundled E. coli Illumina FASTQ at one thread, the Rust and upstream IonHammer executables produced byte-identical corrected FASTA for both mates and identical Hamming cluster archives. The count and subcluster k-mer checkpoints differed in bytes, but both executables resumed successfully from the other's checkpoints at read correction and reproduced both corrected FASTA files. Representative Ion Torrent and BAM comparisons remain open.
- Rust and C++ `--sewage --only-assembler` both detected seven of eight control markers and reported the same abundance CSV. The input used the bundled E. coli reads with an altered E. coli reference and a corresponding diagnostic matrix. The final FASTA, path, FASTG, and GFA also matched byte for byte. The check covers the pipeline, alignment CIGAR, lineage matrix, and report format. Real wastewater mixtures and equal-score lineage ordering still need verification.
- The Rust MTS producer and consumer completed a two-sample KMC1/KMC2 fixture with the expected two-column abundance vector. The producer emits sibling `.kmm` and `.bpr` archives using the shared prefix that the consumer expects.
- The unchanged Python launcher ran the Rust BGC pipeline on the bundled E. coli reads with two custom DNA domain references drawn from the contig. Both preliminary and final HMM matching found one hit per model. The candidate GFA, domain graph DOT, clustered FASTA, HMM statistics, restricted-edge FASTA, raw contigs and scaffolds, and assembly GFA matched C++ byte for byte. Full BGC parity still needs representative biosynthetic gene clusters and bundled amino-acid HMM profiles.

## Twentieth integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `projects/hpcspades/mpi` | Same | MPI runtime and collective primitives, distributed BooPHF segment builder, and perfect-hash map builders | Integration |
| `projects/spaligner` | Same | Long-read alignment, mapping printer, and true-alignment companion | Sequence |
| `projects/mts` and `projects/cds_subgraphs` | Same | MTS bin propagation and statistics, unitig coverage, and CDS mapping statistics | I/O |
| `projects/binspreader` | Same | ID and link indices, binning assignments, and label propagation | Containers |

- The grouped offline all-features check passed through the MPI feature and the new native tool modules. MPI is optional for the core package and uses the installed MPI C compiler wrapper when enabled. The native bridge provides communicator and transport primitives. Rust assigns, builds, and distributes the hash segments.
- A two-rank Open MPI run indexed all 980 distinct 21-mers from the bundled E. coli assembly. Each rank had the same complete, collision-free index, and its lookups agreed with the serial Rust build. The probe needed local MPI sockets. Distributed graph construction and the `spades-hpc` pipeline remain in progress.
- Rust SPAligner mapped the bundled 1 kb E. coli contig across its full length to the matching GFA graph and wrote the expected TSV entry. Representative long reads and direct C++ output comparisons remain open.
- Rust MTS `prop_binning` and `stats` completed an E. coli checkpoint smoke run. The graph contained one 979-base aligned edge, and both its initial and final bin assignments matched the supplied bin.

## Twenty-first integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `projects/hpcspades/mpi/pipeline` and `common/pipeline` | Same | Buffered MPI transfer, stage and phase scheduling, graph state synchronization, and shared checkpoint publication | Integration |
| `projects/hpcspades/mpi/paired_info` and `projects/hpcspades` | Same | Distributed paired-distance algorithms and distance-estimation stage | Integration |
| `projects/binspreader`, `projects/cds_subgraphs`, `projects/pathracer`, and `projects/splitter` | Same | binSPreader executable, all four CDS tools, PathRacer graph and scoring foundations, and splitter topology | Containers, I/O, and sequence |

- The grouped offline all-features check passed for the workspace binaries and the MPI library build linked. The first splitter topology modules and the current PathRacer modules were included. The remaining splitter barcode and PathRacer search dependencies are still being translated.
- A two-rank run loaded the upstream E. coli `late_pair_info_count` checkpoint on rank zero and transferred the graph and dataset state before distributed distance estimation. Both ranks reproduced serial Rust's 15-byte clustered and scaffolding archives. The input included a populated 543-byte raw paired index, and this small graph produced only the two trivial distance records. The same probe crossed an MPI broadcast block boundary and verified that an early decoder error drains the stream and reaches all ranks.
- Workers retain their local graph work directories during state transfer. Distributed checkpoints are published by rank zero through the same save policy as serial stages. The MPI stage layer now supports serial and collective phases, while full distributed graph construction and the `spades-hpc` entry point remain open.

## Twenty-second integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `projects/hpcspades/mpi/kmer_index/extension_index` | Same | Rank-local k-mer counting, sorted shared-bucket merge, extension-index builder, and extension mask reduction | Integration |
| `projects/hpcspades/mpi/assembly_graph/construction` and `projects/hpcspades/mpi/stages` | Same | Distributed tip and A/T clipping, path extraction, graph condensation, and raw and flanking coverage reduction | Integration |
| `projects/splitter` and `projects/pathracer` | Same | Standalone splitter with barcode indexing and the PathRacer sequence frameshift driver and graph search foundations | Containers and sequence |

- The grouped offline all-features library build linked the distributed construction stage and the standalone tool modules. The splitter and PathRacer executable parity runs are still open.
- A two-rank Open MPI run converted the bundled E. coli reads and constructed the graph at (k = 21). Both ranks produced 12 oriented vertices, 10 oriented edges, and the same 466-bin coverage histogram as serial Rust. The `.att`, `.grseq`, `.cvr`, and `.flcvr` archives matched serial Rust and the pinned C++ construction checkpoint byte for byte. The small merged key file exercised graph broadcast, and a larger graph is needed to exercise path extraction across multiple ranks.
- Workers open only the key-file ranges assigned to them for clipping and path extraction. Sorted bucket merges use bounded file buffers. The optional coverage-filter phase builds the same filter on each rank before reader lanes are partitioned. Distributed construction now has a reusable stage entry point. The full `spades-hpc` pipeline still needs its distributed mapping, gap closure, mismatch-correction stages, and executable adapter.

## Twenty-third integration batch

| Source directory | Rust directory | Files | Worker |
| --- | --- | --- | --- |
| `projects/hpcspades/mpi/alignment` and `mpi/pipeline` | Same | Round-robin stream selection, point-to-point listener reduction, and collective listener broadcast | Integration |
| `projects/hpcspades` and `projects/spades` | Same | Distributed gap closing, mismatch correction, paired counting, shared stage assembly, and the positional `spades-hpc` executable | Containers and integration |
| `common/paired_info` and `common/adt` | Same | Collective error handling during paired-reader preparation and checked Bloom filter merges | I/O |
| `projects/pathracer` | Same | Installed graph and frameshift drivers, graph exact match and k-mer diagnostics, and HMMER output | Sequence |

- The grouped offline all-features build linked the MPI library and `spades-hpc`. The workspace-wide binary check passed after correcting a missing import in the PathRacer HMM wrapper. A comparator scan of the upstream HPC subtree enumerated 422 functions and helped identify the listener and stage entry points.
- A two-rank Open MPI run completed the full positional `spades-hpc` workflow on the bundled E. coli reads. Eight graph, FASTA, and path files matched the pinned C++ serial assembler byte for byte. Resuming at paired counting from the C++ mismatch-correction checkpoint reproduced the same eight outputs. Each rank reproduced serial Rust's 134-record raw paired index (543 bytes), which also matched C++, and the four insert-size statistics. The point-to-point exchange crossed a 1 MiB boundary and returned an early decoder failure to both ranks.
- The MPI entry point shares the serial stage plan and records an optional per-rank assembly duration trace. Scheduler submission, multi-host runs, and representative larger MPI datasets still need verification.
- Rust PathRacer recovered an exact 80-base query from the E. coli plasmid-mode assembly graph, reported `80M`, and wrote FASTA, GFA, and HMMER tables. Comparisons against C++ PathRacer and on representative frameshift queries remain open. The upstream experimental event-graph reader expects event paths that its archive writer omits.
- Rust splitter passed the bundled triple-repeat fixture against installed C++ 4.3.0. Both implementations loaded 549 barcodes and counted 3,236 mapped read observations. The two FASTA outputs matched byte for byte, and GFA records matched after excluding the version header and normalizing record order. The pinned development revision still needs a direct splitter comparison.
- Each splitter implementation also loaded the other implementation's `.bmap` cache and reproduced both FASTA outputs byte for byte.

## Twenty-fourth integration batch

- The unchanged upstream Python launcher passed `--test --grid-engine mpi --grid-nnodes 2 --grid-wait -t 2 -m 8` with Rust BayesHammer and Rust `spades-hpc`. Python launched two ranks at k values 21, 33, and 55 through its MPI executor. Final contigs, scaffolds, both path files, and both assembly graphs matched the all-C++ run byte for byte.
- The grouped build linked the MPI executable, IonHammer, `online_vis`, and `open_event_graph`. A two-rank checkpoint resume wrote valid traces with 27 events on rank zero and 13 on rank one, including graph synchronization, paired counting, listener reduction and broadcast, and distance estimation. The eight assembly outputs remained byte-identical to C++.
- Pinned native splitter and SPAligner references were built from `76a8a75d7`. The two splitter FASTA outputs matched on the triple-repeat fixture. SPAligner wrote an identical TSV when aligning the 1 kb E. coli contig against its assembly graph as an exact-match control.
- The online visualization shell loaded a pinned C++ graph checkpoint, listed its environment, printed the 979-base edge with its 21-base overlap, and returned command history using the `[end]` protocol. Drawing and assembly comparison commands are in progress.
- Rust `open_event_graph` validated 120 cursors from each of the Rust and pinned C++ PathRacer archives on the same E. coli graph. It rejected a truncated archive and produced the same replay FASTA from both intact archives with the original HMM supplied separately. The existing archive format omits the HMM and event paths.
- IonHammer matched the pinned C++ output on mixed FASTQ inputs and a synthetic BAM control with flow tags, reverse alignments, and missing tags. The unsigned `ZF` comparison exposed a fallback difference, which was corrected and verified with both signed and unsigned fixtures. Testing on a public Ion Torrent run is in progress.

## Twenty-fifth integration batch

- IonHammer produced byte-identical single-end corrected FASTA for 21,058 biological reads sampled every tenth record from the [Ion Torrent PGM E. coli K-12 DH10B run SRR765912](https://www.ncbi.nlm.nih.gov/sra/SRX245880%5Baccn%5D). Corrected dataset metadata matched after normalizing paths. Both runs reported identical k-mer, cluster, and skipped-correction counts. The control used one thread and excluded technical reads. The full 210,572-read run remains open. The measured 51 seconds for native release and 297 seconds for Rust debug are not a release-performance comparison.
- PathRacer matched pinned C++ byte for byte on the E. coli frameshift FASTAs and the tested nucleotide, protein, and frameshift graph FASTA, GFA, and HMMER output. In-process PathRacer scoring also matched after prior HMMER initialization, with standard HMMER scoring unchanged in the same process. Cursor replay validated pinned nucleotide, amino-acid, and frameshift archives.
- OnlineVis loaded the C++ checkpoint and exercised nine drawing and statistics commands, including repeat resolution, coverage drops, and misassembly diagnostics. Graphviz parsed seven generated DOT files. Terminal readline integration passed the grouped compile check and awaits an interactive run.
- Final workflow translation began with numbered and legacy clap read inputs, mode and restart options, a typed core options API, and Rust helpers for interlaced and contig preprocessing, output copying, scaffold splitting, corrected-read gzip and dataset merging, mismatch polishing, and the bundled test check. The original Python launcher is still the executable reference.
- A direct Rust workflow-helper probe matched Python's split FASTQs on the bundled E. coli pair, both transformed FASTAs, a copied file, and decompressed corrected reads. The Rust bundled-test check accepted the pinned assembly. The workspace-wide offline all-features check passed with the separate `spades-cli` package and embedded assembly INFO templates.
- A typed `clap` invocation generated the embedded INFO configuration and drove a Rust k=21 iteration with an output path containing a space. The eight graph, path, and sequence outputs matched pinned C++ byte for byte. This directly exercised the parser-to-library path; the public workflow executable still needs the stage executor wired in.
- The terminal OnlineVis probe confirmed Tab completion, arrow-key session history, and the original two-interrupt exit behavior. The buffered WebVis protocol and graph-drawing smoke also passed.
- Preprocessing manifests, dataset YAML, correction planning, automatic multi-k selection, final output copying, meta-plasmid combination, and command export are wired into the core library module tree. The grouped all-features compile check passed. The newest workflow integration still needs an end-to-end execution.

## Twenty-sixth integration batch

- The public Rust `spades` executable runs the workflow through the typed core planner and local, MPI, or Slurm executors. It saves Python-compatible parameters and command YAML, exports shell commands, and uses an internal Rust stage entry point for isolated assembly and correction. Test data, default HMMs, and the sewage matrix are embedded or resolved from installed assets.
- `spades --test -t 2 -m 8` passed from a directory outside the checkout with an empty executable search path. The equivalent Rust MPI workflow with two local ranks also passed. Both ran K21, K33, and K55 and reproduced all six final FASTA, path, and graph files from the pinned all-C++ run byte for byte.
- `--continue` skipped finished stages, and `--restart-from k55` reran K55 while preserving K21 and K33. A separately staged installation stopped after K21, continued through contig and scaffold polishing with the packaged BWA companion, and restarted from the saved `k21:simplification` checkpoint. All six file checksums survived that substage restart, and the previous raw-simplification checkpoint stayed intact.
- The Rust and pinned Python/C++ bundled RNA controls passed at one and two threads. K33 and K49 produced identical transcripts, transcript paths, both filtered FASTAs, FASTG, and the two GFA/FASTA graph artifacts checked. The preprocessed gzipped interlaced reads and trusted contigs matched Python's three output files through the public CLI's exported actions.
- Cargo-built `spades-bwa` reproduced the pinned usage text and exit status, all five BWA index files, and E. coli alignment SAM records after removing the command-specific `@PG` header. The staged application and BWA companion ran without Python. A staged `rnaspades` symlink selected the RNA INFO overlays.
- Slurm command export and direct submission planning matched across ten calls to an inert scheduler stub, including quoting, checkpoint dependencies, stop behavior, and error propagation. Live Slurm submission and multi-host MPI verification remain open.
- The optimized Cargo build linked `spades`, `spades-hpc`, `spades-bwa`, and `spades-ionhammer`. The release CLI's bundled plasmid test reproduced all six final FASTA, path, and graph files from pinned C++ byte for byte with no executable search path. The guarded executor allowed cleanup beneath the workflow output and configured temp directories, and an inert Slurm replay refused a deferred symlink escape before writing a checkpoint.
- Optimized IonHammer reproduced the pinned C++ FASTA on the 21,058-read real Ion Torrent sample. The release Rust run took 77.28 seconds and peaked at 243,536 KiB RSS. The earlier native release run took 51.29 seconds with the same one-thread settings. These timings came from separate runs. The full 210,572-read comparison is underway.

## Twenty-seventh integration batch

- The release CLI and pinned C++ both aligned nine real PacBio HiFi reads to a controlled short-read coverage gap. The short-read fixture retained 1,165 original paired-end records outside positions 430–560 of the bundled E. coli region. Eight long-read gap candidates bridged the 429- and 440-base graph segments into one 1,000-base contig. Eight final assembly files, the gap records, and the long-read path dump matched byte for byte. [NCBI PacBio run SRR10971019](https://www.ncbi.nlm.nih.gov/sra/SRX7636524)
- On 21,058 real Ion Torrent reads at k=21, two-rank Rust MPI matched pinned C++ serial on the intermediate FASTG, post-simplification GFA, and pre-repeat-resolution FASTA. Final comparison matched 391 contig and scaffold sequence and coverage records per file and 782 oriented paths per path file. Six numeric labels were permuted among three equal-length and equal-coverage pairs. The 397 final GFA segments and 22 links matched byte for byte. Two Rust MPI repeats reproduced all eight raw output files.
- The MPI packed-key trace recorded 31 disjoint ranges covering all 11,939,664 bytes from real reads. Rank zero read 16 ranges and rank one read 15 ranges. MPI now collectively checks the live virtual address space before applying the memory cap on Linux. Both ranks rejected the same 4 GiB cap before read conversion, and the launcher exited in 0.62 seconds.
- The public biosynthetic CLI matched 13 final files per run against pinned Python and C++ with both custom domain inputs and the six bundled HMM profiles. The custom control produced a cluster. The bundled profiles staged byte-identical assets and returned the same empty candidate set on the E. coli fixture.

## Twenty-eighth integration batch

- Release Rust and pinned C++ IonHammer produced byte-identical corrected FASTA for the first 2,000 instrument-origin BAM records from public GIAB Ion Proton run SRR1767406. The bounded BAM read retained the original record and auxiliary field encodings, including signed `ZF:i`, `ZM:B:s`, `ZP:B:f`, and `RG`. The input included 994 reverse-strand alignments. Both emitted 2,000 reads without BAM tag warnings. [NIST GIAB data index](https://github.com/genome-in-a-bottle/giab_data_indexes)
- The grouped release build linked the public CLI and MPI executable with the optional Unix SRA parser. A library caller exercised `.sra` dispatch, reset, read flags, and paired-mode suppression with both installed NCBI VDB 2.11 libraries. The toolkit confirmed that each of the 210,572 spots in this control has one biological fragment. The first three complete FASTQ records matched the toolkit byte for byte.
- The public release CLI assembled all 210,572 biological fragments from local SRR765912 at k=21. The SRA parser and toolkit `--split-spot --skip-technical` emitted the same ordered sequences, and public SRA and FASTQ runs reproduced all eight assembly artifacts byte for byte. Against pinned Python and C++ on that FASTQ, the FASTG, post-simplification GFA, and pre-repeat-resolution FASTA matched byte for byte. Final comparisons matched all 5,946 sequence and coverage records and 11,892 oriented paths per contig and scaffold file after 36 tied numeric labels were normalized. The 6,557 GFA segments and 1,678 links matched byte for byte. [NCBI run SRR765912](https://www.ncbi.nlm.nih.gov/sra/SRX245880)
- On the installed SRA Toolkit paired regression archive, the Rust interleaving reader reproduced the names, sequences, qualities, and mate order of all 28 pairs. Reset and configured insert size also passed. On a second archive made from 64 bundled E. coli pairs, the public `--12` assembly reproduced eight artifacts from separate mate FASTQs byte for byte. The aligned-input warning passed on a toolkit fixture whose external reference was unavailable for full decoding.
- A separate Rust executable linked to `spades-core` called `IterationConfig::load`, `create_context`, and `assemble_genome` on bundled paired reads at k=21. Its six core assembly artifacts matched the public `clap` CLI byte for byte.
- Full IonHammer correction completed on the same 210,572 FASTQ records in both implementations. This extraction retained the four-base technical prefix per record. Both reproduced the dataset metadata, aggregate correction counts, and all 210,572 output records with the same total length. One read differed by a single base at the site of an insertion. The exact cause is under investigation.

## Twenty-ninth integration batch

- The source inventory surfaced three compiled auxiliary graph files without Rust bodies. `contracted_graph_helper`, `contracted_statistics`, and `graph_condensation` now map their source routines into the core library. Graph condensation identifies path starts after collecting all successors, uses deterministic traversal order, and advances around cycles. The native cycle loop omits that advance.
- Translated `graph_read_correction.hpp` and `modifying_reader_wrapper.hpp` into their mirrored Rust modules. The read modifier preserves the source overloads for named, packed, and paired records and carries trim offsets for the single packed overload. The build reuses the immutable graph view for path correction.
- The grouped optimized CLI and MPI build passed. A standalone Rust library probe covered contraction subgraphs, loops, mean capacity, an unbranching path and a cycle, and replacement of a mapped read while clearing its original qualities.
- Larger BayesHammer and careful runs completed on 200,000 real Illumina pairs. Seven first-mate and three second-mate corrected records differed. Across those ten records, there were four single-base substitutions and six status-only header differences. Final graph and sequence artifacts diverged with the different corrected inputs. [ENA run ERR022075](https://www.ebi.ac.uk/ena/browser/view/ERR022075)
- Replaying Rust assembly on the pinned corrected reads reproduced the post-simplification GFA and FASTG byte for byte. Normalized prepolish generation matched 1,637 contigs, 1,274 scaffolds, 3,127 GFA segments, 2,943 oriented links, 836 jumps, and all oriented paths and coverage records. Replaying Rust polishing with the same pinned assembly and original reads produced byte-identical final contig and scaffold FASTAs. This fixture has 363 gap runs before polishing and 354 after polishing.

## Thirtieth integration batch

- Ported the shared visualization recorders, graph labels and colors, hyperlinks, component writers, and repeat-resolution path visualizer. The grouped release build passed. On bundled E. coli, repeat resolution produced six diagnostic DOTs, six path dumps, and six FASTAs byte-identical to pinned C++. OnlineVis reproduced five earlier DOTs and the captured command transcript byte for byte. Graphviz parsed all eleven files.
- BayesHammer's input k-mer table and Hamming membership matched pinned C++ exactly on ERR022075. Equal-count ordering first changed the selected centers when native GCC 11 partitioned a class of 17 or more members. The Rust count sort now preserves that ordering. Cached subclustering reproduced the complete 341,644,304-byte pinned archive byte for byte. Replaying expansion and read correction matched both 197,111-record mate FASTQs and the 2,791-record unpaired FASTQ byte for byte. The full public `--careful` rerun is in progress with the fix linked.
- IonHammer's localized 23,513-read comparison matched pinned C++ byte for byte. Source and pinned disassembly then identified a single-precision exponential in the penalty estimator that Rust had computed in double precision. After the fix, the optimized one-thread rerun reproduced the full 210,572-record FASTA byte for byte, including the previously divergent base. It took 575.08 seconds and peaked at 1,134,256 KiB RSS under separate host load from the native reference.

## Thirty-first integration batch

- Ported the graph statistics and staged diagnostic printer, including INFO overlays, graph-pack saves, reference and contig positions, and DOT locality outputs. Serial simplification, gap closing, hybrid alignment, and repeat resolution now invoke the printer at the upstream positions. Distributed gap closing prints on rank zero and broadcasts failures before starting collective mapping.
- On the bundled E. coli reference control, the printer produced seven DOT files with byte-identical contents, matching diagnostic counts, and the same isolated-edge lengths. The pinned binary produced the diagnostic files before a subsequent reference consistency-check crash. Rust completed the iteration. The 26 files in the four diagnostic save directories matched by name. Of these, 21 matched byte for byte and three normalized YAML payloads matched after removing run-root differences. The last two differed only in an edge-index mode marker that native writes in ASCII. Rust could read both formats and reproduced every tested lookup. Reverse compatibility is being corrected.
- The public `--meta --only-assembler` workflow at k=21,33 on 200,000 real Illumina pairs reproduced the pinned FASTG and post-simplification GFA byte for byte. Normalized comparisons matched all 750 contig and 440 scaffold sequences and coverage records, 1,950 GFA segments, 1,355 links, 806 jump records, and both oriented path sets. Both outputs had 155 gapped scaffolds containing 310 gap runs. [ENA run ERR022075](https://www.ebi.ac.uk/ena/browser/view/ERR022075)
- The fixed public BayesHammer stage reproduced the corrected outputs from the original-quality 200,000-pair fixture byte for byte. Both implementations changed 51,983 bases across 41,743 reads and reported 2,304 bases that could not be corrected. The full public run completed and matched all prepolish sequence, coverage, and oriented path records after label normalization. Polished outputs still differ on a few sequences. A matched-input replay was byte-identical, and the influence of prepolish FASTA ordering is under investigation.
- Public metaplasmidSPAdes at k=21,33 on the bundled plasmid reads reproduced all 61 sequence and graph artifacts from pinned C++, including 57 files in K33. The component diagnostic now uses native coverage formatting and includes edges independently of the contig output tracker. The pinned implementation uses two distinct containers with the same lookup name.

## Thirty-second integration batch

- Rust now writes the native ASCII `.kmidx` width flag and reads both the native flag and the earlier Rust binary flag. Rust loaded both native and legacy Rust BasePack and FullPack archives and reproduced 1,958 oriented indexed k-mers and 256 negative lookups per archive. Re-emitting the Rust index produced the pinned `.kmidx` bytes. Pinned C++ loaded the repaired Rust FullPack from the distance-estimation checkpoint and reproduced seven final files byte for byte against native-to-native resume. These completion runs omitted the reference and used the same local `sync()` bypass during high disk load. Bare native runs separately established that the old Rust index flag caused checkpoint rollback.
- At k=21 on bundled E. coli, two local MPI ranks produced both early gap diagnostic DOTs and all six assembly artifacts byte-identical to serial Rust. On a run with a regular file blocking the diagnostic directory, both ranks reported the rank-zero filesystem error and exited with code 4.
- Replaying the pinned mismatch corrector on the Rust prepolish FASTAs reproduced the Rust final FASTAs byte for byte. The opposite replay reproduced the pinned outputs. The cause was the order of records tied on length and coverage before assignment of FASTA IDs. The shared Rust sort matches the pinned GCC 11 permutation on both archived prepolish path sets. After the helper was shared, the full BayesHammer subclustering checkpoint still matched byte for byte. The public restart has yet to exercise the shared sort.
- Ported the workflow startup stage's use of cleanup paths from the previous command plan. A fresh plan drops stale completion markers for its stages. In a scratch-output replay, startup removed the old path, stopped after K21, and continuation preserved a newly reused path while skipping K21 and completing output copying.
- The grouped release CLI, positional core, and MPI build passed. An external library harness verified complex-overlap deletion events, conjugates, replacement, reset, and independent observer lifetimes. With native `default=DEBUG`, the bundled E. coli run reproduced the pinned extender and chooser trace payloads. The default INFO run suppressed those payloads.
- Public strand-specific RNA with `--ss fr` at K33 and K49 reproduced the eight pinned transcript and graph artifacts byte for byte. The K49 checkpoint confirms execution of `ss_edge_splitting`. This bundled fixture produced the same artifacts as the unstranded run.
- The pinned CMake project files declare 31 production and standalone diagnostic executable targets, all with corresponding Rust binary entry points. The four additional active declarations register upstream PathRacer unit tests. `spades-bwa` builds the vendored BWA companion and is outside that first-party target count.
- In the public Illumina `--restart-from as` replay with native record ordering, all seven direct K33 assembly outputs matched byte for byte, including both corrector input FASTAs and both oriented path files. The workflow resumed from the already verified corrected FASTQs and completed both mismatch correction stages. The polished contig and scaffold FASTAs and broken scaffold outputs matched byte for byte. The runs produced 1,637 contigs and 1,274 scaffolds, with 190 gapped scaffolds containing 354 gap runs after polishing.
- The local public `--trace-time` option now uses the shared profiler and native output filenames. Rust and pinned Python/C++ emitted parseable K33 and K49 RNA trace files with assembly and construction events, the K49 strand-split stage, and checkpoint save events. The eight public RNA artifacts stayed byte-identical. Additional nested native trace scopes are grouped for verification.

## Thirty-third integration batch

- The grouped release CLI, positional core, and MPI build passed with detailed serial scopes for k-mer counting, graph construction, read mapping, simplification, distance estimation, path extension, and output. At zero granularity, both traces contained all 38 scope names targeted by the bundled E. coli comparison. The native run recorded 189 complete events, and Rust recorded 167. The six assembly artifacts matched byte for byte.
- The public k=21 `--trace-time` comparison produced a valid JSON trace at the native filename with normal granularity. Against both the untraced Rust control and pinned C++, all six assembly artifacts were byte-identical. The untraced run emitted no trace file.
- The offline locked workspace check passed for all binaries with all features. The public CLI also passed its offline locked check with no default features and no MPI.
- The staged `spades` and `spades-bwa` binaries completed `--test --careful --trace-time` from outside the checkout with an empty executable search path. The test produced polished FASTAs and a valid K21 trace using the installed companions.
- A pinned Python/C++ workflow stopped after K21 exposed a quoted, tagged-library-number scalar. The Rust workflow reader now resolves that scalar through YAML before applying the existing numeric checks. With the untouched native input file, public Rust `--continue` skipped K21, ran K33, and reproduced all six outputs of the uninterrupted pinned run byte for byte.
- The next grouped trace refinement matched 78 event names at zero granularity. The native-only names identify its parallel index builder and a compiler-generated anonymous scope. Rust produced no additional event names on this control.
- The public Slurm executor ran 11 dependent payloads through a local command harness, including a one-rank `srun` substitute and the final wait job. All six assembly outputs matched pinned local assembly byte for byte. The harness executes the submitted commands and validates dependency order locally. Live Slurm submission and multi-host MPI remain unverified.

## Thirty-fourth integration batch

- The fresh public metaSPAdes replay on the original-quality 200,000-pair ERR022075 isolate fixture matched all 17 checked files byte for byte after restoring the native output order. The public `--isolate` comparison on those same reads also matched all ten checked assembly artifacts byte for byte at k=21,33. The real mixed-community comparison is underway. [ENA run ERR022075](https://www.ebi.ac.uk/ena/browser/view/ERR022075)
- The public single-cell MDA run matched all eight final assembly artifacts and 36 graph checkpoint files byte for byte on the first 200,000 paired biological reads from single E. coli cell SRR14719546. Both ran K21, K33, and K55 and reported 4,738 contigs, 4,689 scaffolds, and 58 GFA jumps. The bundled E. coli `--sc --careful` and `--large-genome` mechanics controls also matched the pinned modes and corrected mate FASTQs. [MDA study and sequence project](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA733504)
- The public IonHammer-only workflow matched normalized corrected dataset metadata and all 21,058 corrected FASTA records from the real Ion Torrent subset. Concurrent one-thread runs took 226.50 seconds in Rust and 213.61 seconds in pinned Python/C++ under shared load. Peak RSS was 248,268 KiB and 210,592 KiB respectively.
- The bundled E. coli mechanics controls matched 41 metaviral, 16 rnaviral, 21 corona, and 24 combined corona/sewage artifacts byte for byte. This corpus supplies a nonviral negative control for profile matches. The public sewage marker control with an altered E. coli reference and its matching artificial matrix reproduced the lineage CSV and six other final files from pinned C++ byte for byte.
- The default release build and the packaged `--test --careful --trace-time` run passed outside the checkout with an empty executable search path. The default launcher has no dynamic MPI or Python dependency. The packaged biosynthetic mode also loaded and staged all six upstream-identical HMM profiles with an empty search path.
- The public clap CLI now distinguishes native usage errors from semantic failures and missing or invalid input. Twelve representative cases matched pinned exit statuses, including missing files, malformed input, unsupported format, invalid k or coverage cutoff, conflicting stages, and an unknown argument. It accepts explicit byte-sized quality offsets. A correction run with offset 32 reproduced the pinned configuration value and all corrected FASTQ payloads. The existing library functions that return `clap::Error` remain available.
- A positive bundled-profile BGC comparison on ERR022075 matched all individual model hit counts, including 68 preliminary and 56 final hits. The candidate FASTAs exposed a gap-conversion difference, which was corrected by matching the native use of the original path gap estimate.

## Thirty-fifth integration batch

- The standalone Rust and pinned Python/C++ metaSPAdes runs on 200,000 original-quality BMock12 read pairs matched all 17 checked files byte for byte. K21 and K33 produced 29,635 contigs, 29,300 scaffolds, and 335 gap runs. The scaffolded graph had 30,700 segments, 2,426 links, 727 jumps, and 29,300 oriented paths. The shared-host runs took 8m47s and 9m32s, with peak RSS of 1,157,940 KiB and 947,792 KiB respectively. [BMock12 benchmark](https://www.nature.com/articles/s41597-019-0287-z)
- The public RNA workflow on 200,000 original-quality pairs from untreated budding yeast SRR12389031 inferred K49 and K73 in both implementations. All eight final artifacts and the K49 intermediate archive matched byte for byte. The main output included 6,736 transcripts totaling 4,068,686 bases. [Public RNA-seq sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4710889)
- The public plasmid workflow on 300,000 original-quality paired reads from the dairy starter isolate *Lactococcus lactis* SD96 matched all 17 final and K55 files byte for byte. Both ran K21, K33, and K55 and emitted 288 candidate contigs and 285 scaffolds. The candidate contigs gave identical alignment coverage for all ten finished plasmid references, ranging from 74.5% to 100.0% on this bounded read set. [SD96 sequencing and reference assemblies](https://pmc.ncbi.nlm.nih.gov/articles/PMC6965574/)
- The corrected biosynthetic single-thread replay matched all 35 named candidate GFAs, the cluster FASTA, HMM statistics, and 11 raw assembly files byte for byte. All 56 restricted contig sequences matched in output order. Renaming 47 allocator-dependent restricted contig labels made the 110-node, 40-arc domain DOT byte-identical. Two native two-thread repeats agreed on candidate results and varied in the order of writing five restricted FASTA records. Their observed model completion order differed from native single-thread order, changing the choice of strand for two cluster candidates. On one candidate, zero-gap prefix clipping at disconnected joins changed the emitted bases.
- After switching Rust to native model-completion collection, the two-thread replay matched the 35 candidate sequences on the reported strand, all 35 GFA payloads and candidate statistics after removing assigned candidate numbers, all 56 restricted contig sequences after sorting, and all 110 domain vertices and 40 arcs after label normalization. The 11 raw assembly files remained byte-identical. Completion timing still permutes some candidate names and output records across runtimes.
- The optional release MPI companion rebuilt offline. The newly staged public launcher and companion completed K21, K33, and K55 on two local Open MPI ranks and reproduced all six output artifacts from the pinned Python/C++ workflow byte for byte.
- Staged all eight upstream launcher names as `.py` symlinks to the compiled Rust launcher. All generated configurations outside the checkout with an empty executable search path, and the saved arguments selected the expected mode for each mode alias. The staged version and license files matched the pinned upstream copies. The install instructions include the separate group of upstream-installed native tools.
- The offline locked default release build linked all workspace binaries enabled without MPI. A separate offline release build linked the MPI companion. The install instructions cover all 21 upstream-installed project executables, including the optional MPI companion. The staged non-MPI release ran `spades.py --test --careful --trace-time` outside the checkout with an empty executable search path.
- One external Rust process loaded two independent K21 configurations and called the assembly library twice, without the launcher on its search path. All six core assembly files from each context matched pinned C++ byte for byte.
- The public launcher now emits a `warnings.log` with the native pipeline and assembly categories and deduplicates messages on resumed runs. Fresh K21 assembly and its restart matched the native high-uniformity warning payload and all six assembly files. RNA config-only generation matched both pinned unequal-read-length warnings and retained the short-auto-k warning that the native multiline formatter omitted from its summary. A forced output-copy failure matched the abnormal finish banner and warning and error summaries.
- After classifying generated-output failures at the workflow boundary, the grouped release CLI replay returned pinned exit status 255 for that output-copy failure. A missing read still returned 65. The library preserves the original generated-output error and its I/O kind.

## Thirty-sixth integration batch

- The Cargo build now reads `SPADES_MIN_K` and `SPADES_MAX_K` and derives the packed sequence capacity from the same half-open range as the native CMake build. The generated k-mer substitution map dispatch keeps keys and values at the active word width. Runtime archives write active words, and changing the build capacity still requires rebuilding downstream consumers of the Rust `RtSeq` type. The public workflow keeps the original fixed 127 cap.
- The Rust and pinned C++ release builds with bounds `[3, 160)` passed. The alternate Rust positional binary rejected k=1, k=130, and k=161, and the public CLI rejected k=129. On 200,000 real single-cell *E. coli* pairs at k=129, Rust serial, Rust two-rank MPI, and pinned C++ produced the same eight final files byte for byte, including 1,212 contigs and 1,130 scaffolds. The four construction checkpoint files also matched. Rust loaded the native distance-estimation checkpoint and resumed repeat resolution, reproducing all five checked FASTA, path, and GFA files. [Single-cell DNA run](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA733504)
- The grouped default release rebuilt with the original bounds. Its positional binary rejected k=129, and the public runtime reproduced all six pinned K21 files byte for byte with an empty executable search path.
- The local Slurm feasibility audit confirmed that no Slurm/MUNGE package or ready guest is installed. Actual local Slurm requires a disposable guest or an isolated rootless environment that permits the step daemon's UID/GID setup. No shared container store or host services changed.

## Thirty-seventh integration batch

- The K129 archive audit found the same 3,404 k-mer substitutions at the distance-estimation checkpoint after reordering the five-word key/value records. Rust's MPI-only raw paired-index differences follow the pinned MPI insertion and reduction rules for self-conjugate pairs. The serial raw paired index matched byte for byte.
- An offline replay of the 11 differing scaffolding histograms isolated the native four-unit tolerance for nonnegative integer spans at the smoothing cutoff. After restoring that tolerance, the grouped release built successfully with both the default and custom k-mer bounds. Rust resumed from the real pinned K129 predecessor checkpoint and reproduced all 2,668 scaffolding histograms after normalizing the record order, plus five final FASTA, path, and graph files byte for byte.
- HMMER's CMake build now honors the Cargo target's toolchain settings. On Darwin, optional NCBI SRA discovery uses the dylib names, including the versioned VDB aliases. Linux discovery retains its existing order. A full non-MPI release cross-build linked all 32 arm64 Mach-O executables, including the launcher, positional core, and BWA. The scratch build used the pinned zlib-ng sources in static zlib compatibility mode. Executable load commands listed only system dynamic dependencies. Native macOS runtime remains unverified.
- The isolated live Ubuntu Slurm controller accepted dependent jobs, passed an `srun` PMIx launch with two ranks, and completed the bundled K21 SPAdes workflow on one scheduled compute node. All 15 jobs, including the two preflight jobs and final wait job, completed. All eight final checked files matched pinned Python/C++ byte for byte. The scratch installation used a PMIx 4 plugin built from the matching Ubuntu Slurm source and private process reaping. The run exposed a final wait job that truncated the shared workflow log. The launcher and wait job now open the log for append.
- The release replay used two compute daemons on the same physical host with distinct hostnames, addresses, Slurm spool paths, and private temporary directories. The two-rank PMIx probe reported both hostnames, and Slurm allocated both nodes for the actual SPAdes assembly step. All 15 jobs completed and all eight final files again matched pinned Python/C++ byte for byte. The complete text log and warning summary survived the final wait job.
- Standalone SPAligner matched pinned C++ byte for byte on 128 original PacBio HiFi reads using the same K33 graph assembled from 200,000 Illumina pairs. The two studies sequenced the nominal K-12 MG1655 substrain. Both aligned all 128 reads and reported 483 path fragments, including 95 multi-edge fragments. The input graph has 2,264 segments and 1,822 links. [PacBio run](https://www.ncbi.nlm.nih.gov/sra/SRX7636524) · [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6409086/)

## Thirty-eighth integration batch

- The release inventory matched all 31 first-party executable targets against the pinned CMake lists, including all 21 install targets. The core library has no clap dependency. The separate public launcher depends on clap and the core library.
- The final Linux staging check used the latest default launcher, BWA companion, and rebuilt default-range MPI companion. The packaged `.py` alias ran `--test --careful --trace-time` outside the checkout with an empty executable search path, producing all six expected assembly files and a nonempty trace. The default launcher has no dynamic MPI or Python dependency. A second run through the same staged launcher with two local Open MPI ranks passed and matched all eight pinned K21 files byte for byte.
- The Intel macOS cross-build linked both `spades` and `spades-bwa` as x86_64 Mach-O executables. Both listed only macOS system dynamic dependencies. The Intel and arm64 cross-builds used a static scratch zlib and produced launchers targeting macOS 13.0. No native macOS execution was performed.
- The offline notice stager collected 209 files for the reference Linux install and 205 for the Intel macOS cross-package without warnings. It retained vendored source notices, the resolved Cargo packages' notice files, and the build toolchain's Rust library notices. The supplemental archive records the five noodles crate revisions and the upstream notice provenance for Edlib, BooPHF, and CQF. The exact upstream revisions of the adapted Edlib and CQF imports are absent from the SPAdes import commits.

## Thirty-ninth integration batch

- The public clap command now accepts the native `-v` version flag alongside `--version` and the existing `-V` alias. Help lists `-v, --version`, and all three spellings print the release version.
- Restart now reuses a saved assembly scratch directory when its parent is the effective temporary root. The K33 restart and K21 simplification checkpoint restart succeeded with a relative replacement root containing `child/..` and the old root unavailable. Both matched all six final pinned Python/C++ files byte for byte. The substage still loaded from `OUT/K21/saves` and used the output directory's binary reads. An invalid replacement root returned 66 and preserved the workflow manifest.
- The final source audit traced candidate omissions from 159 C/C++ translation units and 423 first-party headers in the pinned build, together with 53 translation units declared by optional targets. It identified two production scaling differences in Rust. Binary read conversion is synchronous, and KMC multiplicity sorting stages one sample in memory. The audit also found a diagnostic display difference in PathRacer's logger metadata. It found no additional omitted graph algorithm or supported option in that closure.

## Fortieth integration batch

- Binary read conversion overlaps reading with writing when multiple threads are available. An ordered reader feeds two reusable buffers to the existing serializer. This preserves record order, offsets, statistics, and output rollback on a write failure. The implementation uses one reader per composite stream.
- KMC multiplicity counting now streams fixed-width records into a temporary file and sorts them through a writable mapping. Four KMC1 and KMC2 archive cases, including empty inputs and k=41 multiword records, matched pinned archives and abundance output byte for byte.
- A grouped optimized build linked all binaries with MPI enabled. Threaded binary conversion on 200,000 original E. coli read pairs matched all seven serial archive and metadata files byte for byte. A forced file size limit returned an error promptly and left both partial paired archive files empty. The bundled E. coli assembly at K21 with two local MPI ranks and two threads matched all eight previously pinned-verified assembly files.
- The release staging recipe now installs the native INFO and CFG templates and the positional SPAligner configuration. It documents the vendored HMMER build prerequisites and Linux dynamic dependencies. The latest staged SPAligner loaded its installed configuration with an empty executable search path and reproduced the fixture alignment byte for byte. The staged `spades.py` alias passed the bundled careful test with the default three k values and with K21 alone. The K21 run matched all six previously pinned-verified files byte for byte and wrote a valid 46-event trace. The package included 209 notice files.

## Forty-first integration batch

- The typed workflow API resolves relative option paths before it writes configuration or plans cleanup. Direct callers now get mismatch correction from `careful` when they leave the mismatch setting unset. Explicit mismatch settings keep precedence, and the assembly overlay still reflects `careful`.
- The grouped optimized library, CLI, and BWA build passed. An external Rust process with an empty executable search path stopped after assembly, resumed in-process through both polishing stages, and cleaned the work directories. With parent-relative output and scratch paths, it reproduced all six outputs of a fresh pinned K21 careful assembly byte for byte. The same process generated a third plan that retained the careful overlay and omitted polishing when explicitly disabled. The public K21 careful smoke check also reproduced all six pinned-verified files.

## Forty-second integration batch

- The Python install audit traced all eight supplementary scripts to their Rust stage actions. The Python pipeline and stage wrappers map to `Plan` and `Action` in `pipeline/spades.rs`. Local, MPI, and Slurm executors retain their module boundaries. The native launcher and library supply the functions of the Python bootstrap and vendored YAML parser. The installed alignment, parallel-launcher, and SAM utility modules have no upstream workflow callers or standalone entry points.
- Added the pinned `save_yaml` and `save_mpi_sh` export behavior. Four fresh exports and one config-only continuation matched command order, serial and MPI command selection, and MPI eligibility. The launcher generated them with an empty executable search path and without an MPI companion. The generated serial cluster script then ran in that environment and produced six files byte for byte equal to the pinned serial script.
- The grouped optimized build passed. Empty invocation displayed help and returned zero. Repeated `-k` validation rejected an earlier invalid value with status 2 and selected the last valid occurrence. Config-only replays matched pinned PHRED autodetection, preserved custom read buffers when the public option was zero, and kept frugal assembly for nonlocal executors.

## Forty-third integration batch

- The grouped optimized build restored the test check after correction for the bundled `--test --only-error-correction` combination. Rust matched the pinned status 255 and the missing-contigs diagnostic. All three corrected FASTQ payloads were byte-identical with an empty executable search path.
- The staged launcher and BWA companion passed the bundled K21 careful workflow with an empty executable search path outside the checkout. All six final files matched the pinned reference and the trace contained events.

## Forty-fourth integration batch

- On 750,000 original-quality S288c yeast pairs at K21 and K33, the full `--large-genome` run matched all three corrected FASTQs, the normalized corrected-dataset metadata, the K21 binary simplified contigs, and all 17 final or K33 sequence, graph, and path artifacts. Both implementations retained 746,547 pairs and 3,367 singles, changed 334,996 bases, and reported zero failed corrections. They produced 3,913 contigs, 3,881 scaffolds, and 33 GFA jumps. The latest threaded replay accepted the original pinned corrected dataset, matched all seven input archives and metadata files from the full Rust run, and reproduced all 17 final or K33 files. [Yeast sequencing experiment](https://www.ncbi.nlm.nih.gov/sra/SRX3228530%5Baccn%5D)
- Real metaplasmidSPAdes on 200,000 original-quality BMock12 pairs at K21 and K33 matched 60 of 61 artifacts byte for byte. The remaining diagnostic FASTA contained the same eight oriented sequences, edge IDs, component assignments, lengths, and coverages. Four records have different order and ordinal labels because the Rust diagnostic writes in edge-ID order. All seven candidate contigs and scaffolds matched, totaling 30,393 bases each. [BMock12 benchmark](https://www.nature.com/articles/s41597-019-0287-z)
- The positive metaviral comparison used 4,000 original-quality PhiX sequencing-control read pairs from SRR1333832. Both releases matched all 96 sequence, graph, and path artifacts, including one circular candidate emitted as a 5,419-base FASTA record. [PhiX sequencing project](https://www.ncbi.nlm.nih.gov/bioproject/251593)
- The positive rnaviral comparison used 4,000 natural MS2 RNA reads from SRR34534435. All 16 sequence, graph, and path artifacts matched byte for byte, including one 3,533-base contig and scaffold. [MS2 RNA sequencing study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12377776/)
- The corona custom-profile check on bundled E. coli matched both marker hits, a four-vertex domain graph with two edges, one 1,000-base candidate, 22 sequence or graph artifacts, and the two copies of the profile statistics byte for byte. A second positive control used the same real MS2 RNA reads and two MS2 markers. Both releases recovered both hits and a 3,533-base candidate, with all 24 sequence, graph, path, and statistics files byte-identical. The built-in corona profiles have a negative-control comparison. [MS2 RNA sequencing study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12377776/)

## Release time and peak RSS

Each pair uses release builds, the same data and thread count, and the indicated workflow phase. The measurements reflect shared Linux host load. CPU time is the sum of user and system time. Peak RSS is the GNU time high-water mark in MiB.

| Workload | Threads | Pinned wall | Rust wall | Pinned CPU s | Rust CPU s | Pinned peak RSS | Rust peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Yeast `--large-genome` assembly after correction, 750,000 original pairs | 2 | 6m29s | 6m03s | 649.4 | 663.1 | 1,255 | 1,188 |
| BMock12 metaSPAdes assembly, 200,000 pairs | 1 | 9m32s | 8m47s | 555.7 | 525.9 | 926 | 1,131 |
| BMock12 metaplasmidSPAdes assembly, 200,000 pairs, initial run | 1 | 6m04s | 14m38s | 361.4 | 470.0 | 925 | 927 |
| BMock12 metaplasmidSPAdes assembly, same-core traced replay | 1 | 6m54s | 8m29s | 384.7 | 403.6 | 926 | 929 |
| Yeast RNA assembly, 200,000 pairs | 1 | 4m21s | 4m14s | 256.3 | 259.1 | 842 | 867 |
| SD96 plasmid assembly, 300,000 pairs | 2 | 2m25s | 2m33s | 262.8 | 259.0 | 1,128 | 1,130 |
| Public IonHammer correction, 21,058 reads | 1 | 3m34s | 3m47s | Unrecorded | Unrecorded | 206 | 242 |
| ERR022075 biosynthetic assembly, 200,000 pairs | 1 | 2m38s | 2m34s | 150.4 | 153.8 | 534 | 537 |

- In the yeast assembly, Rust used 7% less wall time and 5% less peak RSS with 2% more CPU time. The full Rust yeast run took 37m59.83s and peaked at 1,169,316 KiB. An in-place scratch wrapper edit accidentally started a duplicate pinned correction after the original time limit. The duplicate was stopped before replacing the corrected reads, which were verified by checksum. The wrapper reopened the original timing and exit logs, so only the pinned post-correction assembly has a comparable timing.
- BMock12 metaSPAdes used 8% less wall time and 22% more peak RSS with matching artifacts. The IonHammer subset used 6% more wall time and 18% more peak RSS with identical corrected reads.
- The initial metaplasmid Rust run averaged 53% CPU compared with 99% for pinned SPAdes. Rust used 30% more accumulated CPU time and nearly the same peak RSS. Two builds overlapped Rust's K33 stage, and the timed process recorded 41,531 involuntary context switches versus 1,252 in the native run. Both completed all 17 cutoffs and agreed on the K21 handoff, the K33 pre-repeat-resolution graph, and all 501 insert-size histogram cells.
- The traced metaplasmid replay used the same single CPU core sequentially, with no overlapping builds. It reproduced every artifact after normalizing the component diagnostic order. Rust used about 5% more CPU time and 0.4% more RSS. The 95-second wall-time gap included 76 seconds of extra time off CPU. The main elapsed-time outlier in the trace was K33 graph mismatch correction at 161 seconds in Rust versus 78 in pinned SPAdes. Both implementations refreshed the index, normalized substitutions, collected candidates, mapped the eligible library, and applied one correction pass. The post-correction graph and FASTA matched byte for byte. The stage trace measures elapsed time and leaves the individual pre-mapping costs unresolved.

## Final build and package verification

- The pinned checkout remains clean at `76a8a75d7`, with its recorded fast-forward pull preceding the port. The final Cargo and CMake inventory agrees on all 31 first-party production and standalone diagnostic executables. The locked batched release build linked all 33 executables, counting the public clap launcher and vendored BWA companion. The Rust core library remains a separate Cargo target.
- The final Linux package staged the upstream-installed tools, launcher aliases, templates, and 209 notice files. Its compiled `spades.py` alias passed the careful K21 workflow outside the checkout with an empty executable search path and reproduced six pinned files and a valid trace. The same package passed the two-rank MPI run and reproduced eight pinned K21 files. The intermediate Python-driver replacement was rechecked against its archived pinned reference, and all six final files matched.
- The macOS launchers were cross-built for arm64 and x86_64. The live Slurm replay used two isolated compute-node processes on a single physical host. These checks cover linking on macOS and distributed execution within the available Linux host.

## Performance follow-up

- Recorded hardware cycle samples with `perf` on the single-thread BMock12 K33 metaplasmid iteration. Each executable starts from the same binary K21 handoff and original read pairs. The complete pre-change Rust profile attributed about 36% of sampled cycles to BooPHF lookup and construction, 6% to edge-index containment, and 4% to scalar sequence extraction. It accumulated 412.2 CPU seconds and 855.1 billion user-mode cycles.
- The optimization batch reuses substitution-map entries during normalization, computes orientation after the cached hash index is available, and validates edge positions with packed-word comparisons and one lookup. Packed read allocation and binary conversion avoid intermediate allocations and periodic buffered seeks. The k-mer splitter bulk-copies packed bucket words and runs single-worker rounds inline. Raw pair histograms retain their stored distance and merge weights in place, and the graph constructor processes disjoint path-extraction partitions in parallel and joins their outputs in reader order.
- IonHammer now processes subclusters directly at one thread and caches the invariant Boost gamma result for exact-zero count thresholds. The 21,058-read fixture previously launched about 4,166 scoped workers during this stage. The benchmark uses the same numerical thresholds for both executables.
- The batched release build linked all binaries with MPI enabled. An exhaustive scratch probe covered 288,015 packed sequence matches and negatives and checked view serialization. A separate microbenchmark on 409,600 mixed forward and reverse-complement lookups recorded 415 million user-mode cycles for scalar comparison and 87 million for packed comparison, including identical fixture setup. Both found 307,200 matches. The binary conversion probe matched all seven archive and metadata files and verified truncation under a forced write failure. Paired histogram tests covered raw and clustered merges, reverse and self-conjugate pairs, and byte-identical archive round trips. The two-thread public assembly and the two-rank MPI run each matched all eight checked pinned files.

| Profiled IonHammer, 21,058 reads, one thread | CPU seconds | User-mode cycles | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Pinned SPAdes | 98.8 | 191.9 billion | 5m33s | 207 MiB |
| Rust before changes | 95.1 | 183.2 billion | 4m59s | 239 MiB |
| Rust after changes | 69.6 | 129.1 billion | 3m39s | 239 MiB |

All three IonHammer runs produced identical corrected FASTA bytes. The patched build used about 30% less CPU time and 33% fewer cycles than pinned SPAdes, with 15% more peak RSS. The profiling runs used two logical CPUs on the same socket and each spent about one third of elapsed time on CPU. The positional Rust benchmark used YAML numbers for two thresholds that the pinned driver writes as quoted strings. The numerical settings were identical. The Boost long-double power helper dropped from 13.5% of Rust sampled cycles to 4.2%.

| Profiled BMock12 metaplasmid K33, 200,000 pairs, one thread | CPU seconds | User-mode cycles | Wall time | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Pinned SPAdes | 428.7 | 885.6 billion | 17m54s | 956 MiB |
| Rust before changes | 412.2 | 855.1 billion | 20m08s | 928 MiB |
| Rust after changes | 398.0 | 818.5 billion | 16m20s | 919 MiB |

The patched K33 iteration reproduced all 55 pre-change Rust sequence and graph artifacts byte for byte. It matched 54 pinned artifacts byte for byte and matched the remaining component diagnostic by oriented sequence, edge ID, and other metadata after normalizing its order and ordinal labels. Compared with pinned SPAdes, the patched run used 7.2% less CPU time, 7.6% fewer cycles, and 3.9% less peak RSS. The original and patched Rust runs used different cores on the same socket, with the original Rust and pinned C++ bound to the same core. Wall-clock times reflect shared host load.

Aligning cycle samples with stage traces places most of the Rust before-to-after savings in paired information counting and distance estimation. The patched build used about 414 billion cycles for graph construction versus 369 billion upstream. Faster gap closing, mismatch correction, and paired information counting offset the construction gap on this workload. The raw counters, profiles, and replay commands are in `/tmp/spades-perf-k33.NA2kBJ` and `/tmp/spades-perf-ion.gthxoG`.

## metaSPAdes memory follow-up

Replayed BMock12 with the same 200,000 original-quality read pairs, K21 and K33, and one thread. All 17 checked outputs matched pinned SPAdes byte for byte.

| Release build | Peak RSS | CPU seconds | Wall time | User-mode cycles | User-mode cache misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pinned SPAdes | 926 MiB | 652.8 | 14m39s | 1,663 billion | 5.49 billion |
| Rust before | 1,071 MiB | 578.8 | 18m22s | 1,460 billion | 4.82 billion |
| Rust after | 919 MiB | 474.5 | 12m36s | 1,271 billion | 4.16 billion |

Process RSS samples aligned with the stage traces show K33 extension-index construction falling from 921 MiB to 543 MiB after bounding owned k-mer read windows. The overall Rust peak remained in mismatch correction and fell by 152 MiB after also releasing the extension index, detached edge indexes, and packed build inputs at their last use. The runs overlapped on a shared host, so the timing and hardware counter differences are indicative. Raw samples, counters, and artifact comparisons are in `/tmp/spades-meta-rss.7qiL5z`.

## BMock12 one- and eight-thread benchmark

Compared consecutive release runs on the same 200,000 BMock12 read pairs with `--meta --only-assembler -k 21,33 -m 16 --trace-time`. One-thread runs used CPU 4. Eight-thread runs used physical cores 4–11 on the same socket. Each Rust baseline matched all 17 checked artifacts from the same-thread upstream run.

| Release build | Threads | Wall time | CPU seconds | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Pinned SPAdes | 1 | 7m33s | 450.8 | 926 MiB |
| Rust baseline | 1 | 7m12s | 431.8 | 919 MiB |
| Rust optimized | 1 | 6m21s | 380.4 | 923 MiB |
| Pinned SPAdes | 8 | 1m36s | 480.8 | 1,332 MiB |
| Rust baseline | 8 | 2m50s | 433.0 | 1,068 MiB |
| Rust optimized | 8 | 2m19s | 376.1 | 1,278 MiB |

The baseline sped up 2.5× from one to eight threads, compared with 4.7× for upstream. At eight threads the three K33 gap-closer stages took 48.4 seconds in Rust and 11.3 seconds upstream. Their nested Rust read mapping already took less time. Direct edge-index refill still packs its inputs and fills its positions serially, and the BooPHF bridge compiles without OpenMP. Graph construction and mismatch correction account for further portions of the elapsed-time gap.

The optimization batch clears canonical masks in one orientation, adds a CPU-dispatched POPCNT lookup for BooPHF on x86-64, verifies reverse edge lookups against the stored sequence, reuses bounded local single-lane paired mappings, and reduces allocations in bounded path search. All 17 optimized artifacts matched both upstream and the frozen Rust baseline at each thread count. The K21 binary contigs matched frozen Rust, and the K33 library metadata including insert-size histograms matched upstream after normalizing paths. The one-thread trace recorded four cached passes at 0.35 seconds total, and the two K33 paired-counting stages fell from 64.5 to 32.7 seconds combined. The batch reduced user-mode cycles by 12% at one thread and 10% at eight threads. These results measure the batch on the shared Linux host.

Repeated both eight-thread Rust builds with per-process RSS sampling. The baseline took 2m28s, 389.9 CPU seconds, and 1,285 MiB peak RSS. The optimized run took 2m32s, 393.2 CPU seconds, and 1,278 MiB. Both peaks occurred in K33 mismatch correction and both runs matched the 17 pinned artifacts. The initial eight-thread speed and memory deltas varied on replay. The remaining scaling gap is concentrated in stages that rebuild edge indexes, especially gap closing.

The replay command, GNU time and `perf stat` logs, stage traces, and comparisons are in `/tmp/spades-bmock12-thread-bench.zHc96L`.

## Restore upstream parallel assembly work

Restored parallel graph k-mer packing, BooPHF bitmap construction, position filling, extension-mask clearing, perfect-loop candidate scanning, and gap candidate preparation. Linux GNU builds use GCC's OpenMP runtime when available. BooPHF collects its bounded fast-mode records in parallel, restores input order after the barrier, and inserts into the final map in order. Position updates use disjoint locked slices of the compact index and preserve duplicate-slot removal. Construction also fills both sides of each conjugate edge pair in a single coverage walk.

| BMock12 release, eight physical cores | Wall time | CPU seconds | Peak RSS |
| --- | ---: | ---: | ---: |
| Pinned SPAdes, earlier run | 1m36s | 480.8 | 1,332 MiB |
| Pinned SPAdes, refreshed run | 1m52s | 481.4 | 1,332 MiB |
| Rust, initial parallel batch | 1m48s | 430.5 | 1,137 MiB |
| Rust, final parallel batch | 1m31s | 404.5 | 1,132 MiB |

The final Rust run reproduced all 17 BMock12 artifacts byte for byte, matched the K21 binary contigs from the preceding Rust build, and matched upstream K33 library metadata including insert-size histograms after normalizing paths. K33 gap closing dropped from 37.1–41.9 seconds before restoring parallelism to 14.4 seconds. The five direct perfect-hash builds dropped from 15.8 seconds in the initial parallel batch to 7.2 seconds in the final batch. The C++ probe compared serialized one- and eight-thread hash indexes and queried mixed hits and misses, including duplicate keys and fast-mode overflow. The benchmark logs are under `parallel-8`, `pinned-current-8`, and `parallel-final-8` in the same scratch directory.

## Optional polishing aligners

Ran `spades corrector-core` with the same E. coli isolate assembly as reference and the same 200,000 ERR022075 read pairs. The timings include index construction, mapping, and correction with `mapped_squared`. All runs used the same eight-core CPU affinity and the configured thread count below. These are single-run measurements of the polishing stage.

| Aligner | 1 thread wall | 1 thread peak RSS | 8 threads wall | 8 threads peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Bundled BWA | 62.3 s | 140 MiB | 19.9 s | 363 MiB |
| minibwa | 39.0 s | 267 MiB | 11.8 s | 271 MiB |
| BWA-MEM2 | 66.7 s | 310 MiB | 22.3 s | 939 MiB |

Each aligner's corrected FASTA was byte-identical across its two runs. The FASTA differed across aligners. The optional backends filter supplementary and secondary SAM records and validate mate names before splitting pairs. The bundled BWA path retains the pinned upstream pairing behavior.

## Edlib

The [Edlib subcrate](rust/edlib) replaces the C++ dependency in sequence tools
and preserves the SPAdes-specific extended prefix scores and exact global
traceback order. The pinned C++ reference matched all 25,959 differential
cases. The corpus covered cutoff failures, dynamic bounds, the 64-bit block
boundaries, padded prefix endpoints, and Hirschberg reconstruction. Independent
CIGAR replay checked 4,305 paths. The library compiled for macOS ARM64, Windows
GNU x86-64, and WebAssembly.

Single-core timings use pinned C++ compiled with `-O3` and the optimized Rust
build with debug assertions enabled. Both harnesses preloaded pairs of
8,192-base sequences with 120 attempted edits per pair. CPU times are
medians from three runs. Peak RSS includes each harness and its input data.

| Global task | C++ user CPU | Rust user CPU | C++ peak RSS | Rust peak RSS |
| --- | ---: | ---: | ---: | ---: |
| Distance, 2,560 alignments | 2.31 s | 2.16 s | 6.25 MiB | 4.06 MiB |
| Path, 640 alignments | 3.58 s | 3.16 s | 7.19 MiB | 4.38 MiB |

SPAligner produced identical GPA output for 128 PacBio HiFi reads on the
E. coli isolate graph. An eight-thread run pinned to the same eight CPUs took
41.6 s with C++ Edlib and 41.7 s with Rust Edlib. User CPU fell from 41.3 s to
39.0 s and peak RSS fell from 71.7 MiB to 70.3 MiB. Cycle profiles traced the
initial slowdown to the semi-global band update. Inlining that update and
moving endpoint buffers into the caller recovered the time.

The hybrid E. coli fixture matched pinned upstream byte for byte at one and
eight threads across ten artifacts, including the assembly graphs, FASTA
outputs, gap records, and long-read paths.

## BooPHF, GQF, coverage math, SPOA, and SSW

- BooPHF matched native checkpoint bytes across 13 case families, including
  fast-mode overflow and final-map collisions. The packed XXH3 replay also
  matched 16,384 member and 4,096 nonmember lookups. Reusing the worker team
  brought the eight-thread 768,000-key benchmark from 0.494 s to 0.286 s per
  four builds. Pinned C++ took 0.239 s. Peak RSS was 15.1 MiB for Rust and
  16.3 MiB for C++. [Source mapping](rust/boophf/SOURCES.md)
- GQF matched 108,397 native operation results and all 71 checkpoint archives
  over remainder widths 2–56. Separate probes checked removals and writable
  native-format mapped archives. Direct byte and word slot access brought
  the dense 4.2-million-slot benchmarks to 2.825 s for 8-bit slots and 3.060 s
  for packed 7-bit slots. Pinned C took 3.070 s and 3.065 s, with the same
  peak RSS. [Source mapping](rust/gqf/SOURCE.md)
- Nelder–Mead matched pinned NLopt bit for bit across 89 cases and 11,776
  objective evaluations, including evaluation order and stopping decisions.
  The Boost.Math coverage probes found differences of up to 1 ULP in zeta
  and 5 ULP in the skew-normal PDF. The hybrid fixture retained identical
  genomic-info checkpoints while its single-thread coverage stage dropped
  from 30.2 s to 10.0 s. The IonHammer replay on 21,058 real Ion Torrent reads
  reproduced the corrected FASTA and normalized dataset metadata.
  [Source mapping](rust/coverage-math/SOURCES.md)
- The standard pinned SPOA build and `spoars` 0.1.4 matched per-read scores
  and traceback, raw consensus, column coverage, and end trimming on 31,614
  ordered inputs. An explicitly SSE4.1-enabled build of the older native
  source differed on 67 of 374 default-scoring trimmed consensuses. The
  difference comes from the corrected convex gap traceback stopping rule in
  SPOA 4.1.5. The hybrid E. coli fixture matched 11 artifacts at one and eight
  threads, including genomic-info checkpoints, gap records, and long-read paths.
  [SPOA 4.1.5 release](https://github.com/rvaser/spoa/releases/tag/4.1.5)
- SSW matched native scores, endpoints, and CIGARs in 17,558 comparisons,
  including real-contig slices and saturation cases. On the contig-derived
  timing workload the final Rust median was 1.619 s for 9,216 comparisons.
  Pinned C++ took 1.622 s. [Source mapping](rust/ssw/SOURCES.md)

The yeast RNA fixture and the E. coli isolate restart fixture matched all 17
golden outputs in total. The four new subcrates checked for macOS ARM64,
Windows GNU x86-64, and WebAssembly. The default Linux executable links BWA, zlib, and HMMER/Easel.

The final eight-thread BMock12 run matched all 17 files against both pinned
SPAdes and the pre-port Rust build. On the shared host, the pre-port and final
runs took 191.6 s and 192.9 s wall, used 618.5 s and 594.1 s user CPU, and
peaked at 1,133 MiB and 1,140 MiB RSS, respectively. User-mode cycles fell
from 1.497 trillion to 1.414 trillion. The benchmark and stage traces are in
`/tmp/spades-spoars.dokg2c`.

## BooPHF fixed-width hashing and optimization audit

The eight-thread BMock12 trace recorded five direct edge-index perfect-hash
builds at K33, totaling 17.2 s. K21 and K33 also use BooPHF in segmented
index construction. Edge mapping repeatedly queries these indexes.

A fresh replay of the packed-key benchmark put the existing Rust builder
and the native OpenMP builder within run-to-run variation at eight threads.
Specializing XXH3-128 for the 8- and 16-byte records used by SPAdes reduced
median build time by about 10% and user CPU by 16–18% in alternating
eight-thread runs. Peak RSS stayed within 160 KiB of the previous Rust
build. The dispatch occurs once per build. Checkpoint bytes matched the native builder
on both 768,000-key samples drawn from the BMock12 graph, across one- and
eight-thread runs. Each sample mapped all 768,000 members to unique slots and
matched 4,096 additional lookup results. [SPAdes adapter](rust/spades-core/src/common/kmer_index/kmer_mph/boophf.rs)

The release replay matched all 17 BMock12 artifacts. The five direct K33
builds took 11.9 s in the follow-up, after 17.2 s in the earlier run. The two
whole-assembly runs took 137.0 s and 192.9 s, respectively, on the shared
host. Use the alternating packed-key trials to estimate the effect of the
hash specialization.

The read-only audits identified these opportunities for separate benchmarks.

| Path | Candidate | Parity check |
| --- | --- | --- |
| BayesHammer and GQF | Share an immutable view of the completed solid-k-mer filter during parallel splitting. Current lookups acquire its mutex. | Corrected reads and count checkpoints at one and eight threads. [Filter handoff](rust/spades-core/src/projects/hammer/kmer_data.rs) |
| Coverage fit | Hoist fixed mixture weights and scales per objective evaluation. Share the identical powered boundary between adjacent coverage bins. | Objective evaluations and genomic-info checkpoint bytes. [Coverage model](rust/spades-core/src/common/modules/coverage_model/kmer_coverage_model.rs) |
| Read mapping | Defer updating the packed k-mer while graph threading succeeds. Reconstruct the window on index fallback. | Mapping paths and BMock12 artifacts. [Sequence mapper](rust/spades-core/src/common/alignment/sequence_mapper.rs) |
| Edlib and gap search | Reuse a prepared query profile for repeated graph-edge intervals within a gap search. | Extended endpoint order, scores, GPA output, and gap records. [Gap search](rust/spades-core/src/common/alignment/pacbio/gap_dijkstra.rs) |
| FASTQ ingestion | Reuse the record buffers as well as the batch allocation. | Binary read archives, quality conversion, and peak RSS. [Read feeder](rust/spades-core/src/common/io/reads/async_read_stream.rs) |
| SPOA | Compute trim bounds across all retained variants, then materialize only the capped consensus inputs in order. | Exact input sequences, consensus, and coverage. [Gap consensus](rust/spades-core/src/projects/spades/hybrid_gap_closer.rs) |
| SSW | Build the word profile only after byte-score saturation and bypass both profiles on a full exact match. | Exact scores, positions, and CIGARs in the existing differential corpus. [SSW setup](rust/ssw/src/ssw.rs) |
| minibwa polishing | Pass typed alignments in process to avoid writing and rereading intermediate SAM. | Mate and primary-alignment selection, corrected FASTA, and peak RSS. [Alignment output](rust/spades-core/src/common/alignment/minibwa.rs) |

## Coverage fitting, alignment setup, and BayesHammer CQF follow-up

- Coverage fitting prepares the fixed mixture terms once per parameter vector
  and shares the powered boundary between adjacent error bins. A replay of
  the saved hybrid histogram matched all 26,058 optimizer evaluations and the
  final fit bit for bit. An isolated counter pair used 4.9% fewer cycles for
  the full fit, with a 32.4% reduction in the E-step loop. Full-fit wall
  timings varied on the shared host.
- The E. coli hybrid replay matched all 11 artifacts at both one and eight
  threads. This includes the saved coverage parameters, gap records,
  long-read paths, and assembly. In the paired traces, the coverage stage
  took 8.95 s and 8.78 s at one thread and 8.64 s and 7.82 s at eight
  threads, before and after the batch, respectively.
- SPOA preparation measures the trim bounds across all retained variants
  and materializes only the capped ASCII input list in the same order as
  before. An isolated test matched 192 groups with mixed lengths and
  orientations, including groups where later reads determine the trim bounds.
  Preparation median user CPU fell from 1.95 s to 0.30 s over 2,880 groups
  per run. These figures measure preparation separately from consensus.
- SSW bypasses profile construction on a full exact match and builds the
  forward word profile only on byte saturation. All 17,558 pinned
  comparisons had exact score, endpoint, and CIGAR parity, and 24 empty
  cases retained their prior behavior. Exact-match median user CPU fell
  from 4.67 s to 1.63 s. The mixed contig timing was approximately level.
  The byte-fit near-match replay ran slower in several trials, with the
  profile dominated by the same banded traceback as before.
- BayesHammer batches capped updates in a fixed-size stack buffer, then moves
  the completed filter into an immutable view for the parallel splitter.
  The prototype used 24,000 original E. coli reads and 3.72 million k-mer
  events. Median counting time fell from 1.179 to 1.122 s at one thread and
  from 2.807 to 1.167 s at eight. Counts and packed filter blocks matched,
  and forced overflow still disabled filtering. An isolated API replay
  checked counts and freeze behavior with and without capacity overflow.

The BMock12 correction replay used 200,000 paired reads, singleton filtering,
and eight threads on the same CPUs. K-mer indexing took 158.05 s in the
baseline, 113.61 s with immutable lookups, and 64.33 s with batched updates
and immutable lookups. Total wall time fell from 270.72 s to 168.64 s, user
CPU from 728.70 s to 463.80 s, and peak RSS from 1,123,032 KiB to 1,122,600 KiB.

All five corrected FASTQs and the pre-cluster index matched byte for byte.
Corrected dataset metadata matched after normalizing paths. The 22,384,677
Hamming clusters had identical member sets. Later debug checkpoints varied
in Hamming cluster serialization order and the low bits of `total_qual`,
which multiplies `f32` values in worker lock order. In the final comparison,
19,640 of 22,777,116 records had a `total_qual` difference of at most 6 ULP.
Key/index tables, counts, flags, and packed qualities matched.

## In-process local stages and Rust HMMER/Easel

- The bundled workflow produced eight byte-identical assembly artifacts. The Linux trace had one launcher invocation and zero child executable invocations, down from four child stage invocations. It showed no writes to the process address-space or descriptor limits. An embedded caller completed two concurrent runs with independently captured logs and preserved host limits. The pinned real E. coli isolate restart fixture matched all nine artifacts across stop at K21 and continue at K33.
- The Rust HMMER and Easel implementations preserve the pinned PathRacer log-sum initialization sequence and restore caller floating-point control settings. Loaded protein and DNA models matched the pinned native node-by-node transition and emission values and alphabet tables bit for bit. Across 840 standard matcher comparisons, hit selection, scores, flags, and 830 domain records matched. The format checks covered HMMER2, HMMER3 legacy and current versions, pressed models, and mixed protein and DNA model files.
- PathRacer reproduced all 27 checked artifacts across frameshift, nucleotide, and protein workflows, including a FASTA-built model and event archive replay. The positive BGC replay on 200,000 ERR022075 read pairs matched 68 preliminary and 56 final model hits, all 35 candidate GFAs, cluster FASTAs, and HMM statistics. The restricted graph matched after normalizing allocator-derived labels, and all 56 restricted contig sequences matched in output order.

## In-process polishing

BWA, BWA-MEM2, and minibwa use the typed `PolishingIndex` library API for index
construction and mapping. Each assembly reference is loaded once for all of
its read libraries. Legacy BWA calls the pinned C kernels through a typed
bridge. BWA-MEM2 keeps index construction files in private scratch, and minibwa
keeps its index in memory. The standalone aligner subcommands remain available.

The bundled careful workflow reproduced eight prior artifacts per aligner.
Linux traces showed zero child executable invocations for all three and no
changes to the host address-space or descriptor limits. An older BWA-MEM2
checkpoint continued through both polishing stages and produced the same
contig and scaffold FASTAs as a fresh run. The library probe reused a loaded
index across mappings with two thread budgets and returned an error for a
missing read file for each backend. Direct SAM comparisons covered single-end,
paired, and interlaced gzip inputs using real E. coli reads. Alignment records
and reference headers matched the prior implementation. The library SAM
headers omit the command line.

The 200,000-pair ERR022075 comparison used the same reference, CPU affinity,
thread count, and correction strategy as the previous subprocess workflow.
Every corrected FASTA matched its own backend's previous output byte for
byte. Wall time and peak resident memory cover indexing, alignment, and
correction. The old workflow's reported peak can include a child process.

| Aligner | Threads | Wall before → in process | Peak RSS before → in process |
| --- | ---: | ---: | ---: |
| BWA | 1 | 34.87–35.03 s → 35.23–37.07 s | 139–140 → 141 MiB |
| BWA | 8 | 13.47 → 10.09 s | 364 → 349 MiB |
| minibwa | 1 | 21.44 → 19.76 s | 266 → 264 MiB |
| minibwa | 8 | 8.31 → 6.21 s | 270 → 289 MiB |
| BWA-MEM2 | 1 | 33.79 → 32.52 s | 315 → 218 MiB |
| BWA-MEM2 | 8 | 10.84 → 9.89 s | 939 → 941 MiB |

The BWA row at one thread is the range of two runs per version. The other
rows report a single run per version. The workspace linked the launcher with
all three backends on Linux and cross-linked it for Windows GNU x86-64 and
macOS ARM64. The build matrix now includes the optional backends.

## Minibwa default and optional legacy BWA

The default build uses minibwa for BWA-based graph mapping and polishing.
The `legacy-bwa` build preserves the pinned MEM1 graph mapper, default
polisher, and standalone `spades bwa` command. The default executable has
no legacy BWA symbols or system zlib dependency.

The bundled careful workflow and polishing of 2,048 real ERR022075 pairs
matched the previous explicit minibwa path. Direct graph mapping of forward
and reverse exact reads matched the legacy control. The hybrid gap fixture
closed a 130-base short-read gap at 1 and 8 threads and matched all nine
checked legacy artifacts. On the real E. coli graph and 2,048 ERR022075 pairs,
minibwa emitted 763 paired link rows and legacy BWA emitted 772. Each backend
was deterministic across the two thread counts in this fixture.

| Graph mapping, including index construction | Legacy wall time | Minibwa wall time | Legacy peak RSS | Minibwa peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 1 thread | 2.75 s | 1.04 s | 58.1 MiB | 61.3 MiB |
| 8 threads | 2.73 s | 0.93 s | 57.8 MiB | 60.9 MiB |

The pinned-output real-data CI job builds with `legacy-bwa`.
The compatibility build also matched the previous legacy paired-link table
on the real fixture and all nine hybrid artifacts at both thread counts.
The default launcher passed compile checks for macOS ARM64 and Windows GNU
x86-64.

## Real-data backend comparison

The comparisons use launcher revision `6f36c4d` for both backends and
the same read prefixes, options, and CPU affinity within each dataset and
thread count. Wall time and peak RSS are single runs on a shared host.
Use `--graph-aligner` and `--polishing-aligner` to choose independently.
The legacy backend requires `legacy-bwa`.

- **E. coli careful assembly** used 200,000 original-quality ERR022075
  pairs with K21 and K33. At both thread counts the topology, paths, and
  pre-polish FASTAs matched exactly. Polished output kept 1,637 contigs
  and 1,274 scaffolds for both backends. Minibwa changed 106 contig
  sequences and 173 scaffold sequences relative to legacy BWA. Contig
  and scaffold N50 were unchanged at 13,043 and 24,356 bases. The
  polished scaffolds had 350 gap runs with minibwa and 354 with BWA,
  down from 363 before polishing.
- **BMock12 metaSPAdes** used 200,000 original-quality SRR8073716 pairs
  and K21 and K33. Both builds matched all 17 checked pinned assembly
  artifacts at one and eight threads. This workload used the same short-read
  graph mapping path in both builds.
- **Positive hybrid assembly** recovered the historical 1,165 short
  read pairs with a controlled gap and nine HiFi reads from public
  SRR10971019. At both thread counts, minibwa retained seven of legacy
  BWA’s eight gap candidates and produced the same 1,000-base contig.
  All eight checked final assembly, graph, and path artifacts matched.
  A second comparison with 1,167 short-read pairs and 20 unmodified HiFi
  reads recovered the same closure and matched the eight final
  artifacts. Minibwa retained 16 of the 20 legacy candidates in that
  comparison. [PacBio experiment](https://www.ncbi.nlm.nih.gov/sra/SRX7636524)

| Fixture | Threads | Legacy BWA wall / peak RSS | Minibwa wall / peak RSS |
| --- | ---: | ---: | ---: |
| E. coli careful | 1 | 410.91 s / 556 MiB | 354.88 s / 597 MiB |
| E. coli careful | 8 | 103.68 s / 877 MiB | 90.24 s / 837 MiB |
| BMock12 metaSPAdes | 1 | 407.12 s / 963 MiB | 433.09 s / 964 MiB |
| BMock12 metaSPAdes | 8 | 89.33 s / 1,267 MiB | 94.25 s / 1,455 MiB |
| Positive hybrid, 20 HiFi reads | 1 | 2.01 s / 47 MiB | 2.03 s / 48 MiB |
| Positive hybrid, 20 HiFi reads | 8 | 2.22 s / 161 MiB | 2.14 s / 170 MiB |

For reproducing upstream mapping or exact polished sequence output, select
legacy BWA in the applicable stage. The E. coli and hybrid comparisons show
that minibwa can change selected alignments without changing assembly topology
or preventing the tested hybrid gap closure. The lack of a speedup on BMock12
and the higher peak RSS there place limits on generalizing the E. coli timing.

The real-data CI comparison checks an additional two-thread assembly-only
careful run. Its two graphs and both pre-polish FASTAs matched byte for byte
in the local run. Both backends completed polishing with 981 contigs and 669
scaffolds. The separate legacy parity checks matched all eight pinned yeast
RNA artifacts and nine pinned E. coli restart artifacts.

## Public short-read assembly API

The isolate and metaSPAdes assembly-only API takes paired FASTQ paths or a
one-shot batched read source. Custom reads use the existing packed binary
streams. Simplified contigs pass from one k-mer iteration to the next in
memory. The caller can own the final contigs and scaffolds or receive
borrowed records on its own thread. Internal files stay in a private
scratch directory that is cleaned up on completion and ordinary errors.

Paired FASTQ and custom batches reproduced all 981 contigs and 669
scaffolds byte for byte against the minibwa CLI on 200,000 ERR022075 pairs
at K21 and K33. The bundled metaSPAdes case also matched the CLI. Focused
probes verified options validation before consuming custom reads, typed
input and output errors, scratch cleanup, and preservation of the
host process memory and descriptor limits.

| Threads | CLI wall / peak RSS | File-backed owned API wall / peak RSS |
| --- | ---: | ---: |
| 1 | 99.60 s / 592 MiB | 99.71 s / 587 MiB |
| 8 | 27.30 s / 912 MiB | 26.81 s / 678 MiB |

The one-thread runs were sequential on the same core. The CLI writes
additional products. [Library usage](LIBRARY_API.md)
