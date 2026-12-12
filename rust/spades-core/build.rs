use std::env;
use std::ffi::{OsStr, OsString};
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::Command;

fn main() {
    build_kmer_bounds();
    let upstream = Path::new("../../spades/ext");
    let source = upstream.join("src/edlib/edlib.cpp");
    let include = upstream.join("include");
    let header = include.join("edlib/edlib.h");
    let boophf = Path::new("native/boophf.cpp");
    println!("cargo:rerun-if-changed={}", source.display());
    println!("cargo:rerun-if-changed={}", header.display());
    println!("cargo:rerun-if-changed={}", boophf.display());
    println!(
        "cargo:rerun-if-changed={}",
        include.join("boomphf/BooPHF.h").display()
    );
    println!(
        "cargo:rerun-if-changed={}",
        include.join("xxh/xxhash.h").display()
    );

    let out_dir = env::var_os("OUT_DIR").expect("Cargo provides OUT_DIR");
    let out_dir = Path::new(&out_dir);
    stage_boophf_header(&include, out_dir);

    let mut native = cc::Build::new();
    native.cpp(true).std("c++17");
    let compiler = native.get_compiler();
    if compiler.is_like_msvc() {
        native.include(out_dir).include(&include);
    } else {
        native
            .flag("-isystem")
            .flag(out_dir.as_os_str())
            .flag("-isystem")
            .flag(include.as_os_str());
    }
    let openmp_runtime = gcc_openmp_runtime(&compiler);
    if openmp_runtime.is_some() {
        native.flag("-fopenmp");
    }
    native
        .file(source)
        .file(boophf)
        .flag_if_supported("-Wno-unknown-pragmas")
        .compile("spades_native_algorithms");
    if let Some(directory) = openmp_runtime {
        println!("cargo:rustc-link-search=native={}", directory.display());
        println!("cargo:rustc-link-lib=gomp");
    }

    build_gqf(upstream, &include);
    build_nlopt(upstream, &include);
    build_bwa(upstream, &include);
    build_spoa(upstream);
    build_ssw(upstream, &include);
    build_hmmer(upstream);
    if env::var_os("CARGO_FEATURE_MPI").is_some() {
        build_mpi();
    }
    println!("cargo:rustc-link-lib=m");
}

fn gcc_openmp_runtime(compiler: &cc::Tool) -> Option<std::path::PathBuf> {
    if !compiler.is_like_gnu()
        || env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("linux")
        || env::var("CARGO_CFG_TARGET_ENV").as_deref() != Ok("gnu")
    {
        return None;
    }
    let output = compiler
        .to_command()
        .arg("-print-file-name=libgomp.so")
        .output()
        .ok()?;
    if !output.status.success() {
        return None;
    }
    let filename = String::from_utf8_lossy(&output.stdout);
    let library = Path::new(filename.trim());
    (library.is_absolute() && library.is_file()).then(|| {
        library
            .parent()
            .expect("GCC OpenMP runtime directory")
            .to_owned()
    })
}

fn stage_boophf_header(include: &Path, out_dir: &Path) {
    let relative_path = Path::new("boomphf/BooPHF.h");
    let source = fs::read_to_string(include.join(relative_path))
        .expect("read pinned BooPHF header")
        .replace("\r\n", "\n");

    // Keep the lookup rank calculation shared with the pinned portable method.
    let rank_start = "    uint64_t rank(uint64_t pos) const {";
    let rank = source
        .split_once(rank_start)
        .and_then(|(_, tail)| tail.split_once("    void save("))
        .map(|(body, _)| format!("{rank_start}{body}"))
        .expect("find pinned BooPHF rank method");
    assert_eq!(rank.matches("popcount_64(").count(), 2);
    let rank_popcnt = rank
        .replace(
            rank_start,
            "    __attribute__((target(\"popcnt\"), always_inline))\n    inline uint64_t rank_popcnt(uint64_t pos) const {",
        )
        .replace("popcount_64(", "__builtin_popcountll(");

    let lookup_start =
        "    template<class elem_t>\n    uint64_t lookup(const elem_t &elem) const {";
    let lookup = source
        .split_once(lookup_start)
        .and_then(|(_, tail)| tail.split_once("    uint64_t size() const {"))
        .map(|(body, _)| format!("{lookup_start}{body}"))
        .expect("find pinned BooPHF lookup method");
    assert_eq!(lookup.matches(".bitset.rank(").count(), 1);
    let lookup_popcnt = lookup
        .replace(
            lookup_start,
            "    template<class elem_t>\n    __attribute__((target(\"popcnt\"), noinline))\n    uint64_t lookup_popcnt(const elem_t &elem) const {",
        )
        .replace(".bitset.rank(", ".bitset.rank_popcnt(");

    // Keep fast-mode capture and final-map insertion in input order so the
    // final hash slots and serialized index match a single-threaded build.
    let scan_start =
        "        if (_fastmode && level > _fastModeLevel) {\n#           pragma omp parallel for";
    let (prefix, scan) = source
        .split_once(scan_start)
        .expect("find pinned parallel BooPHF scan");
    let (_, suffix) = scan
        .split_once("        if (_fastmode && level == _fastModeLevel)")
        .expect("find pinned BooPHF scan end");
    let scan = r#"        struct Capture {
            std::pair<size_t, size_t> position;
            internal_hash_t hash;
        };
        bool parallel = nthreads > 1 && level != _nb_levels - 1;
        std::vector<Capture> captured;
        if (parallel && _fastmode && level == _fastModeLevel) {
            try {
                captured.resize(setLevelFastmode.size());
            } catch (const std::bad_alloc &) {
                parallel = false;
            }
        }
        auto for_each = [&](size_t size, const auto &visit) {
            if (parallel) {
#               pragma omp parallel for num_threads(nthreads)
                for (size_t i = 0; i < size; ++i)
                    visit(i);
            } else {
                for (size_t i = 0; i < size; ++i)
                    visit(i);
            }
        };
        if (parallel && _fastmode && level == _fastModeLevel) {
            for_each(ranges.size(), [&](size_t i) {
                size_t offset = 0;
                for (const auto &entry : ranges[i]) {
                    const auto position = std::make_pair(i, offset++);
                    const auto hash = _hasher.hashpair128(entry);
                    unsigned found_level;
                    const auto level_hash = getLevel(hash, &found_level, level);
                    if (found_level != level)
                        continue;
                    const auto slot = __sync_fetch_and_add(&_idxLevelsetLevelFastmode, 1);
                    if (slot < captured.size())
                        captured[slot] = {position, hash};
                    insertIntoLevel(level_hash, level, collisions);
                }
            });
            if (_idxLevelsetLevelFastmode > captured.size()) {
                _fastmode = false;
                return;
            }
            captured.resize(_idxLevelsetLevelFastmode);
            std::sort(captured.begin(), captured.end(), [](const Capture &lhs, const Capture &rhs) {
                return lhs.position < rhs.position;
            });
            setLevelFastmode.resize(captured.size());
            for (size_t i = 0; i < captured.size(); ++i)
                setLevelFastmode[i] = captured[i].hash;
            return;
        }
        if (_fastmode && level > _fastModeLevel) {
            for_each(setLevelFastmode.size(), [&](size_t i) {
                processHash(_hasher.hashpair128(setLevelFastmode[i]), level, collisions);
            });
        } else {
            for_each(ranges.size(), [&](size_t i) {
                for (const auto &entry : ranges[i])
                    processHash(_hasher.hashpair128(entry), level, collisions);
            });
        }

        if (_fastmode && level == _fastModeLevel)"#;
    let source = format!("{prefix}{scan}{suffix}")
        .replacen(
            &rank,
            &format!("{rank}#ifdef SPADES_BOOPHF_POPCNT\n{rank_popcnt}#endif\n\n"),
            1,
        )
        .replacen(
            &lookup,
            &format!("{lookup}#ifdef SPADES_BOOPHF_POPCNT\n{lookup_popcnt}#endif\n\n"),
            1,
        );
    let destination = out_dir.join(relative_path);
    fs::create_dir_all(destination.parent().expect("BooPHF header directory"))
        .expect("create and stage BooPHF header directory");
    let target_guard = "#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(_MSC_VER)\n#define SPADES_BOOPHF_POPCNT\n#endif\n";
    fs::write(destination, format!("{target_guard}{source}")).expect("stage BooPHF header");
}

fn build_kmer_bounds() {
    let min = configured_kmer_bound("SPADES_MIN_K", 1);
    let max = configured_kmer_bound("SPADES_MAX_K", 128);
    assert!(
        min > 0 && min < max,
        "expected 0 < SPADES_MIN_K < SPADES_MAX_K"
    );

    let directory = env::var_os("OUT_DIR").expect("Cargo provides OUT_DIR");
    let out = Path::new(&directory);
    fs::write(
        out.join("k_range.rs"),
        format!(
            "/// Inclusive lower bound on the graph k-mer length.\n\
             pub const MIN_K: usize = {min};\n\
             /// Exclusive upper bound on the graph k-mer length.\n\
             pub const MAX_K: usize = {max};\n"
        ),
    )
    .expect("write native k-mer bounds");

    // seq_common uses u64 words containing two bits per nucleotide. The
    // substitution map has one specialization per active width, up to MAX_TS.
    let max_words = max.div_ceil(u64::BITS as usize / 2);
    let mut dispatch = String::from("match word_count {\n");
    for words in 0..=max_words {
        writeln!(
            dispatch,
            "    {words} => Box::new(WordMap::<{words}>::default()),"
        )
        .expect("write match arm");
    }
    dispatch.push_str("    _ => unreachable!(\"unsupported k-mer word count\"),\n}\n");
    fs::write(out.join("kmer_map_dispatch.rs"), dispatch).expect("write k-mer map dispatch");
}

fn configured_kmer_bound(name: &str, default: usize) -> usize {
    println!("cargo:rerun-if-env-changed={name}");
    match env::var(name) {
        Ok(value) => value
            .parse::<u32>()
            .unwrap_or_else(|_| panic!("{name} must be an unsigned 32-bit integer"))
            as usize,
        Err(env::VarError::NotPresent) => default,
        Err(error) => panic!("cannot read {name}: {error}"),
    }
}

fn build_mpi() {
    let bridge = Path::new("native/mpi.c");
    println!("cargo:rerun-if-changed={}", bridge.display());
    println!("cargo:rerun-if-env-changed=MPICC");
    let compiler = env::var_os("MPICC").unwrap_or_else(|| "mpicc".into());
    let flags = Command::new(&compiler)
        .arg("-show")
        .output()
        .expect("the mpi feature requires an MPI C compiler wrapper (MPICC or mpicc)");
    assert!(
        flags.status.success(),
        "MPI C compiler wrapper could not report its link flags"
    );
    let flags =
        String::from_utf8(flags.stdout).expect("MPI compiler wrapper emitted non-UTF-8 flags");

    cc::Build::new()
        .compiler(&compiler)
        .file(bridge)
        .compile("spades_mpi_bridge");

    for flag in flags.split_ascii_whitespace() {
        if let Some(path) = flag.strip_prefix("-L") {
            println!("cargo:rustc-link-search=native={path}");
        } else if let Some(library) = flag.strip_prefix("-l") {
            println!("cargo:rustc-link-lib={library}");
        }
    }
}

fn build_spoa(upstream: &Path) {
    let vendor = upstream.join("src/spoa");
    let bridge = Path::new("native/spoa.cpp");
    println!("cargo:rerun-if-changed={}", vendor.display());
    println!("cargo:rerun-if-changed={}", bridge.display());

    let mut spoa = cc::Build::new();
    spoa.cpp(true)
        .std("c++17")
        .include(vendor.join("include"))
        .file(bridge);
    for file in [
        "alignment_engine.cpp",
        "graph.cpp",
        "simd_alignment_engine_dispatcher.cpp",
        "sisd_alignment_engine.cpp",
    ] {
        spoa.file(vendor.join("src").join(file));
    }
    spoa.compile("spades_spoa");
}

fn build_bwa(upstream: &Path, include: &Path) {
    let sources = upstream.join("src/bwa");
    let bridge = Path::new("native/bwa.c");
    println!("cargo:rerun-if-changed={}", sources.display());
    println!("cargo:rerun-if-changed={}", include.join("bwa").display());
    println!("cargo:rerun-if-changed={}", bridge.display());

    let mut bwa = cc::Build::new();
    bwa.include(include)
        .file(bridge)
        .define("main", "spades_bwa_main");
    let windows = env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows");
    if windows {
        let compatibility = Path::new("native/windows");
        println!("cargo:rerun-if-changed={}", compatibility.display());
        bwa.include(compatibility)
            .include(&sources)
            .file(compatibility.join("bwa_compat.c"))
            .std("gnu17")
            .flag("-include")
            .flag("native/windows/bwa_compat.h")
            .define("HAVE_PTHREAD", None);
        // The Windows GNU Rust target already links MinGW's pthread archive.
    }
    if env::var("CARGO_CFG_TARGET_FAMILY")
        .is_ok_and(|families| families.split(',').any(|family| family == "unix"))
    {
        bwa.define("HAVE_PTHREAD", None);
        println!("cargo:rustc-link-lib=pthread");
    }
    for file in [
        "utils.c",
        "kthread.c",
        "ksw.c",
        "bwt.c",
        "bntseq.c",
        "bwa.c",
        "bwamem.c",
        "bwamem_pair.c",
        "bwamem_extra.c",
        "malloc_wrap.c",
        "is.c",
        "bwtindex.c",
        "rope.c",
        "rle.c",
        "kstring.c",
        // The vendored CMake executable shares the library objects above.
        // The CLI calls the renamed entry point for the BWA subcommand.
        "main.c",
        "fastmap.c",
        "pemerge.c",
        "maxk.c",
        "kopen.c",
        "bwtaln.c",
        "bwtgap.c",
        "bwaseqio.c",
        "bamlite.c",
        "bwtsw2_main.c",
        "bwashm.c",
        "bwtsw2_aux.c",
        "bwtsw2_core.c",
        "bwtsw2_chain.c",
        "bwt_lite.c",
        "bwape.c",
        "bwase.c",
        "bwtsw2_pair.c",
    ] {
        if windows && matches!(file, "bwashm.c" | "kopen.c") {
            continue;
        }
        let source = sources.join(file);
        if windows && file == "bwaseqio.c" {
            let contents = fs::read_to_string(&source).expect("read vendored BWA read I/O");
            let contents =
                contents.replace("index(seq->comment.s, ':')", "strchr(seq->comment.s, ':')");
            let out = env::var_os("OUT_DIR").expect("Cargo provides OUT_DIR");
            let generated = Path::new(&out).join(file);
            fs::write(&generated, contents).expect("write the Windows BWA read I/O overlay");
            bwa.file(generated);
        } else {
            bwa.file(source);
        }
    }
    bwa.compile("spades_bwa");
    // BWA uses the target's C zlib, including for Darwin cross builds.
    println!("cargo:rustc-link-lib=z");
    // On older glibc versions the shm subcommand needs librt for shm_open.
    if env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("linux") {
        println!("cargo:rustc-link-lib=rt");
    }
}

fn build_gqf(upstream: &Path, include: &Path) {
    let vendor = upstream.join("src/gqf/gqf.c");
    let bridge = Path::new("native/gqf.c");
    let slots = Path::new("native/gqf_slots.inc");
    let shift = Path::new("native/gqf_shift.inc");
    let header = include.join("gqf/gqf.h");
    for path in [vendor.as_path(), bridge, slots, shift, header.as_path()] {
        println!("cargo:rerun-if-changed={}", path.display());
    }

    let directory = env::var_os("OUT_DIR").expect("Cargo provides OUT_DIR");
    let out = Path::new(&directory);
    let source = fs::read_to_string(vendor).expect("read the vendored GQF source");
    fs::write(out.join("gqf_vendor.inc"), bound_gqf_access(source))
        .expect("write the GQF source overlay");

    let mut gqf = cc::Build::new();
    if env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        println!("cargo:rerun-if-changed=native/windows/sys/mman.h");
        gqf.include("native/windows");
    }
    gqf.file(bridge)
        .include(include)
        .include(out)
        .include("native")
        .flag_if_supported("-std=gnu11")
        .compile("spades_gqf");
}

fn bound_gqf_access(mut source: String) -> String {
    // Compile from the pinned upstream source and override its unaligned
    // runtime-width slot accesses and the iterator reads past the last block.
    let runtime_slots = "#else\n\n/* Little-endian code ....  Big-endian is TODO */\n\nstatic inline uint64_t get_slot";
    let start = source
        .find(runtime_slots)
        .expect("GQF runtime-width slot code");
    let end = start
        + source[start..]
            .find("\n#endif")
            .expect("end of GQF runtime-width slot code");
    source.replace_range(start..end, "#else\n#include \"gqf_slots.inc\"");

    let packed_shift = "#define REMAINDER_WORD";
    let start = source.find(packed_shift).expect("GQF runtime-width shift");
    let end = start
        + source[start..]
            .find("\n#endif")
            .expect("end of GQF runtime-width shift");
    source.replace_range(start..end, "#include \"gqf_shift.inc\"");

    for (old, new) in [
        (
            "return a_component | b_shifted | (b & b_mask);",
            "return (a_component & b_shifted_mask) | b_shifted | (b & b_mask);",
        ),
        (
            "uint64_t last_word = (last + distance + 1) / 64;",
            "uint64_t last_word = (last + distance) / 64;",
        ),
        (
            "uint64_t bend = (last + distance + 1) % 64;",
            "uint64_t bend = (last + distance) % 64 + 1;",
        ),
        (
            "assert(last < qf->metadata->xnslots && distance < 64);",
            "if (last + 1 == (uint64_t)first) return;\n\tassert(last < qf->metadata->xnslots && distance < 64);",
        ),
        (
            "int64_t i;\n\tif (distance == 1)",
            "int64_t i;\n\tif (last + 1 == (uint64_t)first) return;\n\tif (distance == 1)",
        ),
    ] {
        assert_eq!(
            source.matches(old).count(),
            1,
            "vendored GQF shift changed at {old}"
        );
        source = source.replacen(old, new, 1);
    }

    let scan_start = "\tif (!is_occupied(qf, position, NULL)) {";
    let start = source.find(scan_start).expect("GQF initial iterator scan");
    let end = start
        + source[start..]
            .find("\n\tqfi->qf = qf;")
            .expect("GQF iterator initialization");
    source.replace_range(
        start..end,
        r#"    if (!is_occupied(qf, position, NULL)) {
        uint64_t block_index = position / SLOTS_PER_BLOCK;
        uint64_t idx = bitselectv(get_block(qf, block_index, NULL)->occupieds[0],
                                  position % SLOTS_PER_BLOCK, 0);
        while (idx == SLOTS_PER_BLOCK && block_index + 1 < qf->metadata->nblocks) {
            ++block_index;
            idx = bitselect(get_block(qf, block_index, NULL)->occupieds[0], 0);
        }
        if (idx == SLOTS_PER_BLOCK)
            return false;
        position = block_index * SLOTS_PER_BLOCK + idx;
    }
"#,
    );

    for (old, new) in [
        (
            "while (next_run == 64 && block_index < qfi->qf->metadata->nblocks)",
            "while (next_run == 64 && block_index + 1 < qfi->qf->metadata->nblocks)",
        ),
        (
            "if (block_index == qfi->qf->metadata->nblocks)",
            "if (next_run == 64)",
        ),
        (
            "qfi->current >= qf->metadata->nslots",
            "qfi->current >= qf->metadata->xnslots",
        ),
        (
            "qfi->current < qfi->qf->metadata->nslots",
            "qfi->current < qfi->qf->metadata->xnslots",
        ),
        (
            "qfi->current > qfi->qf->metadata->nslots",
            "qfi->current >= qfi->qf->metadata->xnslots",
        ),
    ] {
        assert_eq!(
            source.matches(old).count(),
            1,
            "vendored GQF iterator changed at {old}"
        );
        source = source.replacen(old, new, 1);
    }
    source
}

fn build_nlopt(upstream: &Path, include: &Path) {
    let source = upstream.join("src/nlopt");
    let headers = include.join("nlopt");
    let bridge = Path::new("native/nlopt.c");
    let math = Path::new("native/coverage_model_math.cpp");
    let ionhammer_math = Path::new("native/ionhammer_math.cpp");
    for path in [
        source.as_path(),
        headers.as_path(),
        bridge,
        math,
        ionhammer_math,
    ] {
        println!("cargo:rerun-if-changed={}", path.display());
    }
    for header in [
        "zeta.hpp",
        "erf.hpp",
        "beta.hpp",
        "digamma.hpp",
        "gamma.hpp",
        "trigamma.hpp",
    ] {
        println!(
            "cargo:rerun-if-changed={}",
            include
                .join("boost/math/special_functions")
                .join(header)
                .display()
        );
    }
    for header in ["skew_normal.hpp", "normal.hpp"] {
        println!(
            "cargo:rerun-if-changed={}",
            include
                .join("boost/math/distributions")
                .join(header)
                .display()
        );
    }

    // The pinned NLopt build has one C API that dispatches to all algorithms.
    // Use the source list from its CMakeLists.txt.
    let mut nlopt = cc::Build::new();
    nlopt
        .include(include)
        .file(bridge)
        .flag_if_supported("-std=gnu11")
        .warnings(false);
    for file in [
        "api/general.c",
        "api/optimize.c",
        "api/options.c",
        "api/deprecated.c",
        "auglag/auglag.c",
        "bobyqa/bobyqa.c",
        "cdirect/cdirect.c",
        "cdirect/hybrid.c",
        "cobyla/cobyla.c",
        "crs/crs.c",
        "esch/esch.c",
        "isres/isres.c",
        "mma/mma.c",
        "mma/ccsa_quadratic.c",
        "mlsl/mlsl.c",
        "neldermead/nldrmd.c",
        "neldermead/sbplx.c",
        "newuoa/newuoa.c",
        "praxis/praxis.c",
        "util/redblack.c",
        "util/rescale.c",
        "util/stop.c",
        "util/timer.c",
        "util/qsort_r.c",
        "util/sobolseq.c",
        "util/mt19937ar.c",
    ] {
        nlopt.file(source.join(file));
    }
    nlopt.compile("spades_nlopt");

    let mut boost = cc::Build::new();
    boost.cpp(true).std("c++17").files([math, ionhammer_math]);
    if boost.get_compiler().is_like_msvc() {
        boost.include(include);
    } else {
        boost.flag("-isystem").flag(include.as_os_str());
    }
    boost.compile("spades_coverage_model_math");
}

fn build_ssw(upstream: &Path, include: &Path) {
    let source = upstream.join("src/ssw");
    let core = source.join("ssw.c");
    let cpp = source.join("ssw_cpp.cpp");
    let headers = include.join("ssw");
    let neon = include.join("sse2neon/sse2neon.h");
    let bridge = Path::new("native/ssw_overlap.cpp");
    for path in [
        core.as_path(),
        cpp.as_path(),
        headers.as_path(),
        neon.as_path(),
        bridge,
    ] {
        println!("cargo:rerun-if-changed={}", path.display());
    }

    cc::Build::new()
        .cpp(true)
        .std("c++17")
        .include(include)
        .file(cpp)
        .file(bridge)
        .warnings(false)
        .compile("spades_ssw_cpp");

    cc::Build::new()
        .include(include)
        .file(core)
        .flag_if_supported("-std=gnu11")
        .warnings(false)
        .compile("spades_ssw");
}

fn build_hmmer(upstream: &Path) {
    use std::path::PathBuf;

    let bridge = Path::new("native/hmmer");
    let vendor = upstream.join("src");
    let vendor = if cfg!(windows) {
        // Avoid the Windows verbatim prefix returned by canonicalize. CMake
        // accepts absolute paths with parent components.
        PathBuf::from(env::var_os("CARGO_MANIFEST_DIR").expect("Cargo provides its manifest path"))
            .join(vendor)
    } else {
        vendor.canonicalize().expect("HMMER vendor path")
    };
    let build = PathBuf::from(env::var_os("OUT_DIR").expect("OUT_DIR")).join("hmmer");
    for path in [
        bridge.to_path_buf(),
        vendor.join("easel"),
        vendor.join("hmmer"),
    ] {
        println!("cargo:rerun-if-changed={}", path.display());
    }

    let cmake = env::var_os("CMAKE").unwrap_or_else(|| OsString::from("cmake"));
    println!("cargo:rerun-if-env-changed=CMAKE");
    let mut configure = Command::new(&cmake);
    configure
        .arg("-S")
        .arg(bridge)
        .arg("-B")
        .arg(&build)
        .arg("-DCMAKE_BUILD_TYPE=Release");
    define_cmake(&mut configure, "SPADES_VENDOR_DIR", vendor.as_os_str());
    configure_hmmer_toolchain(&mut configure);
    let status = configure
        .status()
        .expect("run CMake to configure vendored HMMER");
    assert!(
        status.success(),
        "vendored HMMER CMake configuration failed"
    );

    let mut compile = Command::new(&cmake);
    compile.arg("--build").arg(&build).args([
        "--config",
        "Release",
        "--target",
        "spades_hmmer_bridge",
    ]);
    if let Some(jobs) = env::var_os("NUM_JOBS") {
        compile.arg("--parallel").arg(jobs);
    }
    let status = compile.status().expect("build vendored HMMER");
    assert!(status.success(), "vendored HMMER build failed");

    println!(
        "cargo:rustc-link-search=native={}",
        build.join("lib").display()
    );
    for library in ["spades_hmmer_bridge", "hmmer", "easel"] {
        println!("cargo:rustc-link-lib=static={library}");
    }
}

fn configure_hmmer_toolchain(configure: &mut Command) {
    let target = env::var("TARGET").expect("Cargo provides TARGET");
    let host = env::var("HOST").expect("Cargo provides HOST");
    let kind = if target == host { "HOST" } else { "TARGET" };
    // Match the cmake crate's precedence, including cargo-zigbuild's
    // target-specific CMake toolchain files.
    let variables = [
        format!("CMAKE_TOOLCHAIN_FILE_{target}"),
        format!("CMAKE_TOOLCHAIN_FILE_{}", target.replace('-', "_")),
        format!("{kind}_CMAKE_TOOLCHAIN_FILE"),
        String::from("CMAKE_TOOLCHAIN_FILE"),
    ];
    for variable in &variables {
        println!("cargo:rerun-if-env-changed={variable}");
    }
    if let Some(toolchain) = variables
        .iter()
        .filter_map(env::var_os)
        .find(|value| !value.is_empty())
    {
        define_cmake(configure, "CMAKE_TOOLCHAIN_FILE", &toolchain);
        return;
    }
    if target == host {
        return;
    }
    match env::var("CARGO_CFG_TARGET_OS").as_deref() {
        Ok("macos") => {
            let architecture = match env::var("CARGO_CFG_TARGET_ARCH").as_deref() {
                Ok("aarch64") => "arm64",
                Ok("x86_64") => "x86_64",
                _ => panic!("unsupported macOS architecture for {target}"),
            };
            define_cmake(configure, "CMAKE_SYSTEM_NAME", OsStr::new("Darwin"));
            define_cmake(
                configure,
                "CMAKE_SYSTEM_PROCESSOR",
                OsStr::new(architecture),
            );
            define_cmake(
                configure,
                "CMAKE_OSX_ARCHITECTURES",
                OsStr::new(architecture),
            );
        }
        Ok("windows") => {
            let architecture = env::var_os("CARGO_CFG_TARGET_ARCH").expect("Cargo provides arch");
            define_cmake(configure, "CMAKE_SYSTEM_NAME", OsStr::new("Windows"));
            define_cmake(configure, "CMAKE_SYSTEM_PROCESSOR", &architecture);
        }
        _ => return,
    }

    let build = cc::Build::new();
    let tool = build.get_compiler();
    let compiler = tool.to_command();
    define_cmake(configure, "CMAKE_C_COMPILER", tool.path().as_os_str());
    let has_launcher = compiler.get_program() != tool.path().as_os_str();
    if has_launcher {
        define_cmake(
            configure,
            "CMAKE_C_COMPILER_LAUNCHER",
            compiler.get_program(),
        );
    }
    // A cc launcher receives the actual compiler as its first argument.
    // CMake supplies that argument and parses the quoted flags separately.
    let compiler_args = compiler
        .get_args()
        .skip(usize::from(has_launcher))
        .map(|arg| {
            let arg = arg
                .to_str()
                .expect("CMake compiler arguments must be UTF-8");
            format!("'{}'", arg.replace('\'', "'\\''"))
        })
        .collect::<Vec<_>>()
        .join(" ");
    define_cmake(configure, "CMAKE_C_FLAGS", OsStr::new(&compiler_args));
    define_cmake(configure, "CMAKE_AR", build.get_archiver().get_program());
    define_cmake(configure, "CMAKE_RANLIB", build.get_ranlib().get_program());
    configure.envs(tool.get_envs());
}

fn define_cmake(command: &mut Command, name: &str, value: &OsStr) {
    let mut option = OsString::from(format!("-D{name}="));
    option.push(value);
    command.arg(option);
}
