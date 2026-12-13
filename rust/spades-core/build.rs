use std::env;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::Command;

fn main() {
    build_kmer_bounds();
    if env::var_os("CARGO_FEATURE_LEGACY_BWA").is_some() {
        let upstream = Path::new("../../spades/ext");
        build_bwa(upstream, &upstream.join("include"));
    }
    if env::var_os("CARGO_FEATURE_MPI").is_some() {
        build_mpi();
    }
    println!("cargo:rustc-link-lib=m");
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

fn build_bwa(upstream: &Path, include: &Path) {
    let sources = upstream.join("src/bwa");
    let bridge = Path::new("native/bwa.c");
    let polishing = Path::new("native/bwa_polishing.c");
    println!("cargo:rerun-if-changed={}", sources.display());
    println!("cargo:rerun-if-changed={}", include.join("bwa").display());
    println!("cargo:rerun-if-changed={}", bridge.display());
    println!("cargo:rerun-if-changed={}", polishing.display());

    let mut bwa = cc::Build::new();
    bwa.include(include)
        .include(&sources)
        .file(bridge)
        .file(polishing)
        .define("main", "spades_bwa_main");
    let windows = env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows");
    if windows {
        let compatibility = Path::new("native/windows");
        println!("cargo:rerun-if-changed={}", compatibility.display());
        bwa.include(compatibility)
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
        if file == "bwamem.c" {
            let contents = fs::read_to_string(&source).expect("read vendored BWA MEM");
            // This unused debug pointer is the sole shared write in the batch
            // mapping entry point. Remove it for concurrent typed callers.
            let contents = contents
                .replace(
                    "static const bntseq_t *global_bns = 0; // for debugging only\n",
                    "",
                )
                .replace("\tglobal_bns = bns;\n", "");
            assert!(!contents.contains("global_bns"));
            let out = env::var_os("OUT_DIR").expect("Cargo provides OUT_DIR");
            let generated = Path::new(&out).join(file);
            fs::write(&generated, contents).expect("write the concurrent BWA MEM overlay");
            bwa.file(generated);
        } else if windows && file == "bwaseqio.c" {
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
