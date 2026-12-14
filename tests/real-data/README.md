# Real-read CLI parity on Linux

These opt-in tests compare a release Rust executable with output hashes from pinned native SPAdes `76a8a75d7d50ac8b6b462483b95f630a0d417a7f`. Each fixture uses the first 200,000 original-quality paired reads of one public experiment. The repository contains the provenance, hashes, and test runner. By default the runner works offline against a local cache.

Run the **Real-data parity** workflow manually from GitHub Actions to check the pinned outputs with legacy BWA on Linux and compare both builds on a careful E. coli assembly. It caches the verified read prefixes, retains assembly logs, and reports total wall time and peak RSS. The regular build matrix runs separately.

| Fixture | Reads | Workflow |
|---|---|---|
| `yeast-rna` | SRR12389031, untreated baker’s yeast RNA-seq | Public `--rna` assembly with automatic K49 and K73, then eight artifact comparisons |
| `ecoli-isolate-restart` | ERR022075, *E. coli* K-12 MG1655 genomic reads | Public `--isolate --only-assembler` at K21 and K33. Stop after K21, continue without changing inputs, and compare nine published artifacts |

## Run with a cached fixture directory

Build the release executable with `--features legacy-bwa` for comparison with the pinned aligner. From the repository root, pass the directory containing the named FASTQ files and the release executable. Python 3 is used by the test harness. The Rust executable runs its normal CLI.

```sh
python3 tests/real-data/run.py \
  --spades rust/target/release/spades \
  --fixture-dir /path/to/fixture-cache \
  --work-root /path/to/test-artifacts
```

Both fixtures run by default. Append a fixture name to run just that case. Use `--verify-inputs` to validate the cache before running SPAdes. Each invocation writes to a new subdirectory and reports its path. Keep that directory when diagnosing a failure. The runner uses one assembly thread and a 16 GiB configured limit for both cases to match the golden runs. The bounded samples occupy approximately 71 MiB together when gzip-compressed, with intermediate graphs and binary reads written below the work directory.

Pass `--compare-careful-with /path/to/default/spades` alongside the legacy build in `--spades` to also run `--only-assembler --careful` at two threads on the same E. coli reads. The comparison checks that both runs complete both polishing stages, reproduce the same pre-polish graphs and FASTAs, and produce nonempty polished sequences. It reports exact file matches and FASTA counts for each backend. The legacy fixture hashes above still check pinned upstream outputs.

## Prepare a cache once

With SRA Toolkit installed, use the explicit fetch option to read the selected spots from the pinned public archive URLs in the manifest. The runner validates both downloaded mates before adding missing files to the cache. Existing cache files are validated and preserved.

```sh
python3 tests/real-data/run.py --fixture-dir fixture-cache --fetch-inputs --verify-inputs
```

To prepare without network access, use original-quality `.sra` archives already available locally.

```sh
mkdir -p fixture-cache
for run in SRR12389031 ERR022075; do
  fastq-dump --split-files --gzip -N 1 -X 200000 \
    --outdir fixture-cache "/path/to/original-sra/$run.sra"
done
python3 tests/real-data/run.py --fixture-dir fixture-cache --verify-inputs
```

The expected names are `SRR12389031_1.fastq.gz`, `SRR12389031_2.fastq.gz`, `ERR022075_1.fastq.gz`, and `ERR022075_2.fastq.gz`. Verification checks that both mates have the expected consecutive spot IDs, that sequence and quality lengths agree, and that every sequence and quality byte matches the manifest after normalizing line endings. Archive compression and description text in the FASTQ headers can differ. SRA Lite qualities do not reproduce the expected digests.

## Golden outputs and provenance

The full `--rna` run and a fresh `--isolate` run used the pinned Python workflow with its optimized C++ executables on Linux. The restart test checks that Rust skips the completed K21 marker and reaches the same outputs as the pinned fresh run. The manifest records SHA-256 of each output file as written, including labels and record order. The RNA experiment is [GEO GSM4710889](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4710889). The isolate experiment is [SRA ERX008638](https://www.ncbi.nlm.nih.gov/sra/ERX008638), with the paired run [ERR022075](https://www.ebi.ac.uk/ena/browser/view/ERR022075).
