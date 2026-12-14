#!/usr/bin/env python3
"""Run opt-in SPAdes release parity checks on cached public read prefixes."""

import argparse
import filecmp
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
FIXTURES = json.loads((HERE / "fixtures.json").read_text(encoding="utf-8"))["fixtures"]
DEFAULT_SPADES = HERE.parents[1] / "rust/target/release/spades"


def verify_read(fixture, mate, read, path):
    accession = fixture["accession"].encode("ascii")
    digest = hashlib.sha256()
    bases = 0
    with gzip.open(path, "rb") as stream:
        for spot in range(1, fixture["pairs"] + 1):
            identifier = stream.readline().split(maxsplit=1)
            sequence = stream.readline().rstrip(b"\r\n")
            separator = stream.readline()
            quality = stream.readline().rstrip(b"\r\n")
            expected = b"@%s.%d" % (accession, spot)
            if (
                not identifier
                or identifier[0] not in (expected, b"%s/%d" % (expected, mate))
                or not separator.startswith(b"+")
                or not sequence
                or len(sequence) != len(quality)
            ):
                raise ValueError(f"{path}: invalid or unexpected FASTQ record {spot}")
            bases += len(sequence)
            digest.update(sequence + b"\n" + quality + b"\n")
        if stream.read(1):
            raise ValueError(f"{path}: expected exactly {fixture['pairs']} records")
    if bases != read["bases"] or digest.hexdigest() != read["sequence_quality_sha256"]:
        raise ValueError(
            f"{path}: sequence/quality digest differs from the original-quality fixture"
        )


def prepare_reads(fixture, fixture_dir, fetch):
    reads = fixture["reads"]
    paths = [fixture_dir / read["path"] for read in reads]
    missing = []
    for mate, (read, path) in enumerate(zip(reads, paths), start=1):
        if fetch and not path.exists():
            missing.append((mate, read, path))
        else:
            verify_read(fixture, mate, read, path)
    if not missing:
        return paths

    fixture_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".incoming-", dir=fixture_dir) as temporary:
        print(f"Fetching {fixture['pairs']} pairs from {fixture['accession']}", flush=True)
        result = subprocess.run(
            [
                "fastq-dump", "--split-files", "--gzip", "-N", "1",
                "-X", str(fixture["pairs"]), "--outdir", temporary,
                fixture["sra_url"],
            ],
            check=False,
        )
        if result.returncode:
            raise ValueError(f"fastq-dump exited {result.returncode} for {fixture['accession']}")

        for mate, read in enumerate(reads, start=1):
            verify_read(fixture, mate, read, Path(temporary) / read["path"])
        for mate, read, path in missing:
            try:
                # Publish a complete file without replacing a concurrent cache writer.
                os.link(Path(temporary) / read["path"], path)
            except FileExistsError:
                verify_read(fixture, mate, read, path)
    return paths


def run_spades(binary, arguments, log):
    with log.open("wb") as stream:
        result = subprocess.run(
            [str(binary), *map(str, arguments)],
            stdout=stream,
            stderr=subprocess.STDOUT,
            env={**os.environ, "LC_ALL": "C"},
            check=False,
        )
    if result.returncode:
        raise ValueError(f"SPAdes exited {result.returncode}. See {log}")


def marker(output, stage):
    candidates = list((output / "pipeline_state").glob(f"stage_*_{stage}"))
    if len(candidates) != 1:
        raise ValueError(
            f"{output}: expected one completed {stage} checkpoint, found {len(candidates)}"
        )
    return candidates[0]


def verify_outputs(output, expected):
    differences = []
    for name, golden in expected.items():
        file = output / name
        if not file.is_file():
            differences.append(f"{name}: missing")
            continue
        digest = hashlib.sha256()
        with file.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        actual = digest.hexdigest()
        if actual != golden:
            differences.append(f"{name}: expected {golden}, got {actual}")
    if differences:
        raise ValueError(f"{output} differs from pinned SPAdes\n" + "\n".join(differences))


def run_fixture(binary, name, fixture, reads, work):
    output = work / name
    arguments = [*fixture["args"], "-1", reads[0], "-2", reads[1], "-o", output]
    k_stages = [f"k{k}" for k in fixture["k_iterations"]]
    stop = fixture.get("stop_after")
    if stop:
        run_spades(binary, [*arguments, "--stop-after", stop], work / f"{name}.stop.log")
        completed = marker(output, stop)
        checkpoint_time = completed.stat().st_mtime_ns
        later_stages = [*k_stages[k_stages.index(stop) + 1 :], "terminate"]
        checkpoints = output / "pipeline_state"
        if any(next(checkpoints.glob(f"stage_*_{stage}"), None) for stage in later_stages):
            raise ValueError(f"{output}: an assembly stage ran after --stop-after {stop}")
        if any((output / artifact).exists() for artifact in fixture["expected_sha256"]):
            raise ValueError(f"{output}: final files were published before the restart")
        resume_log = work / f"{name}.continue.log"
        run_spades(binary, ["--continue", "-o", output], resume_log)
        if completed.stat().st_mtime_ns != checkpoint_time:
            raise ValueError(f"{output}: --continue rewrote the completed {stop} checkpoint")
        resume_text = resume_log.read_text(encoding="utf-8").casefold()
        if f"skipping {stop.casefold()} (already processed)" not in resume_text:
            raise ValueError(f"{output}: continuation did not report skipping {stop}")
    else:
        run_spades(binary, arguments, work / f"{name}.log")

    for stage in k_stages:
        marker(output, stage)
    marker(output, "terminate")
    verify_outputs(output, fixture["expected_sha256"])
    print(f"{name}: {len(fixture['expected_sha256'])} artifacts match pinned SPAdes", flush=True)


def compare_careful(legacy, minibwa, reads, work):
    results = {}
    for name, binary in (("legacy-bwa", legacy), ("minibwa", minibwa)):
        output = work / f"ecoli-careful-{name}"
        run_spades(
            binary,
            ["--only-assembler", "--careful", "-k", "21,33", "-t", "2", "-m", "16",
             "--polishing-aligner", "bwa" if name == "legacy-bwa" else "minibwa",
             "-1", reads[0], "-2", reads[1], "-o", output],
            work / f"{output.name}.log",
        )
        for stage in ("k21", "k33", "mc_contigs", "mc_scaffolds", "terminate"):
            marker(output, stage)
        results[name] = output

    before_polishing = (
        "assembly_graph_after_simplification.gfa",
        "assembly_graph_with_scaffolds.gfa",
        "misc/assembled_contigs.fasta",
        "misc/assembled_scaffolds.fasta",
    )
    for artifact in (
        *before_polishing,
        "contigs.fasta",
        "scaffolds.fasta",
    ):
        legacy_file = results["legacy-bwa"] / artifact
        minibwa_file = results["minibwa"] / artifact
        if not legacy_file.stat().st_size or not minibwa_file.stat().st_size:
            raise ValueError(f"ecoli-careful: empty {artifact}")
        exact = filecmp.cmp(legacy_file, minibwa_file, shallow=False)
        if artifact in before_polishing and not exact:
            raise ValueError(f"ecoli-careful: {artifact} changed before polishing")
        if artifact.endswith(".fasta"):
            for name, path in (("legacy-bwa", legacy_file), ("minibwa", minibwa_file)):
                with path.open("rb") as stream:
                    records = bases = 0
                    for line in stream:
                        if line.startswith(b">"):
                            records += 1
                        else:
                            bases += len(line.strip())
                if records == 0 or bases == 0:
                    raise ValueError(f"{path}: no assembled sequences")
                print(f"ecoli-careful {name} {artifact}: {records} records, {bases} bases")
        status = "match byte for byte" if exact else "differ"
        print(f"ecoli-careful {artifact}: backends {status}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixture-dir", required=True, type=Path, help="directory of cached FASTQ.gz prefixes"
    )
    parser.add_argument(
        "--spades", default=DEFAULT_SPADES, type=Path, help="path to the release spades executable"
    )
    parser.add_argument("--work-root", type=Path, help="parent directory for retained run output")
    parser.add_argument(
        "--compare-careful-with", metavar="MINIBWA_SPADES", type=Path,
        help="also compare E. coli careful assembly with a default minibwa build",
    )
    parser.add_argument(
        "--fetch-inputs", action="store_true", help="fetch missing cached reads with fastq-dump"
    )
    parser.add_argument(
        "--verify-inputs", action="store_true", help="validate the cached reads without running SPAdes"
    )
    parser.add_argument(
        "fixtures", metavar="FIXTURE", nargs="*",
        help="yeast-rna and/or ecoli-isolate-restart (default: both)",
    )
    args = parser.parse_args()
    names = args.fixtures or list(FIXTURES)
    if len(set(names)) != len(names) or any(name not in FIXTURES for name in names):
        parser.error(f"choose each fixture at most once from {', '.join(FIXTURES)}")
    if args.compare_careful_with and "ecoli-isolate-restart" not in names:
        parser.error("--compare-careful-with requires the ecoli-isolate-restart fixture")

    try:
        fixture_dir = args.fixture_dir.resolve()
        reads = {
            name: prepare_reads(FIXTURES[name], fixture_dir, args.fetch_inputs) for name in names
        }
        if args.verify_inputs:
            print(f"Validated inputs for {', '.join(names)}")
            return 0
        binary = args.spades.resolve()
        if not binary.is_file() or not os.access(binary, os.X_OK):
            raise ValueError(f"SPAdes executable unavailable: {binary}")
        if args.compare_careful_with:
            minibwa = args.compare_careful_with.resolve()
            if not minibwa.is_file() or not os.access(minibwa, os.X_OK):
                raise ValueError(f"SPAdes executable unavailable: {minibwa}")
        if args.work_root:
            args.work_root.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix="spades-real-data-", dir=args.work_root)).resolve()
        print(f"Retaining run logs and artifacts in {work}", flush=True)
        for name in names:
            run_fixture(binary, name, FIXTURES[name], reads[name], work)
        if args.compare_careful_with:
            compare_careful(binary, minibwa, reads["ecoli-isolate-restart"], work)
    except (OSError, EOFError, ValueError) as error:
        print(error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
