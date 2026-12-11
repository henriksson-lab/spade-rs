#!/usr/bin/env python3
"""Run opt-in SPAdes release parity checks on cached public read prefixes."""

import argparse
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
        if args.work_root:
            args.work_root.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix="spades-real-data-", dir=args.work_root)).resolve()
        print(f"Retaining run logs and artifacts in {work}", flush=True)
        for name in names:
            run_fixture(binary, name, FIXTURES[name], reads[name], work)
    except (OSError, EOFError, ValueError) as error:
        print(error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
