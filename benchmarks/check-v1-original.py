#!/usr/bin/env python3
"""Check the v1 stats matrix against five untimed, separate VCFtools 0.1.17 runs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "run-v1-matrix.py"
matrix = runpy.run_path(str(RUNNER))
server, require, sha = (matrix[k] for k in ("server", "require", "sha"))
ARTIFACTS = {"--freq": "frq", "--counts": "frq.count", "--site-depth": "ldepth",
             "--site-mean-depth": "ldepth.mean", "--missing-site": "lmiss"}


def reference(stats):
    matrix["verify"](stats)
    archive = json.loads((stats / "manifest.json").read_text())
    spec = matrix["workload"]("stats")
    require(archive["case"] == "stats" and archive["workload"] == spec
            and spec["samples"] == 412 and spec["kept"] == 230000
            and spec["options"] == list(ARTIFACTS) and set(spec["outputs"]) == set(ARTIFACTS.values()),
            "Expected the 230k, 412-sample, five-output stats matrix")
    root = server["FIRST"]
    oracle = server["read_hashes"](root / "oracle.sha256")
    for name in ("original.sha256", "inputs.sha256"):
        require(sha(root / name) == oracle[name], f"Changed baseline lock {name}")
    hashes = dict(spec["inputs"], original=(root / "original.sha256").read_text().split()[0],
                  matrix=sha(stats / "SHA256SUMS"), runner=sha(RUNNER), checker=sha(Path(__file__)),
                  **archive["binaries"])
    return hashes, spec["outputs"]


def verify(out, stats=None):
    hashes, expected = reference(stats or out.parent / "stats")
    meta = json.loads((out / "manifest.json").read_text())
    require(meta["hashes"] == dict(hashes, checks=sha(out / "checks.tsv"))
            and meta["original"] == "VCFtools 0.1.17" and meta["timed"] is False
            and meta["jobs"] == len(ARTIFACTS), "Changed check settings or hashes")
    failures = []
    rows = server["read_tsv"](out / "checks.tsv")
    require(len(rows) == len(ARTIFACTS), "Incomplete checks table")
    for row, (option, ext) in zip(rows, ARTIFACTS.items()):
        require(row["option"] == option and row["artifact"] == ext
                and row["expected_sha256"] == expected[ext], f"Unexpected reference for {option}")
        if (row["status"] != "PASS" or row["exit"] != "0" or row["samples"] != "412"
                or row["sites"] != "230000" or row["rows"] != "230000" or int(row["bytes"]) <= 0
                or row["original_sha256"] != expected[ext]):
            failures.append(f"{option} {row['status']}")
    require(not failures, "Original checks failed: " + ", ".join(failures))
    print("VCFtools 0.1.17 matched all five stats outputs")


def run(args):
    server["check_environment"]()
    stats, out = args.stats.resolve(), args.output.resolve()
    source, binary = args.input.resolve(), args.original.resolve()
    paths = dict(original=binary, bgzf=source, tbi=Path(str(source) + ".tbi"))
    require(not out.is_relative_to(HERE.parent), "Use a private output directory outside the repository")
    hashes, expected = reference(stats)
    require(all(sha(p) == hashes[k] for k, p in paths.items()), "Unexpected original, BGZF or TBI")
    out.mkdir(mode=0o700)
    private = out / "private"
    private.mkdir(mode=0o700)

    def check(option):
        ext = ARTIFACTS[option]
        prefix = private / option[2:]
        log, result = prefix.with_suffix(".stderr"), prefix.with_suffix("." + ext)
        row = dict(option=option, artifact=ext, exit=-1, samples=-1, sites=-1, rows=-1, bytes=0,
                   expected_sha256=expected[ext], original_sha256="", status="EXECUTION_ERROR")
        try:
            with log.open("xb") as err:
                row["exit"] = subprocess.run([binary, "--gzvcf", source, option, "--out", prefix],
                                             cwd=private, stdout=err, stderr=subprocess.STDOUT).returncode
            if row["exit"] or not result.is_file() or not result.stat().st_size:
                return row
            text = log.read_bytes()
            samples = re.search(rb"After filtering, kept (\d+) out of 412 Individuals", text)
            sites = re.search(rb"After filtering, kept (\d+) out of a possible 230000 Sites", text)
            with result.open("rb") as stream:
                data_rows = sum(1 for _ in stream) - 1  # exclude the column header
            row.update(samples=int(samples[1]) if samples else -1, sites=int(sites[1]) if sites else -1,
                       rows=data_rows, bytes=result.stat().st_size, original_sha256=sha(result))
            if row["samples"] != 412 or row["sites"] != 230000 or data_rows != 230000:
                row["status"] = "COUNTER_MISMATCH"
            elif row["original_sha256"] != expected[ext]:
                row["status"] = "DIFFERENT"
            else:
                row["status"] = "PASS"
                result.unlink()
        except OSError as exc:
            row["status"] = "IO_ERROR"
            prefix.with_suffix(".error").write_text(str(exc))
        return row

    with ThreadPoolExecutor(max_workers=len(ARTIFACTS)) as pool:
        rows = list(pool.map(check, ARTIFACTS))
    for row in rows:
        print(row["option"], row["status"], flush=True)
    server["save"](out / "checks.tsv", rows)
    hashes["checks"] = sha(out / "checks.tsv")
    server["write_json"](out / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), timed=False, original="VCFtools 0.1.17",
        jobs=len(ARTIFACTS), hashes=hashes, comparison="SHA-256 of whole output files, no normalization"))
    require(all(sha(p) == hashes[k] for k, p in paths.items()), "Original, input or index changed")
    verify(out, stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stats", "--archive", type=Path, help="run-v1-matrix.py --case stats directory")
    for name in ("original", "input", "output", "verify"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify, args.stats)
    elif all((args.stats, args.original, args.input, args.output)):
        os.umask(0o077)
        run(args)
    else:
        parser.error("use --verify DIR [--stats DIR] or supply --stats --original --input --output")
