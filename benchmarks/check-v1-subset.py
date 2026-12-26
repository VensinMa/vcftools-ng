#!/usr/bin/env python3
"""Untimed 2.3M-record regression across three formats and five thread budgets."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import runpy
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
RECOVERY = HERE / "results/adaptive-20261226/recovery"
server = runpy.run_path(str(HERE / "server-baseline.py"))
require, sha, read = (server[k] for k in ("require", "sha", "read_tsv"))
ROOT = "tests/fixtures/osmanthus412.23chr_100k"
INPUTS = {"bgzf": ROOT + ".vcf.gz", "bgzf_index": ROOT + ".vcf.gz.tbi",
          "plain": "data/osmanthus412.subset.vcf", "bcf": ROOT + ".bcf", "bcf_index": ROOT + ".bcf.csi"}
FORMATS = {"bgzf": "--gzvcf", "plain": "--vcf", "bcf": "--bcf"}
OUTPUTS = {"counts": "frq.count", "freq": "frq", "missing-site": "lmiss",
           "site-depth": "ldepth", "site-mean-depth": "ldepth.mean"}
GOLDEN = {key: f"tests/golden/subset-{key}.{ext}" for key, ext in OUTPUTS.items()}
PLAN = [(fmt, n) for fmt in FORMATS for n in ("auto", "8", "96", "128", "192")]


def locks():
    result = {}
    for name, key, wanted in (("inputs.tsv", "asset", {k: k for k in INPUTS}),
                              ("golden-status.tsv", "path", {p: k for k, p in GOLDEN.items()})):
        for row in read(RECOVERY / name):
            if row[key] not in wanted:
                continue
            item = wanted[row[key]]
            require(item not in result and row["status"] == "PASS" and int(row["bytes"]) > 0
                    and re.fullmatch("[0-9a-f]{64}", row["sha256"]), f"Invalid recovery lock for {item}")
            result[item] = (int(row["bytes"]), row["sha256"])
    require(result.keys() == INPUTS.keys() | GOLDEN.keys(), "Missing recovery lock")
    return result


def verify(path, candidate_sha256=None):
    rows, locked = read(path), locks()
    require(len(rows) == len(PLAN), "Incomplete subset matrix")
    binary = candidate_sha256 or rows[0]["candidate_sha256"]
    require(re.fullmatch("[0-9a-f]{64}", binary), "Invalid candidate digest")
    checker = sha(Path(__file__))
    for row, (fmt, n) in zip(rows, PLAN):
        expected = dict(format=fmt, threads=n, samples="412", total="2300000", kept="2300000",
                        comparisons="5", cmp="PASS", candidate_sha256=binary, checker_sha256=checker,
                        input_sha256=locked[fmt][1], index_sha256=locked.get(fmt + "_index", (0, "-"))[1])
        expected.update({key + "_sha256": locked[key][1] for key in OUTPUTS})
        require(row.keys() == expected.keys() | {"effective", "backend"}
                and all(row[key] == value for key, value in expected.items())
                and re.fullmatch("[a-zA-Z0-9_-]+", row["backend"]) and int(row["effective"]) > 0
                and (n == "auto" or int(row["effective"]) <= int(n)), f"Invalid subset result {fmt} {n}")
    print(f"Verified {len(rows)} untimed runs and {len(rows)*len(OUTPUTS)} golden comparisons")


def stamp(path):
    st = path.stat()
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def run(args):
    server["check_environment"]()
    root, binary, out = args.fixtures.resolve(), args.candidate.resolve(), args.output.absolute()
    require(not os.path.lexists(out) and out.parent.is_dir(), "Supply a new TSV path")
    locked = locks()
    files = {k: root / name for k, name in {**INPUTS, **GOLDEN}.items()}
    alternate = Path(str(files["bgzf"]) + ".csi")
    require(not os.path.lexists(alternate), "Unexpected CSI next to the TBI fixture")
    stamps = {k: stamp(p) for k, p in files.items()}
    candidate, checker = sha(binary), sha(Path(__file__))
    print("Checking recovered inputs, indexes and five golden files", flush=True)
    with ThreadPoolExecutor(max_workers=3) as pool:
        for k, digest in zip(files, pool.map(sha, files.values())):
            require((stamps[k][2], digest) == locked[k], f"Changed fixture {k}")
    rows = []
    for fmt, n in PLAN:
        print(f"{fmt} threads={n} starting", flush=True)
        with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
            prefix = Path(tmp) / "check"
            options = [] if n == "auto" else ["--threads", n]
            cmd = [binary, FORMATS[fmt], files[fmt], *options, *("--" + k for k in OUTPUTS), "--out", prefix]
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
            log = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
                       if ": " in line)
            require(log["Exit status"] == "success" and log["Selected samples"] == "412"
                    and log["Total sites"] == log["Kept sites"] == "2300000"
                    and (n == "auto" or log["Requested threads"] == n), f"Unexpected counters {fmt} {n}")
            row = dict(format=fmt, threads=n, effective=log["Effective threads"], backend=log["Selected backend"],
                       samples=log["Selected samples"], total=log["Total sites"], kept=log["Kept sites"],
                       comparisons=0, cmp="PASS", candidate_sha256=candidate, checker_sha256=checker,
                       input_sha256=locked[fmt][1], index_sha256=locked.get(fmt + "_index", (0, "-"))[1])
            for key, ext in OUTPUTS.items():
                actual = prefix.with_suffix("." + ext)
                rc = subprocess.run(["cmp", "-s", "--", files[key], actual]).returncode
                require(rc == 0, f"{fmt} {n} {key}: " + ("different bytes" if rc == 1 else "cmp failed"))
                digest = sha(actual)
                require(digest == locked[key][1], f"Output digest mismatch {fmt} {n} {key}")
                row[key + "_sha256"] = digest
                row["comparisons"] += 1
            rows.append(row)
            print(f"{fmt} threads={n} effective={row['effective']} {row['backend']} PASS", flush=True)
    # The fixtures include a 25 GB plain VCF. Detect changes since the initial
    # digest without rereading all source data for a second time.
    require(all(stamp(p) == stamps[k] for k, p in files.items()) and not os.path.lexists(alternate)
            and sha(binary) == candidate and sha(Path(__file__)) == checker and locks() == locked,
            "Changed fixture, candidate, script or recovery locks")
    server["save"](out, rows)
    verify(out, candidate)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fixtures", "candidate", "output", "verify"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify, sha(args.candidate) if args.candidate else None)
    elif all((args.fixtures, args.candidate, args.output)):
        os.umask(0o077)
        run(args)
    else:
        parser.error("use --verify FILE [--candidate PATH] or supply --fixtures --candidate --output")
