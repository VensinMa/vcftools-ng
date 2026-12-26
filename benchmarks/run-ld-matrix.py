#!/usr/bin/env python3
"""Alternate two builds on the server W13 LD fixture, retaining timings only."""
import argparse
import csv
import fcntl
import os
from pathlib import Path
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
workloads = runpy.run_path(str(HERE / "server-workloads.py"))
server = workloads["SERVER"]
matrix = workloads["MATRIX"]
require, sha = server["require"], server["sha"]


def run(args):
    lab = args.lab.resolve()
    data = lab / "data/real230k"
    inputs = data / "SHA256SUMS"
    out = args.out.resolve()
    bins = {"control": args.control.resolve(), "dev": args.dev.resolve()}
    server["check_environment"]()
    baseline = server["verify"](server["DEFAULT"])
    require(server["machine"](lab) == baseline["machine"], "Server changed")
    require(out.parent.stat().st_dev == data.stat().st_dev == lab.stat().st_dev,
            "Output and input must share the baseline SSD")
    require(sha(inputs) == baseline["inputs"], "Input identity changed")
    subprocess.run(["sha256sum", "--check", "--strict", "SHA256SUMS"], cwd=data, check=True)
    _, opts, suffix, expected, mode = next(
        job for job in workloads["cases"](lab, lab, lab / "server-baseline-20261226/extra-oracles")
        if job[0] == "W13_genotype_ld")
    out.mkdir(mode=0o700)
    logs = out / "logs"
    logs.mkdir()
    hashes = {k: sha(path) for k, path in bins.items()}
    server["write_json"](out / "manifest.json", {
        "server_baseline": sha(server["DEFAULT"] / "SHA256SUMS"),
        "binaries": hashes, "threads": args.threads, "repeats": args.repeats,
        "formats": args.formats, "options": opts, "inputs": sha(inputs),
        "oracle_sha256": expected, "reference": mode,
        "runner": sha(Path(__file__)), "timing": sha(HERE / "run-workstation-matrix.py"),
        "blas": matrix["LIMITS"], "cache": baseline["cache"],
    })
    with (out / "runs.tsv").open("x", buffering=1) as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("format variant threads repeat wall_s user_s sys_s peak_rss_kib "
                        "backend projected kept total samples pipeline_s finalize_s "
                        "bytes artifact_sha256 status".split())
        for fmt in args.formats:
            source = data / ("subset." + matrix["EXT"][fmt])
            for repeat in range(1, args.repeats + 1):
                sweep = list(enumerate(args.threads))
                if repeat % 2 == 0:
                    sweep.reverse()
                for i, n in sweep:
                    order = list(bins)
                    if (repeat + i) % 2 == 0:
                        order.reverse()
                    for label in order:
                        tag = f"{fmt}-{label}-t{n}-r{repeat}"
                        prefix = logs / tag
                        wall, usage = matrix["measure"](
                            [bins[label], "--" + fmt, source, "--threads", str(n), *opts,
                             "--out", prefix], prefix)
                        log = dict(line.split(": ", 1) for line in
                                   prefix.with_suffix(".log").read_text().splitlines()
                                   if ": " in line)
                        require(log["Effective threads"] == str(n) and
                                log["Exit status"] == "success" and
                                log["Selected samples"] == "412" and
                                log["Total sites"] == log["Kept sites"] == "230000",
                                f"Unexpected workload or allocation: {tag}")
                        artifact = Path(str(prefix) + suffix)
                        actual = sha(artifact)
                        require(actual == expected, f"LD output mismatch: {tag} {actual}")
                        writer.writerow([fmt, label, n, repeat, f"{wall:.6f}", usage.ru_utime,
                                         usage.ru_stime, usage.ru_maxrss, log["Selected backend"],
                                         log.get("LD GT-only projected records", "-"),
                                         log["Kept sites"], log["Total sites"], log["Selected samples"],
                                         log["Stage time [ordered input/compute/commit]"].split()[0],
                                         log["Stage time [output finalization]"].split()[0],
                                         artifact.stat().st_size, actual, "PASS"])
                        artifact.unlink()
                        print(f"{tag} {wall:.3f}s PASS", flush=True)
    require(hashes == {k: sha(path) for k, path in bins.items()}, "Binary changed")
    require(server["machine"](lab) == baseline["machine"], "Server changed during run")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "dev", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--lab", type=Path, default=server["LAB"])
    parser.add_argument("--formats", nargs="+", choices=matrix["EXT"], default=["vcf"])
    parser.add_argument("--threads", nargs="+", type=int, default=server["THREADS"])
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1 or min(args.threads) < 1 or any(
            len(set(a)) != len(a) for a in (args.threads, args.formats)):
        parser.error("Use positive repeats, positive distinct threads and distinct formats")
    os.umask(0o077)
    with (args.lab / ".server-benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args)
