#!/usr/bin/env python3
"""Validate one server W13 comparison and print paired medians as TSV."""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import runpy
import statistics
import sys

HERE = Path(__file__).resolve().parent
jobs = runpy.run_path(str(HERE / "server-workloads.py"))
server = jobs["SERVER"]
require = server["require"]


def summarize(manifest, runs):
    formats, threads, repeats = (manifest[k] for k in ("formats", "threads", "repeats"))
    require(set(manifest["binaries"]) == {"control", "dev"}, "Expected control and dev")
    require(formats and len(formats) == len(set(formats)) and
            set(formats) <= set(server["FORMATS"]), "Invalid formats")
    require(threads and len(threads) == len(set(threads)) and min(threads) > 0 and
            repeats > 0, "Invalid thread or repeat list")
    reference = json.loads((server["DEFAULT"] / "coverage-manifest.json").read_text())
    require(manifest["options"] == reference["options"]["W13_genotype_ld"] and
            manifest["blas"] == reference["blas"], "Unexpected W13 options or BLAS settings")
    require(manifest["oracle_sha256"] == jobs["LD"] and
            manifest["inputs"] == server["sha"](server["FIRST"] / "inputs.sha256") and
            manifest["server_baseline"] == server["sha"](server["DEFAULT"] / "SHA256SUMS"),
            "Unrecognized W13 input, oracle or server baseline")
    expected = set(itertools.product(formats, threads, range(1, repeats + 1),
                                     ("control", "dev")))
    groups = {}
    for r in runs:
        fmt, n, version = r["format"], int(r["threads"]), r["variant"]
        key = fmt, n, int(r["repeat"]), version
        require(key in expected, f"Unexpected or duplicate run {key}")
        expected.remove(key)
        require(r["status"] == "PASS" and r["artifact_sha256"] == jobs["LD"] and
                r["samples"] == "412" and r["kept"] == r["total"] == "230000" and
                r["bytes"] == "12967649", f"W13 output mismatch in {key}")
        t, user, system = (float(r[k]) for k in ("wall_s", "user_s", "sys_s"))
        require(0 < t < math.inf and user >= 0 and system >= 0 and
                math.isfinite(user + system), f"Invalid timings in {key}")
        require(r["backend"] in {"plain-ranges", "indexed-regions", "stream"},
                f"Unrecognized backend in {key}")
        groups.setdefault((fmt, n, version), []).append((t, user + system, r["backend"]))
    require(not expected, f"Missing {len(expected)} runs")
    result = []
    for fmt, n in itertools.product(formats, threads):
        def stats(version):
            wall, cpu, backend = zip(*groups[fmt, n, version])
            require(len(set(backend)) == 1, f"Backend varied for {fmt}, {n}, {version}")
            return statistics.median(wall), statistics.median(cpu), backend[0]

        ref, ref_cpu, old_backend = stats("control")
        dev, dev_cpu, new_backend = stats("dev")
        delta = 100 * (dev / ref - 1)
        if old_backend != new_backend:
            trend = "backend-change"
        elif repeats < 3:
            trend = "screen"
        else:
            trend = "faster" if delta < -5 else "slower" if delta > 5 else "tie"
        result.append([fmt, n, repeats, old_backend, new_backend, f"{ref:.6f}", f"{dev:.6f}",
                       f"{delta:+.2f}", f"{ref / dev:.3f}", f"{ref_cpu:.6f}", f"{dev_cpu:.6f}", trend])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    metadata = json.loads((args.results / "manifest.json").read_text())
    rows = summarize(metadata, server["read_tsv"](args.results / "runs.tsv"))
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow("format threads repeats control_backend dev_backend control_s dev_s "
                    "change_pct speedup control_cpu_s dev_cpu_s trend".split())
    writer.writerows(rows)
