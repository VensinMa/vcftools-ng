#!/usr/bin/env python3
"""Verify one paired LD or BGZF comparison and emit one TSV row per budget."""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import re
import runpy
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
runner = runpy.run_path(str(HERE / "run-dense-matrix.py"))
require, sha = runner["require"], runner["sha"]


def summarize(meta, rows):
    name, threads, repeats = (meta[k] for k in ("case", "threads", "repeats"))
    write = name in ("write", "selective")
    require(threads and len(threads) == len(set(threads)) and repeats > 0 and
            set(threads) <= set(runner["THREADS"]) and (write or 1 not in threads),
            "Invalid thread or repeat grid")
    versions = ("control", "dev")
    require(set(meta["binaries"]) == set(versions) and
            all(re.fullmatch("[a-f0-9]{64}", value) for value in meta["binaries"].values()),
            "Missing or invalid binary digests")
    require(meta["server_baseline"] == sha(runner["server"]["DEFAULT"] / "SHA256SUMS") and
            meta["blas"] == runner["matrix"]["LIMITS"], "Baseline or BLAS settings changed")
    if name == "selective":
        require(meta["dense_runner"] == sha(HERE / "run-dense-matrix.py"),
                "Selective measurement method changed")
        spec = runpy.run_path(str(HERE / "run-selective.py"))["definition"]()
    else:
        require(meta["previous"] == sha(runner["PREVIOUS"] / "SHA256SUMS"),
                "Previous reference changed")
        spec = runner["definitions"]().get(name)
    require(spec and meta["workload"] == spec, "Input, options or expected output changed")
    expected = set(itertools.product(threads, versions, range(1, repeats+1)))
    groups = {}
    for row in rows:
        n, version = int(row["threads"]), row["variant"]
        key = n, version, int(row["repeat"])
        require(key in expected, f"Unexpected or duplicate run {key}")
        expected.remove(key)
        reference = "decompress-cmp" if write else "full-decode-cmp"
        require(row["case"] == name and row["status"] == "PASS" and row["samples"] == "412"
                and row["reference"] == reference and
                all(row[k] == spec[k] for k in ("sha256", "backend", "total", "kept", "bytes")),
                f"Unverified result {key}")
        fields = ["wall_s", "user_s", "sys_s", "pipeline_s", "finalize_s"]
        if not write:
            fields.append("setup_s")
        times = [float(row[k]) for k in fields]
        require(all(math.isfinite(t) and t >= 0 for t in times) and times[0] > 0 and
                math.isfinite(times[1]+times[2]) and int(row["peak_rss_kib"]) > 0,
                f"Invalid measurement {key}")
        workers = int(row["compression_threads"])
        valid_pool = 1 <= workers <= min(n, 64) if write and n > 1 else workers == 0
        require(0 < int(row["input_threads"]) <= n and valid_pool
                and int(row["shards"]) > 0, f"Invalid worker count {key}")
        groups.setdefault((n, version), []).append(row)
    require(not expected, f"Missing {len(expected)} runs")

    output = []
    for n in sorted(threads):
        summary = dict(case=name, threads=n, repeats=repeats)
        for label in versions:
            group = groups[n, label]
            for field in ("input_threads", "compute_threads", "compression_threads", "shards"):
                values = {r[field] for r in group}
                if write and field == "compression_threads" and len(values) > 1:
                    # Backlog and hence the number of started workers can
                    # vary even for identical bytes and affinity budgets.
                    counts = [int(v) for v in values]
                    summary[label+"_"+field] = f"{min(counts)}-{max(counts)}"
                    continue
                require(len(values) == 1, f"Inconsistent {field} for {label} -t{n}")
                summary[label+"_"+field] = values.pop()
            wall = [float(r["wall_s"]) for r in group]
            cpu = [float(r["user_s"])+float(r["sys_s"]) for r in group]
            for metric, value in (("s", median(wall)), ("min_s", min(wall)),
                                  ("max_s", max(wall)), ("cpu_s", median(cpu))):
                summary[label+"_"+metric] = f"{value:.6f}"
            for field in ("setup_s", "pipeline_s", "finalize_s"):
                summary[label+"_"+field] = ("-" if write and field == "setup_s"
                                             else f"{median(float(r[field]) for r in group):.3f}")
        for key, suffix in (("change_pct", "_s"), ("cpu_change_pct", "_cpu_s")):
            ref = float(summary["control"+suffix])
            dev = float(summary["dev"+suffix])
            summary[key] = f"{(dev/ref-1)*100:+.2f}" if ref else "-"
        delta = float(summary["change_pct"])
        summary["trend"] = ("screen" if repeats < 3 else
                            "faster" if delta < -5 else "slower" if delta > 5 else "tie")
        output.append(summary)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    metadata = json.loads((folder / "manifest.json").read_text())
    summary = summarize(metadata, runner["read"](folder / "runs.tsv"))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(summary[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(summary)
