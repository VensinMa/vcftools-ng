#!/usr/bin/env python3
"""Aggregate verified serial timings into a TSV. A <=5% change is a tie."""
import argparse
import csv
import hashlib
import itertools
import json
import statistics
import sys
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("results", type=Path)
p.add_argument("oracle", type=Path)
p.add_argument("--legacy-formats", nargs="+", choices=["gzvcf", "vcf", "bcf"],
               help="Required only for the initial two-workload manifest without formats")
args = p.parse_args()
meta = json.loads((args.results / "manifest.json").read_text())
manifest = (args.oracle / "SHA256SUMS").read_bytes()
if hashlib.sha256(manifest).hexdigest() != meta["oracles"]:
    sys.exit("The oracle manifest is different from the one used in this run")
hashes = {name.lstrip("./"): sha for sha, name in
          (line.split() for line in manifest.decode().splitlines())}
if hashlib.sha256((args.oracle / "original.tsv").read_bytes()).hexdigest() != hashes["original.tsv"]:
    sys.exit("Original timings have changed since lock creation")
with (args.oracle / "original.tsv").open() as source:
    original = {(r["format"], r["workload"]): float(r["wall_s"])
                for r in csv.DictReader(source, delimiter="\t")}
formats = meta.get("formats", args.legacy_formats)
if not formats:
    p.error("Missing input formats in legacy manifest, provide --legacy-formats")
remaining = set(itertools.product(formats, meta["workloads"], meta["threads"],
                                  meta["binaries"], range(1, meta["repeats"] + 1)))
groups = {}
with (args.results / "runs.tsv").open() as source:
    for row in csv.DictReader(source, delimiter="\t"):
        key = row["format"], row["workload"], int(row["threads"])
        cell = (*key, row["variant"], int(row["repeat"]))
        if cell not in remaining:
            sys.exit(f"Unexpected or duplicate row {cell}")
        remaining.remove(cell)
        artifact = f'{key[0]}-{key[1]}{meta["workloads"][key[1]][1]}'
        if row["cmp"] != "PASS" or row["oracle_sha256"] != hashes[artifact]:
            sys.exit(f"Invalid gate at {key}")
        groups.setdefault(key, {}).setdefault(row["variant"], []).append(row)


if remaining or not groups:
    sys.exit(f"Incomplete matrix, missing {len(remaining)} rows")


def median(rows, field="wall_s"):
    return statistics.median(float(row[field]) for row in rows)


writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
writer.writerow("format workload threads repeats original_s control_s dev_s delta_pct "
                "dev_min_s dev_max_s vs_original vs_dev_t1 dev_cpu_pct dev_max_mib "
                "control_vcs dev_vcs".split())
for (fmt, work, n), variants in sorted(groups.items()):
    dev = variants["dev"]
    baseline = original[fmt, work]
    wall = median(dev)
    control = delta = control_cs = "-"
    if "control" in variants:
        ref = median(variants["control"])
        control = f"{ref:.4f}"
        delta = f"{100 * (wall/ref-1):+.2f}"
        control_cs = int(median(variants["control"], "voluntary_cs"))
    elapsed = [float(row["wall_s"]) for row in dev]
    t1 = groups.get((fmt, work, 1))
    scaling = f'{median(t1["dev"])/wall:.2f}' if t1 else "-"
    rss = max(int(row["peak_rss_kib"]) for row in dev) / 1024
    writer.writerow([fmt, work, n, len(dev), baseline, control, f"{wall:.4f}", delta,
                     f"{min(elapsed):.4f}", f"{max(elapsed):.4f}", f"{baseline/wall:.2f}",
                     scaling, f'{median(dev, "cpu_pct"):.1f}', f"{rss:.1f}", control_cs,
                     int(median(dev, "voluntary_cs"))])
