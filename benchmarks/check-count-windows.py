#!/usr/bin/env python3
"""Compare large plain VCF counts with the same executable and a forced read-only map."""
import argparse
from collections import defaultdict
import csv
from math import ceil, isfinite
import os
from pathlib import Path
import runpy
from statistics import median

DRIVER = Path(__file__).with_name("run-thread-stability.py")
BENCH = runpy.run_path(str(DRIVER))
require, sha, tsv = (BENCH[k] for k in ("require", "sha", "tsv"))
ROUNDS = {"8": 6, "16": 12, "96": 24, "auto": 24}
ACCESS = {"dev": "fused aligned byte ranges", "mapped": "zero-copy mapped aligned ranges"}


def schedule():
    for n, rounds in ROUNDS.items():
        for rep in range(rounds + 1):
            for label in (list(ACCESS) if rep % 2 else list(ACCESS)[::-1]):
                yield n, rep, label


def protocol():
    return dict(driver=sha(DRIVER), runner=sha(Path(__file__)), commands=BENCH["flags"](),
                locks=BENCH["reference_hashes"]()["full"], rounds=ROUNDS, cpu_mask="0-191",
                control="VCFTOOLS_NG_TEST_PLAIN_ACCESS=mmap", output="tmpfs",
                timing="Alternate the two orders. Exclude repeat 0. P90 uses the nearest rank.")


def verify(root, package, write=False):
    spec = BENCH["load"](root / "windows.json")
    require(spec == dict(protocol(), package=package), "Changed access protocol")
    samples = tsv(root / "windows-runs.tsv")
    require(len(samples) == len(list(schedule())), "Incomplete read window test")
    groups = defaultdict(list)
    plans = {}
    for i, ((n, rep, label), row) in enumerate(zip(schedule(), samples), 1):
        expected = dict(id=i, size="full", scenario="plain", task="counts", build=label,
                        requested=n, repeat=rep, effective=96 if n == "auto" else n,
                        backend="fast-counts-plain", access=ACCESS[label], cmp="PASS",
                        oracle=spec["locks"]["vcf-counts.tsv"], sites=11230392, kept=11230392)
        require(all(row[k] == str(v) for k, v in expected.items()), f"Unexpected read window row {i}")
        BENCH["check_count_plan"](row)
        plan = BENCH["stage"](row)
        require(plans.setdefault(row["effective"], plan) == plan, f"CPU or shard mismatch at row {i}")
        require(isfinite(float(row["wall_s"])) and float(row["wall_s"]) > 0, "Invalid elapsed time")
        if rep:
            groups[n, label].append(float(row["wall_s"]))
    summary = []
    for n, count in ROUNDS.items():
        for label in ACCESS:
            values = sorted(groups[n, label])
            require(len(values) == count, "Missing access trial")
            summary.append(dict(requested=n, access=label, runs=count, min_s=f"{min(values):.6f}",
                                median_s=f"{median(values):.6f}",
                                p90_s=f"{values[ceil(.9 * count) - 1]:.6f}",
                                max_s=f"{max(values):.6f}"))
    path = root / "windows-summary.tsv"
    if write:
        BENCH["write_table"](path, summary)
    require(tsv(path) == [{k: str(v) for k, v in row.items()} for row in summary],
            "Changed read window summary")
    print(f"Verified {len(samples)} plain count outputs and {sum(ROUNDS.values())} access pairs.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "data", "receipt", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    args.scratch = Path("/dev/shm")
    args.size = "full"
    require(os.sched_getaffinity(0) == set(range(192)), "Use the full server")
    receipt = BENCH["load"](args.receipt)
    BENCH["validate_data"](args.data, receipt, args.size)
    exe = args.candidate.resolve()
    spec = dict(protocol(), package=BENCH["package"](exe))
    (args.output / "private").mkdir(parents=True)
    BENCH["save"](args.output / "windows.json", spec)
    with (args.output / "windows-runs.tsv").open("x", newline="") as out:
        for i, (n, rep, label) in enumerate(schedule(), 1):
            row = BENCH["run_one"](args, spec, i, label, exe, "plain", "counts", rep, n,
                                   map_counts=label == "mapped")
            log = (args.output / "private" / f"{i:05d}.log").read_text()
            require(f"Input backend: fast-counts-plain ({ACCESS[label]} with " in log,
                    f"Unexpected input policy at row {i}")
            row["access"] = ACCESS[label]
            if i == 1:
                writer = csv.DictWriter(out, list(row), delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(i, n, rep, label, row["wall_s"], "PASS", flush=True)
    BENCH["validate_data"](args.data, receipt, args.size)
    verify(args.output, BENCH["package"](exe), write=True)


if __name__ == "__main__":
    main()
