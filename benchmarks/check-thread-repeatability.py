#!/usr/bin/env python3
"""Compare repeated identical commands with interleaved auto/manual pairs."""
import argparse
import csv
import os
from pathlib import Path
import random
import runpy
from statistics import median


DRIVER = Path(__file__).with_name("run-thread-stability.py")
BENCH = runpy.run_path(str(DRIVER))
require, sha, tsv = (BENCH[k] for k in ("require", "sha", "tsv"))
SEED = 30122026
# The short plain count can select a single socket according to page
# residency. check-count-pairs.py verifies those repeat pairs separately.
CASES = [(size, fmt, task, "192" if size == "full" and fmt in ("indexed", "unindexed") else "96")
         for size, task in (("full", "counts"), ("small", "compressed"),
                            ("small", "recode"), ("small", "counts"))
         for fmt in ("plain", "indexed", "unindexed", "bcf")
         if (size, task, fmt) != ("small", "counts", "plain")]


def schedule(rounds):
    # Within each block, A and M are equally often first, second, or repeated.
    rng = random.Random(SEED)
    for size, fmt, task, budget in CASES:
        yield size, fmt, task, budget, 0, "warm", 0, budget
        for rep in range(1, rounds + 1):
            pairs = ["AA", "MM", "AM", "MA"]
            rng.shuffle(pairs)
            for pair in pairs:
                for pos, code in enumerate(pair, 1):
                    yield size, fmt, task, budget, rep, pair, pos, "auto" if code == "A" else budget


def protocol():
    return dict(seed=SEED, driver=sha(DRIVER), runner=sha(Path(__file__)), commands=BENCH["flags"](),
                locks={k: v for k, v in BENCH["reference_hashes"]().items() if k != "medium"},
                cases=[list(case) for case in CASES], cpu_mask="0-191", output="tmpfs",
                timing="Same timing and byte comparison as run-thread-stability. Exclude repeat 0.")


def summaries(spec, rows):
    require(all(spec.get(k) == v for k, v in protocol().items()), "Changed repeatability protocol")
    rounds = spec["rounds"]
    require(0 < rounds <= 1000 and len(rows) == len(CASES) * (1 + 8 * rounds), "Missing pairs")
    results = []
    for i, (row, trial) in enumerate(zip(rows, schedule(rounds)), 1):
        size, fmt, task, manual, rep, pair, pos, requested = trial
        require((row["size"], row["scenario"], row["task"], row["requested"], row["build"],
                 int(row["repeat"]), row["pair"], int(row["position"]), int(row["id"])) ==
                (size, fmt, task, requested, "dev", rep, pair, pos, i), f"Unexpected row {i}")
        gold = BENCH["FORMATS"][fmt] + ("-counts.tsv" if task == "counts" else "-recode.vcf")
        sites = BENCH["SITES"][size]
        require(row["cmp"] == "PASS" and row["oracle"] == spec["locks"][size][gold]
                and int(row["sites"]) == sites and int(row["bytes"]) > 0 and row["new_csi"] == "0"
                and int(row["kept"]) == (sites if task == "counts" else BENCH["KEPT"][size])
                and row["effective"] == manual and 0 < float(row["wall_s"]) < 86400,
                f"Unexpected output or CPU budget in row {i}")
        if (fmt == "plain" and task == "counts") or row.get("count_targets", "-") != "-":
            BENCH["check_count_plan"](row)
        if not rep:
            gaps = {"same": [], "mixed": []}
            deltas = {"AM": [], "MA": []}
            times = {"auto": [], manual: []}
            hashes = {row["compressed_sha256"]}
            continue
        hashes.add(row["compressed_sha256"])
        t = float(row["wall_s"])
        times[requested].append(t)
        if pos == 1:
            continue
        first = rows[i - 2]
        require(BENCH["stage"](first) == BENCH["stage"](row), f"Execution plan changed in pair at {i}")
        s = float(first["wall_s"])
        gaps["mixed" if pair in deltas else "same"].append(200 * abs(s - t) / (s + t))
        if pair in deltas:
            deltas[pair].append(100 * ((s / t if pair == "AM" else t / s) - 1))
        if len(gaps["same"]) + len(gaps["mixed"]) == 4 * rounds:
            if task == "compressed":
                require(len(hashes) == 1 and len(hashes.pop()) == 64, "Compressed output varies")
            effect = deltas["AM"] + deltas["MA"]
            results.append(dict(size=size, scenario=fmt, task=task, manual=manual,
                                pairs_per_group=len(effect),
                                same_gap_pct=f"{median(gaps['same']):.3f}",
                                mixed_gap_pct=f"{median(gaps['mixed']):.3f}",
                                same_over_5=sum(d > 5 for d in gaps["same"]),
                                mixed_over_5=sum(d > 5 for d in gaps["mixed"]),
                                auto_first_pct=f"{median(deltas['AM']):.3f}",
                                manual_first_pct=f"{median(deltas['MA']):.3f}",
                                paired_pct=f"{median(effect):.3f}",
                                auto_faster=sum(d < 0 for d in effect),
                                auto_median_s=f"{median(times['auto']):.6f}",
                                manual_median_s=f"{median(times[manual]):.6f}",
                                vs_manual_pct=BENCH["percent"](median(times["auto"]), median(times[manual]))))
    require(len(results) == len(CASES), "Incomplete repeatability study")
    return results


def verify(root, package, write=False):
    spec = BENCH["load"](root / "repeatability.json")
    require(spec["package"] == package, "Different repeatability binary")
    rows = tsv(root / "repeatability.tsv")
    summary = summaries(spec, rows)
    path = root / "repeat-summary.tsv"
    if write:
        BENCH["write_table"](path, summary)
    require(tsv(path) == [{k: str(v) for k, v in r.items()} for r in summary], "Changed pair summary")
    print(f"Verified {len(rows)} repeatability outputs, {(len(rows) - len(CASES)) // 2} paired trials.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "data", "receipt", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--rounds", type=int, default=12)
    args = p.parse_args()
    args.scratch = Path("/dev/shm")
    exe = args.candidate.resolve()
    package = BENCH["package"](exe)
    require(os.sched_getaffinity(0) == set(range(192)) and 0 < args.rounds <= 1000,
            "Unexpected CPU allocation or repeat count")
    spec = dict(**protocol(), utc=BENCH["now"](), rounds=args.rounds, package=package)
    receipt = BENCH["load"](args.receipt)
    for tier in spec["locks"]:
        BENCH["validate_data"](args.data, receipt, tier)
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "private").mkdir()
    BENCH["save"](args.output / "repeatability.json", spec)
    with (args.output / "repeatability.tsv").open("x", newline="") as out:
        for i, trial in enumerate(schedule(args.rounds), 1):
            args.size, fmt, task, _, rep, pair, pos, n = trial
            case = dict(locks=spec["locks"][args.size], commands=spec["commands"])
            row = BENCH["run_one"](args, case, i, "dev", exe, fmt, task, rep, n)
            row.update(pair=pair, position=pos)
            if i == 1:
                writer = csv.DictWriter(out, list(row), delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(i, fmt, task, rep, pair, n, row["wall_s"], "PASS", flush=True)
    for tier in spec["locks"]:
        BENCH["validate_data"](args.data, receipt, tier)
    verify(args.output, BENCH["package"](exe), write=True)


if __name__ == "__main__":
    main()
