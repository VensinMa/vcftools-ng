#!/usr/bin/env python3
"""Check the 32-reader NUMA transition with and without a restricted CPU set."""
import argparse
from collections import defaultdict
import itertools
import os
from pathlib import Path
import random
import runpy
from statistics import median

BENCH = runpy.run_path(str(Path(__file__).with_name("run-thread-stability.py")))
require = BENCH["require"]
BUDGETS = (49, 50, 56, 59, 60, 62)
INPUTS = ("plain", "indexed", "unindexed")
MODES = ("host", "even", "room")
HOST = set(range(192))


def first_node(n, mode):
    # The second socket starts at CPU 48. Both restricted masks have N
    # physical cores, but only one has space for a local 32-reader stage.
    return (n + 1) // 2 if mode == "even" else 32


def allocation(n, mode):
    first = first_node(n, mode)
    return f"0-{first - 1},48-{47 + n - first}"


def schedule(rounds):
    rng = random.Random(301226)
    for source in INPUTS:
        for rep in range(rounds + 1):
            budgets = list(BUDGETS)
            rng.shuffle(budgets)
            for n in budgets:
                modes = list(MODES)
                rng.shuffle(modes)
                for mode in modes:
                    yield source, rep, n, mode


def verify(rows, digest, rounds):
    refs = BENCH["reference_hashes"]()["small"]
    samples = defaultdict(list)
    for i, (row, case) in enumerate(itertools.zip_longest(rows, schedule(rounds)), 1):
        require(row and case, "Incomplete text placement test")
        source, rep, n, mode = case
        ref = refs[BENCH["FORMATS"][source] + "-recode.vcf"]
        require((int(row["id"]), row["scenario"], int(row["repeat"]), row["mode"]) ==
                (i, source, rep, mode), "Changed NUMA comparison order")
        require(row["binary"] == digest and row["mask"] == allocation(n, mode)
                and row["effective"] == row["requested"] == str(n) and row["readers"] == "32"
                and row["local_text"] == ("-" if mode == "even" else "32"),
                f"Unexpected CPU group at row {i}")
        require(row["sites"] == "230000" and row["kept"] == "118305"
                and row["task"] == "recode" and row["new_csi"] == "0" and row["oracle"] == ref
                and row["cmp"] == "PASS" and 0 < float(row["wall_s"]) < 3600,
                f"Invalid text result at row {i}")
        if rep:
            samples[source, n, mode].append(float(row["wall_s"]))
    summary = []
    for source in INPUTS:
        for n in BUDGETS:
            host, even, room = (median(samples[source, n, m]) for m in MODES)
            summary.append(dict(scenario=source, requested=str(n), rounds=str(rounds),
                                host_s=f"{host:.6f}", even_s=f"{even:.6f}", room_s=f"{room:.6f}",
                                room_vs_even_pct=f"{100 * (room / even - 1):.3f}",
                                host_vs_even_pct=f"{100 * (host / even - 1):.3f}"))
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for option in ("data", "receipt", "candidate", "output"):
        ap.add_argument("--" + option, type=Path, required=True)
    ap.add_argument("--rounds", type=int, default=13)
    args = ap.parse_args()
    require(0 < args.rounds < 1000 and os.sched_getaffinity(0) == HOST,
            "Expected the full dual EPYC allocation and a positive round count")
    args.size = "small"
    args.scratch = Path("/dev/shm")
    BENCH["validate_data"](args.data, BENCH["load"](args.receipt), args.size)
    spec = dict(locks=BENCH["reference_hashes"]()[args.size], commands=BENCH["flags"]())
    binary = BENCH["package"](args.candidate)["binary"]
    args.output.mkdir()
    (args.output / "private").mkdir()
    rows = []
    for i, (source, rep, n, mode) in enumerate(schedule(args.rounds), 1):
        first = first_node(n, mode)
        allowed = HOST if mode == "host" else set(range(first)) | set(range(48, 48 + n - first))
        try:
            os.sched_setaffinity(0, allowed)
            row = BENCH["run_one"](args, spec, i, "dev", args.candidate, source, "recode", rep, str(n))
        finally:
            os.sched_setaffinity(0, HOST)
        rows.append(dict(mode=mode, binary=binary, **row))
        print(i, source, rep, n, mode, row["wall_s"], flush=True)
    dest = args.output / "text-placement.tsv"
    BENCH["write_table"](dest, rows)
    results = verify(BENCH["tsv"](dest), binary, args.rounds)
    BENCH["write_table"](args.output / "text-placement-summary.tsv", results)
    print(f"Verified {len(rows)} text placement outputs.")


if __name__ == "__main__":
    main()
