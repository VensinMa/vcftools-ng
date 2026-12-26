#!/usr/bin/env python3
"""Isolate reader placement by shared L3 cache on the dual-socket EPYC test host."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import runpy
from statistics import median
import tempfile

HERE = Path(__file__).resolve().parent
d = runpy.run_path(str(HERE / "run-dispatch.py"))
require, sha, read, mask = (d[key] for key in ("require", "sha", "read", "mask"))
SOURCES = ("bcf", "bgzf", "large-bcf", "large-bgzf")
PLAN = {f"{src}-{label}": dict(inputs=[src]*len(requests), requests=requests, spacing_ms=0)
        for src in SOURCES for label, requests in (("auto", [0]), ("solo", [64]), ("pair", [64, 0]))}
ROUNDS = {"small": 15, "large": 11}
VARIANTS = ("initial", "candidate")


def sequence():
    # Rotate each group through every position and alternate which
    # build runs first. Keep the 230k and 2.3M files in separate sweeps.
    for size, times in ROUNDS.items():
        cases = [key for key in PLAN if key.startswith("large-") == (size == "large")]
        for r in range(times):
            offset = r % len(cases)
            for key in cases[offset:] + cases[:offset]:
                for label in VARIANTS[::1 if (cases.index(key) + r) % 2 == 0 else -1]:
                    yield key, label, r + 1


def components(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["case"], row["variant"], int(row["job"])].append(row)
    for (name, label, i), jobs in groups.items():
        times = sorted(int(row["wall_ns"]) / 1e6 for row in jobs)
        yield dict(case=name, variant=label, job=i, threads=jobs[0]["threads"],
                   effective=jobs[0]["effective"], rounds=len(jobs),
                   median_ms=round(median(times), 3), p90_ms=round(times[(9*len(times)-1)//10], 3),
                   cpu_ms=round(median(float(j["cpu_ms"]) for j in jobs), 3))


def tables(rows):
    batches = list(d["batches"](rows))
    return {"batches": batches, "summary": list(d["summaries"](batches)), "components": list(components(rows))}


def settings(binaries):
    expected, hashes = d["locks"](set(SOURCES), None)
    return dict(inputs=hashes, expected=expected, plan=PLAN, binaries=binaries, rounds=ROUNDS,
                options=list(d["OPTIONS"]), driver=sha(Path(__file__)), runner=sha(HERE / "run-dispatch.py"))


def verify(out, binaries):
    meta = json.loads((out / "manifest.json").read_text())
    require(all(meta[k] == v for k, v in settings(binaries).items()), "Changed placement experiment")
    rows = read(out / "raw.tsv")
    pos = 0
    for case, label, rnd in sequence():
        group = PLAN[case]
        cpus = []
        for job, (src, n) in enumerate(zip(group["inputs"], group["requests"], strict=True), 1):
            row = rows[pos]
            pos += 1
            cpus.append(mask(row["mask"]))
            width = n or (96 if case.endswith("-auto") else 48)
            caches = int(row["cache_groups"])
            if label == "initial":
                require(caches == 0, "Unexpected cache-aware control")
            elif case.endswith("-auto"):
                require(caches == 12, "Missing default L3 grouping")
            elif case.endswith("-solo"):
                require(caches == 8, "Missing explicit L3 grouping")
            else:
                require(0 <= caches <= 12, "Invalid cache group count")
            require((row["case"], row["variant"], int(row["round"]), int(row["job"])) ==
                    (case, label, rnd, job) and row["source"] == src and row["threads"] == str(n or "auto")
                    and int(row["effective"]) == len(cpus[-1]) == width and cpus[-1] <= d["CPUS"]
                    and int(row["explicit"]) == int(not case.endswith("-auto"))
                    and int(row["rows"]) == d["COUNTS"][src]
                    and int(row["start_ns"]) >= 0 and int(row["wall_ns"]) > 0 and float(row["cpu_ms"]) > 0
                    and row["check"] == "PASS" and int(row["comparisons"]) == len(d["OPTIONS"]),
                    "Unexpected allocation or output in " + case)
        if len(cpus) == 1:
            solo = set(range(96)) if case.endswith("-auto") else set(range(32)) | set(range(48, 80))
            require(cpus[0] == solo, "Single-job placement changed")
        else:
            physical = {c % 96 for c in set.union(*cpus)}
            require(cpus[0].isdisjoint(cpus[1]) and len(physical) == 96,
                    "A CPU was reused while another core was free")
    require(pos == len(rows), "Unexpected extra records")
    data = tables(rows)
    for name, values in data.items():
        require(read(out / f"{name}.tsv") == [{k: str(v) for k, v in r.items()} for r in values],
                "Inconsistent " + name)
    print(f"PASS {len(data['batches'])} placement batches, {pos} processes and {pos*5} comparisons")


def run(args):
    d["base"]["check_environment"]()
    require(os.sched_getaffinity(0) == d["CPUS"] and not any(os.environ.get(k) for k in (
        "SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
        "Use the full EPYC allocation")
    out = args.output.resolve()
    require(not out.exists() and not out.is_relative_to(HERE.parent), "Use a new private output path")
    bins = {key: getattr(args, key).resolve() for key in VARIANTS}
    ids = {k: sha(p) for k, p in bins.items()}
    require(len(set(ids.values())) == len(ids), "Supply two distinct builds")
    meta = settings(ids)
    files = d["paths"](args, meta["inputs"])
    stamps = {k: d["large"]["stamp"](f) for k, f in files.items()}
    require({k: sha(p) for k, p in files.items()} == meta["inputs"], "Unexpected files")
    out.mkdir(mode=0o700)
    d["base"]["write_json"](out / "manifest.json", dict(utc=datetime.now(timezone.utc).isoformat(),
        timing="Launch to wait4 per process, batch start to last exit. No external placement.", **meta))
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as td:
        for case, label, rnd in sequence():
            # Both builds report the process-wide startup CPU allocation.
            commands = d["measure"](bins[label], PLAN[case], files, meta["expected"], Path(td), "candidate")
            jobs = [dict(case=case, variant=label, round=rnd, **r) for r in commands]
            rows.extend(jobs)
            print(rnd, case, label, next(d["batches"](jobs))["batch_ms"], flush=True)
    require({k: sha(p) for k, p in bins.items()} == ids
            and stamps == {k: d["large"]["stamp"](p) for k, p in files.items()}, "Inputs changed")
    d["save"](out / "raw.tsv", rows)
    for name, values in tables(rows).items():
        d["save"](out / f"{name}.tsv", values)
    verify(out, ids)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in (*VARIANTS, "subset", "recovered", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    run(parser.parse_args())
