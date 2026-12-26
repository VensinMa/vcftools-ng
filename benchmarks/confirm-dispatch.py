#!/usr/bin/env python3
"""Repeat short single and concurrent cases independently of the first paired sweep."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import runpy
import tempfile

HERE = Path(__file__).resolve().parent
d = runpy.run_path(str(HERE / "run-dispatch.py"))
require, sha, read = (d[k] for k in ("require", "sha", "read"))
ALL = {**d["plan"]("concurrent"), **d["plan"]("pressure"), **d["plan"]("stability")}
CASES = ["bcf-auto-2", "bcf-late-2", "bgzf-auto-2", "bgzf-late-2",
         "bcf-late-4", "bgzf-late-8",
         *[f"bcf-fixed-{n}" for n in (48, 64, 80, 88, 95, 96, 128)],
         "bgzf-fixed-96", "bgzf-fixed-128",
         *[f"bcf-{n}" for n in ("auto", 48, 64, 96, 128, 192)]]
PLAN = {name: ALL[name] for name in CASES}


def schedule(rounds):
    # Move each case through different positions in the run. Within a
    # case, keep alternating the order of the two frozen binaries.
    for rnd in range(rounds):
        order = list(enumerate(CASES))
        cut = (rnd * 8) % len(order)
        for idx, name in order[cut:] + order[:cut]:
            for label in ("integrated", "candidate")[::1 if (rnd + idx) % 2 == 0 else -1]:
                yield rnd + 1, name, label


def verify(out, binaries):
    meta = json.loads((out / "manifest.json").read_text())
    expected, hashes = d["locks"]({"bcf", "bgzf"}, None)
    require(meta["binaries"] == binaries and meta["runner"] == sha(HERE / "run-dispatch.py")
            and meta["driver"] == sha(Path(__file__)) and meta["plan"] == PLAN
            and meta["expected"] == expected and meta["inputs"] == hashes and meta["rounds"] > 0,
            "Invalid confirmation manifest")
    raw = read(out / "raw.tsv")
    sequence = [(rnd, case, label, j, n) for rnd, case, label in schedule(meta["rounds"])
                for j, n in enumerate(PLAN[case]["requests"], 1)]
    require(len(raw) == len(sequence), "Incomplete confirmation")
    for r, (rnd, case, label, j, n) in zip(raw, sequence):
        require((int(r["round"]), r["case"], r["variant"], int(r["job"]), r["threads"])
                == (rnd, case, label, j, str(n or "auto")) and r["source"] == PLAN[case]["inputs"][j - 1]
                and r["rows"] == "230000" and r["check"] == "PASS" and r["comparisons"] == "5"
                and (not n or int(r["effective"]) == n) and int(r["effective"]) == len(d["mask"](r["mask"]))
                and (len(PLAN[case]["requests"]) > 1 or int(r["effective"]) == (n or 96))
                and int(r["wall_ns"]) > 0 and float(r["cpu_ms"]) > 0
                and int(r["start_ns"]) >= PLAN[case]["spacing_ms"] * 1_000_000 * (j - 1),
                f"Invalid confirmation for {case}")
    groups = list(d["batches"](raw))
    for name, data in (("batches", groups), ("summary", d["summaries"](groups))):
        require(read(out / f"{name}.tsv") == [{k: str(v) for k, v in r.items()} for r in data],
                f"Changed confirmation {name}")
    print(f"PASS {len(groups)} confirmation batches, {len(raw)} jobs, {len(raw)*5} output checks")


def run(args):
    d["base"]["check_environment"]()
    require(os.sched_getaffinity(0) == d["CPUS"] and not any(os.environ.get(k) for k in (
        "SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
        "Use the unrestricted EPYC host")
    out = args.output.resolve()
    require(args.rounds > 0 and not out.is_relative_to(HERE.parent), "Use private scratch storage")
    bins = {k: getattr(args, k).resolve() for k in ("integrated", "candidate")}
    expected, hashes = d["locks"]({"bcf", "bgzf"}, None)
    files = d["paths"](args, hashes)
    stamps = {k: d["large"]["stamp"](f) for k, f in files.items()}
    require({k: sha(p) for k, p in files.items()} == hashes, "Unexpected fixtures")
    digests = {k: sha(v) for k, v in bins.items()}
    out.mkdir(mode=0o700)
    d["base"]["write_json"](out / "manifest.json", dict(utc=datetime.now(timezone.utc).isoformat(),
        plan=PLAN, rounds=args.rounds, runner=sha(HERE / "run-dispatch.py"), driver=sha(Path(__file__)),
        binaries=digests, inputs=hashes, expected=expected, options=list(d["OPTIONS"]),
        timing="Same launch, wait4 and SHA-256 checks as run-dispatch.py. Independent rotating order."))
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as td:
        for rnd, name, label in schedule(args.rounds):
            children = d["measure"](bins[label], PLAN[name], files, expected, Path(td), label)
            jobs = [dict(case=name, variant=label, round=rnd, **r) for r in children]
            print(rnd, name, label, next(d["batches"](jobs))["batch_ms"], flush=True)
            rows.extend(jobs)
    require(digests == {k: sha(v) for k, v in bins.items()}
            and stamps == {k: d["large"]["stamp"](p) for k, p in files.items()}, "Files changed")
    batches = list(d["batches"](rows))
    for name, data in (("raw", rows), ("batches", batches), ("summary", list(d["summaries"](batches)))):
        d["save"](out / f"{name}.tsv", data)
    verify(out, digests)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("integrated", "candidate", "subset", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=15)
    run(parser.parse_args())
