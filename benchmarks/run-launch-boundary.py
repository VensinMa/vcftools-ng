#!/usr/bin/env python3
"""Recheck short mixed-job regressions and both sides of the 96-core boundary."""
import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import runpy
import tempfile

HERE = Path(__file__).resolve().parent
LAUNCH = HERE / "run-launch.py"
replay = runpy.run_path(str(LAUNCH))
d = replay["d"]
require, read, save, sha = (d[k] for k in ("require", "read", "save", "sha"))
CANDIDATE = "d005fec256d8435dad84edd01dcdc5df5716ca1a277327dd4a06d8fa577dc6e9"
ROUNDS = 31


def plan():
    jobs = {}

    def add(name, key, a, b):
        jobs[name] = dict(inputs=[key, key], requests=[a, b], spacing_ms=0)

    for key, widths in (("bcf", (88, 92, 94, 95, 96)), ("bgzf", (48, 95, 96))):
        for n in widths:
            add(f"{key}-{n}", key, n, 0)
    add("bgzf-manual-2", "bgzf", 48, 48)
    add("bgzf-auto-2", "bgzf", 0, 0)
    for key, widths in (("bcf", (88, 94, 95, 96)), ("bgzf", (48, 95))):
        for n in widths:
            add(f"large-{key}-{n}-0", "large-" + key, n, 0)
    add("large-bgzf-manual-2", "large-bgzf", 48, 48)
    add("large-bgzf-auto-2", "large-bgzf", 0, 0)
    return jobs


def manifest():
    tasks = plan()
    expected, hashes = replay["validate_inputs"](tasks)
    return dict(runner=sha(Path(__file__)), launch=sha(LAUNCH), dispatch=sha(replay["DISPATCH"]),
                binaries=dict(control=replay["CONTROL"], candidate=CANDIDATE),
                options=list(d["OPTIONS"]), rounds=ROUNDS, plan=tasks, expected=expected, inputs=hashes,
                timing="Paired launches in alternating order with zero requested delay. "
                       "Elapsed from the first launch to the last exit. Check five hashes after each process.")


def verify(folder):
    meta = json.loads((folder / "manifest.json").read_text())
    meta.pop("utc")
    require(meta == manifest(), "Changed test plan, binaries or input identities")
    rows = read(folder / "raw.tsv")
    i = 0
    for rnd, name, label in replay["order"](plan(), ROUNDS):
        spec = meta["plan"][name]
        for j, (key, n) in enumerate(zip(spec["inputs"], spec["requests"], strict=True), 1):
            row = rows[i]
            i += 1
            require((row["case"], row["variant"], int(row["round"]), int(row["job"]),
                     row["source"], row["threads"]) == (name, label, rnd, j, key, str(n or "auto")),
                    "Unexpected process order")
            mask = d["mask"](row["mask"])
            require(mask <= d["CPUS"] and 0 < len(mask) == int(row["effective"]) <= 96
                    and (not n or n == len(mask)) and int(row["group"]) in (1, 2)
                    and row["check"] == "PASS" and int(row["rows"]) == d["COUNTS"][key]
                    and int(row["comparisons"]) == len(meta["expected"][key]) == 5
                    and int(row["wall_ns"]) > 0 and int(row["start_ns"]) >= 0
                    and float(row["cpu_ms"]) > 0 and int(row["rss_kib"]) > 0,
                    "Invalid comparison, timing or CPU limit")
    require(len(rows) == i, "Unexpected extra processes")
    batches = list(d["batches"](rows))
    for key, computed in (("batches", batches), ("summary", d["summaries"](batches))):
        require(read(folder / (key + ".tsv")) ==
                [{k: str(val) for k, val in r.items()} for r in computed], "Changed " + key)
    print("BOUNDARY PASS", len(batches), "batches", i, "processes", 5*i, "outputs")
    return meta


def run(args):
    d["base"]["check_environment"]()
    require(os.sched_getaffinity(0) == d["CPUS"] and not any(os.environ.get(k) for k in
            ("SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT"))
            and all(Path(f"/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list")
                    .read_text().strip() == f"{i},{i+96}" for i in range(96)), "Expected full EPYC allocation")
    folder = args.output.resolve()
    require(not folder.is_relative_to(HERE.parent), "Use private scratch outside the repository")
    spec = manifest()
    files = d["paths"](args, spec["inputs"])
    binaries = {k: getattr(args, k).resolve() for k in spec["binaries"]}
    stamps = {k: d["large"]["stamp"](v) for k, v in files.items()}
    require({k: sha(f) for k, f in files.items()} == spec["inputs"]
            and {k: sha(p) for k, p in binaries.items()} == spec["binaries"], "Wrong inputs or builds")
    folder.mkdir(mode=0o700)
    d["base"]["write_json"](folder / "manifest.json",
                            dict(utc=datetime.now(timezone.utc).isoformat(), **spec))
    rows = []
    with tempfile.TemporaryDirectory(dir=folder) as td, (folder / "raw.tsv").open("x", buffering=1) as f:
        for rnd, name, label in replay["order"](spec["plan"], ROUNDS):
            observed = d["measure"](binaries[label], spec["plan"][name], files,
                                    spec["expected"], Path(td), "candidate")
            pair = [dict(case=name, variant=label, round=rnd, **r) for r in observed]
            if not rows:
                writer = csv.DictWriter(f, fieldnames=pair[0], delimiter="\t", lineterminator="\n")
                writer.writeheader()
            rows.extend(pair)
            writer.writerows(pair)
            if len(rows) % (4 * len(spec["plan"])) == 0:
                print("PASS", rnd, "rounds", len(rows), "processes", flush=True)
    require(stamps == {k: d["large"]["stamp"](p) for k, p in files.items()}
            and {k: sha(p) for k, p in binaries.items()} == spec["binaries"], "Inputs or builds changed")
    batches = list(d["batches"](rows))
    save(folder / "batches.tsv", batches)
    save(folder / "summary.tsv", list(d["summaries"](batches)))
    verify(folder)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("control", "candidate", "subset", "recovered", "output", "verify"):
        parser.add_argument("--" + field, type=Path)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    elif all((args.control, args.candidate, args.subset, args.recovered, args.output)):
        run(args)
    else:
        parser.error("Specify --verify DIR or the builds, both input directories and a new output directory")
