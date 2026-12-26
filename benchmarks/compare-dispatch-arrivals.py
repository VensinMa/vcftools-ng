#!/usr/bin/env python3
"""Measure the cost of starting a default scan before or after a large fixed job."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import runpy
import tempfile

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "run-dispatch.py"
d = runpy.run_path(str(RUNNER))
require, read, save, sha, mask = (d[k] for k in ("require", "read", "save", "sha", "mask"))


def plan(paired=False):
    tasks = {}

    def add(name, inputs, requests, spacing, rounds=11):
        tasks[name] = dict(inputs=inputs, requests=requests, spacing_ms=spacing, rounds=rounds)

    for src in ("bcf", "bgzf"):
        if paired:
            for n in (64, 80, 88):
                add(f"{src}-{n}-fixed", [src, src], [n, 0], 28)
            for n in (64, 88):
                add(f"large-{src}-{n}-fixed", ["large-"+src]*2, [n, 0], 120, 7)
            continue
        for n in (64, 80, 88):
            add(f"{src}-{n}-together", [src, src], [n, 0], 0)
            add(f"{src}-{n}-fixed", [src, src], [n, 0], 28)
            add(f"{src}-{n}-auto", [src, src], [0, n], 28)
        add(f"{src}-80-two", [src]*3, [80, 0, 0], 0)
        # Distinct files. The first job always has ten times as many rows.
        sources = ["large-"+src, src]
        add(f"{src}-files-fixed", sources, [64, 0], 120, 7)
        add(f"{src}-files-auto", sources, [0, 64], 120, 7)
    return tasks


def schedule(tasks, control):
    items = list(tasks)
    versions = (control, "candidate")
    for repeat in range(11):
        first = repeat*7 % len(items)
        for i in range(first, first + len(items)):
            name = items[i % len(items)]
            if tasks[name]["rounds"] > repeat:
                for variant in versions[::1 if (i + repeat) % 2 == 0 else -1]:
                    yield name, variant, repeat+1


def metadata(binaries):
    tasks = plan("preceding" in binaries)
    expected, inputs = d["locks"]({s for case in tasks.values() for s in case["inputs"]}, None)
    return dict(binaries=binaries, plan=tasks, inputs=inputs, expected=expected, options=list(d["OPTIONS"]),
                driver=sha(Path(__file__)), runner=sha(RUNNER))


def check_pair(fixed, automatic, variant):
    # On this EPYC, CPU i and i+96 share a core. A 64/80/88-thread job
    # starts alone, then a 48-CPU default job can use idle SMT siblings.
    chosen = mask(fixed["mask"])
    peer = mask(automatic["mask"])
    n = int(fixed["threads"])
    require(int(fixed["group"]) == 1 and int(automatic["group"]) == 2
            and len(peer) == 48 and chosen.isdisjoint(peer)
            and {c % 96 for c in chosen | peer} == set(range(96))
            and len({c % 96 for c in peer}) == 48
            and sum(c % 96 < 48 for c in chosen) == n//2, "Unexpected mixed-job CPU overlap")
    left = sum(c % 96 < 48 for c in peer)
    groups = int(automatic["cache_groups"])
    if variant == "candidate":
        require(left == 24 and groups == len({c % 96 // 8 for c in peer}),
                "Default job missing balanced siblings or cache groups")
    else:
        require(left == n//2 and groups == 0, "Unexpected earlier mixed-job placement")


def verify(out, binaries):
    meta = json.loads((out/"manifest.json").read_text())
    require(all(meta[k] == v for k, v in metadata(binaries).items()), "Incorrect arrival test matrix")
    raw = read(out/"raw.tsv")
    pos = 0
    paired = "preceding" in binaries
    control = "preceding" if paired else "integrated"
    for case, variant, rnd in schedule(meta["plan"], control):
        spec = meta["plan"][case]
        previous = 0
        for j, (source, request) in enumerate(zip(spec["inputs"], spec["requests"], strict=True)):
            row = raw[pos]
            pos += 1
            width = int(row["effective"])
            start = int(row["start_ns"])
            allowed = mask(row["mask"])
            backend = "indexed-regions" if source.endswith("bcf") else "fast-site-stats-indexed-bgzf"
            require((row["case"], row["variant"], int(row["round"]), int(row["job"])) ==
                    (case, variant, rnd, j+1) and row["threads"] == str(request or "auto")
                    and row["source"] == source and int(row["rows"]) == d["COUNTS"][source]
                    and width == len(allowed) > 0 and allowed <= d["CPUS"] and (not request or request == width)
                    and row["backend"] == backend and row["compute"] == "fused"
                    and int(row["wall_ns"]) > 0 and float(row["cpu_ms"]) > 0
                    and (not j and start == 0 or j and start-previous >= spec["spacing_ms"]*1_000_000)
                    and row["check"] == "PASS" and int(row["comparisons"]) == 5,
                    f"Mismatch in {case} {variant} {rnd} job {j+1}")
            if variant == "candidate":
                fixed, total = int(row["explicit"]), int(row["group"])
                require(1 <= total <= len(spec["requests"]) and 0 <= fixed <= 1 and
                        (fixed == 1 if request else total == fixed + int(row["peers"])),
                        "Missing group membership")
            previous = start
        if paired:
            check_pair(raw[pos-2], raw[pos-1], variant)
    batches = list(d["batches"](raw))
    for key, records in (("batches", batches), ("summary", d["summaries"](batches))):
        require(read(out/(key+".tsv")) == [{k: str(v) for k, v in r.items()} for r in records],
                "Altered arrival test "+key)
    jobs, count = (376, 188) if paired else (1036, 496)
    require(pos == len(raw) == jobs and len(batches) == count, "Incomplete arrival grid")
    label = "SMT placement" if paired else "arrival"
    print(f"PASS {count} {label} batches, {jobs} commands, {jobs*5} output checks")


def run(args):
    d["base"]["check_environment"]()
    require(os.sched_getaffinity(0) == d["CPUS"] and not any(os.environ.get(k) for k in (
        "SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
        "Use the full EPYC server")
    out = args.output.resolve()
    require(not out.exists() and not out.is_relative_to(HERE.parent), "Use a fresh private directory")
    control = "preceding" if args.preceding else "integrated"
    executables = {k: getattr(args, k).resolve() for k in (control, "candidate")}
    digests = {k: sha(v) for k, v in executables.items()}
    require(len(set(digests.values())) == 2, "Use separate builds")
    meta = metadata(digests)
    files = d["paths"](args, meta["inputs"])
    stamps = {k: d["large"]["stamp"](f) for k, f in files.items()}
    require({k: sha(p) for k, p in files.items()} == meta["inputs"], "Changed input or index")
    out.mkdir(mode=0o700)
    d["base"]["write_json"](out/"manifest.json", dict(**meta, utc=datetime.now(timezone.utc).isoformat(),
        timing="Alternating builds, rotating cases. First launch through final wait4, spacing included."))
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        for case, variant, rnd in schedule(meta["plan"], control):
            commands = d["measure"](executables[variant], meta["plan"][case], files,
                                    meta["expected"], Path(tmp), variant)
            jobs = [dict(case=case, variant=variant, round=rnd, **r) for r in commands]
            rows.extend(jobs)
            print(rnd, case, variant, next(d["batches"](jobs))["batch_ms"], flush=True)
    require(digests == {k: sha(p) for k, p in executables.items()}
            and stamps == {k: d["large"]["stamp"](p) for k, p in files.items()}, "Files changed")
    batches = list(d["batches"](rows))
    for key, records in (("raw", rows), ("batches", batches), ("summary", list(d["summaries"](batches)))):
        save(out/(key+".tsv"), records)
    verify(out, digests)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    control = parser.add_mutually_exclusive_group(required=True)
    control.add_argument("--integrated", type=Path, help="Reading-only build, full launch-order matrix")
    control.add_argument("--preceding", type=Path, help="Earlier scheduler, paired idle-SMT comparison")
    for name in ("candidate", "subset", "recovered", "output"):
        parser.add_argument("--"+name, type=Path, required=True)
    run(parser.parse_args())
