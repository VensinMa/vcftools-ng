#!/usr/bin/env python3
"""Paired default and explicit-thread tests on locked BGZF/TBI fixtures, or --verify DIR."""
import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import runpy
import signal
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
CHROM = HERE / "run-chromosomes.py"
chrom = runpy.run_path(str(CHROM))
defaults = runpy.run_path(str(HERE / "run-defaults.py"))
server = defaults["server"]
require, sha, read = (server[k] for k in ("require", "sha", "read_tsv"))
BASE = HERE / "results/defaults-20261226/counts/manifest.json"
WHOLE = HERE / "results/final-full-v0113/all-runs.tsv"
STATS = HERE / "results/scaling-20261226/ratios/sha256.tsv"
DRIVERS = defaults["DRIVERS"] + [Path(__file__).resolve(), CHROM, BASE, WHOLE, STATS]
ARTIFACTS = ("manifest.json", "raw.tsv", "summary.tsv")
VARIANTS = ("control", "candidate")
THREADS = "auto,1,2,4,8,16,32,48,64,96,128,192"
STAGES = "effective backend input_threads compute_threads io_threads coordinator_threads shards".split()


def drivers():
    return {str(p.relative_to(HERE.parent)): sha(p) for p in DRIVERS}


def workload(case):
    locks = chrom["locks"]()
    spec = defaults["workload"]("counts")
    spec["control"] = json.loads(BASE.read_text())["binaries"]["candidate"]
    src, idx = "subset.vcf.gz", "subset.vcf.gz.tbi"
    if case == "whole":
        src, idx = "bgzf", "bgzf_tbi"
        spec["kept"] = chrom["TOTAL"]
        hashes = {r["output_sha256"] for r in read(WHOLE) if r["engine"] == "original"
                  and r["case"] == "bgzf_tbi" and r["exit"] == "0" and r["exact"] == "ORACLE"}
        require(len(hashes) == 1, "Missing or conflicting whole-file oracle")
        spec["outputs"] = {"frq.count": hashes.pop()}
    elif case == "stats":
        opts, exts = defaults["scaling"]["workload"]("ratios")
        archive = {r["name"]: r["sha256"] for r in read(STATS)}
        outputs = {e: archive["ratios-412-spread-t64-control-auto-r1." + e] for e in exts}
        require(outputs["frq.count"] == spec["outputs"]["frq.count"], "Counts oracle mismatch")
        spec.update(options=opts, outputs=outputs)
    else:
        require(case == "counts", "Unknown workload")
    spec["inputs"] = dict(bgzf=locks[src], tbi=locks[idx])
    return spec


def schedule(meta):
    threads = meta["threads"]
    require(threads and len(set(threads)) == len(threads)
            and all(re.fullmatch(r"auto|[1-9]\d*", n) for n in threads)
            and meta["rounds"] > 0, "Use distinct positive thread counts or auto and positive rounds")
    seq = 0
    for r in range(1, meta["rounds"] + 1):
        sweep = list(enumerate(threads))
        for i, n in (sweep if r % 2 else reversed(sweep)):
            for label in (VARIANTS if (i + r) % 2 else VARIANTS[::-1]):
                seq += 1
                yield dict(order=seq, case=meta["case"], round=r, threads=n, variant=label)


def inspect(prefix):
    log = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
               if ": " in line)
    require(log.get("Exit status") == "success", "Unsuccessful exit")
    return dict(effective=log["Effective threads"], backend=log["Selected backend"],
                input_threads=log["Input threads"], compute_threads=log["Compute threads"],
                io_threads=log["HTSlib I/O threads"], coordinator_threads=log["Coordinator threads"],
                shards=log["Planned input shards"], auto_peers=log.get("Auto peers", "-"),
                samples=log["Selected samples"], total=log["Total sites"], kept=log["Kept sites"])


def check(row, key, spec):
    count = len(spec["outputs"])
    ref = key["order"] == 1
    expected = dict(**key, samples=spec["samples"], total=spec["kept"], kept=spec["kept"],
                    files=count, comparisons=0 if ref else count, cmp="REFERENCE" if ref else "PASS")
    require(all(str(row.get(k)) == str(v) for k, v in expected.items()), f"Unexpected run {key}")
    n, effective = key["threads"], int(row["effective"])
    require(effective > 0 and (n == "auto" or effective <= int(n)), "Invalid effective threads")
    require(0 < float(row["wall_s"]) < math.inf and int(row["peak_rss_kib"]) > 0
            and all(0 <= float(row[k]) < math.inf for k in ("user_s", "sys_s"))
            and re.fullmatch(r"[A-Za-z0-9_-]+", row["backend"])
            and re.fullmatch(r"fused|\d+", row["compute_threads"])
            and re.fullmatch(r"-|\d+", row["auto_peers"])
            and all(int(row[k]) >= 0 for k in ("input_threads", "io_threads", "coordinator_threads", "shards")),
            "Invalid resource telemetry")


def summary(meta, rows):
    for n in meta["threads"]:
        group = [r for r in rows if r["threads"] == n]
        result = dict(case=meta["case"], threads=n, rounds=meta["rounds"])
        medians = {}
        for label in VARIANTS:
            data = [r for r in group if r["variant"] == label]
            times = [float(r["wall_s"]) for r in data]
            m = medians[label] = median(times)
            result[label + "_s"] = f"{m:.9f}"
            for k, v in (("min", min(times)), ("max", max(times)), ("mad", median(abs(t-m) for t in times))):
                result[f"{label}_{k}_s"] = f"{v:.9f}"
            result[label + "_sites_per_s"] = f"{int(data[0]['total'])/m:.3f}"
            for field in STAGES:
                result[label + "_" + field] = ",".join(dict.fromkeys(r[field] for r in data))
        result["speedup"] = f"{medians['control']/medians['candidate']:.5f}"
        result["comparisons"] = sum(int(r["comparisons"]) for r in group)
        yield result


def verify(out):
    require(server["read_hashes"](out / "SHA256SUMS") == {k: sha(out / k) for k in ARTIFACTS},
            "Archive digest mismatch")
    meta = json.loads((out / "manifest.json").read_text())
    spec = workload(meta["case"])
    require(meta["drivers"] == drivers() and meta["workload"] == spec
            and meta["binaries"]["control"] == spec["control"]
            and re.fullmatch("[a-f0-9]{64}", meta["binaries"]["candidate"]), "Evidence lock mismatch")
    rows = read(out / "raw.tsv")
    plan = list(schedule(meta))
    require(len(plan) == len(rows), "Incomplete sweep")
    for row, key in zip(rows, plan):
        check(row, key, spec)
    require(read(out / "summary.tsv") == [{k: str(v) for k, v in row.items()} for row in summary(meta, rows)],
            "Summary mismatch")
    print(f"Verified {len(rows)} runs, {(len(rows)-1)*len(spec['outputs'])} file comparisons")


def run(args):
    server["check_environment"]()
    out, src = args.output.resolve(), args.input.resolve()
    require(not out.is_relative_to(HERE.parent) and not os.path.lexists(str(src)+".csi"),
            "Use a new output directory outside the repository and TBI-only input")
    bins = {k: getattr(args, k).resolve() for k in VARIANTS}
    paths = dict(bgzf=src, tbi=Path(str(src)+".tbi"))
    spec = workload(args.case)
    affinity = os.sched_getaffinity(0)
    meta = dict(case=args.case, threads=args.threads, rounds=args.rounds, timeout=args.timeout,
                utc=datetime.now(timezone.utc).isoformat(), affinity=sorted(affinity),
                drivers=drivers(), workload=spec, binaries={k: sha(p) for k, p in bins.items()},
                scheduling="inherited environment and affinity, auto omits --threads",
                timing="SIGCONT to wait4 including exec, excluding cmp and SHA-256, alternating pairs",
                reference="first timed control checked against archive, subsequent files compared with cmp",
                locks="counts from original VCFtools, additional stats from archived 412-sample control")
    plan = list(schedule(meta))
    require(args.timeout > 0 and all(os.access(p, os.X_OK) for p in bins.values())
            and meta["binaries"]["control"] == spec["control"], "Unexpected control or invalid binary")
    require({k: sha(p) for k, p in paths.items()} == spec["inputs"], "Unexpected input or index")
    out.mkdir(mode=0o700)
    server["write_json"](out / "manifest.json", meta)
    rows, refs = [], {}
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        for key in plan:
            seq, label, n = key["order"], key["variant"], key["threads"]
            prefix = Path(tmp) / f"run-{seq}"
            opts = [] if n == "auto" else ["--threads", n]
            cmd = [bins[label], "--gzvcf", src, *opts, *spec["options"], "--out", prefix]
            progress = f"{seq}/{len(plan)} {args.case} {label} threads={n}"
            print(progress + " starting", flush=True)
            obs = defaults["measure"]([(cmd, prefix)], args.timeout, affinity)[0]
            results = {e: prefix.with_suffix("." + e) for e in spec["outputs"]}
            if seq == 1:
                refs = results
                require({k: sha(p) for k, p in refs.items()} == spec["outputs"], "Control differs from archive")
            else:
                for ext, path in results.items():
                    subprocess.run(["cmp", "-s", "--", refs[ext], path], check=True)
                    path.unlink()
            row = dict(**key, **obs, **inspect(prefix), files=len(refs),
                       comparisons=0 if seq == 1 else len(refs), cmp="REFERENCE" if seq == 1 else "PASS")
            check(row, key, spec)
            defaults["append_rows"](out / "raw.tsv", [row])
            rows.append(row)
            print(f"{progress} effective={row['effective']} {row['wall_s']}s {row['cmp']}", flush=True)
        require({k: sha(p) for k, p in refs.items()} == spec["outputs"]
                and {k: sha(p) for k, p in bins.items()} == meta["binaries"]
                and {k: sha(p) for k, p in paths.items()} == spec["inputs"]
                and not os.path.lexists(str(src)+".csi") and drivers() == meta["drivers"],
                "Changed input, index, binary, reference or driver")
    server["save"](out / "summary.tsv", list(summary(meta, rows)))
    with (out / "SHA256SUMS").open("x") as stream:
        for name in ARTIFACTS:
            print(sha(out / name), " " + name, file=stream)
    verify(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, metavar="DIR")
    for name in ("control", "candidate", "input", "output"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--case", choices=("counts", "stats", "whole"), default="counts")
    parser.add_argument("--threads", type=lambda s: s.split(","), default=THREADS)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=1800, help="timeout per run in seconds")
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    elif all((args.control, args.candidate, args.input, args.output)):
        os.umask(0o077)
        for sig in (signal.SIGALRM, signal.SIGTERM):
            signal.signal(sig, defaults["concurrent"]["interrupted"])
        run(args)
    else:
        parser.error("use --verify DIR or supply --control --candidate --input --output")
