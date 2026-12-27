#!/usr/bin/env python3
"""Repeat high-budget text recoding after a possible regression in the initial sweep."""
import argparse
import csv
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import runpy
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
TEXT = runpy.run_path(str(HERE / "run-launch-text.py"))
UP, RELEASE = TEXT["UP"], TEXT["R"]
require, read, save, sha = (TEXT[k] for k in ("require", "read", "save", "sha"))
BUDGETS = ("auto", "64", "96", "128")
TASK = "gzvcf-recode"
COUNT = 31


def schedule():
    for rep in range(1, COUNT+1):
        shift = (rep-1) % len(BUDGETS)
        for n in BUDGETS[shift:] + BUDGETS[:shift]:
            for label in TEXT["LABELS"][::1 if rep % 2 else -1]:
                yield 230000, rep, TASK, n, label


def summaries(rows):
    for n in BUDGETS:
        group = [r for r in rows if r["requested"] == n]
        records = [[r for r in group if r["variant"] == label] for label in TEXT["LABELS"]]
        a, b = [[float(r["wall_s"]) for r in sequence] for sequence in records]
        delta = [y-x for x, y in zip(a, b, strict=True)]
        line = dict(requested=n, pairs=len(a), paired_ms=round(1000*median(delta), 3),
                    faster=sum(d < 0 for d in delta), slower=sum(d > 0 for d in delta))
        for label, sequence, timing in zip(TEXT["LABELS"], records, (a, b), strict=True):
            mid = median(timing)
            line[label+"_s"] = mid
            line[label+"_p90_s"] = sorted(timing)[math.ceil(0.9*len(timing))-1]
            line[label+"_mad_s"] = round(median(abs(v-mid) for v in timing), 6)
            line[label+"_cpu_s"] = median(float(t["cpu_s"]) for t in sequence)
            line[label+"_rss_kib"] = max(int(t["rss_kib"]) for t in sequence)
        yield line


def verify(folder, package=None):
    metadata = json.loads((folder / "manifest.json").read_text())
    spec = TEXT["identities"]()
    require(metadata["locks"] == spec and metadata["runner"] == sha(Path(__file__))
            and metadata["control"]["binary"] == TEXT["CONTROL_BIN"]
            and (not package or metadata["candidate"] == package), "Changed high-budget repeat inputs")
    rows = read(folder / "runs.tsv")
    for row, job in zip(rows, schedule(), strict=True):
        TEXT["validate"](row, job, spec)
        require(row["backend"] == "fast-filter-recode-indexed-bgzf"
                and int(row["bytes"]) == int(UP["locks"]()["references"][TASK][0]),
                "Unexpected backend or output length")
    require([{k: str(v) for k, v in row.items()} for row in summaries(rows)] ==
            read(folder / "summary.tsv"), "Changed paired observations")
    print("REPEAT PASS", len(rows), "byte comparisons")


def run(args):
    UP["BASE"]["check_environment"]()
    require(os.sched_getaffinity(0) == set(range(192)) and not any(os.environ.get(k) for k in
            ("SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
            "Expected unrestricted EPYC CPU allocation")
    spec = TEXT["identities"]()
    output = args.output.resolve()
    require(not output.is_relative_to(HERE.parent), "Use a fresh private directory")
    source = (args.subset / "subset.vcf.gz").resolve()
    flags, suffix = UP["WORKLOAD"]["recode"]
    ref = (args.oracle / (TASK + suffix)).resolve()
    paths = {source: spec["inputs"]["vcf.gz"], Path(str(source)+".tbi"): spec["inputs"]["vcf.gz.tbi"],
             ref: spec["expected"][TASK]}
    exe = {k: getattr(args, k).resolve() for k in TEXT["LABELS"]}

    def check():
        require(not os.path.lexists(str(source)+".csi") and
                all(sha(p) == expected for p, expected in paths.items()), "Changed input or reference")
        result = {}
        for k in TEXT["LABELS"]:
            archive = getattr(args, k+"_archive")
            require(sha(archive) == spec[k], "Changed package")
            result[k] = RELEASE["check_package"](archive, exe[k])
        return result

    packages = check()
    output.mkdir(mode=0o700)
    logs, tables = output / "logs", output / "evidence"
    logs.mkdir()
    tables.mkdir()
    UP["BASE"]["write_json"](tables / "manifest.json", dict(
        locks=spec, utc=datetime.now(timezone.utc).isoformat(), **packages, runner=sha(Path(__file__)),
        timing="31 paired trials. Alternate first build and rotate thread order. tmpfs with cmp after wait4."))
    results = []
    with (tables / "runs.tsv").open("x", buffering=1) as f:
        for job in schedule():
            size, rep, task, n, label = job
            prefix = logs / f"{n}-{rep}-{label}"
            with tempfile.TemporaryDirectory(dir="/dev/shm") as temp:
                target = Path(temp) / "result"
                cmd = [exe[label], "--gzvcf", source, *flags, "--no-log-file", "--out", target]
                if n != "auto":
                    cmd.extend(["--threads", n])
                wall, cpu = UP["WORK"]["measure"](cmd, prefix)
                info = dict(s.split(": ", 1) for s in prefix.with_suffix(".stderr").read_text().splitlines()
                            if ": " in s)
                require(info.get("CPU group jobs") == "1" and int(info["Total sites"]) == size
                        and info["Selected samples"] == "412" and info["Exit status"] == "success",
                        "Unrelated peer or changed input")
                dest = target.with_suffix(suffix)
                subprocess.run(["cmp", "--silent", dest, ref], check=True)
                row = dict(sites=size, round=rep, task=task, requested=n, variant=label,
                           effective=info["Effective threads"], local=info.get("Text CPUs on one NUMA node", 0),
                           readers=info["Input threads"], shards=info["Planned input shards"],
                           backend=info["Selected backend"], wall_s=round(wall, 6),
                           cpu_s=round(cpu.ru_utime + cpu.ru_stime, 6), rss_kib=cpu.ru_maxrss,
                           bytes=dest.stat().st_size, expected=spec["expected"][task], cmp="PASS")
                TEXT["validate"](row, job, spec)
            if not results:
                writer = csv.DictWriter(f, fieldnames=row, delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            results.append(row)
            if len(results) % 8 == 0:
                print("PASS", rep, "rounds", flush=True)
    require(packages == check(), "Portable package changed")
    save(tables / "summary.tsv", list(summaries(results)))
    verify(tables, packages["candidate"])


if __name__ == "__main__":
    os.umask(0o077)
    cli = argparse.ArgumentParser(description=__doc__)
    inputs = ("subset", "oracle", "candidate", "control", "candidate-archive", "control-archive", "output")
    for name in (*inputs, "verify"):
        cli.add_argument("--" + name, type=Path)
    args = cli.parse_args()
    if args.verify:
        verify(args.verify)
    elif all(getattr(args, key.replace("-", "_")) for key in inputs):
        run(args)
    else:
        cli.error("Specify the two portable builds, subset, references and output directory")
