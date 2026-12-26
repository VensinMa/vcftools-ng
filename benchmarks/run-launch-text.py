#!/usr/bin/env python3
"""Test automatic and explicit VCF readers on the same host and frozen data."""
import argparse
import csv
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import random
import runpy
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
UPGRADE = HERE / "run-launch-upgrade.py"
UP = runpy.run_path(str(UPGRADE))
D = runpy.run_path(str(HERE / "run-dispatch.py"))
R = UP["RELEASE"]
read, save, sha, require = (UP[k] for k in ("read", "save", "sha", "require"))
CONTROL = "9c72bee02255bcc92f89d75754f437c2e3e17790b6c37666c203f65d776583b6"
CONTROL_BIN = "ce675d2c023d69f68b5152b388314e208d3bdaf6d1f6a86c08eb4ec1d871004c"
LABELS = ("control", "candidate")
SIZES = {230000: 5, 2300000: 3}
TASKS = ("vcf-counts", "vcf-recode", "gzvcf-recode")
LOCK = HERE / "results/v0114-real-filter-subset/baseline.lock.tsv"


def identities():
    old = UP["locks"]()
    large = {r["key"]: r["value"] for r in read(LOCK)}
    expected = {name: old["references"][name][1] for name in TASKS}
    expected.update({"large-" + name: large["golden_bgzf_sha256" if name.startswith("gz") else
                                           "golden_plain_sha256"] for name in TASKS[1:]})
    expected["large-vcf-counts"] = D["locks"]({"large-bgzf"}, None)[0]["large-bgzf"]["frq.count"]
    inputs = {ext: old["inputs"]["subset." + ext] for ext in ("vcf", "vcf.gz", "vcf.gz.tbi")}
    for key, ext in (("plain", "vcf"), ("bgzf", "vcf.gz"), ("bgzf_index", "vcf.gz.tbi")):
        inputs["large-" + ext] = large[key + "_sha256"]
    return dict(runner=sha(Path(__file__)), upgrade=sha(UPGRADE), measure=old["measure"],
                control=CONTROL, candidate=old["archive"], commands=old["commands"],
                inputs=inputs, expected=expected, baseline=sha(LOCK))


def group_name(size, name):
    return ("large-" if size > 230000 else "") + name


def cases(size):
    for name in TASKS:
        if size == 230000:
            budgets = (0, 32, 96) if name != "gzvcf-recode" else (0, 2, 4, 8, 16, 24, 32, 48, 64, 96, 128, 192)
        else:
            budgets = {"vcf-counts": (0,), "vcf-recode": (0, 32), "gzvcf-recode": (0, 32, 96)}[name]
        for budget in budgets:
            yield name, str(budget or "auto")


def schedule():
    for size, repeats in SIZES.items():
        for rnd in range(1, repeats + 1):
            jobs = list(cases(size))
            random.Random(size + rnd).shuffle(jobs)
            for task, n in jobs:
                for label in LABELS[::1 if rnd % 2 else -1]:
                    yield size, rnd, task, n, label


def validate(row, job, spec):
    size, rnd, task, n, label = job
    effective = 96 if n == "auto" else int(n)
    local = 0
    if label == "candidate" and n == "auto":
        local = auto_width(size, task)
    require((int(row["sites"]), int(row["round"]), row["task"], row["requested"], row["variant"]) == job
            and int(row["effective"]) == effective and int(row["local"]) == local
            and int(row["readers"]) == (local or effective) and row["backend"].startswith("fast-")
            and int(row["shards"]) > 0 and int(row["bytes"]) > 0 and row["cmp"] == "PASS"
            and float(row["wall_s"]) > 0 and float(row["cpu_s"]) > 0 and int(row["rss_kib"]) > 0
            and row["expected"] == spec["expected"][group_name(size, task)],
            "Changed allocation, result or comparison order for " + str(job))


def auto_width(size, task):
    if task == "vcf-counts" and size > 230000:
        return 0
    return 32


def summaries(rows):
    for size, repeats in SIZES.items():
        for task, n in cases(size):
            for name in LABELS:
                sub = [r for r in rows if (int(r["sites"]), r["task"], r["requested"], r["variant"])
                       == (size, task, n, name)]
                require(len(sub) == repeats, "Incomplete text reader measurements")
                times = sorted(float(r["wall_s"]) for r in sub)
                mid = median(times)
                cpu = median(float(r["cpu_s"]) for r in sub)
                yield dict(sites=size, task=task, requested=n, variant=name, runs=repeats,
                           effective=sub[0]["effective"], readers=sub[0]["readers"], local=sub[0]["local"],
                           shards=sub[0]["shards"], median_s=mid, p90_s=times[math.ceil(0.9 * repeats) - 1],
                           mad_s=round(median(abs(t - mid) for t in times), 6), cpu_s=cpu,
                           rss_kib=max(int(r["rss_kib"]) for r in sub),
                           sites_per_s=round(size / mid), cmp="PASS")


def verify(folder, package=None):
    manifest = json.loads((folder / "manifest.json").read_text())
    spec = identities()
    require(spec == manifest["locks"] and manifest["control"]["binary"] == CONTROL_BIN
            and (not package or manifest["candidate"] == package), "Unexpected builds, inputs or runner")
    rows = read(folder / "runs.tsv")
    for row, job in zip(rows, schedule(), strict=True):
        validate(row, job, spec)
    require([{k: str(v) for k, v in row.items()} for row in summaries(rows)]
            == read(folder / "summary.tsv"), "Changed VCF measurements")
    print("TEXT PASS", len(rows), "byte comparisons at two input sizes")


def run(args):
    UP["BASE"]["check_environment"]()
    require(os.sched_getaffinity(0) == set(range(192)) and not any(os.environ.get(k) for k in
            ("SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
            "Use an unrestricted EPYC allocation")
    out = args.output.resolve()
    require(not out.is_relative_to(HERE.parent), "Use private scratch outside the source tree")
    spec = identities()
    files = {}
    for large in (False, True):
        for kind, ext in (("plain", "vcf"), ("bgzf", "vcf.gz"), ("bgzf_index", "vcf.gz.tbi")):
            path = (args.recovered / D["large"]["INPUTS"][kind] if large else args.subset / ("subset." + ext))
            files[("large-" if large else "") + ext] = path.resolve()
    refs = {}
    for name in TASKS:
        fmt, task = name.split("-")
        refs[name] = args.oracle / (name + UP["WORKLOAD"][task][1])
        refs["large-" + name] = (args.recovered / "tests/golden/subset-counts.frq.count" if task == "counts"
                                 else args.gold / "golden" / (fmt + ".vcf"))
    paths = {**files, **refs}
    stamps = {key: R["fixed"](path) for key, path in paths.items()}
    require({k: sha(p) for k, p in paths.items()} == {**spec["inputs"], **spec["expected"]},
            "Wrong input or oracle")
    exe = {k: getattr(args, k).resolve() for k in LABELS}

    def packages():
        result = {}
        for k in LABELS:
            archive = getattr(args, k + "_archive")
            require(sha(archive) == spec[k], "Package differs")
            result[k] = R["check_package"](archive, exe[k])
        return result

    def unchanged():
        require(stamps == {k: R["fixed"](p) for k, p in paths.items()} and
                not any(os.path.lexists(str(files[p]) + ".csi") for p in ("vcf.gz", "large-vcf.gz")),
                "Competing index or changed inputs")

    packs = packages()
    unchanged()
    out.mkdir(mode=0o700)
    logs = out / "logs"
    logs.mkdir()
    evidence = out / "evidence"
    evidence.mkdir()
    UP["BASE"]["write_json"](evidence / "manifest.json", dict(
        locks=spec, utc=datetime.now(timezone.utc).isoformat(), **packs,
        timing="Alternating builds. Portable launcher through wait4. Output on tmpfs. cmp after each process."))
    rows = []
    with (evidence / "runs.tsv").open("x", buffering=1) as f:
        for job in schedule():
            size, rnd, name, n, label = job
            fmt, task = name.split("-")
            src = files[group_name(size, UP["FORMATS"][fmt])]
            flags, suffix = UP["WORKLOAD"][task]
            key = group_name(size, name)
            prefix = logs / f"{key}-{n}-{rnd}-{label}"
            with tempfile.TemporaryDirectory(dir="/dev/shm") as td:
                target = Path(td) / "result"
                cmd = [exe[label], "--" + fmt, src, *flags, "--no-log-file", "--out", target]
                if n != "auto":
                    cmd.extend(["--threads", n])
                wall, cpu = UP["WORK"]["measure"](cmd, prefix)
                info = dict(s.split(": ", 1) for s in prefix.with_suffix(".stderr").read_text().splitlines()
                            if ": " in s)
                require(info.get("CPU group jobs") == "1" and int(info["Total sites"]) == size
                        and info["Selected samples"] == "412" and info["Exit status"] == "success",
                        "Unexpected peer or record count")
                dest = target.with_suffix(suffix)
                subprocess.run(["cmp", "--silent", dest, refs[key]], check=True)
                row = dict(sites=size, round=rnd, task=name, requested=n, variant=label,
                           effective=info["Effective threads"], local=info.get("Text CPUs on one NUMA node", 0),
                           readers=info["Input threads"], shards=info["Planned input shards"],
                           backend=info["Selected backend"], wall_s=round(wall, 6),
                           cpu_s=round(cpu.ru_utime + cpu.ru_stime, 6), rss_kib=cpu.ru_maxrss,
                           bytes=dest.stat().st_size, expected=spec["expected"][key], cmp="PASS")
                validate(row, job, spec)
            if not rows:
                writer = csv.DictWriter(f, fieldnames=row, delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            rows.append(row)
            if len(rows) % 12 == 0:
                print("PASS", len(rows), "files", flush=True)
    unchanged()
    require(packages() == packs, "Changed VCF binaries")
    save(evidence / "summary.tsv", list(summaries(rows)))
    verify(evidence, packs["candidate"])


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = ("control", "control-archive", "candidate", "candidate-archive",
              "subset", "oracle", "recovered", "gold", "output")
    for key in (*inputs, "verify"):
        parser.add_argument("--" + key, type=Path)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    elif all(getattr(args, name.replace("-", "_")) for name in inputs):
        run(args)
    else:
        parser.error("Select --verify or provide both builds, the locked input data and an output path")
