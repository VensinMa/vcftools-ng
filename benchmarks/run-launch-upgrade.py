#!/usr/bin/env python3
"""Measure a server upgrade with and without the installed Conda launcher."""
import argparse
import csv
from datetime import datetime, timezone
from itertools import permutations
import json
import os
from pathlib import Path
import random
import runpy
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
RELEASE = runpy.run_path(str(HERE / "run-release-v1.py"))
WORK = runpy.run_path(str(HERE / "run-workstation-matrix.py"))
BASE = RELEASE["BASE"]
check_file = RELEASE["check_file"]
require, read, sha, save = (BASE[k] for k in ("require", "read_tsv", "sha", "save"))
# Pinned binaries of the previous installation. Both invocations run the same ELF.
SHARED = "d0bd5f6a88ccdf760a3684eeb7d5a4d8c4fb094aaa1b08c37c6c4324a0519e4e"
DIRECT = "6ff395ec9d173fbc389c4cd3bb0ea529a1a919d63849f1a0d27f1ed8c78bd7f5"
VARIANTS = ("shared", "direct", "candidate")
FORMATS = WORK["EXT"]
WORKLOAD = WORK["WORKLOAD"]
BUDGETS = ("auto", "32", "96", "128")
PERMUTATIONS = tuple(permutations(VARIANTS))
SYSTEM_PATH = "/usr/local/bin:/usr/bin:/bin"


def locks():
    historical = read(HERE / "results/server-20261226/runs.tsv")
    reference = {}
    for fmt in FORMATS:
        for task in WORKLOAD:
            row, = {(int(r["bytes"]), r["oracle_sha256"], int(r["kept"])) for r in historical
                    if r["format"] == fmt and r["workload"] == task and r["cmp"] == "PASS"}
            reference[fmt + "-" + task] = list(row)
    return dict(shared=SHARED, direct=DIRECT, archive=RELEASE["identity"]()["archive"][1],
                runner=sha(Path(__file__)), measure=sha(HERE / "run-workstation-matrix.py"),
                inputs=BASE["read_hashes"](HERE / "results/epyc-20261226/inputs.sha256"),
                references=reference, commands={k: v[0] for k, v in WORKLOAD.items()},
                threads=list(BUDGETS), path=SYSTEM_PATH)


def schedule():
    # Every job appears twice in each position, once in every possible order.
    tasks = [(fmt, task, n) for fmt in FORMATS for task in WORKLOAD for n in BUDGETS]
    rng = random.Random(190113)
    offset = {key: i for i, key in enumerate(tasks)}
    for rep in range(len(PERMUTATIONS)):
        rng.shuffle(tasks)
        for key in tasks:
            for label in PERMUTATIONS[(offset[key] + rep) % len(PERMUTATIONS)]:
                yield (rep + 1, *key, label)


def summaries(rows):
    for fmt in FORMATS:
        for task in WORKLOAD:
            for n in BUDGETS:
                for name in VARIANTS:
                    selected = [r for r in rows if (r["format"], r["task"], r["requested"], r["variant"])
                                == (fmt, task, n, name)]
                    elapsed = [float(r["wall_s"]) for r in selected]
                    wall = median(elapsed)
                    cpu = median(float(r["user_s"]) + float(r["system_s"]) for r in selected)
                    backend, = {r["backend"] for r in selected}
                    yield dict(format=fmt, task=task, requested=n, variant=name, rounds=len(selected),
                               effective=selected[0]["effective"], backend=backend,
                               median_s=round(wall, 6), p90_s=max(elapsed),
                               mad_s=round(median(abs(t - wall) for t in elapsed), 6),
                               cpu_s=round(cpu, 6), sites_per_s=round(230000 / wall),
                               rss_kib=max(int(r["rss_kib"]) for r in selected), check="PASS")


def validate(r, job, spec):
    rep, fmt, task, n, label = job
    budget = (96 if label == "candidate" else 128) if n == "auto" else int(n)
    require((int(r["round"]), r["format"], r["task"], r["requested"], r["variant"]) == job and
            int(r["effective"]) == budget and r["backend"] and int(r["sites"]) == 230000 and
            [int(r["bytes"]), r["sha256"], int(r["kept"])] == spec["references"][fmt + "-" + task]
            and float(r["wall_s"]) > 0 and float(r["user_s"]) > 0 and int(r["rss_kib"]) > 0
            and r["cmp"] == "PASS", f"Incorrect output or allocation for {job}")


def verify(folder, package):
    manifest = json.loads((folder / "manifest.json").read_text())
    spec = locks()
    require(manifest["locks"] == spec and manifest["package"] == package, "Wrong upgrade binaries or data")
    rows = read(folder / "runs.tsv")
    for r, job in zip(rows, schedule(), strict=True):
        validate(r, job, spec)
    expected = [{k: str(v) for k, v in row.items()} for row in summaries(rows)]
    require(expected == read(folder / "summary.tsv"), "Upgrade summary changed")
    print("UPGRADE PASS", len(rows), "matching files in all six launch orders")


def run(args):
    require(os.sched_getaffinity(0) == set(range(192)), "Use the unrestricted EPYC host")
    require(os.environ["PATH"] == SYSTEM_PATH and os.environ.get("LC_ALL") == "C"
            and not any(k.startswith(("CONDA_", "VCFTOOLS_NG_", "LD_")) for k in os.environ),
            "Start from a clean environment with the system PATH and LC_ALL=C")
    folder = args.output.resolve()
    require(not folder.is_relative_to(HERE.parent), "Use a private results directory")
    folder.mkdir(mode=0o700)
    logs = folder / "logs"
    logs.mkdir()
    out = folder / "evidence"
    out.mkdir()
    spec = locks()
    exe = {k: getattr(args, k).resolve() for k in VARIANTS}
    source = {k: args.subset.resolve() / ("subset." + ext) for k, ext in FORMATS.items()}
    oracle = {key: args.oracle.resolve() / (key + WORKLOAD[key.split("-")[1]][1])
              for key in spec["references"]}

    def check():
        require(sha(exe["shared"]) == SHARED and sha(exe["direct"]) == DIRECT and
                f"exec '{exe['direct']}' " in exe["shared"].read_text(), "Unexpected previous installation")
        for k in ("shared", "direct"):
            version = subprocess.check_output([exe[k], "--version"], text=True).strip()
            require(version == "vcftools-ng 0.14.3", "Wrong previous version")
        for name, h in spec["inputs"].items():
            require(sha(args.subset / name) == h, "Input changed")
        for key, ref in oracle.items():
            check_file(ref, tuple(spec["references"][key][:2]))
        check_file(args.archive, RELEASE["identity"]()["archive"])
        return RELEASE["check_package"](args.archive, exe["candidate"])

    package = check()
    BASE["write_json"](out / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), locks=spec, package=package,
        timing="Process launch through wait4, including any wrapper, output on tmpfs. cmp after every job."))
    rows = []
    with (out / "runs.tsv").open("x", buffering=1) as output:
        for job in schedule():
            rep, fmt, task, n, label = job
            opts, ext = WORKLOAD[task]
            ref = fmt + "-" + task
            with tempfile.TemporaryDirectory(dir="/dev/shm") as tmp:
                prefix = Path(tmp) / "result"
                cmd = [exe[label], "--" + fmt, source[fmt], *opts, "--no-log-file", "--out", prefix]
                if n != "auto":
                    cmd.extend(["--threads", n])
                log = logs / f"{ref}-{n}-{rep}-{label}"
                wall, usage = WORK["measure"](cmd, log)
                contents = log.with_suffix(".stderr").read_text().splitlines()
                info = dict(line.split(": ", 1) for line in contents if ": " in line)
                require(info["Exit status"] == "success" and
                        (label != "candidate" or info["CPU group jobs"] == "1"), "Failed or concurrent job")
                actual = prefix.with_suffix(ext)
                subprocess.run(["cmp", "--silent", oracle[ref], actual], check=True)
                row = dict(round=rep, format=fmt, task=task, requested=n, variant=label,
                           effective=info["Effective threads"], backend=info["Selected backend"],
                           sites=info["Total sites"], kept=info["Kept sites"],
                           wall_s=round(wall, 6), user_s=usage.ru_utime, system_s=usage.ru_stime,
                           rss_kib=usage.ru_maxrss, bytes=actual.stat().st_size,
                           sha256=spec["references"][ref][1], cmp="PASS")
                validate(row, job, spec)
                if not rows:
                    writer = csv.DictWriter(output, fieldnames=list(row), delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                rows.append(row)
                if len(rows) % 24 == 0:
                    print("PASS", len(rows), "outputs", flush=True)
    require(check() == package, "Inputs or programs changed")
    save(out / "summary.tsv", list(summaries(rows)))
    verify(out, package)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in (*VARIANTS, "archive", "subset", "oracle", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    run(parser.parse_args())
