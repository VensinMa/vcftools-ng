#!/usr/bin/env python3
"""Compare the two portable v1 BCF placements at five sample counts."""
import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import random
import runpy
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SUB = runpy.run_path(str(HERE / "check-launch-subsets.py"))
REL, REC = SUB["REL"], SUB["REC"]
require, read, save, sha = (REC[k] for k in ("require", "read", "save", "sha"))
BEFORE = "fdfa2b715a5bc922326ced357d9ff4247bd31a46c513fa6ba0bff1bac329c36f"
BUDGETS = ("auto", "24", "32", "48", "64", "96", "128", "192")
LABELS = ("control", "candidate")
COUNTS = (*SUB["COUNTS"], 412)
ROUNDS = 5


def order():
    tasks = [(k, n) for n in BUDGETS for k in COUNTS]
    rng = random.Random(174233)
    for i in range(ROUNDS):
        rng.shuffle(tasks)
        for j, (k, n) in enumerate(tasks):
            for variant in LABELS[::1 if (i+j) % 2 == 0 else -1]:
                yield i+1, k, n, variant


def references(folder):
    locked = {int(r["samples"]): (int(r["bytes"]), r["sha256"]) for r in read(folder / "original.tsv")}
    full = REC["identity"]()
    locked[412] = (full["size"], full["sha256"])
    return locked


def summary(rows):
    for k in COUNTS:
        for n in BUDGETS:
            for label in LABELS:
                matches = [r for r in rows if (int(r["samples"]), r["requested"], r["variant"]) == (k, n, label)]
                elapsed = [float(r["wall_s"]) for r in matches]
                wall = median(elapsed)
                cpu = median(float(r["user_s"])+float(r["system_s"]) for r in matches)
                yield dict(samples=k, requested=n, variant=label, effective=matches[0]["effective"],
                           local_cpus=matches[0]["local_cpus"], rounds=len(elapsed), median_s=wall,
                           p90_s=max(elapsed), mad_s=round(median(abs(t-wall) for t in elapsed), 6),
                           cpu_s=round(cpu, 6), sites_per_s=round(230000/wall),
                           rss_kib=max(int(r["rss_kib"]) for r in matches), check="PASS")


def verify(out, subset, package):
    SUB["verify"](subset, package)
    meta = json.loads((out / "manifest.json").read_text())
    require(meta["candidate"] == package and meta["before"] == BEFORE
            and meta["after"] == REL["identity"]()["archive"][1]
            and meta["runner"] == sha(Path(__file__)) and meta["workload"] == REC["identity"]()
            and meta["rounds"] == ROUNDS, "Changed NUMA comparison")
    locked = references(subset)
    rows = read(out / "runs.tsv")
    for r, (rep, k, n, label) in zip(rows, order(), strict=True):
        budget = REL["allocation"](n)
        local = 24 if budget > 48 and label == "candidate" else 0
        require((int(r["round"]), int(r["samples"]), r["requested"], r["variant"]) == (rep, k, n, label)
                and int(r["local_cpus"]) == local and int(r["effective"]) == budget
                and float(r["wall_s"]) > 0 and float(r["user_s"]) > 0 and int(r["rss_kib"]) > 0
                and r["backend"] == "stream" and int(r["compute"]) == 16 and int(r["hts"]) == 5
                and (int(r["bytes"]), r["sha256"]) == locked[k] and r["cmp"] == "PASS",
                f"Wrong comparison at {rep} {k} {n} {label}")
    require(read(out / "summary.tsv") == [{k: str(v) for k, v in r.items()} for r in summary(rows)],
            "Changed NUMA summary")
    print("NUMA PASS", len(rows), "matching files at five sample counts")


def run(args):
    REC["base"]["check_environment"]()
    require(os.sched_getaffinity(0) == set(range(192)) and not os.environ.get("VCFTOOLS_NG_CPU_PLACEMENT"),
            "Use the unrestricted EPYC host")
    out = args.output.resolve()
    require(not out.is_relative_to(HERE.parent), "Use a new private results directory")
    out.mkdir(mode=0o700)
    source, subset = args.bcf.resolve(), args.subsets.resolve()
    images = {k: getattr(args, k).resolve() for k in LABELS}
    archives = {k: getattr(args, k + "_archive").resolve() for k in LABELS}
    subset_records = subset / "evidence"
    locked = references(subset_records)
    files = {k: subset / str(k) / "reference.recode.vcf" for k in SUB["COUNTS"]}
    files[412] = args.full_reference.resolve()
    spec = REC["identity"]()
    keep = {k: subset / str(k) / "keep" for k in SUB["COUNTS"]}
    samples = subprocess.check_output(["bcftools", "query", "-l", source]).splitlines()
    masks = {k: b"".join(samples[i*411//(k-1)] + b"\n" for i in range(k)) for k in keep}

    def check():
        require(sha(source) == spec["input"] and sha(Path(str(source)+".csi")) == spec["index"]
                and sha(archives["control"]) == BEFORE and all(keep[k].read_bytes() == masks[k] for k in keep),
                "Wrong BCF, sample file or baseline")
        REL["check_file"](archives["candidate"], REL["identity"]()["archive"])
        for k, f in files.items():
            REL["check_file"](f, locked[k])
        return {k: REL["check_package"](archives[k], images[k]) for k in LABELS}

    packages = check()
    SUB["verify"](subset_records, packages["candidate"])
    REC["base"]["write_json"](out / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), runner=sha(Path(__file__)), workload=spec,
        before=BEFORE, after=sha(archives["candidate"]), **packages, rounds=ROUNDS,
        timing="Process launch to wait4, tmpfs output. cmp after each run. Reference hashes before and after."))
    rows = []
    with (out / "runs.tsv").open("x", buffering=1) as log:
        for rep, k, n, label in order():
            with tempfile.TemporaryDirectory(dir="/dev/shm") as scratch:
                prefix = Path(scratch) / "out"
                cmd = [images[label], "--bcf", source, *REL["NG"], "--out", prefix]
                if k != 412:
                    cmd.extend(["--keep", keep[k]])
                if n != "auto":
                    cmd.extend(["--threads", n])
                wall, usage = REC["work"]["measure"](cmd, prefix)
                text = prefix.with_suffix(".stderr").read_text()
                info = dict(s.split(": ", 1) for s in text.splitlines() if ": " in s)
                require(info["CPU group jobs"] == "1" and int(info["Selected samples"]) == k and
                        info["Exit status"] == "success" and info["Total sites"] == "230000",
                        "Concurrent job or unexpected sample set")
                actual = prefix.with_suffix(".recode.vcf")
                subprocess.run(["cmp", "--silent", files[k], actual], check=True)
                row = dict(round=rep, samples=k, requested=n, variant=label,
                           effective=info["Effective threads"], backend=info["Selected backend"],
                           compute=info["Compute threads"], hts=info["HTSlib I/O threads"],
                           local_cpus=info.get("BCF stream CPUs on one NUMA node", "0"),
                           wall_s=round(wall, 6), user_s=usage.ru_utime, system_s=usage.ru_stime,
                           rss_kib=usage.ru_maxrss, bytes=actual.stat().st_size, sha256=locked[k][1], cmp="PASS")
                if not rows:
                    writer = csv.DictWriter(log, fieldnames=list(row), delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                rows.append(row)
                if len(rows) % 20 == 0:
                    print("PASS", len(rows), "outputs", flush=True)
    require(check() == packages, "Programs or references changed")
    save(out / "summary.tsv", list(summary(rows)))
    verify(out, subset_records, packages["candidate"])


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "candidate-archive", "control", "control-archive", "bcf",
                 "subsets", "full-reference", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    run(parser.parse_args())
