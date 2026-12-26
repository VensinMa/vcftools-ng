#!/usr/bin/env python3
"""Interleaved, serial BCF recode timing on the original EPYC 230k fixture."""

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
AB = HERE / "run-workstation-matrix.py"
BASE = HERE / "server-baseline.py"
work, base = (runpy.run_path(str(path)) for path in (AB, BASE))
sha, read, save, require = (base[k] for k in ("sha", "read_tsv", "save", "require"))
OLD = HERE / "results/epyc-20261226"
OPTIONS = runpy.run_path(str(HERE / "run-release-v1.py"))["NG"]
CONTROL = "8d019318103c9f6d7ff0aeb4eae71a61400da3f558092483686fa256adb30e0b"
BUDGETS = ("auto", *map(str, range(1, 17)), "24", "32", "48", "64", "96", "128", "192")
LABELS = ("control", "candidate")


def identity():
    files = {path: digest for digest, path in
             (line.split() for line in (OLD / "inputs.sha256").read_text().splitlines())}
    oracle, = {(int(r["bytes"]), r["oracle_sha256"]) for r in read(OLD / "formats-runs.tsv")
               if r["format"] == "bcf" and r["workload"] == "recode" and r["cmp"] == "PASS"}
    return dict(input=files["subset.bcf"], index=files["subset.bcf.csi"], size=oracle[0],
                sha256=oracle[1], options=OPTIONS, order=list(BUDGETS), runner=sha(Path(__file__)),
                measure=sha(AB), helpers=sha(BASE))


def sequence(rounds):
    for i in range(rounds):
        for j, n in list(enumerate(BUDGETS))[::1 if i % 2 == 0 else -1]:
            for variant in LABELS[::1 if (i + j) % 2 == 0 else -1]:
                yield i + 1, n, variant


def summary(rows):
    for n in BUDGETS:
        for variant in LABELS:
            group = [r for r in rows if r["requested"] == n and r["variant"] == variant]
            times = sorted(float(r["wall_s"]) for r in group)
            mid = median(times)
            cpus = [float(r["user_s"]) + float(r["system_s"]) for r in group]
            first = group[0]
            yield dict(requested=n, variant=variant, runs=len(group), effective=int(first["effective"]),
                       workers=first["compute"], hts_io=first["hts_io"], scheduler=first["scheduler"],
                       median_s=mid, p90_s=times[math.ceil(len(times)*0.9)-1],
                       mad_s=round(median(abs(t-mid) for t in times), 6),
                       cpu_s=round(median(cpus), 6), rss_kib=max(int(r["rss_kib"]) for r in group),
                       sites_per_s=round(230000/mid), exact="PASS")


def verify(out):
    manifest = json.loads((out / "manifest.json").read_text())
    spec = identity()
    require(manifest["locks"] == spec and manifest["binaries"]["control"] == CONTROL
            and len(manifest["binaries"]["candidate"]) == 64 and manifest["rounds"] >= 1,
            "Wrong inputs, binaries or workload")
    rows = read(out / "runs.tsv")
    for row, (rnd, n, label) in zip(rows, sequence(manifest["rounds"]), strict=True):
        effective = 96 if n == "auto" else int(n)
        together = label == "candidate" and effective in (2, 3)
        expected = "caller-assisted BCF recode (one batch)" if together else "bounded ordered pipeline (3 batches)"
        workers, hts = int(row["compute"]), int(row["hts_io"])
        used = workers + hts + int(hts > 0) + (1 if together or effective == 1 else 2)
        require(row["scheduler"] == expected and min(hts, workers) >= 0 and used == min(16 if label == "control" else 24, effective),
                f"Unexpected thread split for {label} {n}")
        if label == "candidate" and effective <= 7:
            require(hts == 0, "Premature HTSlib pool")
        require((int(row["round"]), row["requested"], row["variant"]) == (rnd, n, label)
                and int(row["effective"]) == effective
                and float(row["wall_s"]) > 0 and float(row["user_s"]) > 0 and int(row["rss_kib"]) > 0
                and row["kept"] == "118305" and row["sites"] == "230000" and row["backend"] == "stream"
                and int(row["bytes"]) == spec["size"] and row["sha256"] == spec["sha256"]
                and row["cmp"] == "PASS", f"Invalid {rnd} {n} {label}")
    require(read(out / "summary.tsv") == [{k: str(v) for k, v in r.items()} for r in summary(rows)],
            "Changed recode summary")
    print(f"RECODE PASS {len(rows)} comparisons")
    return manifest


def run(args):
    base["check_environment"]()
    require(os.sched_getaffinity(0) == set(range(192)) and not any(os.environ.get(k) for k in
            ("SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
            "Use the unrestricted host")
    output = args.output.resolve()
    require(args.rounds > 0 and not output.is_relative_to(HERE.parent), "Use a new private results directory")
    output.mkdir(mode=0o700)
    src = args.subset.resolve() / "subset.bcf"
    csi = Path(str(src) + ".csi")
    oracle = args.oracle.resolve() / "bcf-recode.recode.vcf"
    files = {k: getattr(args, k).resolve() for k in LABELS}
    spec = identity()

    def check():
        require(sha(src) == spec["input"] and sha(csi) == spec["index"]
                and oracle.stat().st_size == spec["size"] and sha(oracle) == spec["sha256"],
                "Wrong BCF, CSI, or VCFtools 0.1.17 reference")
        return {k: sha(f) for k, f in files.items()}

    binaries = check()
    require(binaries["control"] == CONTROL, "Wrong pre-recode candidate")
    base["write_json"](output / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), locks=spec, binaries=binaries, rounds=args.rounds,
        timing="Process startup through wait4, output in tmpfs. Both cmp and SHA-256 outside timing."))
    rows = []
    with (output / "runs.tsv").open("x", buffering=1) as fh:
        for rnd, n, label in sequence(args.rounds):
            with tempfile.TemporaryDirectory(dir="/dev/shm") as scratch:
                prefix = Path(scratch) / "out"
                command = [files[label], "--bcf", src, *OPTIONS, "--out", prefix]
                if n != "auto":
                    command.extend(["--threads", n])
                wall, usage = work["measure"](command, prefix)
                log = prefix.with_suffix(".stderr").read_text()
                info = dict(line.split(": ", 1) for line in log.splitlines() if ": " in line)
                actual = prefix.with_suffix(".recode.vcf")
                require(info["CPU group jobs"] == "1" and info["Selected samples"] == "412"
                        and info["Index used"] == "no" and info["Exit status"] == "success",
                        "Peer detected or input changed")
                subprocess.run(["cmp", "--silent", oracle, actual], check=True)
                digest = sha(actual)
                require(digest == spec["sha256"], "Output hash differs")
                row = dict(round=rnd, requested=n, variant=label, effective=info["Effective threads"],
                           wall_s=round(wall, 6), user_s=usage.ru_utime, system_s=usage.ru_stime,
                           rss_kib=usage.ru_maxrss, backend=info["Selected backend"],
                           scheduler=info["Scheduler"], compute=info["Compute threads"],
                           hts_io=info["HTSlib I/O threads"], kept=info["Kept sites"],
                           sites=info["Total sites"], bytes=actual.stat().st_size, sha256=digest, cmp="PASS")
                if not rows:
                    writer = csv.DictWriter(fh, fieldnames=row, delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                rows.append(row)
                print(rnd, n, label, round(wall, 3), flush=True)
    require(binaries == check() and spec == identity(), "Files changed during measurement")
    save(output / "summary.tsv", list(summary(rows)))
    verify(output)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in (*LABELS, "output", "subset", "oracle", "verify"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    elif all(getattr(args, k) for k in (*LABELS, "output", "subset", "oracle")):
        run(args)
    else:
        parser.error("Supply all inputs, binaries and output directory, or --verify DIR")
