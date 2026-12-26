#!/usr/bin/env python3
"""Paired 230k default-thread BGZF recode with independent archive verification."""
import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
import math
import os
from pathlib import Path
import re
import runpy
import shutil
from statistics import median
import subprocess
import time

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "run-scaling.py"
scaling = runpy.run_path(str(RUNNER))
server, sha = scaling["server"], scaling["sha"]
require = server["require"]
SIZES = (17, 206, 247, 309)
OPTS = scaling["workload"]("recode")[0]
require(OPTS[-3:] == ["--counts", "--recode-vcf", "--recode-INFO-all"], "Unexpected workload")
OPTS = OPTS[:-2] + ["--recode"]
FIELDS = ("samples round variant wall_s user_s sys_s peak_rss_kib requested threads backend "
          "input_threads compute_threads shards projected_samples total kept counts_sha256 "
          "vcf_sha256 gz_sha256 gz_same comparisons cmp").split()


def measure(cmd, prefix):
    # Inherit the same CPU mask and unmodified environment as a normal invocation.
    with prefix.with_suffix(".stderr").open("xb") as err:
        start = time.perf_counter()
        with subprocess.Popen(cmd, stderr=err, stdout=subprocess.DEVNULL) as child:
            _, status, usage = os.wait4(child.pid, 0)
            elapsed = time.perf_counter() - start
            child.returncode = os.waitstatus_to_exitcode(status)
            require(child.returncode == 0, f"Failed run: {prefix.name}")
    return elapsed, usage


def locks():
    base = HERE / "results/chromosomes-20261226/paired/manifest.json"
    prior = json.loads(base.read_text())["hashes"]
    return dict({key: prior[key] for key in ("subset.vcf.gz", "subset.vcf.gz.tbi",
                *(f"spread-{k}.txt" for k in SIZES))}, control=prior["candidate"])


def schedule(rounds):
    for r in range(1, rounds + 1):
        for k in (SIZES if r % 2 else reversed(SIZES)):
            for variant in (("control", "candidate") if r % 2 else ("candidate", "control")):
                yield k, r, variant


def summary(rows):
    result = []
    for k in SIZES:
        group = [row for row in rows if int(row["samples"]) == k]
        times = [[float(row["wall_s"]) for row in group if row["variant"] == variant]
                 for variant in ("control", "candidate")]
        a, b = map(median, times)
        result.append(dict(samples=str(k), rounds=str(len(times[0])), kept=group[0]["kept"],
                           control_s=f"{a:.6f}", candidate_s=f"{b:.6f}", speedup=f"{a/b:.4f}",
                           control_mad_s=f"{median(abs(x-a) for x in times[0]):.6f}",
                           candidate_mad_s=f"{median(abs(x-b) for x in times[1]):.6f}"))
    return result


def verify(out):
    meta = json.loads((out / "manifest.json").read_text())
    require(meta["rounds"] > 0 and meta["options"] == OPTS and meta["threads"] == "default",
            "Invalid default recode settings")
    for name, expected in locks().items():
        require(meta["hashes"][name] == expected, f"Lock mismatch for {name}")
    for name in ("raw.tsv", "summary.tsv"):
        require(sha(out / name) == meta["hashes"][name], f"Changed table {name}")
    rows = server["read_tsv"](out / "raw.tsv")
    refs = {}
    for row, (k, r, variant) in zip(rows, schedule(meta["rounds"]), strict=True):
        first = k not in refs
        ref = refs.setdefault(k, row)
        require((row["samples"], row["round"], row["variant"]) == (str(k), str(r), variant)
                and math.isfinite(float(row["wall_s"])) and float(row["wall_s"]) > 0
                and 0 < int(row["threads"]) <= int(row["requested"])
                and row["backend"] == "indexed-regions" and int(row["total"]) == 230000
                and 0 < int(row["kept"]) <= 230000 and 0 <= int(row["projected_samples"]) <= 230000
                and all(re.fullmatch("[0-9a-f]{64}", row[f]) for f in
                        ("counts_sha256", "vcf_sha256", "gz_sha256"))
                and all(row[f] == ref[f] for f in ("kept", "counts_sha256", "vcf_sha256"))
                and int(row["gz_same"]) == (row["gz_sha256"] == ref["gz_sha256"])
                and int(row["comparisons"]) == (0 if first else 2)
                and row["cmp"] == ("REFERENCE" if first else "PASS"),
                f"Invalid run {k} {r} {variant}")
    require(summary(rows) == server["read_tsv"](out / "summary.tsv"), "Summary mismatch")
    compared = [row for row in rows if row["cmp"] == "PASS"]
    print(f"{len(rows)} timed, {2*len(compared)} comparisons passed, "
          f"{sum(int(row['gz_same']) for row in compared)}/{len(compared)} identical BGZF hashes")


def run(args):
    server["check_environment"]()
    source, out = args.input.resolve(), args.output.resolve()
    require(not out.is_relative_to(HERE.parent) and not os.path.lexists(str(source)+".csi")
            and args.rounds > 0, "Require TBI-only input, private output and positive rounds")
    require(not os.environ.get(scaling["PLACEMENT"]), "Unexpected CPU placement override")
    files = {"control": args.control.resolve(), "candidate": args.candidate.resolve(),
             "subset.vcf.gz": source, "subset.vcf.gz.tbi": Path(str(source)+".tbi")}
    for p in (Path(__file__), RUNNER, scaling["MATRIX"], scaling["BASELINE"]):
        files[p.name] = p
    with gzip.open(source, "rb") as f:
        names = next(s for s in f if s.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    require(len(names) == len(set(names)) == 412, "Unexpected input sample count")
    out.mkdir(mode=0o700)
    logs = out / "private"
    logs.mkdir(mode=0o700)
    masks = {k: scaling["sample_list"](logs, names, k, "spread")[1] for k in SIZES}
    files.update({p.name: p for p in masks.values()})
    hashes = {key: sha(p) for key, p in files.items()}
    require(all(hashes[key] == value for key, value in locks().items()), "Control, input or mask changed")
    meta = dict(utc=datetime.now(timezone.utc).isoformat(), hashes=hashes, rounds=args.rounds,
                options=OPTS, threads="default", distribution="spread", environment="inherited", machine=server["machine"](out),
                timing="serial perf_counter/wait4, alternate order, exclude decompression, cmp and digest",
                reference="first control per sample count, raw BGZF identity is informational")
    refs = {}
    with (out / "raw.tsv").open("x", buffering=1) as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for k, r, variant in schedule(args.rounds):
            prefix = logs / f"{k}-{r}-{variant}"
            cmd = [files[variant], "--gzvcf", source, "--keep", masks[k], *OPTS, "--out", prefix]
            wall, usage = measure(cmd, prefix)
            info = dict(s.split(": ", 1) for s in prefix.with_suffix(".log").read_text().splitlines()
                        if ": " in s)
            kept = int(info["Kept sites"])
            require(info["Exit status"] == "success" and int(info["Selected samples"]) == k
                    and info["Selected backend"] == "indexed-regions" and int(info["Total sites"]) == 230000
                    and 0 < kept <= 230000 and not prefix.with_suffix(".recode.vcf").exists(),
                    f"Unexpected result for {prefix.name}")
            counts, gz, vcf = [prefix.with_suffix(s) for s in (".frq.count", ".recode.vcf.gz", ".decoded")]
            with gzip.open(gz, "rb") as src, vcf.open("xb") as dest:
                shutil.copyfileobj(src, dest, 1 << 20)
            digests = [sha(p) for p in (counts, vcf, gz)]
            first = k not in refs
            ref = refs.setdefault(k, (kept, counts, vcf, digests[-1]))
            require(kept == ref[0], "Kept-site count changed")
            if not first:
                for expected, actual in zip(ref[1:3], (counts, vcf)):
                    subprocess.run(["cmp", "--", expected, actual], check=True)
                    actual.unlink()
            gz.unlink()
            row = [k, r, variant, f"{wall:.6f}", f"{usage.ru_utime:.6f}", f"{usage.ru_stime:.6f}",
                   usage.ru_maxrss, int(info["Requested threads"]), int(info["Effective threads"]),
                   info["Selected backend"], int(info["Input threads"]), int(info["Compute threads"]),
                   int(info["Planned input shards"]), int(info.get("Indexed VCF sample-projected records", 0)),
                   230000, kept, *digests, int(digests[-1] == ref[-1]), 0 if first else 2,
                   "REFERENCE" if first else "PASS"]
            writer.writerow(dict(zip(FIELDS, row, strict=True)))
            print(prefix.name, row[3], row[-1], flush=True)
    require(all(sha(path) == hashes[key] for key, path in files.items()), "Changed input, tool or script")
    server["save"](out / "summary.tsv", summary(server["read_tsv"](out / "raw.tsv")))
    hashes.update({key: sha(out / key) for key in ("raw.tsv", "summary.tsv")})
    server["write_json"](out / "manifest.json", meta)
    verify(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "candidate", "input", "output", "verify"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    os.umask(0o077)
    if args.verify:
        verify(args.verify)
    elif all((args.control, args.candidate, args.input, args.output)):
        run(args)
    else:
        parser.error("Provide --control --candidate --input --output or --verify DIR")
