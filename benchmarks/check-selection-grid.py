#!/usr/bin/env python3
"""Untimed 230k-site validation against independently run VCFtools 0.1.17."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import os
from pathlib import Path
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
runner = runpy.run_path(str(HERE / "run-selection.py"))
server = runner["server"]
digest = runner["digest"]
STATS = runner["STATS"]
THREADS = (1, 2, 4, 8, 16, 32, 64, 128)


def execute(binary, args, prefix):
    with prefix.with_suffix(".stderr").open("xb") as log:
        subprocess.run([binary, *args, "--out", prefix], check=True, stderr=log,
                       stdout=subprocess.DEVNULL, env={**os.environ, **runner["timing"]["LIMITS"]})


def main(args):
    server["check_environment"]()
    data, out = args.data.resolve(), args.output.resolve()
    if out.is_relative_to(HERE.parent):
        raise ValueError("Use a private output directory outside the source tree")
    sources = {"gzvcf": data / "subset.vcf.gz", "vcf": data / "subset.vcf",
               "bcf": data / "subset.bcf"}
    lock = server["FIRST"]
    if digest(args.original) != (lock / "original.sha256").read_text().split()[0]:
        raise ValueError("Unexpected VCFtools reference binary")
    inputs = server["read_hashes"](lock / "inputs.sha256")
    for name, sha in inputs.items():
        if digest(data / name) != sha:
            raise ValueError(f"Input lock mismatch for {name}")
    if os.path.lexists(str(sources["gzvcf"]) + ".csi"):
        raise ValueError("Unexpected CSI next to TBI-locked input")

    out.mkdir(mode=0o700)
    logs = out / "private"
    logs.mkdir()
    positions, _ = runner["workload"](HERE.parent, "position")
    sample_stats, _ = runner["workload"](HERE.parent, "samples")
    positions = positions[:-2]
    sample_filters = sample_stats[:-2-len(STATS)]
    # Generate independent reference files from the same text VCF, without
    # passing the original a compressed positions list.
    refs = {"recode.vcf": [*positions, "--recode", "--recode-INFO-all"]}
    for flag, ext in STATS.items():
        refs[ext] = [*sample_filters, "--" + flag]
    reference = logs / "original"

    def original(ext):
        prefix = logs / ("original-" + ext.replace(".", "_"))
        execute(args.original, ["--gzvcf", sources["gzvcf"], *refs[ext]], prefix)
        prefix.with_suffix("." + ext).rename(reference.with_suffix("." + ext))

    with ThreadPoolExecutor(max_workers=len(refs)) as pool:
        list(pool.map(original, refs))
    files = [reference.with_suffix("." + ext) for ext in refs]
    server["save"](out / "oracles.tsv",
                   [dict(artifact=f.name, sha256=digest(f), bytes=f.stat().st_size) for f in files])
    server["write_json"](out / "manifest.json", dict(
        candidate=digest(args.candidate), original=digest(args.original), threads=THREADS,
        fixture_lock=digest(lock / "inputs.sha256"), inputs=inputs,
        scripts={p.name: digest(p) for p in (Path(__file__), HERE / "run-selection.py")},
        filters={p.name: digest(p) for p in positions + sample_filters if isinstance(p, Path)}))
    for i, arg in enumerate(positions):
        if isinstance(arg, Path):
            path = logs / (arg.name + ".gz")
            path.write_bytes(gzip.compress(arg.read_bytes(), mtime=0))
            positions[i] = path
    # The legacy BCF writer has a different Character-field padding convention.
    # Only the numeric summaries can use the text oracle for that input.
    tasks = [(fmt, case) for fmt in sources for case in ("position", "stats")
             if (fmt, case) != ("bcf", "position")]

    def check(job):
        fmt, case, n = job
        prefix = logs / f"{fmt}-{case}-t{n}"
        opts = [*positions, "--recode-vcf", "--recode-INFO-all"] if case == "position" else sample_stats[:-2]
        execute(args.candidate, ["--" + fmt, sources[fmt], "--threads", str(n), *opts], prefix)
        info = dict(s.split(": ", 1) for s in prefix.with_suffix(".log").read_text().splitlines()
                    if ": " in s)
        if (int(info["Effective threads"]) != n or int(info["Total sites"]) != 230000
                or int(info["Selected samples"]) != (412 if case == "position" else 17)
                or int(info["Kept sites"]) <= 0 or info["Exit status"] != "success"):
            raise RuntimeError(f"Incorrect counts or execution status for {job}")
        suffixes = ["recode.vcf"] if case == "position" else list(STATS.values())
        for ext in suffixes:
            result = prefix.with_suffix("." + ext)
            subprocess.run(["cmp", "--", result, reference.with_suffix("." + ext)], check=True)
            with result.open("rb") as f:
                count = (sum(not line.startswith(b"#") for line in f) if case == "position"
                         else sum(1 for _ in f) - 1)
            if int(info["Kept sites"]) != count:
                raise RuntimeError(f"Wrong output length for {job}: {ext}")
            result.unlink()
        row = [fmt, case, n, info["Selected backend"], info["Selected samples"], 230000,
               info["Kept sites"], len(suffixes), "PASS",
               int(info.get("Indexed VCF positions rejected before FORMAT decoding", 0)),
               int(info.get("Indexed VCF sample-projected records", 0))]
        if fmt == "gzvcf" and info["Selected backend"] == "indexed-regions" and not any(row[-2:]):
            raise RuntimeError(f"Indexed selection was not exercised for {job}")
        print(*row, flush=True)
        return row

    # Validate small thread counts concurrently. Do not use the times for performance claims.
    with (out / "checks.tsv").open("x", buffering=1) as f, ThreadPoolExecutor(max_workers=6) as pool:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("format case threads backend samples total kept files cmp rejected_positions projected_samples".split())
        for fmt, case in tasks:
            w.writerows(pool.map(check, [(fmt, case, n) for n in THREADS[:6]]))
            for n in THREADS[6:]:
                w.writerow(check((fmt, case, n)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "original", "data", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    os.umask(0o077)
    main(parser.parse_args())
