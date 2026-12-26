#!/usr/bin/env python3
"""Interleaved A/B selection benchmarks on the recovered 2.3M-site subset."""
import argparse
import csv
from datetime import datetime, timezone
import os
from pathlib import Path
import re
import runpy
import shlex
from statistics import median
import subprocess

HERE = Path(__file__).resolve().parent
MATRIX = HERE / "run-workstation-matrix.py"
timing = runpy.run_path(str(MATRIX))
digest, measure = timing["digest"], timing["measure"]
BASELINE = HERE / "server-baseline.py"
server = runpy.run_path(str(BASELINE))
RECOVERY = HERE / "results/adaptive-20261226/recovery"
CASES = {"position": ("position-selection", 16), "samples": ("samples", 63776),
         "hwe": ("mac-hwe", 57595)}
STATS = {"freq": "frq", "counts": "frq.count", "missing-site": "lmiss",
         "site-depth": "ldepth", "site-mean-depth": "ldepth.mean"}


def workload(root, case):
    data, gold = root / "tests/fixtures", root / "tests/golden"
    refs = {"recode.vcf": gold / f"subset-{CASES[case][0]}-recode.recode.vcf"}
    if case == "position":
        opts = ["--positions", data / "positions.keep.txt", "--exclude-positions",
                data / "positions.exclude.txt", "--not-chr", "chr2"]
    else:
        opts = ["--keep", data / "samples.keep.txt", "--indv", "W-DA-8",
                "--remove", data / "samples.remove.txt", "--remove-indv", "W-CP-5"]
        opts += ("--min-alleles 2 --max-alleles 2 --remove-indels --minQ 40 "
                 "--minGQ 20 --minDP 5 --maxDP 30 --min-meanDP 10 "
                 "--max-missing 0.9 --maf 0.1").split()
        if case == "samples":
            for name, ext in STATS.items():
                opts.append("--" + name)
                refs[ext] = gold / f"subset-samples-{name}.{ext}"
        else:
            opts += "--mac 4 --max-mac 12 --hwe 0.001".split()
    return opts + ["--recode-vcf", "--recode-INFO-all"], refs


def table(stream, fields):
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(fields.split())
    return writer


def benchmark(args):
    server["check_environment"]()
    root, out = args.fixtures.resolve(), args.output.resolve()
    if out.is_relative_to(HERE.parent):
        raise ValueError("Use a private output directory outside the source tree")
    out.mkdir(mode=0o700)
    logs = out / "private"
    logs.mkdir()
    bins = {"control": args.control.resolve(), "candidate": args.candidate.resolve()}
    sources = {"gzvcf": root / "tests/fixtures/osmanthus412.23chr_100k.vcf.gz"}
    if args.plain and any(c != "position" for c in args.cases):
        sources["vcf"] = root / "data/osmanthus412.subset.vcf"
    jobs = {case: workload(root, case) for case in args.cases}
    files = set(sources.values())
    index = Path(str(sources["gzvcf"]) + ".tbi")
    if os.path.lexists(str(sources["gzvcf"]) + ".csi"):
        raise ValueError("Unexpected CSI next to TBI-locked BGZF input")
    files.add(index)
    inputs = {r["asset"]: r["sha256"] for r in server["read_tsv"](RECOVERY / "inputs.tsv")
              if r["status"] == "PASS"}
    gold = {r["path"]: r["sha256"] for r in server["read_tsv"](RECOVERY / "golden-status.tsv")
            if r["status"] == "PASS"}
    locked = {sources["gzvcf"]: inputs["bgzf"], index: inputs["bgzf_index"]}
    if "vcf" in sources:
        locked[sources["vcf"]] = inputs["plain"]
    for opts, refs in jobs.values():
        for path in opts:
            if isinstance(path, Path):
                files.add(path)
                locked[path] = digest(HERE.parent / path.relative_to(root))
        for path in refs.values():
            files.add(path)
            locked[path] = gold[str(path.relative_to(root))]
    hashes = {k: digest(v) for k, v in bins.items()}
    with (out / "sha256.tsv").open("x") as stream:
        writer = table(stream, "kind name sha256")
        for name, sha in hashes.items():
            writer.writerow(["binary", name, sha])
        for path in (Path(__file__), MATRIX, BASELINE):
            writer.writerow(["runner", path.name, digest(path)])
        for path in sorted(files):
            kind = "golden" if path.parent.name == "golden" else "input"
            if digest(path) != locked[path]:
                raise RuntimeError(f"Input or oracle does not match lock: {path}")
            writer.writerow([kind, path.relative_to(root), locked[path]])

    grid = [(fmt, case, n) for fmt in sources for case in jobs
            if fmt == "gzvcf" or case != "position" for n in args.threads]
    server["write_json"](out / "manifest.json", {
        "utc": datetime.now(timezone.utc).isoformat(), "machine": server["machine"](out),
        "binaries": hashes, "blas": timing["LIMITS"], "rounds": args.rounds,
        "threads": args.threads, "cases": args.cases, "formats": list(sources),
        "cache": "inputs read during hash checks, no cache flush or timed fsync",
        "timing": "serial process wall time, excluding cmp; alternate paired order",
    })
    times = {key: {label: [] for label in bins} for key in grid}
    with (out / "raw.tsv").open("x", buffering=1) as stream:
        writer = table(stream, "format case threads round variant wall_s user_s sys_s "
                       "peak_rss_kib backend input_threads shards samples total kept files cmp rejected_positions projected_samples")
        for r in range(1, args.rounds + 1):
            sweep = list(enumerate(grid))
            for i, key in (sweep if r % 2 else reversed(sweep)):
                fmt, case, n = key
                opts, refs = jobs[case]
                for label in (list(bins) if (i + r) % 2 else list(reversed(bins))):
                    prefix = logs / f"{fmt}-{case}-t{n}-r{r}-{label}"
                    cmd = [bins[label], "--" + fmt, sources[fmt], "--threads", str(n),
                           *opts, "--out", prefix]
                    prefix.with_suffix(".cmd").write_text(shlex.join(map(str, cmd)) + "\n")
                    wall, usage = measure(cmd, prefix)
                    log = prefix.with_suffix(".log").read_text()
                    info = dict(line.split(": ", 1) for line in log.splitlines() if ": " in line)
                    total, kept = int(info["Total sites"]), int(info["Kept sites"])
                    if (info["Exit status"] != "success" or int(info["Effective threads"]) != n
                            or int(info["Selected samples"]) != (412 if case == "position" else 17)
                            or total != 2300000 or kept != CASES[case][1]):
                        raise RuntimeError(f"Unexpected status, threads or counts in {prefix}.log")
                    backend = info["Selected backend"]
                    if not re.fullmatch(r"[A-Za-z0-9_-]+", backend):
                        raise ValueError(f"Unexpected backend label in {prefix}.log")
                    for ext, ref in refs.items():
                        result = prefix.with_suffix("." + ext)
                        subprocess.run(["cmp", "--", result, ref], check=True)
                        result.unlink()
                    times[key][label].append(wall)
                    writer.writerow([*key, r, label, f"{wall:.6f}", f"{usage.ru_utime:.6f}",
                                     f"{usage.ru_stime:.6f}", usage.ru_maxrss, backend,
                                     int(info["Input threads"]), int(info["Planned input shards"]),
                                     int(info["Selected samples"]), total, kept, len(refs), "PASS",
                                     int(info.get("Indexed VCF positions rejected before FORMAT decoding", 0)),
                                     int(info.get("Indexed VCF sample-projected records", 0))])
                    print(f"{prefix.name} {wall:.3f}s PASS", flush=True)
    if any(digest(path) != hashes[k] for k, path in bins.items()):
        raise RuntimeError("Benchmark binary changed during the sweep")
    with (out / "summary.tsv").open("x") as stream:
        writer = table(stream, "format case threads rounds control_median_s candidate_median_s "
                       "speedup cmp")
        for key, values in times.items():
            a, b = median(values["control"]), median(values["candidate"])
            writer.writerow([*key, args.rounds, f"{a:.6f}", f"{b:.6f}", f"{a/b:.4f}", "PASS"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "candidate", "fixtures", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--threads", type=lambda s: [int(n) for n in s.split(",")],
                        default="32,64,128")
    parser.add_argument("--cases", type=lambda s: s.split(","), default="position,samples,hwe")
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--plain", action="store_true", help="also run samples/hwe on plain VCF")
    args = parser.parse_args()
    if (min(args.threads) < 1 or args.rounds < 1 or not set(args.cases) <= CASES.keys()
            or any(len(set(v)) != len(v) for v in (args.threads, args.cases))):
        parser.error("use distinct positive threads, positive rounds and distinct known cases")
    os.umask(0o077)
    benchmark(args)
