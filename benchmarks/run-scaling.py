#!/usr/bin/env python3
"""Interleaved sample and CPU placement sweeps on the locked 230k BGZF fixture."""
import argparse
import csv
from datetime import datetime, timezone
import gzip
import os
from pathlib import Path
import re
import runpy
import shlex
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
MATRIX = HERE / "run-workstation-matrix.py"
BASELINE = HERE / "server-baseline.py"
timing, server = runpy.run_path(str(MATRIX)), runpy.run_path(str(BASELINE))
sha, measure = timing["digest"], timing["measure"]
SIZES = {"ratios": [17, 52, 103, 104, 206, 309, 391, 412], "layouts": [104, 309],
         "recode": [17, 104, 206, 309, 391], "mask": [104, 309], "edge": [104]}
PLACEMENT = "VCFTOOLS_NG_CPU_PLACEMENT"
FIELDS = "case samples distribution threads variant layout"
METRICS = ("wall_s user_s sys_s peak_rss_kib voluntary_cs involuntary_cs backend placement affinity_cpus "
           "input_threads compute_threads shards projected_samples total kept bytes files comparisons cmp")


def workload(case):
    filters = "--minGQ 20 --minDP 5 --maxDP 30 --min-meanDP 10 --max-missing 0.90 --maf 0.1".split()
    if case == "mask":
        return filters + ["--counts", "--site-depth"], ["frq.count", "ldepth"]
    if case == "recode":
        return (["--min-alleles", "2", "--max-alleles", "2", *filters, "--counts",
                 "--recode-vcf", "--recode-INFO-all"], ["frq.count", "recode.vcf"])
    return (["--freq", "--counts", "--site-depth", "--site-mean-depth", "--missing-site"],
            ["frq", "frq.count", "ldepth", "ldepth.mean", "lmiss"])


def sample_list(folder, names, k, dist):
    indices = {i * (len(names)-1) // (k-1) for i in range(k)}
    if dist == "early":
        indices = set(range(k))
    elif dist == "late":
        indices = set(range(len(names)-k, len(names)))
    path = folder / f"{dist}-{k}.txt"
    path.write_bytes(b"".join(name + b"\n" for i, name in enumerate(names)
                              if (i in indices) != (dist == "remove")))
    return ["--remove" if dist == "remove" else "--keep", path]


def schedule(args):
    grid = [(case, k, dist, n) for case in args.cases for k in SIZES[case]
            for dist in (("early", "late", "remove") if case == "edge" else ("spread",))
            for n in (args.threads if case == "layouts" else [64])]
    for r in range(1, args.rounds + 1):
        for key in (grid if r % 2 else reversed(grid)):
            if key[0] == "layouts":
                labels = [("candidate", x) for x in ("auto", "compact", "balanced")]
            else:
                labels = [("control", "auto"), ("candidate", "auto")]
            offset = (r - 1) % len(labels)
            for label in labels[offset:] + labels[:offset]:
                yield r, key, label


def run_one(binary, source, job, prefix, key, layout, reference):
    case, k, dist, n = key
    opts, exts = workload(case)
    cmd = [binary, "--gzvcf", source, "--threads", str(n), *job, *opts, "--out", prefix]
    os.environ[PLACEMENT] = layout
    prefix.with_suffix(".cmd").write_text(f"{PLACEMENT}={layout} " + shlex.join(map(str, cmd)) + "\n")
    wall, usage = measure(cmd, prefix)
    log = prefix.with_suffix(".log").read_text()
    info = dict(s.split(": ", 1) for s in log.splitlines() if ": " in s)
    total, kept = int(info["Total sites"]), int(info["Kept sites"])
    projected = int(info.get("Indexed VCF sample-projected records", 0))
    placement = info.get("CPU placement", "unreported")
    backend = info["Selected backend"]
    if (info["Exit status"] != "success" or int(info["Effective threads"]) != n
            or int(info["Selected samples"]) != k or total != 230000 or not 0 <= kept <= total
            or (case not in ("mask", "recode") and kept != total) or not 0 <= projected <= total
            or not re.fullmatch(r"[a-zA-Z0-9_-]+", backend)
            or placement not in ("auto", "compact", "balanced", "unreported")
            or (case == "layouts" and (placement == "unreported" or layout not in ("auto", placement)))):
        raise RuntimeError(f"Unexpected counters or labels in {prefix.name}.log")
    if reference and kept != reference[0]:
        raise RuntimeError(f"Kept sites changed in {prefix.name}")
    files = [prefix.with_suffix("." + ext) for ext in exts]
    size = sum(f.stat().st_size for f in files)
    if reference:
        for path, ref in zip(files, reference[1]):
            subprocess.run(["cmp", "--", ref, path], check=True)
            path.unlink()
    return [f"{wall:.6f}", f"{usage.ru_utime:.6f}", f"{usage.ru_stime:.6f}", usage.ru_maxrss,
            usage.ru_nvcsw, usage.ru_nivcsw, backend, placement,
            int(info.get("Indexed sample physical CPUs", n)), int(info["Input threads"]),
            int(info["Compute threads"]), int(info["Planned input shards"]), projected, total,
            kept, size, len(files), len(files) if reference else 0,
            "PASS" if reference else "REFERENCE"], (kept, files)


def summarize(out, rounds):
    times = {}
    for row in server["read_tsv"](out / "raw.tsv"):
        key = tuple(row[k] for k in FIELDS.split())
        times.setdefault(key, []).append(float(row["wall_s"]))
    rows = []
    for key, values in times.items():
        if len(values) != rounds:
            raise RuntimeError("Incomplete timed sweep")
        mid = median(values)
        mad = median(abs(x - mid) for x in values)
        baseline = ("candidate" if key[0] == "layouts" else "control", "auto")
        speedup = median(times[key[:4] + baseline]) / mid
        rows.append(dict(zip(FIELDS.split(), key), rounds=rounds, median_s=f"{mid:.6f}",
                         min_s=f"{min(values):.6f}", max_s=f"{max(values):.6f}",
                         mad_s=f"{mad:.6f}", sites_per_s=f"{230000/mid:.2f}",
                         speedup=f"{speedup:.4f}"))
    server["save"](out / "summary.tsv", rows)


def run(args):
    server["check_environment"]()
    source, out = args.input.resolve(), args.output.resolve()
    if out.is_relative_to(HERE.parent) or os.path.lexists(str(source) + ".csi"):
        raise ValueError("Use a private output outside the repository and the TBI-only input")
    locked = server["read_hashes"](server["FIRST"] / "inputs.sha256")
    bins = {"control": args.control.resolve(), "candidate": args.candidate.resolve()}
    files = {**bins, "subset.vcf.gz": source, "subset.vcf.gz.tbi": Path(str(source) + ".tbi"),
             **{p.name: p for p in (Path(__file__), MATRIX, BASELINE)}}
    hashes = {label: sha(path) for label, path in files.items()}
    if any(hashes[k] != locked[k] for k in ("subset.vcf.gz", "subset.vcf.gz.tbi")):
        raise ValueError("Input or TBI is not the frozen real230k fixture")
    with gzip.open(source, "rb") as stream:
        names = next(line for line in stream if line.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    if len(names) != 412 or len(set(names)) != 412:
        raise ValueError("Unexpected sample header")
    out.mkdir(mode=0o700)
    logs = out / "private"
    logs.mkdir()
    server["write_json"](out / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), machine=server['machine'](out),
        cases=args.cases, rounds=args.rounds,
        layout_threads=args.threads, fixed_threads=64,
        blas=timing["LIMITS"], cache="pre-read via digest, no flush or timed fsync",
        timing="perf_counter + wait4, external cmp excluded, alternate sweep and rotate labels",
        oracle="first measured control, layouts use first measured auto candidate per sample count",
        speedup="control or layout auto median wall time divided by row median"))
    references, jobs = {}, {}
    with tempfile.TemporaryDirectory(dir=logs) as temp, (out / "raw.tsv").open("x", buffering=1) as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow((FIELDS + " round " + METRICS).split())
        for r, key, (variant, layout) in schedule(args):
            case, k, dist, n = key
            if (k, dist) not in jobs:
                jobs[k, dist] = sample_list(Path(temp), names, k, dist)
                path = jobs[k, dist][1]
                hashes[path.name] = sha(path)
            tag = f"{case}-{k}-{dist}-t{n}-{variant}-{layout}-r{r}"
            ref = references.get(key[:3])
            metrics, outputs = run_one(bins[variant], source, jobs[k, dist], logs / tag, key, layout, ref)
            if not ref:
                for path in outputs[1]:
                    dest = Path(temp) / path.name
                    path.rename(dest)
                    hashes[dest.name] = sha(dest)
                references[key[:3]] = outputs[0], [Path(temp) / p.name for p in outputs[1]]
            writer.writerow([*key, variant, layout, r, *metrics])
            print(tag, metrics[0], metrics[-1], flush=True)
    if any(sha(p) != hashes[k] for k, p in files.items()):
        raise RuntimeError("Binary, input or script changed during sweep")
    server["save"](out / "sha256.tsv", [dict(name=k, sha256=v) for k, v in hashes.items()])
    summarize(out, args.rounds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "candidate", "input", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--cases", type=lambda s: s.split(","), default="ratios,layouts,recode,mask")
    parser.add_argument("--threads", type=lambda s: list(map(int, s.split(","))),
                        default="48,64,96,128,192", help="comma-separated layout threads")
    args = parser.parse_args()
    if (args.rounds < 1 or min(args.threads) < 1 or not set(args.cases) <= SIZES.keys()
            or any(len(v) != len(set(v)) for v in (args.cases, args.threads))):
        parser.error("Use distinct known cases, distinct positive threads and positive rounds")
    os.umask(0o077)
    run(args)
