#!/usr/bin/env python3
"""Single-host serial A/B. Requires explicitly locked per-format VCFtools output."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import time

EXT = {"gzvcf": "vcf.gz", "bcf": "bcf", "vcf": "vcf"}
FILTERS = ("--min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30 "
           "--min-meanDP 7 --max-missing 0.9 --maf 0.1").split()
WORKLOAD = {"counts": (["--counts"], ".frq.count"),
            "recode": (FILTERS + ["--recode-vcf", "--recode-INFO-all"], ".recode.vcf")}
LIMITS = dict.fromkeys(("BLIS_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                        "MKL_NUM_THREADS"), "1")


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            sha.update(chunk)
    return sha.hexdigest()


def measure(cmd, prefix):
    with prefix.with_suffix(".stderr").open("wb") as err:
        start = time.perf_counter()
        with subprocess.Popen(cmd, stderr=err, stdout=subprocess.DEVNULL,
                              env={**os.environ, **LIMITS}) as child:
            _, status, usage = os.wait4(child.pid, 0)
            wall = time.perf_counter() - start
            child.returncode = os.waitstatus_to_exitcode(status)
            if child.returncode:
                raise RuntimeError(f"exit {child.returncode}, see {err.name}")
    return wall, usage


def run(args):
    data, oracle, out = args.data.resolve(), args.oracle.resolve(), args.out.resolve()
    extra_csi = data / "subset.vcf.gz.csi"
    if extra_csi.exists() or extra_csi.is_symlink():
        raise RuntimeError(f"Unexpected CSI next to the TBI-locked input: {extra_csi}")
    bins = {"dev": args.dev.resolve()}
    if args.control:
        bins["control"] = args.control.resolve()
    out.mkdir(mode=0o700)
    logs = out / "logs"
    logs.mkdir()
    for folder in (data, oracle):
        subprocess.run(["sha256sum", "--check", "--strict", "SHA256SUMS"],
                       cwd=folder, check=True)
    if (data / "SHA256SUMS").read_bytes() != (oracle / "inputs.sha256").read_bytes():
        raise RuntimeError("inputs do not match the oracle lock")
    hashes = {name.lstrip("./"): sha for sha, name in
              (line.split() for line in (oracle / "SHA256SUMS").read_text().splitlines())}
    metadata = {
        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "kernel": platform.release(), "affinity": sorted(os.sched_getaffinity(0)),
        "cache": "pre-read by validation, no cache flush or timed fsync",
        "blas": LIMITS, "repeats": args.repeats, "threads": args.threads,
        "inputs": digest(data / "SHA256SUMS"), "oracles": digest(oracle / "SHA256SUMS"),
        "binaries": {k: digest(v) for k, v in bins.items()},
        "formats": args.formats,
        "workloads": {k: WORKLOAD[k] for k in args.workloads},
        "runner_sha256": digest(Path(__file__))}
    (out / "manifest.json").write_text(json.dumps(metadata, indent=2) + "\n")
    with (out / "runs.tsv").open("x", buffering=1) as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow("format workload variant threads repeat wall_s user_s sys_s cpu_pct "
                        "peak_rss_kib voluntary_cs involuntary_cs backend shards kept total "
                        "bytes oracle_sha256 cmp".split())
        for fmt in args.formats:
            source = data / ("subset." + EXT[fmt])
            for work in args.workloads:
                opts, suffix = WORKLOAD[work]
                golden = oracle / (fmt + "-" + work + suffix)
                identity = hashes[golden.name]
                for repeat in range(1, args.repeats + 1):
                    # Alternate sweep direction and A/B order to limit time drift.
                    sweep = list(enumerate(args.threads))
                    if repeat % 2 == 0:
                        sweep.reverse()
                    for i, n in sweep:
                        order = list(bins)
                        if (i + repeat) % 2:
                            order.reverse()
                        for label in order:
                            tag = f"{fmt}-{work}-{label}-t{n}-r{repeat}"
                            prefix = logs / tag
                            cmd = [bins[label], "--" + fmt, source, "--threads", str(n),
                                   *opts, "--out", prefix]
                            wall, r = measure(cmd, prefix)
                            log = prefix.with_suffix(".stderr").read_text()
                            desc = dict(line.split(": ", 1) for line in log.splitlines()
                                        if ": " in line)
                            if int(desc["Effective threads"]) != n:
                                raise RuntimeError(f"CPU allocation changed in {tag}")
                            artifact = Path(str(prefix) + suffix)
                            subprocess.run(["cmp", "--", golden, artifact], check=True)
                            writer.writerow([fmt, work, label, n, repeat, f"{wall:.6f}",
                                             f"{r.ru_utime:.6f}", f"{r.ru_stime:.6f}",
                                             f"{100*(r.ru_utime+r.ru_stime)/wall:.2f}",
                                             r.ru_maxrss, r.ru_nvcsw, r.ru_nivcsw,
                                             desc.get("Selected backend", desc.get("Input backend")),
                                             desc.get("Planned input shards", "-"), desc["Kept sites"],
                                             desc["Total sites"], artifact.stat().st_size,
                                             identity, "PASS"])
                            artifact.unlink()
                            print(f"{tag} {wall:.3f}s PASS", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("data", "oracle", "dev", "out"):
        p.add_argument(arg, type=Path)
    p.add_argument("--control", type=Path)
    p.add_argument("--formats", nargs="+", choices=EXT, default=["gzvcf"])
    p.add_argument("--workloads", nargs="+", choices=WORKLOAD, default=list(WORKLOAD))
    p.add_argument("--threads", nargs="+", type=int,
                   default=[1, 2, 4, 8, 16, 32, 48, 64, 96, 128, 192])
    p.add_argument("--repeats", type=int, default=3)
    opts = p.parse_args()
    if opts.repeats < 1 or min(opts.threads) < 1 or len(set(opts.threads)) != len(opts.threads):
        p.error("positive repeats and distinct positive thread counts required")
    if any(len(set(items)) != len(items) for items in (opts.formats, opts.workloads)):
        p.error("duplicate formats or workloads")
    os.umask(0o077)
    run(opts)
