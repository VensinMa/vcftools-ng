#!/usr/bin/env python3
"""Balanced comparison of the two large BGZF count reader startup policies.

Run on the unrestricted EPYC test host with the private input receipt. Only
startup.json, startup-runs.tsv and startup-summary.tsv are public artifacts.
"""
import argparse
from collections import defaultdict
import csv
import math
import os
from pathlib import Path
import runpy
import shutil
from statistics import median
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
DRIVER = HERE / "run-thread-stability.py"
BENCH = runpy.run_path(str(DRIVER))
load, save, sha, require, tsv = (BENCH[k] for k in ("load", "save", "sha", "require", "tsv"))
SCENARIOS = ("indexed", "unindexed")
BUILDS = ("previous", "candidate")
BUDGETS = ("auto", "192")
SLOW_S = 1.30
PATCH_FILES = ("src/automatic_cpu.h", "src/reader_gate.h", "src/fast_counts.cpp",
               "tests/reader_gate.cpp")


def check_sources(previous, candidate, repo):
    """Verify the new files and reconstruct the earlier files in isolation."""
    def hashes(path):
        entries = {}
        for line in path.read_text().splitlines():
            digest, name = line.split("  ", 1)
            require(name not in entries and (repo / name).resolve().is_relative_to(repo),
                    "Invalid source path")
            entries[name] = digest
        return entries

    before = hashes(previous / "source.sha256")
    after = hashes(candidate / "source.sha256")
    require(before.keys() == after.keys(), "Source inventory changed")
    before.update(hashes(candidate / "prior-gate.sha256"))
    after.update(hashes(candidate / "gate.sha256"))
    require(before.keys() == after.keys() and
            {k for k, v in before.items() if v != after[k]} == set(PATCH_FILES),
            "Unexpected reader startup changes")
    for name, digest in after.items():
        require(sha(repo / name) == digest, "Changed current source " + name)
    with tempfile.TemporaryDirectory() as directory:
        temp = Path(directory)
        for name in PATCH_FILES:
            (temp / name).parent.mkdir(exist_ok=True)
            shutil.copyfile(repo / name, temp / name)
        subprocess.run(["git", "apply", "--reverse", "--unidiff-zero", "--whitespace=error",
                        (candidate / "startup.patch").resolve()], cwd=temp, check=True)
        for name in PATCH_FILES:
            require(sha(temp / name) == before[name], "Changed previous source " + name)


def schedule(rounds):
    # A four-sequence Williams design balances run position and the preceding
    # command. Include one excluded warm-up for each combination.
    variants = [(build, budget) for build in BUILDS for budget in BUDGETS]
    for scenario in SCENARIOS:
        for rep in range(rounds + 1):
            for offset in (0, 1, 3, 2):
                yield scenario, rep, *variants[(rep + offset) % 4]


def timing(rows):
    samples = [float(r["wall_s"]) for r in rows]
    return dict(n=len(rows), median_s=f"{median(samples):.6f}",
                p90_s=f"{sorted(samples)[math.ceil(.9 * len(samples)) - 1]:.6f}",
                max_s=f"{max(samples):.6f}", above_1300_ms=sum(t > SLOW_S for t in samples))


def arrivals(rounds):
    for rep in range(1, rounds + 1):
        for scenario in SCENARIOS:
            for second in ("auto", "64"):
                yield scenario, rep, second, 120 if rep % 2 == 0 else 0


def arrival(args, scenario, rep, second, delay):
    """Start a peer while the full scan is reading. Do not time these jobs."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("VCFTOOLS_NG_")}
    env.update(LC_ALL="C", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    jobs, rows = [], []
    with tempfile.TemporaryDirectory(dir=args.scratch) as tmp:
        try:
            for index, size in enumerate(("full", "medium")):
                prefix = Path(tmp) / size
                src = args.data / size / "data.vcf.gz"
                if not index and scenario == "unindexed":
                    src = prefix.with_suffix(".vcf.gz")
                    src.symlink_to((args.data / size / "data.vcf.gz").resolve())
                cmd = [args.candidate, "--gzvcf", src, "--counts", "--no-log-file", "--out", prefix]
                if index and second != "auto":
                    cmd.extend(["--threads", second])
                with prefix.with_suffix(".log").open("xb") as log:
                    job = subprocess.Popen(cmd, stderr=log, stdout=subprocess.DEVNULL, env=env)
                    jobs.append((job, prefix, size))
                if not index:
                    task = Path(f"/proc/{job.pid}/task")
                    limit = time.monotonic() + 10
                    while len(list(task.glob("[0-9]*"))) < 16:
                        require(job.poll() is None and time.monotonic() < limit, "Missed first reader pool")
                        time.sleep(.001)
                    time.sleep(delay / 1000)
            for job, prefix, size in jobs:
                require(job.wait(timeout=90) == 0, "Count failed with a late peer")
                BENCH["byte_compare"](args.data / size / "gzvcf-counts.tsv",
                                      prefix.with_suffix(".frq.count"), False)
                lines = prefix.with_suffix(".log").read_text().splitlines()
                info = dict(line.split(": ", 1) for line in lines if ": " in line)
                rows.append(dict(scenario=scenario, repeat=rep, peer=second, delay_ms=delay,
                                 size=size, jobs=info["CPU group jobs"], cpus=info["Effective threads"],
                                 readers=info["Input threads"], backend=info["Selected backend"],
                                 startup=info.get("BGZF count startup CPUs", "0"),
                                 minimum=info.get("Adaptive readers min", "-"),
                                 changes=info.get("Reader CPU changes", "-"),
                                 skipped=info.get("Reader affinity skips", "0"),
                                 sites=info["Total sites"], cmp="PASS"))
        finally:
            for job, *_ in jobs:
                if job.poll() is None:
                    job.kill()
                    job.wait()
    return rows


def verify_arrivals(folder, binary, rounds=4):
    rows = tsv(folder / "arrivals.tsv")
    expected = list(arrivals(rounds))
    require(len(rows) == 2 * len(expected), "Incomplete late peer check")
    for i, (scenario, rep, second, delay) in enumerate(expected):
        first, peer = rows[2*i:2*i+2]
        for r, size in zip((first, peer), ("full", "medium")):
            require((r["scenario"], int(r["repeat"]), r["peer"], int(r["delay_ms"]), r["size"]) ==
                    (scenario, rep, second, delay, size) and r["cmp"] == "PASS" and r["skipped"] == "0"
                    and r["binary"] == binary and int(r["sites"]) == BENCH["SITES"][size],
                    "Invalid concurrent output or mask")
        require(first["startup"] == first["cpus"] == first["readers"] == "192"
                and first["backend"] == ("fast-counts-indexed-bgzf" if scenario == "indexed"
                                         else "fast-counts-bgzf-blocks")
                and first["jobs"] == "1" and peer["jobs"] == "2" and peer["startup"] == "0"
                and (second == "auto" or peer["cpus"] == second)
                and 0 < int(first["minimum"]) < 192 and int(first["changes"]) > 0,
                "Late peer did not resize the automatic reader pool")
    return len(expected)


def protocol(rounds, packages):
    require(rounds >= 4 and rounds % 4 == 0, "Use a positive multiple of four rounds")
    require(set(packages) == set(BUILDS) and
            all(len({p[k] for p in packages.values()}) == 1 for k in ("helper", "launcher"))
            and packages["previous"]["binary"] != packages["candidate"]["binary"],
            "Expected two builds with a common helper and launcher")
    return dict(rounds=rounds, packages=packages, size="full", slow_s=SLOW_S,
                locks=BENCH["reference_hashes"]()["full"], commands=BENCH["flags"](),
                runner=sha(DRIVER), comparison=sha(Path(__file__)))


def verify(folder, previous, candidate, write=False):
    info = load(folder / "startup.json")
    expected_protocol = protocol(info["rounds"], {"previous": previous, "candidate": candidate})
    # The first collector used the same schedule, parser and data checks.
    # Only its post-run validator expected a skip count for the fixed
    # control, which does not change affinity and emits no such counter.
    if info["comparison"] == "a9d29db1913eefcbf32afaa379b961c1189c0eb0f50e8796b61611cd758420ed":
        expected_protocol["comparison"] = info["comparison"]
    require(info == {"utc": info["utc"], **expected_protocol}, "Changed startup experiment")
    rows = tsv(folder / "startup-runs.tsv")
    expected = list(schedule(info["rounds"]))
    require(len(rows) == len(expected), "Missing startup trials")
    groups, plans = defaultdict(list), defaultdict(set)
    for i, (r, (scenario, rep, build, budget)) in enumerate(zip(rows, expected), 1):
        msg = f"Invalid {scenario} startup run {i}"
        require((int(r["id"]), r["scenario"], int(r["repeat"]), r["build"], r["requested"]) ==
                (i, scenario, rep, build, budget), msg)
        require(r["size"] == "full" and r["task"] == "counts" and r["cmp"] == "PASS"
                and r["mask"] == "0-191" and r["readers"] == r["effective"] == "192"
                and int(r["shards"]) >= 4 * 192 and r["kept"] == r["sites"] == str(BENCH["SITES"]["full"])
                and r["startup_cpus"] == ("192" if build == "candidate" else "0")
                and r["affinity_skips"] == ("-" if (build, budget) == ("previous", "192") else "0")
                and r["new_csi"] == "0"
                and r["index"] == ("TBI" if scenario == "indexed" else "-")
                and r["backend"] == ("fast-counts-indexed-bgzf" if scenario == "indexed"
                                     else "fast-counts-bgzf-blocks")
                and r["oracle"] == info["locks"]["gzvcf-counts.tsv"]
                and int(r["bytes"]) > 0 and 0 < float(r["wall_s"]) < 86400, msg)
        plans[scenario].add(BENCH["stage"](r))
        if rep:
            groups[scenario, build, budget].append(r)
            groups[scenario, build, "pooled"].append(r)
    require(all(len(v) == 1 for v in plans.values()), "Unexpected plan change")
    summary = []
    for scenario in SCENARIOS:
        for build in BUILDS:
            for budget in (*BUDGETS, "pooled"):
                summary.append(dict(scenario=scenario, build=build, requested=budget,
                                    **timing(groups[scenario, build, budget])))
    path = folder / "startup-summary.tsv"
    if write:
        BENCH["write_table"](path, summary)
    require(tsv(path) == [{k: str(v) for k, v in r.items()} for r in summary],
            "Changed startup distribution")
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--previous", type=Path)
    for name in ("candidate", "receipt", "data", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--scratch", type=Path, default=Path("/dev/shm"))
    p.add_argument("--rounds", type=int, default=48)
    p.add_argument("--arrivals-only", action="store_true",
                   help="Only test late arrivals on the two large inputs")
    args = p.parse_args()
    if not args.arrivals_only and not args.previous:
        p.error("use --previous for the balanced comparison")
    args.size = "full"
    require(os.sched_getaffinity(0) == set(range(192)), "Expected the full EPYC CPU set")
    receipt = load(args.receipt)
    BENCH["validate_data"](args.data, receipt, args.size)
    if args.arrivals_only:
        BENCH["validate_data"](args.data, receipt, "medium")
        package = BENCH["package"](args.candidate.resolve())
        args.output.mkdir(parents=True, exist_ok=True)
        rows = []
        require(not (args.output / "arrivals.tsv").exists(), "Already recorded late arrivals")
        for trial in arrivals(4):
            rows.extend(arrival(args, *trial))
        for size in ("full", "medium"):
            BENCH["validate_data"](args.data, receipt, size)
        require(BENCH["package"](args.candidate.resolve()) == package, "Changed concurrent binary")
        for row in rows:
            row["binary"] = package["binary"]
        BENCH["write_table"](args.output / "arrivals.tsv", rows)
        print("Verified late arrivals", verify_arrivals(args.output, package["binary"]))
        return
    programs = {name: getattr(args, name).resolve() for name in BUILDS}
    packages = {name: BENCH["package"](exe) for name, exe in programs.items()}
    info = {"utc": BENCH["now"](), **protocol(args.rounds, packages)}
    (args.output / "private").mkdir(parents=True, mode=0o700)
    save(args.output / "startup.json", info)
    with (args.output / "startup-runs.tsv").open("x", newline="") as out:
        for i, (scenario, rep, build, budget) in enumerate(schedule(args.rounds), 1):
            row = BENCH["run_one"](args, info, i, build, programs[build], scenario, "counts", rep, budget)
            log = args.output / "private" / f"{i:05d}.log"
            fields = dict(line.split(": ", 1) for line in log.read_text().splitlines() if ": " in line)
            row.update(startup_cpus=fields.get("BGZF count startup CPUs", "0"),
                       affinity_skips=fields.get("Reader affinity skips", "-"))
            if i == 1:
                writer = csv.DictWriter(out, list(row), delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(i, scenario, rep, build, budget, row["wall_s"], row["cmp"], flush=True)
    BENCH["validate_data"](args.data, receipt, args.size)
    require(all(BENCH["package"](exe) == packages[k] for k, exe in programs.items()), "Changed binary")
    summary = verify(args.output, packages["previous"], packages["candidate"], write=True)
    for s in summary:
        if s["requested"] == "pooled":
            print(*s.values())
    print("Verified", i, "outputs with matched CPU, reader and shard plans.")


if __name__ == "__main__":
    main()
