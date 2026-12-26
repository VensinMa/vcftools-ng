#!/usr/bin/env python3
"""Inspect actual text-reader placement separately from the timed comparisons."""
import argparse
import csv
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
TEXT = runpy.run_path(str(HERE / "run-launch-text.py"))
D, UP = TEXT["D"], TEXT["UP"]
read, sha, require = (D[k] for k in ("read", "sha", "require"))
ALL = "0-191"
# task, inherited CPUs, explicit limit, startup ceiling, local width, override
CASES = (
    ("vcf-counts", ALL, 0, 96, 32, ""),
    ("vcf-counts", ALL, 96, 96, 0, ""),
    ("vcf-counts", "48-95", 0, 48, 0, ""),
    ("vcf-counts", "0-15,48-63", 0, 32, 0, ""),
    ("vcf-counts", "0-23,48-71", 0, 48, 0, ""),
    ("vcf-counts", "0-31,48-79", 0, 64, 32, ""),
    ("vcf-counts", "0-31,48-79", 0, 64, 0, "balanced"),
    ("vcf-counts", ALL, 0, 96, 0, "pread"),
    ("vcf-recode", ALL, 0, 96, 32, ""),
    ("vcf-recode", ALL, 96, 96, 0, ""),
    ("gzvcf-recode", ALL, 0, 96, 32, ""),
    ("gzvcf-recode", ALL, 96, 96, 0, ""),
    ("gzvcf-recode", "0-7,48-83", 0, 44, 32, ""),
    ("gzvcf-recode", "0-23,48-71", 0, 48, 0, ""),
    ("gzvcf-recode", "48-63", 96, 16, 0, ""),
)


def verify(path, digest):
    spec = TEXT["identities"]()
    rows = read(path)
    for row, (task, inherited, request, budget, local, mode) in zip(rows, CASES, strict=True):
        allowed = D["mask"](inherited)
        active = D["mask"](row["active"])
        startup = D["mask"](row["startup"])
        require((row["task"], row["inherited"], row["requested"], row["override"]) ==
                (task, inherited, str(request or "auto"), mode or "-")
                and len(startup) == int(row["effective"]) == budget
                and len(active) == int(row["readers"]) == (local or budget)
                and int(row["localized"]) == local and active <= startup <= allowed
                and int(row["samples"]) >= 1 and int(row["tasks"]) >= 4
                and row["runner"] == sha(Path(__file__)) and row["binary"] == digest
                and row["expected"] == spec["expected"][task] and row["cmp"] == "PASS",
                "Changed text-reader assignment or output")
        if local:
            physical = {cpu % 96 for cpu in active}
            require(len(physical) == local and len({cpu // 48 for cpu in physical}) == 1,
                    "Expected distinct physical cores on one node")
        else:
            require(active == startup, "Unexpected change to startup mask")
    print("TEXT LOCALITY PASS", len(rows), "live CPU checks and byte comparisons")


def probe(candidate, subset, reference, job, expected):
    task, inherited, request, budget, local, mode = job
    kind, action = task.split("-")
    source = subset / ("subset." + UP["FORMATS"][kind])
    flags, suffix = UP["WORKLOAD"][action]
    env = dict(os.environ, **UP["WORK"]["LIMITS"])
    if mode == "balanced":
        env["VCFTOOLS_NG_CPU_PLACEMENT"] = mode
    if mode == "pread":
        env["VCFTOOLS_NG_TEST_PLAIN_ACCESS"] = mode
    observed = set()
    peak, samples = 0, 0
    with tempfile.TemporaryDirectory(dir="/dev/shm") as scratch:
        prefix = Path(scratch) / "out"
        cmd = ["taskset", "-c", inherited, candidate, "--" + kind, source,
               *flags, "--out", prefix, "--no-log-file"]
        if request:
            cmd += ["--threads", str(request)]
        log = prefix.with_suffix(".stderr")
        with log.open("xb") as err, subprocess.Popen(cmd, stderr=err, env=env) as proc:
            deadline = time.monotonic() + 120
            tasks = Path(f"/proc/{proc.pid}/task")
            try:
                while proc.poll() is None:
                    require(time.monotonic() < deadline, "Text CPU probe timed out")
                    tids = list(tasks.glob("[0-9]*"))
                    if len(tids) >= 4:
                        group = []
                        for tid in tids:
                            try:
                                group.append(frozenset(os.sched_getaffinity(int(tid.name))))
                            except ProcessLookupError:
                                continue
                        if len(group) >= 4:
                            peak = max(peak, len(group))
                            samples += 1
                            observed.update(group)
                    time.sleep(0.002)
            finally:
                if proc.poll() is None:
                    proc.kill()
            require(proc.returncode == 0, "Text locality job failed")
        info = dict(line.split(": ", 1) for line in log.read_text().splitlines() if ": " in line)
        require(len(observed) == 1 and info["Total sites"] == "230000" and
                info["Exit status"] == "success", f"Unexpected worker masks for {job}")
        active = D["compact"](next(iter(observed)))
        require(mode == "balanced" or info.get("CPU group jobs") == "1", "Unexpected competing job")
        subprocess.run(["cmp", "--silent", reference / (task + suffix), prefix.with_suffix(suffix)], check=True)
    return dict(task=task, inherited=inherited, requested=request or "auto", override=mode or "-",
                effective=info["Effective threads"], readers=info["Input threads"],
                startup=info.get("CPU allocation", active), active=active,
                localized=info.get("Text CPUs on one NUMA node", 0), samples=samples,
                tasks=peak, expected=expected, cmp="PASS", runner=sha(Path(__file__)), binary=sha(candidate))


# The second command joins after the first has placed its readers. These
# expected budgets describe this particular 96-core SMT2 host. Distinguish
# CPU IDs from physical cores when a large explicit request uses siblings.
# (requests, effective ceilings, actual workers, shared physical cores)
PAIRS = (
    (("auto", "auto"), (96, 48), (32, 48), 0),
    (("auto", "64"), (96, 64), (32, 64), 0),
    (("64", "auto"), (64, 48), (64, 48), 16),
    (("32", "64"), (32, 64), (32, 64), 0),
    (("auto", "32"), (96, 32), (32, 32), 0),
    (("auto", "48"), (96, 48), (32, 48), 0),
    (("auto", "96"), (96, 96), (32, 96), 32),
    (("48", "auto"), (48, 48), (48, 48), 0),
)


def live_masks(process):
    masks = []
    for task in Path(f"/proc/{process.pid}/task").glob("[0-9]*"):
        try:
            masks.append(os.sched_getaffinity(int(task.name)))
        except ProcessLookupError:
            continue
    return masks


def pair_run(exe, subset, oracle, pair):
    flags, suffix = UP["WORKLOAD"]["recode"]
    env = dict(os.environ, **UP["WORK"]["LIMITS"])
    jobs, prefixes, logs = [], [], []
    sizes = [0, 0]
    cpus = [set(), set()]
    with tempfile.TemporaryDirectory(dir="/dev/shm") as td:
        deadline = time.monotonic() + 90

        def active():
            require(time.monotonic() < deadline and all(proc.poll() is None for proc in jobs),
                    "Late reader timed out or exited before observation")

        try:
            for i, n in enumerate(pair):
                prefix = Path(td) / f"job{i}"
                prefixes.append(prefix)
                logs.append(prefix.with_suffix(".stderr"))
                cmd = [exe, "--gzvcf", subset / "subset.vcf.gz", *flags, "--out", prefix]
                if n != "auto":
                    cmd.extend(["--threads", n])
                with logs[i].open("xb") as log:
                    jobs.append(subprocess.Popen(cmd, stderr=log, env=env))
                while len(live_masks(jobs[i])) < 8:
                    active()
                    time.sleep(0.002)
            samples = 0
            while samples < 8:
                active()
                masks = [live_masks(job) for job in jobs]
                if min(map(len, masks)) >= 8:
                    for i, group in enumerate(masks):
                        cpus[i].update(*group)
                        sizes[i] = max(sizes[i], len(group))
                    samples += 1
                time.sleep(0.005)
            for job in jobs:
                require(job.wait(timeout=90) == 0, "Concurrent text recode failed")
        finally:
            for job in jobs:
                if job.poll() is None:
                    job.kill()
                    job.wait()
        for i, n in enumerate(pair):
            info = dict(s.split(": ", 1) for s in logs[i].read_text().splitlines() if ": " in s)
            out = prefixes[i].with_suffix(suffix)
            subprocess.run(["cmp", "--silent", oracle / ("gzvcf-recode" + suffix), out], check=True)
            yield dict(pair=",".join(pair), order=i+1, requested=n, effective=info["Effective threads"],
                       group=info["CPU group jobs"], readers=info["Input threads"],
                       startup=info["CPU allocation"], active=D["compact"](cpus[i]),
                       localized=info.get("Text CPUs on one NUMA node", "0"), tasks=sizes[i],
                       samples=samples, sha256=sha(out), cmp="PASS", runner=sha(Path(__file__)), binary=sha(exe))


def verify_pairs(path, digest):
    expected = TEXT["identities"]()["expected"]["gzvcf-recode"]
    rows = read(path)
    require(len(rows) == 2 * len(PAIRS), "Missing staggered text scans")
    for index, (pair, budgets, workers, siblings) in enumerate(PAIRS):
        seen, cores = set(), set()
        for i, n in enumerate(pair):
            row = rows[2 * index + i]
            c, start = D["mask"](row["active"]), D["mask"](row["startup"])
            physical = {cpu % 96 for cpu in c}
            local = 32 if n == "auto" and i == 0 else 0
            require(row["pair"] == ",".join(pair) and row["requested"] == n
                    and int(row["order"]) == int(row["group"]) == i+1
                    and len(start) == int(row["effective"]) == budgets[i]
                    and len(c) == len(physical) == int(row["readers"]) == workers[i]
                    and c <= start <= D["CPUS"] and not seen.intersection(c)
                    and int(row["localized"]) == local and int(row["tasks"]) >= 8
                    and (not local or len({core // 48 for core in physical}) == 1)
                    and int(row["samples"]) == 8 and row["sha256"] == expected and row["cmp"] == "PASS"
                    and row["runner"] == sha(Path(__file__)) and row["binary"] == digest,
                    f"Unexpected CPU sharing or output in {pair} job {i+1}")
            seen.update(c)
            cores.update(physical)
        require(len(seen) - len(cores) == siblings, f"Unexpected SMT overlap in {pair}")
    print("TEXT PEERS PASS", len(rows), "processes with observed CPU masks and checked VCFs")


def run(args):
    UP["BASE"]["check_environment"]()
    require(os.sched_getaffinity(0) == D["CPUS"] and
            not any(os.environ.get(k) for k in ("VCFTOOLS_NG_CPU_PLACEMENT", "VCFTOOLS_NG_TEST_PLAIN_ACCESS")),
            "Expected unmodified EPYC allocation")
    target = args.output.resolve()
    require(not target.is_relative_to(HERE.parent), "Use a private output path")
    spec = TEXT["identities"]()
    for name, digest in spec["inputs"].items():
        if not name.startswith("large-"):
            require(sha(args.subset / ("subset." + name)) == digest, "Input mismatch")
    require(not os.path.lexists(args.subset / "subset.vcf.gz.csi"), "Unexpected competing index")
    for name in TEXT["TASKS"]:
        ref = args.oracle / (name + UP["WORKLOAD"][name.split("-")[1]][1])
        require(sha(ref) == spec["expected"][name], "Wrong reference")
    with target.open("x", buffering=1) as f:
        for i, job in enumerate(CASES):
            row = probe(args.candidate.resolve(), args.subset, args.oracle, job, spec["expected"][job[0]])
            if not i:
                writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n", delimiter="\t")
                writer.writeheader()
            writer.writerow(row)
            print(job[0], row["requested"], row["startup"], row["active"], flush=True)
    verify(target, sha(args.candidate))
    peers = target.with_suffix(".pairs.tsv")
    with peers.open("x", buffering=1) as f:
        for pair, *_ in PAIRS:
            for row in pair_run(args.candidate.resolve(), args.subset, args.oracle, pair):
                if f.tell() == 0:
                    writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n", delimiter="\t")
                    writer.writeheader()
                writer.writerow(row)
                print(row["pair"], row["order"], row["active"], flush=True)
    verify_pairs(peers, sha(args.candidate))


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("candidate", "subset", "oracle", "output"):
        parser.add_argument("--" + field, required=True, type=Path)
    run(parser.parse_args())
