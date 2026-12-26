#!/usr/bin/env python3
"""Observe live worker CPU masks separately from the BCF throughput experiment."""
import argparse
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
REC = runpy.run_path(str(HERE / "run-launch-recode.py"))
D = runpy.run_path(str(HERE / "run-dispatch.py"))
require, sha, save, read = (REC[k] for k in ("require", "sha", "save", "read"))
# Inherited masks, user request, active ceiling, narrowed to one node.
CASES = (
    ("default", "0-191", "auto", 96, True),
    ("manual", "0-191", "96", 96, True),
    ("balanced", "0-191", "64", 64, True),
    ("smt", "0-191", "192", 192, True),
    ("small", "0-15", "96", 16, False),
    ("single", "48-95", "auto", 48, False),
    ("boundary", "0-11,48-59", "auto", 24, False),
    ("narrow-nodes", "0-15,48-63", "32", 32, False),
    ("uneven", "0-15,48-79", "auto", 48, True),
    ("siblings", "96-119,144-167", "48", 48, True),
    ("explicit-policy", "0-191", "96", 96, False),
)
mask, compact = D["mask"], D["compact"]


def workload(counts):
    spec = REC["identity"]()
    spec.update(width=24, suffix=".recode.vcf")
    if counts:
        digest, = {row["oracle_sha256"] for row in read(REC["OLD"] / "formats-runs.tsv")
                   if row["format"] == "bcf" and row["workload"] == "counts" and row["cmp"] == "PASS"}
        spec.update(width=20, sha256=digest, options=["--counts", "--no-log-file"], suffix=".frq.count")
    return spec


def verify(path, executable, counts=False):
    spec = workload(counts)
    rows = read(path)
    for r, (case, inherited, n, expected, narrow) in zip(rows, CASES, strict=True):
        observed, startup = mask(r["observed"]), mask(r["startup"])
        require((r["case"], r["inherited"], r["requested"]) == (case, inherited, n)
                and len(startup) == int(r["effective"]) == expected
                and startup <= mask(inherited) and observed <= startup
                and int(r["tasks"]) >= 8 and int(r["samples"]) >= 3
                and r["binary"] == executable and r["runner"] == sha(Path(__file__))
                and r["input"] == spec["input"] and r["output"] == spec["sha256"]
                and r["cmp"] == "PASS", "Invalid live budget or output in " + case)
        require(int(r["localized"]) == (spec["width"] if narrow else 0), "Unexpected placement in " + case)
        if narrow:
            cores = {cpu % 96 for cpu in observed}
            require(len(cores) == len(observed) == spec["width"] and len({cpu // 48 for cpu in cores}) == 1,
                    "Cross-node placement or shared physical CPU in " + case)
        else:
            require(observed == startup, "Unexpected mask change in " + case)
    print("LOCALITY PASS", len(rows), "observed allocations and matching files")


def observe(binary, source, ref, case_spec, spec):
    case, allowed, n, _, _ = case_spec
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               BLIS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    if case == "explicit-policy":
        env["VCFTOOLS_NG_CPU_PLACEMENT"] = "balanced"
    with tempfile.TemporaryDirectory(dir="/dev/shm") as scratch:
        prefix = Path(scratch) / "out"
        cmd = ["taskset", "-c", allowed, binary, "--bcf", source, *spec["options"], "--out", prefix]
        if n != "auto":
            cmd.extend(["--threads", n])
        log = prefix.with_suffix(".stderr")
        peak, samples = 0, 0
        masks = set()
        with log.open("xb") as f, subprocess.Popen(cmd, env=env, stderr=f) as child:
            try:
                tasks = Path(f"/proc/{child.pid}/task")
                deadline = time.monotonic() + 60
                while child.poll() is None:
                    require(time.monotonic() < deadline, "Timed out in " + case)
                    tids = list(tasks.glob("[0-9]*"))
                    # Wait until after exec and construction of the HTSlib pool.
                    if len(tids) >= 8 and "Scheduler: bounded ordered" in log.read_text():
                        observed = []
                        for tid in tids:
                            try:
                                observed.append(frozenset(os.sched_getaffinity(int(tid.name))))
                            except ProcessLookupError:
                                continue
                        if len(observed) >= 8:
                            peak = max(peak, len(observed))
                            samples += 1
                            masks.update(observed)
                    time.sleep(0.01)
            finally:
                if child.poll() is None:
                    child.kill()
                    child.wait()
        require(child.returncode == 0 and len(masks) == 1 and samples >= 3, "Unstable masks in " + case)
        info = dict(s.split(": ", 1) for s in log.read_text().splitlines() if ": " in s)
        require(info["Selected backend"] == "stream" and info["Exit status"] == "success",
                "Unexpected dispatch in " + case)
        startup = info.get("CPU allocation")
        if case == "explicit-policy":
            require(not startup and info["CPU placement"] == "balanced", "Explicit override ignored")
            startup = compact(next(iter(masks)))
        else:
            require(info["CPU group jobs"] == "1", "Run without competing jobs")
        out = prefix.with_suffix(spec["suffix"])
        subprocess.run(["cmp", "--silent", ref, out], check=True)
        return dict(case=case, inherited=allowed, requested=n, effective=info["Effective threads"],
                    startup=startup, observed=compact(next(iter(masks))), tasks=peak, samples=samples,
                    localized=info.get("BCF stream CPUs on one NUMA node", "0"),
                    output=sha(out), cmp="PASS")


# Hold no lock on the first job. Start the second only when the first job's
# workers are active, then check the actual masks while both jobs are alive.
PAIRS = (("auto", "auto"), ("96", "auto"), ("auto", "96"), ("96", "96"))


def live_pair(binary, source, reference, requests, spec):
    with tempfile.TemporaryDirectory(dir="/dev/shm") as tmp:
        jobs, logs, outputs = [], [], []
        deadline = time.monotonic() + 60

        def ready():
            require(time.monotonic() < deadline, "Pair timed out")
            require(all(p.poll() is None for p in jobs), "Job exited before sampling")
            return all("Scheduler: bounded ordered" in log.read_text() for log in logs)

        try:
            for i, n in enumerate(requests):
                prefix = Path(tmp) / f"job{i}"
                logs.append(prefix.with_suffix(".stderr"))
                outputs.append(prefix.with_suffix(spec["suffix"]))
                cmd = [binary, "--bcf", source, *spec["options"], "--out", prefix]
                if n != "auto":
                    cmd.extend(["--threads", n])
                with logs[i].open("xb") as stderr:
                    jobs.append(subprocess.Popen(cmd, stderr=stderr))
                while not ready():
                    time.sleep(0.002)
            live = [set(), set()]
            peak = [0, 0]
            sampled = 0
            while sampled < 6:
                ready()
                observed = []
                for job in jobs:
                    tasks = Path(f"/proc/{job.pid}/task")
                    masks = []
                    for task in tasks.glob("[0-9]*"):
                        try:
                            masks.append(frozenset(os.sched_getaffinity(int(task.name))))
                        except ProcessLookupError:
                            continue
                    observed.append(masks)
                if all(len(v) >= 8 for v in observed):
                    sampled += 1
                    for i in range(2):
                        live[i].update(observed[i])
                        peak[i] = max(peak[i], len(observed[i]))
                time.sleep(0.005)
            for job in jobs:
                require(job.wait(timeout=60) == 0, "Concurrent BCF analysis failed")
        finally:
            for job in jobs:
                if job.poll() is None:
                    job.kill()
                    job.wait()
        for i, n in enumerate(requests):
            require(len(live[i]) == 1, "Inconsistent worker affinity")
            info = dict(s.split(": ", 1) for s in logs[i].read_text().splitlines() if ": " in s)
            subprocess.run(["cmp", "--silent", reference, outputs[i]], check=True)
            yield dict(pair=",".join(requests), order=i+1, requested=n, effective=info["Effective threads"],
                       group=info["CPU group jobs"], startup=info["CPU allocation"],
                       observed=compact(next(iter(live[i]))), tasks=peak[i], samples=sampled,
                       localized=info.get("BCF stream CPUs on one NUMA node", "0"),
                       output=sha(outputs[i]), cmp="PASS")


def verify_pairs(path, executable, counts=False):
    spec = workload(counts)
    rows = read(path)
    require(len(rows) == 2*len(PAIRS), "Missing peer result")
    for index, pair in enumerate(PAIRS):
        cores = set()
        for i, n in enumerate(pair):
            row = rows[2*index+i]
            cpus, allocation = mask(row["observed"]), mask(row["startup"])
            physical = {cpu % 96 for cpu in cpus}
            require(row["pair"] == ",".join(pair) and int(row["order"]) == int(row["group"]) == i+1
                    and row["requested"] == n and int(row["effective"]) == len(allocation)
                    and len(allocation) == (48 if i and n == "auto" else 96)
                    and cpus <= allocation and len(cpus) == len(physical)
                    and int(row["samples"]) == 6 and int(row["tasks"]) >= 8 and not cores & physical
                    and len({c // 48 for c in physical}) == 1
                    and (int(row["localized"]), len(cpus)) == ((0, 48) if i and n == "auto" else (spec["width"], spec["width"]))
                    and row["input"] == spec["input"] and row["output"] == spec["sha256"]
                    and row["binary"] == executable and row["runner"] == sha(Path(__file__))
                    and row["cmp"] == "PASS", f"Overlapping or inconsistent BCF pair {pair}")
            cores.update(physical)
    print("PAIRS PASS", len(rows), "matching files and distinct physical cores")


def check(args, binary, source, spec):
    stamp = sha(binary)
    rows = []
    for case in CASES:
        row = observe(binary, source, args.reference.resolve(), case, spec)
        rows.append(dict(**row, binary=stamp, input=spec["input"], runner=sha(Path(__file__))))
        print(row["case"], row["startup"], row["observed"], row["tasks"], flush=True)
    require(sha(binary) == stamp, "Program changed")
    save(args.output, rows)
    verify(args.output, stamp, args.counts)
    pairs = []
    for pair in PAIRS:
        for r in live_pair(binary, source, args.reference.resolve(), pair, spec):
            pairs.append(dict(**r, input=spec["input"], runner=sha(Path(__file__)), binary=stamp))
            print(pair, r["order"], r["startup"], r["observed"], flush=True)
    path = args.output.with_suffix(".pairs.tsv")
    require(sha(binary) == stamp and not path.exists(), "Binary changed or result already exists")
    save(path, pairs)
    verify_pairs(path, stamp, args.counts)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "bcf", "reference", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--counts", action="store_true",
                        help="Test an unindexed BCF stream against the locked counts file")
    args = parser.parse_args()
    require(os.sched_getaffinity(0) == set(range(192)) and not args.output.exists(),
            "Use the unrestricted EPYC host and a fresh output path")
    REC["base"]["check_environment"]()
    spec = workload(args.counts)
    binary = args.candidate.resolve()
    require(sha(args.bcf) == spec["input"] and sha(Path(str(args.bcf)+".csi")) == spec["index"]
            and sha(args.reference) == spec["sha256"], "Wrong real input or reference")
    if args.counts:
        with tempfile.TemporaryDirectory(dir=args.output.resolve().parent) as temp:
            path = Path(temp) / "scan.bcf"
            shutil.copyfile(args.bcf, path)
            require(sha(path) == spec["input"], "Changed unindexed BCF")
            check(args, binary, path, spec)
            require(not list(path.parent.glob("scan.bcf.*")), "Unexpected index")
    else:
        check(args, binary, args.bcf.resolve(), spec)
