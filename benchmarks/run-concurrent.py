#!/usr/bin/env python3
"""Run paired concurrent EPYC batches or check an archived result with --verify DIR.

Example: run-concurrent.py OLD NEW OUT --budgets 96 192 --jobs 1 2 4 8
         --cases region write mixed --repeats 3
"""
import argparse
import fcntl
import itertools
import json
import math
import os
from pathlib import Path
import re
import runpy
import signal
from statistics import median
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
dense = runpy.run_path(str(HERE / "run-dense-matrix.py"))
server, limits = dense["server"], dense["matrix"]["LIMITS"]
require, sha = server["require"], server["sha"]
VERSIONS = ("control", "dev")
CASES = ("region", "write", "mixed")


def topology():
    # Group siblings by physical core, then pack contiguous cores by NUMA node.
    available = os.sched_getaffinity(0)
    rows = subprocess.check_output(["lscpu", "-p=CPU,CORE,SOCKET,NODE"], text=True)
    groups = {}
    for line in rows.splitlines():
        if line.startswith("#"):
            continue
        cpu, core, socket, node = map(int, line.split(","))
        if cpu in available:
            groups.setdefault((node, socket, core), []).append(cpu)
    return [dict(node=k[0], socket=k[1], core=k[2], cpus=sorted(groups[k]))
            for k in sorted(groups)]


def allocation(cores, budget, jobs):
    require(budget in (96, 192) and jobs > 0 and 96 % jobs == 0 and budget // jobs >= 2,
            "Jobs must divide 96 physical cores and allow at least two CPUs per task")
    require(len(cores) == 96 and all(len(c["cpus"]) == 2 for c in cores)
            and sorted(cpu for c in cores for cpu in c["cpus"]) == list(range(192)),
            "Expected 96 complete SMT pairs on the reference server")
    size = 96 // jobs
    return [sorted(cpu for core in cores[start:start+size] for cpu in core["cpus"][:budget//96])
            for start in range(0, 96, size)]


def schedule(meta):
    for key in ("budgets", "jobs", "cases"):
        require(meta[key] and len(meta[key]) == len(set(meta[key])), f"Empty or duplicate {key}")
    require(set(meta["cases"]) <= set(CASES) and meta["repeats"] > 0, "Invalid cases or repeats")
    grid = [(case, budget, jobs) for case, budget, jobs in
            itertools.product(meta["cases"], meta["budgets"], meta["jobs"])
            if case != "mixed" or jobs % 2 == 0]
    require(grid, "Mixed batches need an even number of tasks")
    for repeat in range(1, meta["repeats"] + 1):
        for i in (range(len(grid)) if repeat % 2 else reversed(range(len(grid)))):
            case, budget, jobs = grid[i]
            masks = allocation(meta["cores"], budget, jobs)
            # Keep A/B on identical cores. Rotate mixed workloads between repeats.
            tasks = [((CASES[(j + repeat - 1) % 2] if case == "mixed" else case), mask)
                     for j, mask in enumerate(masks)]
            for variant in (VERSIONS if (repeat + i) % 2 else VERSIONS[::-1]):
                yield dict(case=case, budget=budget, jobs=jobs, threads=budget//jobs,
                           repeat=repeat, variant=variant), tasks


def launch(command, mask, prefix):
    """Child only. Stop before exec so the parent can release a ready batch."""
    try:
        os.setsid()
        for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGPIPE):
            signal.signal(sig, signal.SIG_DFL)
        with open(os.devnull, "rb+") as null, prefix.with_suffix(".stderr").open("xb") as err:
            os.dup2(null.fileno(), 0)
            os.dup2(null.fileno(), 1)
            os.dup2(err.fileno(), 2)
        os.sched_setaffinity(0, mask)
        if os.sched_getaffinity(0) != set(mask):
            os._exit(125)
        os.kill(os.getpid(), signal.SIGSTOP)
        os.execve(command[0], command, {**os.environ, **limits})
    except BaseException:
        os._exit(126)


def measure(commands, timeout):
    """Time from first release through last wait4, before touching any artifact."""
    pending, observations = {}, {}
    signal.alarm(timeout)
    try:
        for slot, (command, mask, prefix) in enumerate(commands):
            pid = os.fork()
            if pid == 0:
                launch(command, mask, prefix)
            pending[pid] = slot
            _, status = os.waitpid(pid, os.WUNTRACED)
            if not os.WIFSTOPPED(status):
                del pending[pid]
                raise RuntimeError(f"Task {slot} failed before release")
            require(os.WSTOPSIG(status) == signal.SIGSTOP and os.sched_getaffinity(pid) == set(mask),
                    f"Task {slot} has the wrong CPU affinity")
        start = time.perf_counter()
        for pid in pending:
            os.kill(pid, signal.SIGCONT)
        while pending:
            pid, status, usage = os.wait4(-1, 0)
            elapsed = time.perf_counter() - start
            slot = pending.pop(pid)
            code = os.waitstatus_to_exitcode(status)
            if code:
                raise RuntimeError(f"Task {slot} exited with status {code}")
            observations[slot] = dict(wall_s=f"{elapsed:.9f}", user_s=f"{usage.ru_utime:.6f}",
                                      sys_s=f"{usage.ru_stime:.6f}", peak_rss_kib=usage.ru_maxrss)
        return observations
    finally:
        signal.alarm(0)
        for pid in pending:
            try:
                os.killpg(pid, signal.SIGKILL)
            except ProcessLookupError:  # interrupted before setsid
                try:
                    os.kill(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
        for pid in pending:
            os.waitpid(pid, 0)


def check_result(prefix, name, spec, threads):
    log = dict(s.split(": ", 1) for s in prefix.with_suffix(".log").read_text().splitlines()
               if ": " in s)
    expected = {"Effective threads": str(threads), "CPU affinity budget": f"{threads} CPUs",
                "Selected backend": spec["backend"], "Selected samples": "412",
                "Total sites": spec["total"], "Kept sites": spec["kept"],
                "Exit status": "success", "  Output bytes": spec["bytes"]}
    if name == "region":
        expected.update({"Index used": "yes", "Index type": "TBI"})
        require(log.get("Index validation", "").startswith("PASS"), "Index validation failed")
    for field, value in expected.items():
        require(log.get(field) == value, f"{prefix.name}: unexpected {field}")
    artifact = prefix.with_suffix(".recode.vcf.gz" if name == "write" else ".geno.ld")
    digest = sha(artifact)
    require(digest == spec["sha256"] and artifact.stat().st_size == int(spec["bytes"]),
            f"{prefix.name}: {name} output differs from locked reference")
    return dict(backend=log["Selected backend"], samples=log["Selected samples"],
                total=log["Total sites"], kept=log["Kept sites"], bytes=log["  Output bytes"],
                sha256=digest, status="PASS")


def batches(meta, rows):
    it = iter(rows)
    for batch, (key, tasks) in enumerate(schedule(meta), 1):
        wall = cpu = total = kept = size = 0
        for slot, (name, mask) in enumerate(tasks):
            row = next(it, None)
            spec = meta["workloads"][name]
            expected = dict(batch=batch, **key, slot=slot, workload=name,
                            cpus=",".join(map(str, mask)), status="PASS", samples="412")
            expected.update({k: spec[k] for k in ("total", "kept", "bytes", "sha256", "backend")})
            require(row and all(str(row.get(k)) == str(v) for k, v in expected.items()),
                    f"Missing, reordered or invalid result for batch {batch} task {slot}")
            elapsed, user, system = (float(row[k]) for k in ("wall_s", "user_s", "sys_s"))
            require(0 < elapsed < math.inf and 0 <= user < math.inf and 0 <= system < math.inf
                    and int(row["peak_rss_kib"]) > 0, "Invalid timing or peak RSS")
            wall, cpu = max(wall, elapsed), cpu + user + system
            total += int(row["total"])
            kept += int(row["kept"])
            size += int(row["bytes"])
        yield dict(batch=batch, **key, wall_s=f"{wall:.9f}", cpu_s=f"{cpu:.6f}",
                   jobs_s=f"{len(tasks)/wall:.6f}", sites_s=f"{total/wall:.3f}",
                   total=total, kept=kept, bytes=size, status="PASS")
    require(next(it, None) is None, "Unexpected extra task rows")


def summarize(data):
    groups = {}
    for row in data:
        key = tuple(row[k] for k in ("case", "budget", "jobs", "threads"))
        groups.setdefault(key, {"control": [], "dev": []})[row["variant"]].append(row)
    for (case, budget, jobs, threads), pair in groups.items():
        row = dict(case=case, budget=budget, jobs=jobs, threads=threads, repeats=len(pair["dev"]))
        for label, group in pair.items():
            for metric in ("wall_s", "jobs_s", "sites_s", "cpu_s"):
                row[label+"_"+metric] = f"{median(float(r[metric]) for r in group):.6f}"
            for func in (min, max):
                row[f"{label}_{func.__name__}_s"] = f"{func(float(r['wall_s']) for r in group):.6f}"
        for metric in ("wall_s", "jobs_s", "cpu_s"):
            old, new = (float(row[v+"_"+metric]) for v in VERSIONS)
            row[metric+"_change_pct"] = f"{(new/old-1)*100:+.2f}" if old else "-"
        yield row


def verify(out):
    meta = json.loads((out / "manifest.json").read_text())
    require(meta["workloads"] == workloads(meta["cases"]) and meta["blas"] == limits and
            meta["server_baseline"] == sha(server["DEFAULT"] / "SHA256SUMS") and
            meta["dense_runner"] == sha(HERE / "run-dense-matrix.py") and
            set(meta["binaries"]) == set(VERSIONS) and
            all(re.fullmatch("[a-f0-9]{64}", x) for x in meta["binaries"].values()),
            "Unexpected workload or benchmark identity")
    rows = server["read_tsv"](out / "runs.tsv")
    batch_rows = list(batches(meta, rows))
    for filename, expected in (("batches.tsv", batch_rows), ("summary.tsv", summarize(batch_rows))):
        require([{k: str(v) for k, v in r.items()} for r in expected] == server["read_tsv"](out / filename),
                f"{filename} does not match task measurements")
    print(f"Verified {len(rows)} tasks in {len(batch_rows)} batches", flush=True)


def workloads(cases):
    return {k: v for k, v in dense["definitions"]().items()
            if k in CASES[:2] and (k in cases or "mixed" in cases)}


def run(args):
    lab, out = args.lab.resolve(), args.out.resolve()
    binaries = {label: getattr(args, label).resolve() for label in VERSIONS}
    server["check_environment"]()
    baseline = server["verify"](server["DEFAULT"])
    require(server["machine"](lab) == baseline["machine"], "Server changed")
    require(out.parent.stat().st_dev == lab.stat().st_dev, "Expected output on baseline SSD")
    specs = workloads(args.cases)
    meta = dict(cases=args.cases, budgets=args.budgets, jobs=args.jobs, repeats=args.repeats,
                timeout=args.timeout, cores=topology(), binaries={k: sha(v) for k, v in binaries.items()},
                workloads=specs, blas=limits, cache=baseline["cache"],
                server_baseline=sha(server["DEFAULT"] / "SHA256SUMS"),
                dense_runner=sha(HERE / "run-dense-matrix.py"), runner=sha(Path(__file__)),
                timing="First SIGCONT to last wait4. Per-task wall measured from common release. "
                       "CPU includes child setup. Output SHA-256 and size checked after batch.")
    require(args.timeout > 0 and all(os.access(p, os.X_OK) for p in binaries.values()),
            "Positive timeout and executable binaries required")
    plan = list(schedule(meta))
    out.mkdir(mode=0o700)
    inputs = {name: dense["check_input"](lab, name, spec)[0] for name, spec in specs.items()}
    results = []
    for i, (key, tasks) in enumerate(plan, 1):
        with tempfile.TemporaryDirectory(dir=out) as temp:
            commands = []
            for slot, (name, mask) in enumerate(tasks):
                prefix = Path(temp) / f"task-{slot}"
                commands.append(([binaries[key["variant"]], "--vcf" if name == "write" else "--gzvcf",
                                  inputs[name], "--threads", str(len(mask)), *specs[name]["options"],
                                  "--out", prefix], mask, prefix))
            observed = measure(commands, args.timeout)
            for slot, (name, mask) in enumerate(tasks):
                checked = check_result(commands[slot][2], name, specs[name], len(mask))
                results.append(dict(batch=i, **key, slot=slot, workload=name, cpus=",".join(map(str, mask)),
                                    **observed[slot], **checked))
            elapsed = max(float(r["wall_s"]) for r in observed.values())
            print(f"{i}/{len(plan)} {key['case']} {key['variant']} {key['jobs']}x{key['threads']} "
                  f"{elapsed:.3f}s {len(tasks)/elapsed:.3f} jobs/s PASS", flush=True)
    require(meta["binaries"] == {k: sha(v) for k, v in binaries.items()}, "Binary changed")
    require(server["machine"](lab) == baseline["machine"] and topology() == meta["cores"],
            "Environment changed")
    data = list(batches(meta, results))
    server["write_json"](out / "manifest.json", meta)
    server["save"](out / "runs.tsv", results)
    server["save"](out / "batches.tsv", data)
    server["save"](out / "summary.tsv", list(summarize(data)))
    verify(out)


def interrupted(signum, frame):
    raise SystemExit(f"Concurrent benchmark interrupted by signal {signum}")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--verify":
        verify(Path(sys.argv[2]))
        sys.exit(0)
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("control", "dev", "out"):
        p.add_argument(arg, type=Path)
    p.add_argument("--lab", type=Path, default=server["LAB"])
    p.add_argument("--budgets", nargs="+", type=int, choices=(96, 192), default=[96, 192])
    p.add_argument("--jobs", nargs="+", type=int, default=[1, 2, 4, 8])
    p.add_argument("--cases", nargs="+", choices=CASES, default=["region", "write"])
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--timeout", type=int, default=600, help="maximum seconds per batch")
    args = p.parse_args()
    os.umask(0o077)
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGALRM, interrupted)
    with (args.lab / ".server-benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args)
