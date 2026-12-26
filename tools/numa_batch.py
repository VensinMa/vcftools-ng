#!/usr/bin/env python3
"""Run a batch of vcftools-ng jobs in disjoint Linux CPU masks.

Example jobs.json: [["--vcf","a.vcf","--freq"], ["--bcf","b.bcf","--counts"]]
Preview: python3 tools/numa_batch.py --jobs-file jobs.json --out-dir results --plan
Remove --plan to run. Each job gets its own output prefix and stderr file.
"""
import argparse
from collections import Counter, defaultdict, deque
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time


def topology():
    """Return only the logical CPUs in the caller's current affinity mask."""
    allowed = os.sched_getaffinity(0)
    rows = subprocess.check_output(["lscpu", "-p=CPU,CORE,SOCKET,NODE"], text=True)
    groups = defaultdict(list)
    for row in rows.splitlines():
        if not row or row.startswith("#"):
            continue
        cpu, core, socket, node = row.split(",")
        if int(cpu) in allowed:
            key = (0 if node in ("", "-") else int(node), int(socket), int(core))
            groups[key].append(int(cpu))
    if {cpu for group in groups.values() for cpu in group} != allowed:
        raise ValueError("lscpu does not cover the current CPU mask")
    return [dict(node=n, socket=s, core=c, cpus=sorted(groups[n, s, c]))
            for n, s, c in sorted(groups)]


def plan(cores, budget, jobs, policy="local"):
    """Allocate all budgeted CPUs, keeping each physical core in one job."""
    if policy not in ("local", "spread"):
        raise ValueError("policy must be local or spread")
    groups, seen = {}, set()
    for core in cores:
        key = core["node"], core["socket"], core["core"]
        cpus = core["cpus"]
        if (key in groups or not cpus or
                any(type(x) is not int or x < 0 for x in (*key, *cpus)) or
                len(set(cpus)) != len(cpus) or seen.intersection(cpus)):
            raise ValueError("invalid or overlapping core topology")
        seen.update(cpus)
        groups[key] = sorted(cpus)
    if (type(jobs) is not int or type(budget) is not int or
            not 1 <= jobs <= budget <= len(seen) or jobs > len(groups)):
        raise ValueError("need one physical core per job and jobs <= budget <= available CPUs")

    pools = defaultdict(deque)
    for (node, _, _), siblings in sorted(groups.items()):
        pools[node].append(siblings)
    masks = [[] for _ in range(jobs)]
    counts = [Counter() for _ in masks]
    used = Counter()
    owners = []

    def take(job, node):
        siblings = pools[node].popleft()
        if not pools[node]:
            del pools[node]
        owners.append((job, node, siblings))
        masks[job].append(siblings[0])
        counts[job][node] += 1
        used[node] += 1

    physical = min(budget, len(groups))
    if policy == "local":
        size, extra = divmod(physical, jobs)
        for job in range(jobs):
            need = size + (job < extra)
            while need:
                # Prefer a node that fits the whole job, then the least used.
                node = min(pools, key=lambda n: (max(0, need - len(pools[n])),
                                                 used[n], -len(pools[n]), n))
                count = min(need, len(pools[node]))
                for _ in range(count):
                    take(job, node)
                need -= count
    else:
        # Rotate jobs so that a small node can contribute to several masks.
        for i in range(physical):
            job = i % jobs
            take(job, min(pools, key=lambda n: (counts[job][n], used[n], -len(pools[n]), n)))

    # Add one SMT layer at a time. Partially visible sibling groups may
    # prevent equal job widths, so always give the next CPU to a smaller job.
    def rank(item):
        job, node, cpu = item
        return len(masks[job]), counts[job][node], used[node], job, cpu

    remaining = budget - physical
    for layer in range(1, max(map(len, groups.values()))):
        if not remaining:
            break
        extras = [(job, n, cpus[layer]) for job, n, cpus in owners if layer < len(cpus)]
        while extras and remaining:
            job, node, cpu = min(extras, key=rank)
            extras.remove((job, node, cpu))
            masks[job].append(cpu)
            counts[job][node] += 1
            used[node] += 1
            remaining -= 1
    return [sorted(mask) for mask in masks]


def commands(args):
    jobs = json.loads(args.jobs_file.read_text(encoding="utf-8"))
    if not isinstance(jobs, list) or not jobs:
        raise ValueError("expected a nonempty JSON array of argument arrays")
    managed = {"--threads", "-t", "--out", "--log-file", "--stdout"}
    for i, job in enumerate(jobs, 1):
        if not isinstance(job, list) or not job or any(
                not isinstance(a, str) or "\0" in a for a in job):
            raise ValueError(f"job {i} must be a nonempty array of strings")
        for a in job:
            if a.split("=", 1)[0] in managed or (a.startswith("-t") and a[2:].isdigit()):
                raise ValueError(f"job {i} cannot override batch options with {a}")
    if os.path.lexists(args.out_dir):
        raise ValueError(f"output directory already exists: {args.out_dir}")
    cores = topology()
    budget = len(cores) if args.budget is None else args.budget
    masks = plan(cores, budget, len(jobs), args.policy)
    result = []
    for i, (job, mask) in enumerate(zip(jobs, masks), 1):
        prefix = str(args.out_dir / f"job-{i}")
        # Put these first so a malformed final user argument cannot consume them.
        argv = [args.binary, "--threads", str(len(mask)), "--out", prefix, *job]
        result.append(dict(cpus=mask, argv=argv, stderr=prefix + ".stderr"))
    return result


def bind(mask):
    os.sched_setaffinity(0, mask)
    if os.sched_getaffinity(0) != set(mask):
        raise RuntimeError("CPU affinity changed during launch")


def run(batch):
    pending = {}
    interrupted = 0

    # Defer cancellation until Popen has returned and the child is tracked.
    def stop(signum, frame):
        nonlocal interrupted
        interrupted = signum

    for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, stop)
    try:
        for i, task in enumerate(batch, 1):
            if interrupted:
                return 128 + interrupted
            with open(task["stderr"], "xb") as err:
                # Single-threaded launcher. Bind before exec, including any
                # workers started by the binary's shared libraries.
                pending[i] = subprocess.Popen(
                    task["argv"], start_new_session=True, preexec_fn=lambda: bind(task["cpus"]),
                    stdin=subprocess.DEVNULL, stderr=err)
        while pending:
            if interrupted:
                return 128 + interrupted
            for i, proc in list(pending.items()):
                code = proc.poll()
                if code is None:
                    continue
                if code:
                    print(f'job {i} exited with {code}, see {batch[i-1]["stderr"]}', file=sys.stderr)
                    return code if code > 0 else 128 - code
                del pending[i]
            if pending:
                time.sleep(0.02)
        return 0
    finally:
        # Include helpers spawned by the job, even when its leader failed.
        for proc in pending.values():
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        for proc in pending.values():
            proc.wait()


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", default="vcftools-ng")
    parser.add_argument("--jobs-file", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path, help="new directory, must not exist")
    parser.add_argument("--budget", type=int, help="total CPUs, defaults to visible physical cores")
    parser.add_argument("--policy", choices=["local", "spread"], default="local")
    parser.add_argument("--plan", action="store_true", help="print JSON without creating files")
    args = parser.parse_args()
    if not hasattr(os, "sched_setaffinity"):
        parser.error("Linux CPU affinity is required")
    try:
        batch = commands(args)
        if args.plan:
            print(json.dumps(batch, indent=2))
            return 0
        if not shutil.which(args.binary):
            parser.error(f"executable not found: {args.binary}")
        args.out_dir.mkdir(mode=0o700)
        return run(batch)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    sys.exit(main())
