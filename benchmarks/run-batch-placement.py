#!/usr/bin/env python3
"""Interleaved concurrent indexed VCF recode waves. Use --verify DIR for offline checks."""
import argparse
from datetime import datetime, timezone
import gzip
import json
import math
import os
from pathlib import Path
import re
import runpy
import shutil
import signal
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
ALLOCATOR = HERE.parent / "tools/numa_batch.py"
concurrent = runpy.run_path(str(HERE / "run-concurrent.py"))
scaling = runpy.run_path(str(HERE / "run-scaling.py"))
server = concurrent["server"]
sha, require = server["sha"], server["require"]
LOCK = server["FIRST"] / "inputs.sha256"
DRIVERS = [Path(__file__).resolve(), ALLOCATOR, LOCK] + [HERE / name for name in (
    "run-concurrent.py", "run-dense-matrix.py", "run-scaling.py",
    "run-workstation-matrix.py", "server-baseline.py")]
LABELS = [("control", "shared"), ("candidate", "shared"),
          ("candidate", "local"), ("candidate", "spread")]
ARTIFACTS = ["manifest.json", "tasks.tsv", "raw.tsv", "summary.tsv"]
OPTIONS, EXTS = scaling["workload"]("recode")
SAMPLES, TOTAL = 247, 230000


def drivers():
    return {str(path.relative_to(HERE.parent)): sha(path) for path in DRIVERS}


def input_lock():
    locked = server["read_hashes"](LOCK)
    return {name: locked[name] for name in ("subset.vcf.gz", "subset.vcf.gz.tbi")}


def cpu_list(mask):
    return ",".join(map(str, mask))


def schedule(meta):
    allocator = runpy.run_path(str(ALLOCATOR))["plan"]
    cores, budget, counts = meta["cores"], meta["budget"], meta["jobs"]
    cpus = sorted(cpu for core in cores for cpu in core["cpus"])
    require(cpus == meta["affinity"] and counts and len(counts) == len(set(counts))
            and meta["rounds"] > 0 and 0 < budget <= len(cpus), "Invalid CPU grid")
    masks = {}
    for jobs in counts:
        require(jobs > 0 and budget % jobs == 0 and budget // jobs >= 2,
                "Job counts must divide the budget and permit at least two threads per job")
        masks[jobs, "shared"] = [cpus] * jobs
        for policy in ("local", "spread"):
            group = allocator(cores, budget, jobs, policy)
            used = {cpu for mask in group for cpu in mask}
            require(len(group) == jobs and len(used) == budget and used <= set(cpus)
                    and all(len(m) == budget // jobs for m in group), "Invalid disjoint CPU allocation")
            masks[jobs, policy] = group
    wave = 0
    for r in range(1, meta["rounds"] + 1):
        sweep = list(enumerate(counts))
        for i, jobs in (sweep if r % 2 else reversed(sweep)):
            offset = (i + r - 1) % len(LABELS)
            for variant, policy in LABELS[offset:] + LABELS[:offset]:
                wave += 1
                yield dict(wave=wave, round=r, jobs=jobs, budget=budget, threads=budget // jobs,
                           variant=variant, policy=policy), masks[jobs, policy]


def inspect(prefix, threads):
    log = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
               if ": " in line)
    expected = {"Effective threads": str(threads), "CPU affinity budget": f"{threads} CPUs",
                "Selected samples": str(SAMPLES), "Total sites": str(TOTAL),
                "Selected backend": "indexed-regions", "Index used": "yes", "Index type": "TBI",
                "Exit status": "success"}
    require(all(log.get(k) == v for k, v in expected.items())
            and log.get("Index validation", "").startswith("PASS"),
            f"{prefix.name}: unexpected backend, CPU budget or site counts")
    return dict(backend=log["Selected backend"], samples=SAMPLES, total=TOTAL,
                kept=int(log["Kept sites"]), input_threads=int(log["Input threads"]),
                compute_threads=int(log["Compute threads"]), shards=int(log["Planned input shards"]),
                affinity_cpus=int(log.get("Indexed sample physical CPUs", threads)),
                projected_samples=int(log.get("Indexed VCF sample-projected records", 0)))


def waves(meta, rows):
    it = iter(rows)
    for key, masks in schedule(meta):
        wall = cpu = 0.0
        for slot, mask in enumerate(masks):
            row = next(it, {})
            expected = dict(**key, slot=slot, launch_cpus=cpu_list(mask), backend="indexed-regions",
                            samples=SAMPLES, total=TOTAL, kept=meta["kept"], comparisons=len(EXTS), cmp="PASS")
            require(all(str(row.get(k)) == str(v) for k, v in expected.items()),
                    f"Missing, reordered or inconsistent result for wave {key['wave']} slot {slot}")
            t, user, system = (float(row[k]) for k in ("wall_s", "user_s", "sys_s"))
            require(0 < t < math.inf and 0 <= user < math.inf and 0 <= system < math.inf
                    and int(row["peak_rss_kib"]) > 0 and 0 < int(row["affinity_cpus"]) <= key["threads"]
                    and 0 < int(row["input_threads"]) <= key["threads"]
                    and 0 <= int(row["compute_threads"]) <= key["threads"]
                    and int(row["shards"]) > 0 and 0 <= int(row["projected_samples"]) <= TOTAL,
                    "Invalid task measurement")
            wall = max(wall, t)
            cpu += user + system
        n = key["jobs"]
        yield dict(**key, wall_s=f"{wall:.9f}", cpu_s=f"{cpu:.6f}", total=n * TOTAL,
                   kept=n * meta["kept"], sites_per_s=f"{n*TOTAL/wall:.3f}",
                   jobs_per_s=f"{n/wall:.6f}", comparisons=n*len(EXTS), cmp="PASS")
    require(next(it, None) is None, "Unexpected extra task rows")


def summary(rows):
    groups = {}
    for row in rows:
        key = tuple(row[k] for k in ("jobs", "budget", "threads", "variant", "policy"))
        groups.setdefault(key, []).append(row)
    for (jobs, budget, threads, variant, policy), group in groups.items():
        times = [float(r["wall_s"]) for r in group]
        yield dict(jobs=jobs, budget=budget, threads=threads, variant=variant, policy=policy,
                   rounds=len(times), median_s=f"{median(times):.9f}", min_s=f"{min(times):.9f}",
                   max_s=f"{max(times):.9f}", sites_per_s=f"{median(jobs*TOTAL/t for t in times):.3f}",
                   jobs_per_s=f"{median(jobs/t for t in times):.6f}",
                   comparisons=sum(r["comparisons"] for r in group), cmp="PASS")


def verify(out):
    require(server["read_hashes"](out / "SHA256SUMS") == {f: sha(out / f) for f in ARTIFACTS},
            "Archive checksum mismatch")
    meta = json.loads((out / "manifest.json").read_text())
    require(meta["drivers"] == drivers() and meta["inputs"] == input_lock()
            and meta["options"] == OPTIONS and meta["blas"] == concurrent["limits"]
            and meta["samples"] == SAMPLES and meta["total"] == TOTAL and 0 < meta["kept"] <= TOTAL
            and set(meta["hashes"]) == {"candidate", "control", "taskset", "keep", *EXTS}
            and all(re.fullmatch("[0-9a-f]{64}", x) for x in meta["hashes"].values()),
            "Unexpected script, input or workload identity")
    tasks = server["read_tsv"](out / "tasks.tsv")
    data = list(waves(meta, tasks))
    for name, expected in (("raw.tsv", data), ("summary.tsv", summary(data))):
        require(server["read_tsv"](out / name) == [{k: str(v) for k, v in r.items()} for r in expected],
                f"{name} inconsistent with recorded tasks")
    print(f"Verified {len(data)} waves, {len(tasks)} tasks, {len(tasks)*len(EXTS)} comparisons")


def run(args):
    server["check_environment"]()
    os.environ.pop(scaling["PLACEMENT"], None)
    src, out = args.input.resolve(), args.output.resolve()
    paths = {"subset.vcf.gz": src, "subset.vcf.gz.tbi": Path(str(src) + ".tbi")}
    require(not out.is_relative_to(HERE.parent) and not os.path.lexists(str(src) + ".csi"),
            "Expected private output outside the source tree and TBI-only input")
    bins = {"control": args.control.resolve(), "candidate": args.candidate.resolve(),
            "taskset": Path(shutil.which("taskset") or "/nonexistent/taskset").resolve()}
    require(args.timeout > 0 and all(os.access(p, os.X_OK) for p in bins.values()),
            "Expected executable binaries, taskset and positive timeout")
    inputs = {k: sha(p) for k, p in paths.items()}
    require(inputs == input_lock(), "Input or TBI differs from the locked real230k fixture")
    with gzip.open(src, "rb") as f:
        names = next(s for s in f if s.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    require(len(names) == len(set(names)) == 412, "Unexpected sample header")
    meta = dict(utc=datetime.now(timezone.utc).isoformat(), cores=concurrent["topology"](),
                affinity=sorted(os.sched_getaffinity(0)), budget=args.budget, jobs=args.jobs,
                rounds=args.rounds, timeout=args.timeout, drivers=drivers(), inputs=inputs,
                hashes={k: sha(p) for k, p in bins.items()}, blas=concurrent["limits"],
                options=OPTIONS, samples=SAMPLES, total=TOTAL, selection="spread --keep",
                reference="one untimed control, shared CPU mask",
                timing="first SIGCONT to last wait4, includes taskset on local/spread, excludes cmp",
                masks="launch CPU lists before application thread-budget enforcement",
                cache="input hash check and control warm-up, no cache drop or timed fsync")
    plan = list(schedule(meta))
    out.mkdir(mode=0o700)
    tasks = []
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        work = Path(tmp)
        keep = scaling["sample_list"](work, names, SAMPLES, "spread")
        meta["hashes"]["keep"] = sha(keep[1])

        def command(variant, n, prefix):
            return [bins[variant], "--gzvcf", src, "--threads", str(n), *keep, *OPTIONS, "--out", prefix]

        oracle = work / "reference"
        n = args.budget // args.jobs[0]
        subprocess.run(command("control", n, oracle), env={**os.environ, **concurrent["limits"]},
                       check=True, timeout=args.timeout, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        meta["kept"] = inspect(oracle, n)["kept"]
        refs = {ext: oracle.with_suffix("." + ext) for ext in EXTS}
        meta["hashes"].update({ext: sha(path) for ext, path in refs.items()})
        for key, masks in plan:
            commands = []
            for slot, mask in enumerate(masks):
                prefix = work / f"wave-{key['wave']}-slot-{slot}"
                cmd = command(key["variant"], key["threads"], prefix)
                if key["policy"] != "shared":
                    cmd = [bins["taskset"], "-c", cpu_list(mask), *cmd]
                commands.append((cmd, mask, prefix))
            observed = concurrent["measure"](commands, args.timeout)
            for slot, (_, mask, prefix) in enumerate(commands):
                counters = inspect(prefix, key["threads"])
                require(counters["kept"] == meta["kept"], "Kept sites differ from control")
                for ext, ref in refs.items():
                    result = prefix.with_suffix("." + ext)
                    subprocess.run(["cmp", "-s", "--", ref, result], check=True)
                    result.unlink()
                tasks.append(dict(**key, slot=slot, launch_cpus=cpu_list(mask), **observed[slot],
                                  **counters, comparisons=len(EXTS), cmp="PASS"))
            wall = max(float(x["wall_s"]) for x in observed.values())
            print(f"{key['wave']}/{len(plan)} {key['variant']} {key['policy']} "
                  f"{key['jobs']}x{key['threads']} {wall:.3f}s PASS", flush=True)
        require(all(meta["hashes"][k] == sha(p) for k, p in {**bins, **refs, "keep": keep[1]}.items())
                and all(inputs[k] == sha(p) for k, p in paths.items()) and drivers() == meta["drivers"]
                and concurrent["topology"]() == meta["cores"], "Environment changed during sweep")
    data = list(waves(meta, tasks))
    server["write_json"](out / "manifest.json", meta)
    for name, rows in (("tasks.tsv", tasks), ("raw.tsv", data), ("summary.tsv", list(summary(data)))):
        server["save"](out / name, rows)
    with (out / "SHA256SUMS").open("x") as stream:
        for name in ARTIFACTS:
            print(sha(out / name), " " + name, file=stream)
    verify(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, metavar="DIR")
    for name in ("control", "candidate", "input", "output"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--jobs", type=lambda s: list(map(int, s.split(","))), default="2,4,8")
    parser.add_argument("--budget", type=int, default=96)
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=600, help="maximum seconds per wave")
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    elif all((args.control, args.candidate, args.input, args.output)):
        os.umask(0o077)
        signal.signal(signal.SIGALRM, concurrent["interrupted"])
        signal.signal(signal.SIGTERM, concurrent["interrupted"])
        run(args)
    else:
        parser.error("use --verify DIR or supply --control --candidate --input --output")
