#!/usr/bin/env python3
"""Compare unconfigured concurrent default invocations. Verify saved evidence with --verify DIR."""
import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
import math
import os
from pathlib import Path
import re
import runpy
import signal
from statistics import median
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
BATCH = HERE / "run-batch-placement.py"
batch = runpy.run_path(str(BATCH))
concurrent, scaling, server = (batch[k] for k in ("concurrent", "scaling", "server"))
require, sha, TOTAL = batch["require"], batch["sha"], batch["TOTAL"]
PREVIOUS = HERE / "results/chromosomes-20261226/concurrent/manifest.json"
COUNTS = server["FIRST"] / "oracle.sha256"
DRIVERS = [Path(__file__).resolve(), PREVIOUS, COUNTS] + [
    p for p in batch["DRIVERS"] if p != batch["ALLOCATOR"]]
VARIANTS = ("control", "candidate")
ARTIFACTS = batch["ARTIFACTS"]


def drivers():
    return {str(p.relative_to(HERE.parent)): sha(p) for p in DRIVERS}


def workload(case):
    previous = json.loads(PREVIOUS.read_text())
    lock = previous["hashes"]
    if case == "counts":
        return dict(samples=412, kept=TOTAL, options=["--counts"],
                    outputs={"frq.count": server["read_hashes"](COUNTS)["gzvcf-counts.frq.count"]},
                    control=lock["candidate"])
    require(case == "recode" and previous["options"] == batch["OPTIONS"]
            and previous["samples"] == 247, "Recode workload changed")
    return dict(samples=247, kept=previous["kept"], options=batch["OPTIONS"],
                outputs={ext: lock[ext] for ext in batch["EXTS"]},
                control=lock["candidate"], keep=lock["keep"])


def schedule(meta):
    counts = meta["jobs"]
    require(counts and len(counts) == len(set(counts)) and min(counts) > 0
            and meta["rounds"] > 0, "Expected distinct positive job counts and positive rounds")
    wave = 0
    for r in range(1, meta["rounds"] + 1):
        sweep = list(enumerate(counts))
        for i, n in (sweep if r % 2 else reversed(sweep)):
            for label in (VARIANTS if (i + r) % 2 else VARIANTS[::-1]):
                wave += 1
                yield dict(wave=wave, case=meta["case"], round=r, jobs=n, variant=label)


def measure(commands, timeout, inherited):
    # Same common start as run-concurrent.py, with no CPU binding or environment changes.
    pending, observations = {}, {}
    signal.alarm(timeout)
    try:
        for slot, (cmd, prefix) in enumerate(commands):
            pid = os.fork()
            if pid == 0:
                try:
                    for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGPIPE):
                        signal.signal(sig, signal.SIG_DFL)
                    with open(os.devnull, "rb+") as null, prefix.with_suffix(".stderr").open("xb") as err:
                        os.dup2(null.fileno(), 0)
                        os.dup2(null.fileno(), 1)
                        os.dup2(err.fileno(), 2)
                    os.kill(os.getpid(), signal.SIGSTOP)
                    os.execv(cmd[0], cmd)
                except BaseException:
                    os._exit(126)
            pending[pid] = slot
            _, status = os.waitpid(pid, os.WUNTRACED)
            if not os.WIFSTOPPED(status):
                pending.pop(pid)
                raise RuntimeError(f"Launch failure for slot {slot}")
            require(os.sched_getaffinity(pid) == inherited, "Inherited CPU mask changed")
        start = time.perf_counter()
        for pid in pending:
            os.kill(pid, signal.SIGCONT)
        while pending:
            pid, status, usage = os.wait4(-1, 0)
            elapsed = time.perf_counter() - start
            slot = pending.pop(pid)
            require(os.waitstatus_to_exitcode(status) == 0, f"Failed task {commands[slot][1].name}")
            observations[slot] = dict(wall_s=f"{elapsed:.9f}", user_s=f"{usage.ru_utime:.6f}",
                                      sys_s=f"{usage.ru_stime:.6f}", peak_rss_kib=usage.ru_maxrss)
        return observations
    finally:
        signal.alarm(0)
        for pid in pending:
            try:
                os.kill(pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        for pid in pending:
            os.waitpid(pid, 0)


def cpu_mask(text, available):
    cpus = set()
    for item in text.split(","):
        require(re.fullmatch(r"[0-9]+(?:-[0-9]+)?", item), "Invalid CPU allocation")
        bounds = list(map(int, item.split("-")))
        a, b = bounds[0], bounds[-1]
        require(a <= b and b - a < len(available), "Invalid CPU range")
        part = set(range(a, b + 1))
        require(part <= available and not cpus & part, "Repeated or unavailable CPU")
        cpus.update(part)
    return cpus


def inspect(prefix, spec):
    log = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
               if ": " in line)
    expected = {"Exit status": "success", "Selected samples": str(spec["samples"]),
                "Kept sites": str(spec["kept"]), "Total sites": str(TOTAL)}
    require(all(log.get(k) == v for k, v in expected.items()), f"Unexpected counts for {prefix.name}")
    return dict(threads=int(log["Effective threads"]), cpu_allocation=log.get("CPU allocation", "-").replace(" ", ""),
                auto_peers=log.get("Auto peers", "-"), backend=log["Selected backend"],
                input_threads=int(log["Input threads"]), compute_threads=log["Compute threads"],
                shards=int(log["Planned input shards"]), samples=spec["samples"],
                total=TOTAL, kept=spec["kept"])


def waves(meta, tasks, keys=None):
    spec = meta["workload"]
    available = set(meta["affinity"])
    it = iter(tasks)
    for key in (schedule(meta) if keys is None else keys):
        limits, masks, peers = [], [], []
        elapsed = cpu = 0.0
        for slot in range(key["jobs"]):
            row = next(it, {})
            expected = dict(**key, slot=slot, samples=spec["samples"], total=TOTAL, kept=spec["kept"],
                            comparisons=len(spec["outputs"]), cmp="PASS")
            require(all(str(row.get(k)) == str(v) for k, v in expected.items()),
                    f"Invalid task in wave {key['wave']} slot {slot}")
            t, u, s = (float(row[k]) for k in ("wall_s", "user_s", "sys_s"))
            n = int(row["threads"])
            require(0 < t < math.inf and 0 <= u < math.inf and 0 <= s < math.inf
                    and int(row["peak_rss_kib"]) > 0 and 0 < n <= len(available)
                    and re.fullmatch("[a-zA-Z0-9_-]+", row["backend"])
                    and re.fullmatch("fused|[0-9]+", row["compute_threads"])
                    and int(row["input_threads"]) > 0 and int(row["shards"]) >= 0,
                    "Invalid resource telemetry")
            if key["variant"] == "candidate":
                require(row["auto_peers"].isdigit() and row["cpu_allocation"] != "-",
                        "Candidate must report Auto peers and CPU allocation")
                masks.append(cpu_mask(row["cpu_allocation"], available))
                peers.append(int(row["auto_peers"]))
                require(peers[-1] >= 1, "Auto peer count must include the current process")
            else:
                require(row["cpu_allocation"] == row["auto_peers"] == "-", "Unexpected control telemetry")
            limits.append(n)
            elapsed = max(elapsed, t)
            cpu += u + s
        jobs = key["jobs"]
        unique = len(set().union(*masks))
        yield dict(**key, wall_s=f"{elapsed:.9f}", cpu_s=f"{cpu:.6f}",
                   min_threads=min(limits), max_threads=max(limits), sum_threads=sum(limits),
                   min_peers=min(peers, default="-"), max_peers=max(peers, default="-"),
                   unique_cpus=unique if masks else "-",
                   duplicate_assignments=sum(map(len, masks))-unique if masks else "-",
                   total=jobs*TOTAL, kept=jobs*spec["kept"], sites_per_s=f"{jobs*TOTAL/elapsed:.3f}",
                   jobs_per_s=f"{jobs/elapsed:.6f}", comparisons=jobs*len(spec["outputs"]), cmp="PASS")
    require(next(it, None) is None, "Unexpected additional task")


def summary(rows):
    grouped = {}
    for row in rows:
        grouped.setdefault((row["jobs"], row["variant"]), []).append(row)
    for (n, label), g in grouped.items():
        times = [float(r["wall_s"]) for r in g]
        control = median(float(r["wall_s"]) for r in grouped[n, "control"])
        yield dict(case=g[0]["case"], jobs=n, variant=label, rounds=len(g),
                   median_s=f"{median(times):.9f}", min_s=f"{min(times):.9f}", max_s=f"{max(times):.9f}",
                   speedup=f"{control/median(times):.4f}", sites_per_s=f"{median(n*TOTAL/t for t in times):.3f}",
                   jobs_per_s=f"{median(n/t for t in times):.6f}",
                   min_threads=min(r["min_threads"] for r in g), max_threads=max(r["max_threads"] for r in g),
                   comparisons=sum(r["comparisons"] for r in g), cmp="PASS")


def verify(out):
    require(server["read_hashes"](out / "SHA256SUMS") == {f: sha(out / f) for f in ARTIFACTS},
            "Archive digest mismatch")
    meta = json.loads((out / "manifest.json").read_text())
    spec = workload(meta["case"])
    require(meta["drivers"] == drivers() and meta["inputs"] == batch["input_lock"]()
            and meta["workload"] == spec and meta["binaries"]["control"] == spec["control"]
            and re.fullmatch("[a-f0-9]{64}", meta["binaries"]["candidate"]),
            "Workload, script or input mismatch")
    tasks = server["read_tsv"](out / "tasks.tsv")
    rows = list(waves(meta, tasks))
    for filename, data in (("raw.tsv", rows), ("summary.tsv", summary(rows))):
        require(server["read_tsv"](out / filename) == [{k: str(v) for k, v in r.items()} for r in data],
                f"Inconsistent {filename}")
    print(f"Verified {len(rows)} waves, {len(tasks)} tasks, {len(tasks)*len(spec['outputs'])} comparisons")


def append_rows(path, rows):
    with path.open("a") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        if stream.tell() == 0:
            writer.writeheader()
        writer.writerows(rows)


def run(args):
    server["check_environment"]()
    require(not any(os.environ.get(v) for v in ("VCFTOOLS_NG_CPU_PLACEMENT", "SLURM_CPUS_PER_TASK",
                                                "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC")),
            "Unexpected CPU placement or scheduler override")
    out, src = args.output.resolve(), args.input.resolve()
    require(not out.is_relative_to(HERE.parent) and not os.path.lexists(str(src)+".csi"),
            "Use a new private output directory outside the repository and the TBI-only input")
    paths = {"subset.vcf.gz": src, "subset.vcf.gz.tbi": Path(str(src)+".tbi")}
    bins = {k: getattr(args, k).resolve() for k in VARIANTS}
    spec = workload(args.case)
    affinity = os.sched_getaffinity(0)
    meta = dict(case=args.case, jobs=args.jobs, rounds=args.rounds, timeout=args.timeout,
                utc=datetime.now(timezone.utc).isoformat(), affinity=sorted(affinity),
                cores=concurrent["topology"](), drivers=drivers(), workload=spec,
                inputs=batch["input_lock"](), binaries={k: sha(p) for k, p in bins.items()},
                scheduling="inherited environment and affinity, default CLI thread allocation",
                reference="untimed control with archived SHA-256 check",
                timing="first SIGCONT to last wait4, excluding cmp, alternate order each round",
                missing="Control has no CPU allocation or auto peer telemetry. Dash means unavailable.")
    require(args.timeout > 0 and all(os.access(p, os.X_OK) for p in bins.values())
            and meta["binaries"]["control"] == spec["control"], "Expected previous control and executable candidate")
    require({k: sha(p) for k, p in paths.items()} == meta["inputs"], "Unexpected real230k input or index")
    plan = list(schedule(meta))
    out.mkdir(mode=0o700)
    server["write_json"](out / "manifest.json", meta)
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        work, keep = Path(tmp), []
        if args.case == "recode":
            with gzip.open(src, "rb") as f:
                names = next(line for line in f if line.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
            keep = scaling["sample_list"](work, names, spec["samples"], "spread")
            require(sha(keep[1]) == spec["keep"], "Keep list changed")

        def command(label, prefix):
            return [bins[label], "--gzvcf", src, *keep, *spec["options"], "--out", prefix]

        oracle = work / "reference"
        print(f"{args.case}: preparing untimed control", flush=True)
        subprocess.run(command("control", oracle), check=True, timeout=args.timeout,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        inspect(oracle, spec)
        refs = {ext: oracle.with_suffix("." + ext) for ext in spec["outputs"]}
        require({k: sha(p) for k, p in refs.items()} == spec["outputs"], "Warm control differs from archive")
        for key in plan:
            prefixes = [work / f"wave-{key['wave']}-slot-{i}" for i in range(key["jobs"])]
            commands = [(command(key["variant"], p), p) for p in prefixes]
            progress = f"{key['wave']}/{len(plan)} {key['variant']} jobs={key['jobs']}"
            print(f"{progress} starting", flush=True)
            observed = measure(commands, args.timeout, affinity)
            tasks = []
            for slot, prefix in enumerate(prefixes):
                counters = inspect(prefix, spec)
                for ext, ref in refs.items():
                    result = prefix.with_suffix("." + ext)
                    subprocess.run(["cmp", "-s", "--", ref, result], check=True)
                    result.unlink()
                tasks.append(dict(**key, slot=slot, **observed[slot], **counters, comparisons=len(refs), cmp="PASS"))
            # Keep completed waves even if a later launch fails. Only a complete
            # sweep gets a summary, checksum manifest and successful verification.
            wave = list(waves(meta, tasks, [key]))[0]
            append_rows(out / "tasks.tsv", tasks)
            append_rows(out / "raw.tsv", [wave])
            rows.append(wave)
            budgets = [row["threads"] for row in tasks]
            print(f"{progress} {float(wave['wall_s']):.3f}s threads={budgets} "
                  f"reported CPUs={wave['unique_cpus']} PASS", flush=True)
        require({k: sha(p) for k, p in refs.items()} == spec["outputs"]
                and {k: sha(p) for k, p in bins.items()} == meta["binaries"]
                and {k: sha(p) for k, p in paths.items()} == meta["inputs"]
                and concurrent["topology"]() == meta["cores"] and drivers() == meta["drivers"],
                "Inputs, binaries, topology, outputs or scripts changed")
    server["save"](out / "summary.tsv", list(summary(rows)))
    with (out / "SHA256SUMS").open("x") as f:
        for name in ARTIFACTS:
            print(sha(out / name), " " + name, file=f)
    verify(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, metavar="DIR")
    for name in ("control", "candidate", "input", "output"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--case", choices=("recode", "counts"), default="recode")
    parser.add_argument("--jobs", type=lambda s: list(map(int, s.split(","))), default="1,2,4,8")
    parser.add_argument("--rounds", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=1800, help="timeout per wave in seconds")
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
