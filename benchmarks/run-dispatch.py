#!/usr/bin/env python3
"""Server acceptance. Separate reading-path gains from independent process coordination."""
import argparse
from collections import defaultdict
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import runpy
from statistics import median
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
V1 = HERE / "results/v1-20261226"
base = runpy.run_path(str(HERE / "server-baseline.py"))
large = runpy.run_path(str(HERE / "check-v1-subset.py"))
regions = runpy.run_path(str(HERE / "check-dispatch-chromosomes.py"))
require, sha, read, save = (base[k] for k in ("require", "sha", "read_tsv", "save"))
OPTIONS = regions["ARTIFACTS"]
CPUS = set(range(192))
COUNTS = {"bcf": 230000, "bgzf": 230000, "large-bcf": 2300000, "large-bgzf": 2300000,
          **regions["CHROMOSOMES"]}
SOURCES = {k: "--bcf" if k.endswith("bcf") else "--gzvcf" for k in COUNTS}


def plan(suite):
    tasks = {}

    def add(name, source, threads, delay=0):
        inputs = [source] * len(threads) if isinstance(source, str) else source
        tasks[name] = dict(inputs=inputs, requests=threads, spacing_ms=delay)

    if suite in ("reads", "stability"):
        for key in ("bcf", "large-bcf", "chr1", "chr3"):
            budgets = [0, 64, 96, 192]
            if suite == "reads" and key == "bcf":
                budgets = [0, 1, 2, 4, 8, 16, 32, 48, 64, 96, 128, 192]
            elif suite == "stability":
                budgets = [0, 48, 64, 96, 128, 192]
            for n in budgets:
                add(f"{key}-{n or 'auto'}", key, [n])
    elif suite == "concurrent":
        for fmt in ("bcf", "bgzf"):
            for n in (1, 2, 4, 8):
                add(f"{fmt}-auto-{n}", fmt, [0] * n)
                add(f"{fmt}-manual-{n}", fmt, [96 // n] * n)
                if n > 1:
                    add(f"{fmt}-late-{n}", fmt, [0] * n, 36)
            add(f"{fmt}-mixed-4", fmt, [0, 24, 0, 24])
            add(f"{fmt}-different-5", fmt, [32, 24, 20, 12, 8])
            add(f"{fmt}-manual-late-4", fmt, [24] * 4, 18)
        add("formats-mixed-4", ["bcf", "bgzf"] * 2, [0, 16, 0, 32])
        add("formats-manual-4", ["bcf", "bgzf"] * 2, [32, 24, 16, 24])
    elif suite == "pressure":
        # Same data, near-saturation requests. Start explicit first to
        # expose the default job to an already allocated physical budget.
        for fmt in ("bcf", "bgzf"):
            for n in (48, 64, 80, 88, 95, 96, 128):
                add(f"{fmt}-fixed-{n}", fmt, [n, 0])
            add(f"{fmt}-fixed-80-two", fmt, [80, 0, 0])
    elif suite == "sustained":
        for fmt in ("large-bcf", "large-bgzf"):
            for n in (2, 4):
                add(f"{fmt}-late-{n}", fmt, [0] * n, 180)
            add(f"{fmt}-auto-4", fmt, [0] * 4)
        add("large-formats-4", ["large-bcf", "large-bgzf"] * 2, [0, 24, 0, 24], 120)
    else:
        raise ValueError(suite)
    return tasks


def variants(suite):
    if suite == "stability":
        return ("candidate",)
    return ("v1" if suite == "reads" else "integrated", "candidate")


def locks(sources, reference):
    small = base["read_hashes"](base["FIRST"] / "inputs.sha256")
    recovered = large["locks"]()
    original = {r["artifact"]: r["original_sha256"] for r in read(V1 / "original/checks.tsv")
                if r["status"] == "PASS"}
    require(original.keys() == set(OPTIONS.values()), "Incomplete 230k original references")
    full = regions["verify"](reference) if sources & regions["CHROMOSOMES"].keys() else {}
    expected, hashes = {}, {}
    for key in sorted(sources):
        if key in full:
            expected[key] = full[key]
            hashes["whole"] = regions["INPUTS"]["bgzf"]
            hashes["whole-index"] = regions["INPUTS"]["tbi"]
        elif key.startswith("large-"):
            fmt = key[6:]
            expected[key] = {suffix: recovered[name][1] for name, suffix in large["OUTPUTS"].items()}
            hashes[key], hashes[key + "-index"] = recovered[fmt][1], recovered[fmt + "_index"][1]
        else:
            name = "subset.bcf" if key == "bcf" else "subset.vcf.gz"
            ext = ".csi" if key == "bcf" else ".tbi"
            expected[key] = original
            hashes[key], hashes[key + "-index"] = small[name], small[name + ext]
    return expected, hashes


def paths(args, hashes):
    files = {}
    for key in hashes:
        if key.endswith("-index"):
            continue
        if key == "whole":
            files[key] = args.whole.resolve()
        elif key.startswith("large-"):
            files[key] = args.recovered.resolve() / large["INPUTS"][key[6:]]
        else:
            files[key] = args.subset.resolve() / ("subset.bcf" if key == "bcf" else "subset.vcf.gz")
    for key, f in list(files.items()):
        ext = ".csi" if key.endswith("bcf") else ".tbi"
        files[key + "-index"] = Path(str(f) + ext)
        if ext == ".tbi":
            require(not os.path.lexists(str(f) + ".csi"), f"Unexpected CSI for {key}")
    return files


def mask(text):
    cpus = set()
    for part in text.split(","):
        a, _, b = part.partition("-")
        lo, hi = int(a), int(b or a)
        require(0 <= lo <= hi < 192, "Invalid CPU mask")
        values = set(range(lo, hi + 1))
        require(not cpus & values, "Duplicate CPU")
        cpus.update(values)
    return cpus


def compact(cpus):
    groups = []
    for cpu in sorted(cpus):
        if groups and groups[-1][1] + 1 == cpu:
            groups[-1][1] = cpu
        else:
            groups.append([cpu, cpu])
    return ",".join(str(a) if a == b else f"{a}-{b}" for a, b in groups)


def measure(exe, spec, files, expected, tmp, variant):
    """Launch unrelated commands, with no affinity, quota or coordination helper."""
    jobs = list(zip(spec["inputs"], spec["requests"], strict=True))
    running, finished, observed, output = {}, {}, {}, []
    next_launch = 0
    try:
        while len(finished) < len(jobs):
            while len(running) < len(jobs) and time.monotonic_ns() >= next_launch:
                key, request = jobs[len(running)]
                prefix = tmp / f"job-{len(running)}"
                source = files["whole" if key in regions["CHROMOSOMES"] else key]
                cmd = [exe, SOURCES[key], source, *OPTIONS, "--out", prefix]
                if key in regions["CHROMOSOMES"]:
                    cmd.extend(["--chr", key])
                if request:
                    cmd.extend(["--threads", str(request)])
                with prefix.with_suffix(".err").open("wb") as err:
                    start = time.monotonic_ns()
                    proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=err)
                running[proc.pid] = (proc, start, prefix, key, request)
                next_launch = start + spec["spacing_ms"] * 1_000_000
            for pid in running.keys() - finished.keys() - observed.keys():
                current = os.sched_getaffinity(pid)
                if len(current) < len(CPUS) or running[pid][4] == len(CPUS):
                    observed[pid] = current
            # Blocking wait once all the requested launches and mask samples
            # are complete. Reap early exits while waiting for later arrivals.
            pid, status, usage = os.wait4(-1, 0 if len(observed) == len(jobs) else os.WNOHANG)
            if pid == 0:
                time.sleep(0.0008)
                continue
            end = time.monotonic_ns()
            proc, _, prefix, key, _ = running[pid]
            proc.returncode = os.waitstatus_to_exitcode(status)
            require(proc.returncode == 0 and pid in observed, f"{key} exit or missing CPU sample")
            finished[pid] = (end, usage)
    finally:
        for proc, *_ in running.values():
            if proc.returncode is None:
                proc.kill()
                proc.wait()
    first = min(job[1] for job in running.values())
    for i, (pid, (_, start, prefix, key, request)) in enumerate(running.items()):
        end, usage = finished[pid]
        log = prefix.with_suffix(".log").read_text()
        info = dict(line.split(": ", 1) for line in log.splitlines() if ": " in line)
        effective = int(info["Effective threads"])
        cpus = observed[pid]
        require(info["Exit status"] == "success" and info["Selected samples"] == "412"
                and info["Total sites"] == info["Kept sites"] == str(COUNTS[key]), "Unexpected counts")
        require(cpus <= CPUS and len(cpus) == effective and (not request or effective == request),
                f"CPU budget mismatch {key} {request}")
        if variant == "candidate" or not request:
            require(mask(info["CPU allocation"]) == cpus, "Live and logged startup masks disagree")
        if variant == "candidate":
            require("CPU coordination unavailable" not in log and 1 <= int(info["CPU group jobs"]) <= len(jobs)
                    and int(info.get("Reader affinity skips", 0)) == 0, "Dropped CPU coordination")
        require((request and "Auto peers" not in info)
                or (not request and 1 <= int(info["Auto peers"]) <= len(jobs)), "Unexpected peers")
        for suffix, digest in expected[key].items():
            result = prefix.with_suffix("." + suffix)
            require(sha(result) == digest, f"{variant} {key} {request} {suffix} differs")
            result.unlink()
        output.append(dict(job=i + 1, source=key, threads=request or "auto", effective=effective,
                           backend=info["Selected backend"], readers=info["Input threads"],
                           compute=info["Compute threads"], shards=info["Planned input shards"],
                           peers=info.get("Auto peers", "-"), group=info.get("CPU group jobs", "-"),
                           explicit=info.get("CPU group explicit", "-"), mask=compact(cpus),
                           cache_groups=int(info.get("Reader cache groups", 0)),
                           reader_min=info.get("Adaptive readers min", "-"),
                           changes=info.get("Adaptive reader changes", "-"),
                           reassignments=info.get("Reader CPU changes", "-"),
                           start_ns=start - first, wall_ns=end - start,
                           cpu_ms=round(1000 * (usage.ru_utime + usage.ru_stime), 3),
                           rss_kib=usage.ru_maxrss, rows=COUNTS[key], comparisons=len(expected[key]),
                           check="PASS"))
        for ext in (".log", ".err"):
            prefix.with_suffix(ext).unlink()
    return output


def batches(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["case"], row["variant"], int(row["round"]))].append(row)
    for (name, variant, rnd), jobs in groups.items():
        masks = [mask(job["mask"]) for job in jobs]
        cpus = set.union(*masks)
        cores = {cpu % 96 for cpu in cpus}
        total = sum(map(len, masks))
        elapsed = max(int(job["start_ns"]) + int(job["wall_ns"]) for job in jobs) / 1e6
        rows_count = sum(int(job["rows"]) for job in jobs)
        yield dict(case=name, variant=variant, round=rnd, processes=len(jobs),
                   requests=",".join(str(job["threads"]) for job in jobs),
                   span_ms=round(max(int(job["start_ns"]) for job in jobs) / 1e6, 6),
                   batch_ms=round(elapsed, 6), slowest_ms=round(max(int(job["wall_ns"]) for job in jobs) / 1e6, 6),
                   cpu_ms=round(sum(float(job["cpu_ms"]) for job in jobs), 3),
                   startup_logical=len(cpus), startup_physical=len(cores),
                   repeated_logical=total - len(cpus), repeated_physical=total - len(cores),
                   adjusted=sum(job["changes"] != "-" and int(job["changes"]) > 0 for job in jobs),
                   remapped=sum(job["reassignments"] != "-" and int(job["reassignments"]) > 0 for job in jobs),
                   rows=rows_count, rows_per_s=round(rows_count * 1000 / elapsed),
                   comparisons=sum(int(job["comparisons"]) for job in jobs), check="PASS")


def summaries(raw):
    grouped = defaultdict(list)
    for row in raw:
        grouped[(row["case"], row["variant"])].append(row)
    for (name, variant), runs in grouped.items():
        times = sorted(r["batch_ms"] for r in runs)
        mid = median(times)
        first = runs[0]
        yield dict(case=name, variant=variant, processes=first["processes"], requests=first["requests"],
                   rounds=len(times), median_ms=round(mid, 3), p90_ms=round(times[(len(times)*9 - 1)//10], 3),
                   mad_ms=round(median(abs(t-mid) for t in times), 3),
                   slowest_ms=round(median(r["slowest_ms"] for r in runs), 3),
                   cpu_ms=round(median(r["cpu_ms"] for r in runs), 3),
                   rows_per_s=round(first["rows"] * 1000 / mid),
                   min_physical=min(r["startup_physical"] for r in runs),
                   overlap_batches=sum(r["repeated_physical"] > 0 for r in runs),
                   adjusted=sum(r["adjusted"] for r in runs), remapped=sum(r["remapped"] for r in runs),
                   comparisons=sum(r["comparisons"] for r in runs))

def verify(out, reference=None):
    meta = json.loads((out / "manifest.json").read_text())
    suite = meta["suite"]
    tasks = plan(suite)
    labels = variants(suite)
    require(meta["plan"] == tasks and meta["runner"] == sha(Path(__file__))
            and set(meta["binaries"]) == set(labels) and meta["options"] == list(OPTIONS)
            and meta["rounds"] > 0 and meta["cpus"] == compact(CPUS), "Changed dispatch plan")
    sources = {k for spec in tasks.values() for k in spec["inputs"]}
    expected, hashes = locks(sources, reference or out.parent / "chromosomes")
    require(meta["expected"] == expected and meta["inputs"] == hashes, "Changed dispatch locks")
    rows = read(out / "raw.tsv")
    require(len(rows) == sum(len(spec["inputs"]) for spec in tasks.values()) * len(labels)
            * meta["rounds"], "Incomplete process records")
    keys = set()
    for row in rows:
        spec = tasks[row["case"]]
        job, rnd = int(row["job"]), int(row["round"])
        key = row["case"], row["variant"], rnd, job
        require(1 <= job <= len(spec["inputs"]) and row["variant"] in labels
                and 1 <= rnd <= meta["rounds"] and key not in keys, f"Invalid row {key}")
        keys.add(key)
        n = spec["requests"][job - 1]
        effective = int(row["effective"])
        require(row["threads"] == str(n or "auto") and row["source"] == spec["inputs"][job - 1]
                and row["check"] == "PASS" and int(row["comparisons"]) == len(OPTIONS)
                and int(row["rows"]) == COUNTS[row["source"]] and int(row["wall_ns"]) > 0
                and float(row["cpu_ms"]) > 0 and int(row["rss_kib"]) > 0
                and int(row["start_ns"]) >= (job - 1) * spec["spacing_ms"] * 1000000
                and len(mask(row["mask"])) == effective and (not n or effective == n)
                and (row["peers"] == "-") == bool(n) and 0 <= int(row["readers"]) <= effective,
                f"Unexpected job {key}")
        if row["variant"] == "candidate":
            require(0 <= int(row["explicit"]) <= int(row["group"]) <= len(spec["inputs"])
                    and int(row["group"]) >= 1, "Invalid group size")
            if n:
                require(row["reader_min"] == row["changes"] == row["reassignments"] == "-",
                        "Explicit request dynamically resized")
            if row["reader_min"] != "-":
                require(1 <= int(row["reader_min"]) <= int(row["readers"])
                        and int(row["changes"]) >= 0 and int(row["reassignments"]) >= 0,
                        "Invalid adaptive reader counters")
            if row["source"].startswith("chr"):
                require(row["backend"] == "fast-site-stats-indexed-bgzf", "Lost chromosome fast path")
            if row["source"].endswith("bcf") and effective >= 4:
                require(row["backend"] == "indexed-regions" and row["compute"] == "fused",
                        "Lost BCF block scan")
    groups = list(batches(rows))
    for file, computed in (("batches.tsv", groups), ("summary.tsv", list(summaries(groups)))):
        require(read(out / file) == [{k: str(v) for k, v in row.items()} for row in computed],
                f"Invalid {suite} {file}")
    print(f"{suite} PASS {len(groups)} batches {len(rows)} processes {len(rows)*len(OPTIONS)} comparisons")
    return meta, len(groups), len(rows)


def run(args):
    base["check_environment"]()
    require(os.sched_getaffinity(0) == CPUS and not any(os.environ.get(name) for name in (
        "SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
        "Expected full unmodified EPYC server allocation")
    require(all(Path(f"/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list")
                .read_text().strip() == f"{i},{i + 96}" for i in range(96)), "Unexpected CPU topology")
    out = args.output.resolve()
    require(args.rounds > 0 and not out.is_relative_to(HERE.parent), "Use new private scratch outside repo")
    tasks = plan(args.suite)
    labels = variants(args.suite)
    require(all(getattr(args, k) for k in labels), f"Required binaries {labels}")
    bins = {k: getattr(args, k).resolve() for k in labels}
    src = {k for spec in tasks.values() for k in spec["inputs"]}
    ref = args.reference or out.parent / "chromosomes"
    expected, hashes = locks(src, ref)
    files = paths(args, hashes)
    stamps = {k: large["stamp"](f) for k, f in files.items()}
    require(hashes == {k: sha(f) for k, f in files.items()}, "Input or index changed")
    out.mkdir(mode=0o700)
    meta = dict(utc=datetime.now(timezone.utc).isoformat(), suite=args.suite, plan=tasks,
                options=list(OPTIONS), rounds=args.rounds, runner=sha(Path(__file__)),
                binaries={k: sha(v) for k, v in bins.items()}, cpus=compact(CPUS), expected=expected,
                inputs=hashes, timing="monotonic_ns from first launch through last wait4. Includes launch "
                "offsets. No affinity overrides. Startup masks sampled via sched_getaffinity on main "
                "threads. SHA-256 checks and output cleanup after each batch, outside timing.")
    base["write_json"](out / "manifest.json", meta)
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as scratch, (out / "raw.tsv").open("x", buffering=1) as f:
        for rnd in range(args.rounds):
            for i, name in list(enumerate(tasks))[::1 if rnd % 2 == 0 else -1]:
                for label in labels[::1 if (i + rnd) % 2 == 0 else -1]:
                    results = measure(bins[label], tasks[name], files, expected, Path(scratch), label)
                    children = [dict(case=name, variant=label, round=rnd + 1, **row) for row in results]
                    if not rows:
                        writer = csv.DictWriter(f, fieldnames=children[0], delimiter="\t", lineterminator="\n")
                        writer.writeheader()
                    writer.writerows(children)
                    rows.extend(children)
                    batch = next(batches(children))
                    print(rnd + 1, name, label, batch["batch_ms"], batch["startup_physical"], flush=True)
    require(meta["binaries"] == {k: sha(v) for k, v in bins.items()}
            and stamps == {k: large["stamp"](f) for k, f in files.items()}, "Files changed during timing")
    entries = list(batches(rows))
    save(out / "batches.tsv", entries)
    save(out / "summary.tsv", list(summaries(entries)))
    verify(out, ref)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--suite", choices=("reads", "stability", "concurrent", "sustained", "pressure"), required=True)
    p.add_argument("--rounds", type=int, default=5)
    for name in ("subset", "recovered", "whole", "reference", "v1", "integrated", "candidate", "output"):
        p.add_argument("--" + name, type=Path, required=name in ("candidate", "output"))
    run(p.parse_args())
