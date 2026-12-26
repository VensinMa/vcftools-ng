#!/usr/bin/env python3
"""Time unlike commands launched together, including a filtered compressed recode."""
import argparse
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
d = runpy.run_path(str(HERE / "run-dispatch.py"))
recode = runpy.run_path(str(HERE / "check-v1-recode.py"))
require, sha, read = (d[k] for k in ("require", "sha", "read"))
TASKS = ("large-bcf", "recode", "counts", "plain")
PLAN = {
    "auto": ([0, 0, 0, 0], 0),
    "manual": ([48, 24, 12, 12], 0),
    "mixed": ([0, 32, 0, 16], 0),
    "late": ([0, 0, 0, 0], 90),
}
SAMPLES = 247
OPTIONS = {"large-bcf": list(d["OPTIONS"]), "plain": list(d["OPTIONS"]),
           "counts": ["--counts"], "recode": recode["prior"]["OPTS"]}


def references():
    gold, locks = d["locks"]({"large-bcf", "bgzf"}, None)
    locks["plain"] = d["base"]["read_hashes"](d["base"]["FIRST"] / "inputs.sha256")["subset.vcf"]
    previous = recode["references"]()[SAMPLES]
    expected = {"large-bcf": gold["large-bcf"], "plain": gold["bgzf"],
                "counts": {"frq.count": gold["bgzf"]["frq.count"]},
                "recode": {"frq.count": previous["counts_sha256"], "recode.vcf.gz": previous["vcf_sha256"]}}
    kept = dict.fromkeys(TASKS, 230000)
    kept.update({"large-bcf": 2300000, "recode": int(previous["kept"])})
    return locks, expected, kept, previous["gz_sha256"]


def execute(binary, source, keep, tmp, case, variant, rnd, expected, kept, gz):
    requested, spacing = PLAN[case]
    running, complete, observed = {}, {}, {}
    next_start = 0
    try:
        while len(complete) < len(TASKS):
            while len(running) < len(TASKS) and time.monotonic_ns() >= next_start:
                i = len(running)
                task, n = TASKS[i], requested[i]
                prefix = tmp / task
                opt = {"large-bcf": "--bcf", "plain": "--vcf"}.get(task, "--gzvcf")
                cmd = [binary, opt, source.get(task, source["bgzf"])]
                if task == "recode":
                    cmd.extend(keep)
                if n:
                    cmd.extend(["--threads", str(n)])
                cmd.extend([*OPTIONS[task], "--out", prefix])
                with prefix.with_suffix(".err").open("wb") as f:
                    start = time.monotonic_ns()
                    p = subprocess.Popen(cmd, stderr=f, stdout=subprocess.DEVNULL)
                running[p.pid] = (p, task, prefix, start)
                next_start = start + spacing * 1_000_000
            for pid in running.keys() - complete.keys() - observed.keys():
                cpus = os.sched_getaffinity(pid)
                if len(cpus) < len(d["CPUS"]):
                    observed[pid] = cpus
            pid, status, usage = os.wait4(-1, 0 if len(observed) == len(TASKS) else os.WNOHANG)
            if not pid:
                time.sleep(0.0008)
                continue
            end = time.monotonic_ns()
            p, task, _, _ = running[pid]
            p.returncode = os.waitstatus_to_exitcode(status)
            require(p.returncode == 0 and pid in observed, f"Failed {task} or missing CPU observation")
            complete[pid] = (end, usage)
    finally:
        for p, *_ in running.values():
            if p.returncode is None:
                p.kill()
                p.wait()
    first = min(x[-1] for x in running.values())
    result = []
    for i, (pid, (_, task, prefix, start)) in enumerate(running.items()):
        n = requested[i]
        end, usage = complete[pid]
        log = prefix.with_suffix(".log").read_text()
        info = dict(s.split(": ", 1) for s in log.splitlines() if ": " in s)
        effective = int(info["Effective threads"])
        # The sample stage may further narrow a previously selected mask.
        initial = d["mask"](info["CPU allocation"]) if "CPU allocation" in info else set(range(n))
        total = 2300000 if task == "large-bcf" else 230000
        samples = SAMPLES if task == "recode" else 412
        require(info["Exit status"] == "success" and int(info["Selected samples"]) == samples
                and int(info["Total sites"]) == total and int(info["Kept sites"]) == kept[task]
                and len(initial) == effective and (not n or effective == n) and observed[pid] <= initial
                and (variant != "candidate" or ("CPU allocation" in info and "CPU coordination unavailable" not in log)),
                f"Changed counters or CPU budget for {task}")
        same = "-"
        for ext, digest in expected[task].items():
            path = prefix.with_suffix("." + ext)
            if ext == "recode.vcf.gz":
                same = str(int(sha(path) == gz))
                actual = recode["decoded_sha256"](path)
            else:
                actual = sha(path)
            require(actual == digest, f"Output mismatch for {task} {ext}")
            path.unlink()
        result.append(dict(case=case, variant=variant, round=rnd, job=i + 1, task=task, threads=n or "auto",
                           effective=effective, mask=d["compact"](initial), observed=d["compact"](observed[pid]),
                           backend=info["Selected backend"], changes=info.get("Adaptive reader changes", "-"),
                           reassignments=info.get("Reader CPU changes", "-"), start_ns=start - first,
                           wall_ns=end - start, cpu_ms=round((usage.ru_utime + usage.ru_stime)*1000, 3),
                           rows=total, kept=kept[task], samples=samples, comparisons=len(expected[task]),
                           gz_same=same, check="PASS"))
    return result


def verify(out, binaries):
    meta = json.loads((out / "manifest.json").read_text())
    locks, expected, kept, gz = references()
    require(meta["runner"] == sha(Path(__file__)) and meta["binaries"] == binaries
            and meta["inputs"] == locks and meta["expected"] == expected and meta["options"] == OPTIONS
            and meta["mask"] in recode["LOCK"].values() and meta["compressed"] == gz
            and meta["rounds"] > 0 and meta["plan"] == {k: list(v) for k, v in PLAN.items()}, "Changed mixed plan")
    rows = read(out / "raw.tsv")
    keys = set()
    for row in rows:
        case, task, rnd = row["case"], row["task"], int(row["round"])
        requests, spacing = PLAN[case]
        index = TASKS.index(task)
        key = (case, task, row["variant"], rnd)
        require(key not in keys and 1 <= rnd <= meta["rounds"] and row["variant"] in binaries
                and int(row["job"]) == index + 1 and int(row["start_ns"]) >= index * spacing * 1_000_000
                and int(row["wall_ns"]) > 0 and row["check"] == "PASS"
                and int(row["kept"]) == kept[task] and int(row["comparisons"]) == len(expected[task])
                and int(row["samples"]) == (SAMPLES if task == "recode" else 412)
                and int(row["rows"]) == (2300000 if task == "large-bcf" else 230000)
                and row["threads"] == str(requests[index] or "auto")
                and (not requests[index] or int(row["effective"]) == requests[index])
                and len(d["mask"](row["mask"])) == int(row["effective"])
                and d["mask"](row["observed"]) <= d["mask"](row["mask"]), f"Wrong mixed record {key}")
        keys.add(key)
    require(len(keys) == len(PLAN)*len(TASKS)*len(binaries)*meta["rounds"], "Incomplete mixed runs")
    batches = list(d["batches"](rows))
    for name, values in (("batches", batches), ("summary", d["summaries"](batches))):
        require(read(out / f"{name}.tsv") == [{k: str(v) for k, v in r.items()} for r in values],
                f"Changed mixed {name}")
    print(f"PASS {len(batches)} mixed batches, {len(rows)} commands, "
          f"{sum(int(r['comparisons']) for r in rows)} comparisons")


def run(args):
    d["base"]["check_environment"]()
    require(os.sched_getaffinity(0) == d["CPUS"] and not any(os.environ.get(k) for k in (
        "SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
        "Use the unrestricted EPYC host")
    bins = {k: getattr(args, k).resolve() for k in ("integrated", "candidate")}
    out = args.output.resolve()
    require(not out.is_relative_to(HERE.parent) and args.rounds > 0, "Use a private scratch path and positive rounds")
    locks, expected, kept, gz = references()
    files = d["paths"](args, {k: v for k, v in locks.items() if k != "plain"})
    files["plain"] = args.subset.resolve() / "subset.vcf"
    stamps = {k: d["large"]["stamp"](p) for k, p in files.items()}
    require({k: sha(p) for k, p in files.items()} == locks, "Unexpected input files")
    with gzip.open(files["bgzf"], "rb") as f:
        names = next(s for s in f if s.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    out.mkdir(mode=0o700)
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as td:
        tmp = Path(td)
        keep = recode["scaling"]["sample_list"](tmp, names, SAMPLES, "spread")
        mask = sha(keep[1])
        require(recode["LOCK"][keep[1].name] == mask, "Different 247-sample mask")
        digests = {k: sha(p) for k, p in bins.items()}
        d["base"]["write_json"](out / "manifest.json", dict(utc=datetime.now(timezone.utc).isoformat(),
            plan=PLAN, rounds=args.rounds, options=OPTIONS, inputs=locks, mask=mask, expected=expected,
            compressed=gz, binaries=digests, runner=sha(Path(__file__)), tasks=TASKS,
            timing="First launch through last wait4, including launch offsets. Checks outside timed interval."))
        for rnd in range(args.rounds):
            for index, case in list(enumerate(PLAN))[::1 if rnd % 2 == 0 else -1]:
                for label in list(bins)[::1 if (index + rnd) % 2 == 0 else -1]:
                    jobs = execute(bins[label], files, keep, tmp, case, label, rnd + 1, expected, kept, gz)
                    rows.extend(jobs)
                    print(rnd + 1, case, label, next(d["batches"](jobs))["batch_ms"], flush=True)
    require(digests == {k: sha(v) for k, v in bins.items()}
            and stamps == {k: d["large"]["stamp"](p) for k, p in files.items()}, "File changed")
    batches = list(d["batches"](rows))
    for name, data in (("raw", rows), ("batches", batches), ("summary", list(d["summaries"](batches)))):
        d["save"](out / f"{name}.tsv", data)
    verify(out, digests)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("integrated", "candidate", "subset", "recovered", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=5)
    run(parser.parse_args())
