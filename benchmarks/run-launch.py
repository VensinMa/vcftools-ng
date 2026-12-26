#!/usr/bin/env python3
"""Interleaved EPYC replay of BCF streams and independent mixed-width scans."""

import argparse
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
DISPATCH = HERE / "run-dispatch.py"
d = runpy.run_path(str(DISPATCH))
base = d["base"]
require, sha, read, save = (d[k] for k in ("require", "sha", "read", "save"))
CONTROL = "aef302cb5088d25fb873c50d314a2b938d56ed5bd9006947fbba84cd387fa2ff"
LABELS = ("control", "candidate")

# The original harness sampled the startup budget, before bounded BCF
# streams could return surplus CPUs. Retain that identity for its two
# archived builds only. New stream runs sample at the scheduler marker.
PRIOR = "cd4fa227d5b721571658e362553787bfb68d566c27058b81a1f4cc448f0fc8db"
CONFIRM_CONTROL = "d12b18d01c6ed19aba906850b6fc5de362cd20d3c5610dcf425c2b1ada624118"
PRIOR_BUILDS = {
    "8d019318103c9f6d7ff0aeb4eae71a61400da3f558092483686fa256adb30e0b",
    CONFIRM_CONTROL,
}


def wide_stream(case, request):
    return case.startswith("stream-") and (not request or request > 48)


def check_placement(row, n, label):
    budget = n or 96
    initial, active = (d["mask"](row[k]) for k in ("mask", "observed"))
    width = 20 if label == "candidate" else 0
    require(len(initial) == int(row["effective"]) == budget and active <= initial <= d["CPUS"]
            and int(row["local_cpus"]) == width, "Invalid stream placement")
    if width:
        cores = {cpu % 96 for cpu in active}
        require(len(active) == len(cores) == width and len({c // 48 for c in cores}) == 1,
                "Expected one local CPU per BCF worker")
    else:
        require(active == initial, "Control did not retain its startup mask")


def measure_stream(binary, request, path, expected, tmp, label):
    # A first sample immediately after launch can see either of the two
    # valid masks. Observe the process after affinity setup on both builds.
    prefix = tmp / "single"
    cmd = [binary, "--bcf", path, *d["OPTIONS"], "--out", prefix]
    if request:
        cmd += ["--threads", str(request)]
    log = prefix.with_suffix(".err")
    with log.open("wb") as err:
        start = time.monotonic_ns()
        with subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=err) as proc:
            try:
                while "Scheduler: " not in log.read_text():
                    require(proc.poll() is None and time.monotonic_ns() - start < 30_000_000_000,
                            "Missing scheduler marker")
                    time.sleep(0.0008)
                live = os.sched_getaffinity(proc.pid)
                _, status, usage = os.wait4(proc.pid, 0)
                elapsed = time.monotonic_ns() - start
                proc.returncode = os.waitstatus_to_exitcode(status)
            finally:
                if proc.returncode is None:
                    proc.kill()
        require(proc.returncode == 0, "BCF stream failed")
    text = log.read_text()
    info = dict(s.split(": ", 1) for s in text.splitlines() if ": " in s)
    require(info["Total sites"] == info["Kept sites"] == "230000" and info["Selected samples"] == "412"
            and info["Exit status"] == "success" and info["CPU group jobs"] == "1"
            and info["CPU group explicit"] == str(int(bool(request)))
            and info.get("Auto peers") == (None if request else "1")
            and "CPU coordination unavailable" not in text, "Unexpected BCF output or peer")
    for suffix, digest in expected.items():
        output = prefix.with_suffix("." + suffix)
        require(sha(output) == digest, "BCF stream output differs")
        output.unlink()
    row = dict(job=1, source="bcf", threads=request or "auto", effective=info["Effective threads"],
               backend=info["Selected backend"], readers=info["Input threads"],
               compute=info["Compute threads"], shards=info["Planned input shards"],
               peers=info.get("Auto peers", "-"), group=info["CPU group jobs"],
               explicit=info["CPU group explicit"], mask=info["CPU allocation"],
               cache_groups=0, reader_min="-", changes="-", reassignments="-",
               start_ns=0, wall_ns=elapsed, cpu_ms=round(1000 * (usage.ru_utime + usage.ru_stime), 3),
               rss_kib=usage.ru_maxrss, rows=230000, comparisons=len(expected), check="PASS",
               observed=d["compact"](live), local_cpus=info.get("BCF stream CPUs on one NUMA node", 0))
    check_placement(row, request, label)
    return [row]


def plan(suite):
    tasks = {}

    def add(name, source, widths, delay=0):
        tasks[name] = dict(inputs=[source] * len(widths), requests=widths, spacing_ms=delay)

    if suite == "stream":
        for n in (1, 2, 3, 4, 8, 16, 32, 48, 64, 96, 128, 192, 0):
            add(f"indexed-{n or 'auto'}", "bcf", [n])
        for n in (1, 2, 3, 4, 5, 6, 7, 8, 12, 16, 20, 32, 64, 96, 128, 192, 0):
            add(f"stream-{n or 'auto'}", "bcf", [n])
    elif suite == "confirm":
        # Retest the default-pair slowdown and compare the unindexed BCF
        # workers directly to the build immediately before localization.
        for n in (1, 2, 4, 8):
            add(f"bgzf-auto-{n}", "bgzf", [0] * n)
        add("bgzf-manual-2", "bgzf", [48, 48])
        add("bgzf-96", "bgzf", [96, 0])
        for n in (0, 96, 128):
            add(f"stream-{n or 'auto'}", "bcf", [n])
    elif suite == "burst":
        for key in ("bcf", "bgzf"):
            for n in (2, 4, 8):
                add(f"{key}-auto-{n}", key, [0] * n)
                add(f"{key}-manual-{n}", key, [96 // n] * n)
    elif suite == "mixed":
        for key in ("bcf", "bgzf"):
            for width in (48, 60, 64, 80, 88, 95, 96):
                add(f"{key}-{width}", key, [width, 0])
            for width in (64, 80, 88):
                for delay in (0, 120):
                    add(f"large-{key}-{width}-{delay}", "large-" + key, [width, 0], delay)
                add(f"reverse-{key}-{width}", "large-" + key, [0, width], 120)
    else:
        raise ValueError("Unknown suite")
    return tasks


def order(tasks, rounds):
    for rnd in range(rounds):
        for i, name in list(enumerate(tasks))[::1 if rnd % 2 == 0 else -1]:
            for label in LABELS[::1 if (rnd + i) % 2 == 0 else -1]:
                yield rnd + 1, name, label


def validate_inputs(tasks):
    return d["locks"]({k for spec in tasks.values() for k in spec["inputs"]}, None)


def verify(out):
    meta = json.loads((out / "manifest.json").read_text())
    tasks = plan(meta["suite"])
    expected, hashes = validate_inputs(tasks)
    control = CONFIRM_CONTROL if meta["suite"] == "confirm" else CONTROL
    prior = (control == CONTROL and meta["runner"] == PRIOR and
             meta["binaries"]["candidate"] in PRIOR_BUILDS)
    require((prior or meta["runner"] == sha(Path(__file__))) and meta["dispatch"] == sha(DISPATCH)
            and meta["binaries"]["control"] == control and len(meta["binaries"]["candidate"]) == 64
            and meta["plan"] == tasks and meta["rounds"] >= 1 and meta["options"] == list(d["OPTIONS"])
            and meta["inputs"] == hashes and meta["expected"] == expected, "Changed manifest")
    rows = read(out / "raw.tsv")
    cursor = 0
    for rnd, name, label in order(tasks, meta["rounds"]):
        task = tasks[name]
        for index, (key, n) in enumerate(zip(task["inputs"], task["requests"], strict=True), 1):
            row = rows[cursor]
            cursor += 1
            require((row["case"], row["variant"], int(row["round"]), int(row["job"]),
                     row["source"], row["threads"]) == (name, label, rnd, index, key, str(n or "auto")),
                    "Unexpected case or order")
            effective = int(row["effective"])
            require(row["check"] == "PASS" and int(row["rows"]) == d["COUNTS"][key]
                    and len(expected[key]) == int(row["comparisons"]) == 5
                    and int(row["wall_ns"]) > 0 and float(row["cpu_ms"]) > 0
                    and int(row["rss_kib"]) > 0 and int(row["start_ns"]) >= 0
                    and 0 < effective == len(d["mask"](row["mask"])) <= (192 if n else 96)
                    and (not n or n == effective) and 1 <= int(row["group"]) <= len(task["inputs"]),
                    "Changed comparison, budget or allocation")
            if not prior and meta["suite"] in ("stream", "confirm"):
                if wide_stream(name, n):
                    check_placement(row, n, label)
                else:
                    require(row["observed"] == row["mask"] and row["local_cpus"] == "0",
                            "Unexpected narrow BCF placement")
            if name.startswith("stream-") or (name.startswith("indexed-") and 0 < n < 4):
                require(row["backend"] == "stream" and int(row["shards"]) == 0, "Unexpected index use")
                if label == "candidate":
                    require(row["compute"] == ("fused" if effective <= 7 else
                            str(min(effective, 20) - 3 - (1 + (min(effective, 20) - 1) // 4))),
                            "Unexpected stream worker count")
            elif key.endswith("bcf"):
                require(row["backend"] == "indexed-regions" and row["compute"] == "fused",
                        "Lost indexed BCF blocks")
    require(cursor == len(rows), "Additional runs")
    batches = list(d["batches"](rows))
    for target, values in (("batches", batches), ("summary", d["summaries"](batches))):
        require(read(out / (target + ".tsv")) == [{k: str(v) for k, v in r.items()} for r in values],
                f"Changed {target} table")
    print(meta["suite"], "PASS", len(batches), "batches", len(rows), "processes",
          sum(int(r["comparisons"]) for r in rows), "outputs", flush=True)
    return meta


def run(args):
    base["check_environment"]()
    require(os.sched_getaffinity(0) == d["CPUS"] and not any(os.environ.get(k) for k in
            ("SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT"))
            and all(Path(f"/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list")
                    .read_text().strip() == f"{i},{i+96}" for i in range(96)),
            "Expected full EPYC allocation with paired siblings")
    out = args.output.resolve()
    require(args.rounds > 0 and not out.is_relative_to(HERE.parent), "Use new private scratch outside repo")
    tasks = plan(args.suite)
    bins = {k: getattr(args, k).resolve() for k in LABELS}
    expected, hashes = validate_inputs(tasks)
    files = d["paths"](args, hashes)
    stamps = {k: d["large"]["stamp"](p) for k, p in files.items()}
    require({k: sha(f) for k, f in files.items()} == hashes, "Changed input or index")
    identities = {k: sha(v) for k, v in bins.items()}
    control = CONFIRM_CONTROL if args.suite == "confirm" else CONTROL
    require(identities["control"] == control, "Unexpected control program")
    out.mkdir(mode=0o700)
    meta = dict(utc=datetime.now(timezone.utc).isoformat(), suite=args.suite, plan=tasks,
                options=list(d["OPTIONS"]), rounds=args.rounds, runner=sha(Path(__file__)),
                dispatch=sha(DISPATCH), binaries=identities, expected=expected, inputs=hashes,
                timing="First launch through last wait4 including offsets. Hashes outside timing. "
                "stream-* uses a byte-identical BCF without a sidecar. indexed-* has an existing CSI. "
                "Unindexed requests above 48 CPUs sample affinity after the scheduler marker. "
                "No backend, placement or scheduling overrides. Zero means no thread option.")
    base["write_json"](out / "manifest.json", meta)
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as scratch, (out / "raw.tsv").open("x", buffering=1) as f:
        tmp = Path(scratch)
        stream = tmp / "scan.bcf"
        if args.suite in ("stream", "confirm"):
            shutil.copyfile(files["bcf"], stream)
            require(sha(stream) == hashes["bcf"], "Invalid stream copy")
        for rnd, name, label in order(tasks, args.rounds):
            data = {**files, "bcf": stream} if name.startswith("stream-") else files
            n = tasks[name]["requests"][0]
            if wide_stream(name, n):
                records = measure_stream(bins[label], n, stream, expected["bcf"], tmp, label)
            else:
                records = d["measure"](bins[label], tasks[name], data, expected, tmp, "candidate")
                if args.suite in ("stream", "confirm"):
                    for record in records:
                        record.update(observed=record["mask"], local_cpus=0)
            require(not list(tmp.glob("scan.bcf.*")), "Sidecar created during stream benchmark")
            results = [dict(case=name, variant=label, round=rnd, **r) for r in records]
            if not rows:
                writer = csv.DictWriter(f, fieldnames=results[0], delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerows(results)
            rows.extend(results)
            print(rnd, name, label, next(d["batches"](results))["batch_ms"], flush=True)
        if stream.exists():
            require(sha(stream) == hashes["bcf"], "Stream changed")
    require(identities == {k: sha(v) for k, v in bins.items()}
            and stamps == {k: d["large"]["stamp"](p) for k, p in files.items()}, "Files changed during run")
    batches = list(d["batches"](rows))
    save(out / "batches.tsv", batches)
    save(out / "summary.tsv", list(d["summaries"](batches)))
    verify(out)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("mixed", "stream", "burst", "confirm"))
    parser.add_argument("--rounds", type=int, default=5)
    for name in ("control", "candidate", "subset", "recovered", "output", "verify"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    elif all((args.suite, args.control, args.candidate, args.subset, args.output)) and (
            args.suite != "mixed" or args.recovered):
        run(args)
    else:
        parser.error("Specify --verify DIR or all inputs for the selected suite")
