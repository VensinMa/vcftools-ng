#!/usr/bin/env python3
"""Check live Linux reader affinity and recovery after another command is killed.

An untimed check for the two-node EPYC measurement host. The second process
registers normally and blocks on a private sample FIFO. Observe real reader
TIDs in the first process before terminating only the child at that FIFO.
"""
import argparse
import os
from pathlib import Path
import runpy
import signal
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
d = runpy.run_path(str(HERE / "run-dispatch.py"))
wait_for_fifo = runpy.run_path(str(HERE.parent / "tests/auto_cpu.py"))["wait_for_keep"]
require, sha, read, mask, compact = (d[k] for k in ("require", "sha", "read", "mask", "compact"))
SOURCES = ("large-bcf", "large-bgzf")
CASES = [(src, n) for src in SOURCES for n in (0, 48, 60, 64)]
INITIAL = set(range(96))
# This acceptance driver targets the fixed EPYC host, where each L3 cache
# has eight cores. Check the actual kernel topology before starting a scan.
CACHES = {frozenset(range(i, i + 8)) for i in range(0, 96, 8)}
# Two jobs have a fair share of 48 cores each. 60 fixed leaves 36
# physical cores. 64 fixed triggers sharing of idle hardware threads.
WIDTH = {0: 48, 48: 48, 60: 36, 64: 48}


def info(path):
    return dict(line.split(": ", 1) for line in path.read_text().splitlines() if ": " in line)


def observe(proc, size, previous=None):
    deadline = time.monotonic() + 5
    while proc.poll() is None and time.monotonic() < deadline:
        seen = {}
        for entry in Path(f"/proc/{proc.pid}/task").iterdir():
            tid = int(entry.name)
            try:
                actual = os.sched_getaffinity(tid)
            except ProcessLookupError:
                continue
            require(actual <= INITIAL and (tid != proc.pid or actual == INITIAL),
                    "A reader escaped the startup set or the main mask changed")
            if tid == proc.pid:
                continue
            if size == len(INITIAL):
                if frozenset(actual) in CACHES:
                    seen[tid] = actual
            elif len(actual) == size and tid in previous:
                seen[tid] = actual
        if size == len(INITIAL):
            if {frozenset(v) for v in seen.values()} == CACHES:
                if previous is None and len(seen) >= 48:
                    return seen
                if previous is not None and sum(
                        seen.get(t) == cpus for t, cpus in previous.items()) >= 8:
                    return seen
        elif len(seen) >= 8:
            require(len(set.union(*seen.values())) == size, "Readers disagree on their allocation")
            return seen
        time.sleep(0.002)
    raise RuntimeError(f"Could not verify reader placement on {size} CPUs")


def stop(proc):
    if proc.poll() is None:
        proc.kill()
        proc.wait(timeout=10)


def probe(exe, files, gold, work, src, fixed):
    primary, err = work / "scan", work / "scan.stderr"
    peer_err, fifo = work / "peer.stderr", work / "sample.keep"
    os.mkfifo(fifo)
    threads = fixed or 48
    opt = [d["SOURCES"][src], files[src]]
    with err.open("wb") as stderr:
        job = subprocess.Popen([exe, *opt, *d["OPTIONS"], "--out", primary], stderr=stderr,
                               stdout=subprocess.DEVNULL)
    try:
        deadline = time.monotonic() + 10
        # Fused BGZF reports the scheduler after output has finished.
        # Observe live TIDs after the initial allocation on both paths.
        while b"Effective threads:" not in err.read_bytes():
            require(job.poll() is None and time.monotonic() < deadline, "Scan did not start")
            time.sleep(0.002)
        before = observe(job, 96)
        cmd = [exe, *opt, "--keep", fifo, "--counts", "--out", work / "peer"]
        if fixed:
            cmd += ["-t", str(fixed)]
        with peer_err.open("wb") as stderr:
            peer = subprocess.Popen(cmd, stderr=stderr, stdout=subprocess.DEVNULL)
        try:
            with wait_for_fifo(peer, fifo, peer_err):
                busy = os.sched_getaffinity(peer.pid)
                group = info(peer_err)
                require(len(busy) == threads and mask(group["CPU allocation"]) == busy
                        and group["CPU group jobs"] == "2"
                        and int(group["CPU group explicit"]) == int(bool(fixed)), "Unexpected peer")
                moved = observe(job, WIDTH[fixed], before)
                reduced = set.union(*moved.values())
                peer.kill()
                require(peer.wait(timeout=5) == -signal.SIGKILL, "Peer did not die at the FIFO")
        finally:
            stop(peer)
        expected = {tid: before[tid] for tid in moved}
        resumed = observe(job, 96, expected)
        restored = sum(resumed.get(t) == cpus for t, cpus in expected.items())
        require(job.wait(timeout=60) == 0, "Long scan failed")
    finally:
        stop(job)
    log = info(primary.with_suffix(".log"))
    require(log["Exit status"] == "success" and log["CPU group jobs"] == "1"
            and mask(log["CPU allocation"]) == INITIAL and log["Effective threads"] == "96"
            and log["Selected samples"] == "412" and log["Total sites"] == log["Kept sites"] == "2300000"
            and int(log["Reader cache groups"]) == len(CACHES) and log["Reader affinity skips"] == "0", "Scan state changed")
    for suffix, digest in gold[src].items():
        require(sha(primary.with_suffix("." + suffix)) == digest, "Recovered scan output mismatch")
    return dict(source=src, peer=fixed or "auto", startup=compact(INITIAL), peer_cpus=compact(busy),
                narrowed=compact(reduced), initial_tids=len(before), narrowed_tids=len(moved),
                resumed_tids=restored, cache_groups=len(CACHES), recovered=compact(set.union(*resumed.values())),
                minimum=log["Adaptive readers min"], changes=log["Adaptive reader changes"],
                remaps=log["Reader CPU changes"], exit="SIGKILL", comparisons=len(gold[src]), check="PASS")


def verify(path, binary):
    rows = read(path)
    _, locks = d["locks"](set(SOURCES), None)
    require(len(rows) == len(CASES), "Missing recovery checks")
    for row, (src, fixed) in zip(rows, CASES):
        reduced, peer = mask(row["narrowed"]), mask(row["peer_cpus"])
        require(row["source"] == src and row["peer"] == str(fixed or "auto")
                and row["binary"] == binary and row["checker"] == sha(Path(__file__))
                and row["input"] == locks[src] and row["index"] == locks[src + "-index"]
                and mask(row["startup"]) == mask(row["recovered"]) == INITIAL
                and len(peer) == (fixed or 48) and peer <= d["CPUS"] and reduced < INITIAL
                and len(reduced) == int(row["minimum"]) == WIDTH[fixed]
                and int(row["cache_groups"]) == len(CACHES) and int(row["initial_tids"]) >= 48
                and 8 <= int(row["resumed_tids"]) <= int(row["narrowed_tids"]) <= int(row["initial_tids"])
                and int(row["changes"]) >= 2 and int(row["remaps"]) >= 2 and row["exit"] == "SIGKILL"
                and row["comparisons"] == "5" and row["check"] == "PASS", "Recovery invariant failed")
    print(f"PASS {len(rows)} live recovery cycles and {len(rows) * 5} output checks")


def run(args):
    d["base"]["check_environment"]()
    require(os.sched_getaffinity(0) == d["CPUS"] and not any(os.environ.get(k) for k in (
        "SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
        "Use the unrestricted EPYC allocation")
    for cpu in INITIAL:
        cache = Path(f"/sys/devices/system/cpu/cpu{cpu}/cache/index3/shared_cpu_list")
        members = frozenset(mask(cache.read_text().strip()) & INITIAL)
        require(members in CACHES and cpu in members, "Unexpected L3 topology")
    out, exe = args.output.resolve(), args.candidate.resolve()
    require(not out.exists() and not out.is_relative_to(HERE.parent), "Use a new, private output path")
    gold, locks = d["locks"](set(SOURCES), None)
    files = d["paths"](args, locks)
    stamps = {k: d["large"]["stamp"](f) for k, f in files.items()}
    require({k: sha(f) for k, f in files.items()} == locks, "Unexpected input files")
    binary, rows = sha(exe), []
    for src, n in CASES:
        with tempfile.TemporaryDirectory(dir=out.parent) as td:
            result = probe(exe, files, gold, Path(td), src, n)
            rows.append(dict(**result, input=locks[src], index=locks[src+"-index"],
                             binary=binary, checker=sha(Path(__file__))))
            print(src, n or "auto", result["narrowed"], result["resumed_tids"], flush=True)
    require(sha(exe) == binary and stamps == {k: d["large"]["stamp"](f) for k, f in files.items()},
            "Binary or fixture changed")
    d["save"](out, rows)
    verify(out, binary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("candidate", "recovered", "output"):
        parser.add_argument("--" + k, type=Path, required=True)
    run(parser.parse_args())
