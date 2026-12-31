#!/usr/bin/env python3
"""EPYC placement checks on the same locked 230k data as the thread sweep."""
import argparse
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import time


BENCH = runpy.run_path(str(Path(__file__).with_name("run-thread-stability.py")))
require = BENCH["require"]
mask = BENCH["mask"]
# Each child reports ready, waits for the common pipe to close, then execs
# the actual launcher. No change to CPU affinity or memory policy.
GATE = """import os,sys
os.write(int(sys.argv[1]), b'x')
os.close(int(sys.argv[1]))
os.read(int(sys.argv[2]), 1)
os.close(int(sys.argv[2]))
os.execv(sys.argv[3], sys.argv[3:])"""


def start(exe, source, prefix, gate=None, explicit=False, physical=False, plain_counts=False):
    cmd = [exe]
    if explicit and physical:
        cmd += ["--bcf", source / "data.bcf", *BENCH["flags"]()["compressed"], "--threads", "64"]
    elif explicit:
        cmd += ["--vcf", source / "data.vcf", *BENCH["flags"]()["recode"], "--threads", "96"]
    elif plain_counts:
        cmd += ["--vcf", source / "data.vcf", "--counts", "--no-log-file"]
    else:
        cmd += ["--gzvcf", source / "data.vcf.gz", "--counts", "--no-log-file"]
    cmd += ["--out", prefix]
    if gate:
        cmd = ["python3", "-I", "-c", GATE, *map(str, gate), *cmd]
    with prefix.with_suffix(".log").open("wb") as log:
        return subprocess.Popen(cmd, pass_fds=gate or (), stderr=log, stdout=subprocess.DEVNULL,
                                preexec_fn=(lambda: os.sched_setaffinity(0, range(96))) if physical else None)


def trial(exe, source, n, rep, case, plain_counts=False):
    split = case == "split"
    mixed = case not in ("burst", "ranges")
    require(not plain_counts or not mixed, "Only use VCF counts for uniform bursts")
    with tempfile.TemporaryDirectory(dir="/dev/shm") as tmp:
        ready, signal = os.pipe()
        hold, release = os.pipe()
        jobs, rows = [], []
        prefixes = [Path(tmp) / str(i) for i in range(n)]
        first = set()
        try:
            if mixed:
                jobs.append(start(exe, source, prefixes[0], explicit=True, physical=split))
                deadline = time.monotonic() + 10
                task = Path(f"/proc/{jobs[0].pid}/task")
                while jobs[0].poll() is None and time.monotonic() < deadline:
                    if len(list(task.glob("[0-9]*"))) >= 24:
                        first = os.sched_getaffinity(jobs[0].pid)
                        if split:
                            for tid in task.iterdir():
                                try:
                                    first.update(os.sched_getaffinity(int(tid.name)))
                                except ProcessLookupError:
                                    continue
                            if len(first) < 64:
                                time.sleep(0.001)
                                continue
                        break
                    time.sleep(0.001)
                require(len(first) == (64 if split else 32), "Did not observe explicit recode masks")
                jobs.append(start(exe, source, prefixes[1], physical=split))
            else:
                for prefix in prefixes:
                    jobs.append(start(exe, source, prefix, (signal, hold), plain_counts=plain_counts))
                os.close(signal)
                signal = None
                for _ in jobs:
                    require(os.read(ready, 1) == b"x", "Child did not reach barrier")
                os.close(release)
                release = None
            for job in jobs:
                require(job.wait(timeout=60) == 0, "Concurrent command failed")
            for i, prefix in enumerate(prefixes):
                log = prefix.with_suffix(".log").read_text().splitlines()
                info = dict(line.split(": ", 1) for line in log if ": " in line)
                explicit = mixed and i == 0
                oracle, suffix = (("vcf-recode.vcf", ".recode.vcf") if explicit
                                  else ("gzvcf-counts.tsv", ".frq.count"))
                if plain_counts:
                    oracle = "vcf-counts.tsv"
                if explicit and split:
                    require(info.get("BGZF output CPU group") == "48" and
                            "BGZF output workers retaining inherited CPUs" not in info,
                            "Missing split BCF output group")
                    oracle, suffix = "bcf-recode.vcf", ".recode.vcf.gz"
                BENCH["byte_compare"](source / oracle, prefix.with_suffix(suffix), explicit and split)
                rows.append(dict(case=case, jobs=n, repeat=rep, job=i,
                                 requested=info["Requested threads"] if explicit else "auto",
                                 peers=info["CPU group jobs"],
                                 effective=info["Effective threads"], initial=info["CPU allocation"],
                                 readers=info["Input threads"], cmp="PASS",
                                 charged=",".join(map(str, sorted(first))) if explicit else info["CPU allocation"]))
                if plain_counts:
                    require("CPU coordination unavailable, using local topology" not in log,
                            "No CPU reservation for short count")
                    rows[-1]["shared"] = (info["Physical cores shared at placement"]
                                          if int(info["CPU group jobs"]) > 1 else "0")
                if case == "ranges":
                    rows[-1].update(charged=info.get("Count reader allocation", info["CPU allocation"]),
                                    backend=info["Selected backend"],
                                    late=info.get("BGZF count CPUs after peer arrival", "-"))
        finally:
            for fd in (ready, signal, hold, release):
                if fd is not None:
                    os.close(fd)
            for job in jobs:
                if job.poll() is None:
                    job.kill()
                    job.wait()
        return rows


def verify(rows):
    cases = {}
    for r in rows:
        cases.setdefault((r["case"], int(r["jobs"]), int(r["repeat"])), []).append(r)
    require(cases, "No measurements")
    rounds = max(rep for _, _, rep in cases)
    expected = (("burst", 2), ("burst", 4), ("burst", 8), ("mixed", 2), ("split", 2))
    require(0 < rounds <= len(cases) // len(expected) and
            set(cases) == {(case, n, i) for i in range(1, rounds + 1) for case, n in expected},
            "Incomplete set of burst or mixed trials")
    for (case, n, rep), group in cases.items():
        mixed = case != "burst"
        masks = [mask(r["charged"]) for r in group]
        widths = {"mixed": [32, 64], "split": [64, 32]}.get(case, [96 // n] * n)
        require([len(m) for m in masks] == widths and set.union(*masks) == set(range(96)),
                f"Physical CPU overlap or incomplete reservation, {case}/{n} repeat {rep}")
        for i, r in enumerate(group):
            explicit = mixed and i == 0
            budget = 64 if case == "split" else 96
            require(int(r["job"]) == i and int(r["peers"]) == (1 if explicit else n)
                    and int(r["effective"]) == (budget if explicit else widths[i])
                    and r["requested"] == (str(budget) if explicit else "auto") and r["cmp"] == "PASS"
                    and int(r["readers"]) == (1 if explicit and case == "split" else widths[i])
                    and masks[i] <= mask(r["initial"]),
                    f"Unexpected allocation, {case}/{n} repeat {rep} job {i}")
    print(f"Verified {len(cases)} concurrent groups, {len(rows)} exact outputs")


def verify_ranges(rows, rounds):
    """On this host the SMT sibling of each representative CPU is CPU + 96."""
    require(rounds > 0 and len(rows) == 14 * rounds, "Incomplete unindexed burst test")
    cursor = changed = overlap = uneven = 0
    for rep in range(1, rounds + 1):
        for n in (2, 4, 8):
            cores = []
            for job in range(n):
                r = rows[cursor]
                cursor += 1
                start, readers = mask(r["initial"]), mask(r["charged"])
                require(r["case"] == "ranges" and r["requested"] == "auto" and
                        (int(r["repeat"]), int(r["jobs"]), int(r["job"])) == (rep, n, job) and
                        1 <= int(r["peers"]) <= n and r["cmp"] == "PASS" and
                        r["backend"] == "fast-counts-bgzf-blocks" and
                        readers <= start <= set(range(192)) and len(start) == int(r["effective"]) and
                        0 < int(r["readers"]) == len(readers) and
                        (r["late"] == "-" if start == readers else int(r["late"]) == len(readers)),
                        f"Unexpected block reader pool at row {cursor}")
                changed += int(start != readers)
                cores.append({cpu % 96 for cpu in readers})
            overlap += int(sum(map(len, cores)) > len(set.union(*cores)))
            uneven += int(any(len(s) != 96 // n for s in cores))
    print(f"Verified {len(rows)} unindexed counts. Pools resized before launch: {changed}. "
          f"Groups with overlapping CPU sets: {overlap}. Unequal shares: {uneven}.")
    return changed, overlap, uneven


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--data", type=Path)
    parser.add_argument("--receipt", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--rounds", type=int, default=4)
    parser.add_argument("--unindexed-only", action="store_true")
    args = parser.parse_args()
    if args.verify:
        data = BENCH["tsv"](args.verify)
        if args.unindexed_only:
            verify_ranges(data, args.rounds)
        else:
            verify(data)
        return
    require(args.output and args.candidate and args.data and args.receipt and args.rounds > 0,
            "Need candidate, data, receipt and output")
    require(os.sched_getaffinity(0) == set(range(192)), "Use the full EPYC allocation")
    BENCH["validate_data"](args.data, BENCH["load"](args.receipt), "small")
    rows = []
    if args.unindexed_only:
        with tempfile.TemporaryDirectory(dir="/dev/shm") as directory:
            source = Path(directory)
            for name in ("data.vcf.gz", "gzvcf-counts.tsv"):
                (source / name).symlink_to((args.data / "small" / name).resolve())
            for rep in range(1, args.rounds + 1):
                for n in (2, 4, 8):
                    rows.extend(trial(args.candidate.resolve(), source, n, rep, "ranges"))
            require(not (source / "data.vcf.gz.csi").exists(), "Unexpected index")
        BENCH["write_table"](args.output, rows)
        verify_ranges(rows, args.rounds)
        return
    for rep in range(1, args.rounds + 1):
        for n, case in ((2, "burst"), (4, "burst"), (8, "burst"), (2, "mixed"), (2, "split")):
            rows.extend(trial(args.candidate.resolve(), args.data / "small", n, rep, case))
            BENCH["write_table"](args.output, rows)
    verify(rows)


if __name__ == "__main__":
    main()
