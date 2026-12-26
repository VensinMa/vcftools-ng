#!/usr/bin/env python3
"""Untimed Linux CPU-budget acceptance on the locked dual EPYC host and full BGZF."""
import argparse
import json
import os
from pathlib import Path
import runpy
import signal
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
matrix = runpy.run_path(str(HERE / "run-v1-matrix.py"))
defaults, server, require, sha = (matrix[k] for k in ("defaults", "server", "require", "sha"))
spec = matrix["workload"]("whole")
all_cpus = set(range(192))
mask = defaults["cpu_mask"]
# name, inherited CPU mask, simulated SLURM allocation, explicit N, expected, SMT
cases = [
    ("single", "0-191", "-", "auto", 192, True),
    ("one-node", "48-95,144-191", "-", "auto", 96, True),
    ("partial", "0-127", "-", "auto", 96, False),
    ("quota", "0-191", "128", "auto", 96, False),
    ("explicit", "0-191", "-", "128", 128, False),
    ("quota-explicit", "0-191", "64", "192", 64, False),
    ("mask-explicit", "0-31,48-79", "-", "128", 64, False),
    ("paired-a", "0-191", "-", "auto", 48, False),
    ("paired-b", "0-191", "-", "auto", 48, False),
]


def verify(path, candidate):
    rows = server["read_tsv"](path)
    require(len(rows) == len(cases), "Incomplete budget test")
    paired = set()
    for r, (name, inherited, cap, n, effective, smt) in zip(rows, cases):
        peers = "2" if name.startswith("paired-") else ("1" if n == "auto" else "-")
        expected = dict(case=name, inherited=inherited, slurm=cap, threads=n, effective=str(effective),
                        peers=peers, smt=str(int(smt)), binary=candidate,
                        counts_sha256=spec["outputs"]["frq.count"])
        require(all(r[k] == v for k, v in expected.items()), f"Unexpected result for {name}")
        cpus = mask(r["cpu_set"], mask(inherited, all_cpus))
        require(len(cpus) == effective, f"CPU limit mismatch: {name}")
        if peers == "2":
            require(cpus in (set(range(48)), set(range(48, 96))) and not paired & cpus
                    and r["source"] == "allocation-log", "Overlapping or nonlocal jobs")
            paired.update(cpus)
        else:
            require(r["source"] == "sched_getaffinity", "Missing live CPU check")
            if n == "auto" and not smt:
                require(cpus == set(range(96)), "SMT used with incomplete pairs or quota")
    print(f"Verified {len(rows)} CPU assignments and whole-file counts")


def check(prefix, scenario, binary, live=None):
    name, inherited, cap, n, _, _ = scenario
    log = dict(s.split(": ", 1) for s in prefix.with_suffix(".log").read_text().splitlines() if ": " in s)
    require(log["Exit status"] == "success" and int(log["Total sites"]) == spec["kept"]
            and log["Total sites"] == log["Kept sites"], "Lost records")
    if live is not None and n == "auto":
        require(mask(log["CPU allocation"], all_cpus) == live, "Log and live mask disagree")
    result = prefix.with_suffix(".frq.count")
    row = dict(case=name, inherited=inherited, slurm=cap, threads=n, effective=log["Effective threads"],
               peers=log.get("Auto peers", "-"), smt=int("Automatic SMT" in log),
               source="allocation-log" if live is None else "sched_getaffinity",
               cpu_set=log["CPU allocation"] if live is None else ",".join(map(str, sorted(live))),
               binary=binary, counts_sha256=sha(result))
    result.unlink()
    return row


def run(args):
    server["check_environment"]()
    require(os.sched_getaffinity(0) == all_cpus and not any(os.environ.get(v) for v in (
        "VCFTOOLS_NG_CPU_PLACEMENT", "SLURM_CPUS_PER_TASK", "NSLOTS", "PBS_NP", "LSB_DJOB_NUMPROC")),
        "Requires the unrestricted dual EPYC host")
    exe, source, out = args.candidate.resolve(), args.input.resolve(), args.output.resolve()
    require(not out.is_relative_to(HERE.parent) and not out.exists(), "Use a new private output path")
    binary = sha(exe)
    require(binary == args.digest and sha(source) == spec["inputs"]["bgzf"]
            and sha(Path(str(source) + ".tbi")) == spec["inputs"]["tbi"]
            and not os.path.lexists(str(source) + ".csi"), "Different binary, source, or index")
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        rows, pair = [], []
        for scenario in cases:
            name, inherited, cap, n, _, _ = scenario
            prefix = Path(tmp) / name
            cmd = [exe, "--gzvcf", source, "--counts", "--out", prefix]
            if name.startswith("paired-"):
                pair.append((cmd, prefix))
                continue
            if n != "auto":
                cmd.extend(["--threads", n])
            env = dict(os.environ)
            if cap != "-":
                env["SLURM_CPUS_PER_TASK"] = cap
            print("Checking", name, flush=True)
            stderr = prefix.with_suffix(".stderr")
            with stderr.open("wb") as err, subprocess.Popen(
                    ["taskset", "-c", inherited, *cmd], env=env, stderr=err) as job:
                try:
                    deadline = time.monotonic() + 30
                    while b"Effective threads:" not in stderr.read_bytes():
                        require(job.poll() is None and time.monotonic() < deadline, "Startup failed")
                        time.sleep(0.005)
                    live = os.sched_getaffinity(job.pid)
                    require(job.wait(timeout=180) == 0, "Counts failed")
                finally:
                    if job.poll() is None:
                        job.kill()
            rows.append(check(prefix, scenario, binary, live))
        signal.signal(signal.SIGALRM, defaults["concurrent"]["interrupted"])
        defaults["measure"](pair, 180, all_cpus)
        rows.extend(check(prefix, scenario, binary) for (_, prefix), scenario in zip(pair, cases[-2:]))
        require(sha(exe) == binary, "Changed executable")
        server["save"](out, rows)
    verify(out, binary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("candidate", "input", "output", "verify"):
        parser.add_argument("--" + option, type=Path)
    parser.add_argument("--whole", type=Path, required=True, help="Completed whole-file matrix directory")
    args = parser.parse_args()
    matrix["verify"](args.whole)
    archive = json.loads((args.whole / "manifest.json").read_text())
    require(archive["case"] == "whole", "Expected whole-file matrix")
    args.digest = archive["binaries"]["candidate"]
    if args.verify:
        verify(args.verify, args.digest)
    elif args.candidate and args.input and args.output:
        os.umask(0o077)
        run(args)
    else:
        parser.error("Pass --verify FILE or --candidate, --input, --output")
