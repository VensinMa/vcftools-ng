#!/usr/bin/env python3
"""Untimed restricted-process checks for the Linux EPYC dispatch matrix."""
import argparse
import os
from pathlib import Path
import resource
import runpy
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
matrix = runpy.run_path(str(HERE / "run-dispatch.py"))
require, sha, read, compact, mask = (matrix[k] for k in ("require", "sha", "read", "compact", "mask"))
SPARSE = {0, 4, 8, 12, 48, 52, 56, 60}
PAIRED = {0, 4, 48, 52, 96, 100, 144, 148}
ALL = matrix["CPUS"]
UNEVEN = set(range(36)) | set(range(48, 70))
SPLITS = {"wide-default": set(range(32)) | set(range(48, 80)),
          "wide-explicit": set(range(32)) | set(range(48, 80)),
          "uneven-explicit": set(range(26)) | set(range(48, 70))}
# Case, inherited CPUs, explicit threads (zero omits flag), job limit, fd limit, expected budget.
CASES = [
    ("sparse-default", SPARSE, 0, 0, 0, 8),
    ("sparse-explicit", SPARSE, 192, 0, 0, 8),
    ("sparse-smaller", SPARSE, 4, 0, 0, 4),
    ("paired-default", PAIRED, 0, 0, 0, 4),
    ("paired-explicit", PAIRED, 8, 0, 0, 8),
    ("job-default", ALL, 0, 6, 0, 6),
    ("job-explicit", ALL, 64, 6, 0, 6),
    ("job-mask", SPARSE, 64, 4, 0, 4),
    ("wide-default", ALL, 0, 64, 0, 64),
    ("wide-explicit", ALL, 64, 0, 0, 64),
    ("uneven-explicit", UNEVEN, 48, 0, 0, 48),
    ("file-limit", ALL, 128, 0, 80, 128),
    ("unindexed", ALL, 32, 0, 0, 32),
]


def verify(path, binary):
    rows = read(path)
    require(len(rows) == len(CASES), "Missing allocation checks")
    _, hashes = matrix["locks"]({"bcf"}, None)
    for row, (name, inherited, n, slurm, fd, goal) in zip(rows, CASES):
        expected = dict(case=name, inherited=compact(inherited), threads=str(n or "auto"),
                        slurm=str(slurm or "-"), file_limit=str(fd or "-"), effective=str(goal),
                        backend="stream" if name == "unindexed" else "indexed-regions",
                        comparisons="5", check="PASS", binary=binary, checker=sha(Path(__file__)),
                        bcf=hashes["bcf"], csi="-" if name == "unindexed" else hashes["bcf-index"])
        cpus = mask(row["observed"])
        require(all(row[k] == v for k, v in expected.items()) and cpus <= inherited
                and len(cpus) == goal and int(row["samples"]) > 0
                and (not fd or int(row["readers"]) <= 8), f"Invalid allocation for {name}")
        if name in SPLITS:
            require(cpus == SPLITS[name], f"Unexpected cross-node allocation for {name}")
        if name != "unindexed":
            require(1 <= int(row["readers"]) < goal and 1 <= int(row["peak_tasks"]) <= goal,
                    f"Invalid block reader pool for {name}")
    print(f"PASS {len(rows)} restricted jobs and {5 * len(rows)} output checks")


def observe(cmd, cwd, env, inherited, fd):
    def restrict():
        os.sched_setaffinity(0, inherited)
        if fd:
            resource.setrlimit(resource.RLIMIT_NOFILE, (fd, fd))

    observed = set()
    samples = peak = 0
    path = cwd / "job.stderr"
    with path.open("wb") as log, subprocess.Popen(cmd, cwd=cwd, env=env, stdout=subprocess.DEVNULL,
                                                    stderr=log, preexec_fn=restrict) as proc:
        deadline = time.monotonic() + 90
        try:
            while proc.poll() is None:
                require(time.monotonic() < deadline, "Allocation check timeout")
                if b"Scheduler:" in path.read_bytes():
                    try:
                        masks = [os.sched_getaffinity(int(t.name))
                                 for t in Path(f"/proc/{proc.pid}/task").iterdir()]
                    except (FileNotFoundError, ProcessLookupError):
                        continue
                    if masks:
                        observed.update(set.union(*masks))
                        samples += 1
                        peak = max(peak, len(masks))
                time.sleep(0.005)
            require(proc.returncode == 0 and samples > 0, "Missing live mask or command failure")
        finally:
            if proc.poll() is None:
                proc.kill()
    return observed, samples, peak


def run(args):
    matrix["base"]["check_environment"]()
    require(os.sched_getaffinity(0) == ALL and not any(os.environ.get(k) for k in (
        "SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC", "VCFTOOLS_NG_CPU_PLACEMENT")),
        "Use the unrestricted server allocation")
    source, exe, out = (p.resolve() for p in (args.input, args.candidate, args.output))
    expected, hashes = matrix["locks"]({"bcf"}, None)
    binary = sha(exe)
    require(not out.exists() and not out.is_relative_to(HERE.parent) and sha(source) == hashes["bcf"]
            and sha(Path(str(source) + ".csi")) == hashes["bcf-index"], "Unexpected path or BCF/CSI")
    rows = []
    for name, inherited, n, slurm, fd, goal in CASES:
        with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
            work = Path(tmp)
            alias = work / "unindexed.bcf"
            alias.symlink_to(source)
            prefix = work / "result"
            env = dict(os.environ)
            if slurm:
                env["SLURM_CPUS_PER_TASK"] = str(slurm)
            cmd = [exe, "--bcf", alias if name == "unindexed" else source, *matrix["OPTIONS"],
                   "--out", prefix]
            if n:
                cmd.extend(["--threads", str(n)])
            actual, samples, peak = observe(cmd, work, env, inherited, fd)
            log = prefix.with_suffix(".log").read_text()
            info = dict(line.split(": ", 1) for line in log.splitlines() if ": " in line)
            require(info["Exit status"] == "success" and info["Selected samples"] == "412"
                    and info["Total sites"] == info["Kept sites"] == "230000"
                    and int(info["Effective threads"]) == goal and mask(info["CPU allocation"]) == actual
                    and not Path(str(alias) + ".csi").exists(), f"Incorrect counters or allocation for {name}")
            if name != "unindexed":
                require(info["Compute threads"] == "fused", "BCF block path was skipped")
            for suffix, digest in expected["bcf"].items():
                require(sha(prefix.with_suffix("." + suffix)) == digest, f"{name} {suffix} mismatch")
            rows.append(dict(case=name, inherited=compact(inherited), threads=n or "auto", slurm=slurm or "-",
                             file_limit=fd or "-", effective=goal, observed=compact(actual), samples=samples,
                             peak_tasks=peak, readers=info["Input threads"], backend=info["Selected backend"],
                             comparisons=5, check="PASS", binary=binary, checker=sha(Path(__file__)),
                             bcf=hashes["bcf"], csi="-" if name == "unindexed" else hashes["bcf-index"]))
            print(name, compact(actual), flush=True)
    require(sha(exe) == binary, "Binary changed")
    matrix["save"](out, rows)
    verify(out, binary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("input", "candidate", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    run(parser.parse_args())
