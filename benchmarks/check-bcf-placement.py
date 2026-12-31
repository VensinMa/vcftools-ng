#!/usr/bin/env python3
"""Sample the CPU groups of real BCF streams on the two-socket EPYC host."""
import argparse
import os
from pathlib import Path
import runpy
import subprocess
import tempfile
import time


shared = runpy.run_path(str(Path(__file__).with_name("check-thread-sharing.py")))
BENCH, mask, require = (shared[key] for key in ("BENCH", "mask", "require"))
HOST = "0-191"
# Visible CPUs, requested ceiling, effective budget, physical slots,
# output slots in a separate CPU group (zero for an unsplit process).
CASES = [
    (HOST, "48", 48, 48, 0), (HOST, "49", 49, 49, 36),
    (HOST, "50", 50, 50, 37), (HOST, "56", 56, 56, 41),
    (HOST, "63", 63, 63, 47), (HOST, "64", 64, 64, 48),
    (HOST, "96", 96, 96, 72), (HOST, "128", 128, 96, 72),
    (HOST, "192", 192, 96, 72), (HOST, "auto", 96, 96, 72),
    ("48-95", "auto", 48, 48, 0), ("0-15,24-39,48-63,72-87", "64", 64, 64, 48),
    ("96-191", "auto", 96, 96, 72), ("0-31,96-127", "auto", 32, 32, 0),
    ("0-21,48-68", "43", 43, 43, 0), ("0-21,48-69", "44", 44, 44, 32),
]


def labels(cpus):
    return ",".join(map(str, sorted(cpus))) or "-"


def observe(proc, logfile, allowed, physical):
    """Sample every live thread after the input and output pools are configured."""
    samples = 0
    groups = set()
    deadline = time.monotonic() + 90
    while proc.poll() is None:
        require(time.monotonic() < deadline, "Timed out while observing a BCF stream")
        time.sleep(0.005)
        if not samples and b"Scheduler: " not in logfile.read_bytes():
            continue
        try:
            tasks = os.listdir(f"/proc/{proc.pid}/task")
            pipeline = frozenset(os.sched_getaffinity(proc.pid))
        except (FileNotFoundError, ProcessLookupError):
            continue
        current = []
        for tid in tasks:
            try:
                current.append(frozenset(os.sched_getaffinity(int(tid))))
            except ProcessLookupError:
                continue
        if len(current) < 2:
            continue
        require(all(cpus <= allowed for cpus in current), "A worker left the inherited allocation")
        other = [cpus for cpus in current if cpus != pipeline]
        require(all(len(cpus) == 1 and not cpus & pipeline for cpus in other),
                "Output worker lacks a dedicated CPU outside the pipeline")
        output = frozenset().union(*other)
        require(len(output) == len(other), "Two output workers use the same CPU")
        if len(pipeline) + len(output) < physical:
            # The compressors and optional writer start on demand. Count
            # complete samples only, but check disjointness during growth.
            continue
        groups.add((pipeline, output))
        samples += 1
    require(proc.returncode == 0 and len(groups) == 1, "Missing or inconsistent BCF CPU groups")
    pipeline, output = groups.pop()
    return pipeline, output, samples


def trial(case, source, exe, digest):
    visible, requested, _, physical, _ = case
    allowed = mask(visible)
    with tempfile.TemporaryDirectory(dir="/dev/shm") as work:
        prefix = Path(work) / "result"
        log = prefix.with_suffix(".log")
        cmd = [exe, "--bcf", source / "data.bcf", *BENCH["flags"]()["compressed"], "--out", prefix]
        if requested != "auto":
            cmd += ["--threads", requested]
        with log.open("wb") as stderr:
            proc = subprocess.Popen(cmd, stderr=stderr, stdout=subprocess.DEVNULL,
                                    preexec_fn=lambda: os.sched_setaffinity(0, allowed))
            try:
                pipeline, output, samples = observe(proc, log, allowed, physical)
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
        info = dict(s.split(": ", 1) for s in log.read_text().splitlines() if ": " in s)
        require("BGZF output workers retaining inherited CPUs" not in info, "Placement failed")
        compressed = BENCH["byte_compare"](source / "bcf-recode.vcf",
                                            prefix.with_suffix(".recode.vcf.gz"), True)
        return dict(visible=visible, requested=requested, effective=info["Effective threads"],
                    allocation=info["CPU allocation"], pipeline=labels(pipeline), output=labels(output),
                    reserved=info.get("BGZF output CPU group", "0"), samples=samples,
                    dedicated=len(output),
                    binary=digest, compressed_sha256=compressed, cmp="PASS")


def verify(rows, binary):
    require(len(rows) == len(CASES), "Incomplete BCF placement matrix")
    hashes = set()
    for case, row in zip(CASES, rows):
        visible, requested, budget, physical, reserved = case
        allocation = mask(row["allocation"])
        pipeline = mask(row["pipeline"])
        output = mask(row["output"]) if row["output"] != "-" else set()
        cpus = pipeline | output
        require((row["visible"], row["requested"], int(row["effective"])) == case[:3] and
                int(row["samples"]) > 0 and row["binary"] == binary and row["cmp"] == "PASS",
                f"Unexpected BCF placement metadata for {case}")
        require(len(allocation) == budget and cpus <= allocation <= mask(visible) and
                not pipeline & output and len(cpus) == len({i % 96 for i in cpus}) == physical,
                f"Overlap, oversubscription or unexpected SMT for {case}")
        require(len(output) == int(row["reserved"]) == int(row["dedicated"]) == reserved,
                f"Wrong output reservation for {case}")
        if reserved:
            require(len({(i % 96) // 48 for i in pipeline}) == 1,
                    f"Nonlocal BCF pipeline for {case}")
        hashes.add(row["compressed_sha256"])
    require(len(hashes) == 1 and len(hashes.pop()) == 64, "BCF compression changed with placement")
    print(f"Verified {len(rows)} BCF placements and outputs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "data", "receipt", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    require(os.sched_getaffinity(0) == mask(HOST) and not args.output.exists(),
            "Use the complete EPYC allocation and a new output file")
    receipt = BENCH["load"](args.receipt)
    BENCH["validate_data"](args.data, receipt, "small")
    digest = BENCH["package"](args.candidate)["binary"]
    rows = [trial(case, args.data / "small", args.candidate, digest) for case in CASES]
    BENCH["validate_data"](args.data, receipt, "small")
    verify(rows, digest)
    BENCH["write_table"](args.output, rows)
