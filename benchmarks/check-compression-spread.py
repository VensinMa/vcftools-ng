#!/usr/bin/env python3
"""Paired text compression measurements and separate Linux CPU affinity checks."""
import argparse
import csv
import os
from pathlib import Path
import runpy
from statistics import median
import subprocess
import tempfile
import time


DRIVER = Path(__file__).with_name("run-thread-stability.py")
BENCH = runpy.run_path(str(DRIVER))
require, sha, mask, tsv = (BENCH[k] for k in ("require", "sha", "mask", "tsv"))
SCENARIOS = ("plain", "indexed", "unindexed")
HOST = "0-191"
# Visible CPUs, argument, effective ceiling, physical reader width, number of
# distinct targets for compression and writing. Readers can use the entire width.
MASKS = [
    (HOST, "auto", 96, 96, 95), (HOST, "48", 48, 48, 0),
    (HOST, "49", 49, 49, 48), (HOST, "64", 64, 64, 63),
    (HOST, "96", 96, 96, 95), (HOST, "128", 128, 96, 95),
    (HOST, "192", 192, 96, 95), ("48-95", "auto", 48, 48, 0),
    ("96-191", "auto", 96, 96, 95), ("0-31,96-127", "auto", 32, 32, 0),
    ("0-15,24-39,48-63,72-87", "64", 64, 64, 63),
    ("0-20,48-67", "41", 41, 41, 0), ("0-20,48-68", "42", 42, 42, 41),
]


def observed(proc, log, visible, width, targets):
    """Check the live masks during growth. Do not use these runs for timing."""
    seen = set()
    count = 0
    until = time.monotonic() + 90
    while proc.poll() is None:
        require(time.monotonic() < until, "Timeout sampling compression threads")
        time.sleep(.005)
        if not count and b"CPU placement: " not in log.read_bytes():
            continue
        try:
            main = frozenset(os.sched_getaffinity(proc.pid))
            ids = os.listdir(f"/proc/{proc.pid}/task")
        except (FileNotFoundError, ProcessLookupError):
            continue
        if len(main) != width or len(ids) < 2:
            continue
        cores = set()
        for ident in ids:
            try:
                group = os.sched_getaffinity(int(ident))
            except ProcessLookupError:
                continue
            require(group <= main <= visible, "Text worker escaped its reservation")
            if group != main:
                require(len(group) == 1 and not group & cores, "Unexpected or duplicate output target")
                cores.update(group)
        require(len(cores) <= targets, "Too many dedicated output targets")
        if len(cores) == targets:
            seen.add((main, frozenset(cores)))
            count += 1
    require(proc.returncode == 0 and count and len(seen) == 1, "Missing or inconsistent affinity samples")
    main, cores = seen.pop()
    return main, cores, count


def observe(args, fmt, case):
    visible, n, _, width, targets = case
    allowed = mask(visible)
    source = args.data / "small"
    with tempfile.TemporaryDirectory(dir=args.scratch) as tmp:
        prefix = Path(tmp) / "result"
        log = prefix.with_suffix(".log")
        cmd = [args.candidate, "--" + fmt, source / ("data" + BENCH["EXT"][fmt]),
               *BENCH["flags"]()["compressed"], "--out", prefix]
        if n != "auto":
            cmd += ["--threads", n]
        with log.open("wb") as stream:
            proc = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=stream,
                                    preexec_fn=lambda: os.sched_setaffinity(0, allowed))
            try:
                main, cores, count = observed(proc, log, allowed, width, targets)
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
        info = dict(line.split(": ", 1) for line in log.read_text().splitlines() if ": " in line)
        require("BGZF output workers retaining inherited CPUs" not in info and
                "BGZF output CPU group" not in info and info["CPU group jobs"] == "1", "Unexpected placement")
        digest = BENCH["byte_compare"](source / (fmt + "-recode.vcf"), prefix.with_suffix(".recode.vcf.gz"), True)
        return dict(fmt=fmt, visible=visible, requested=n, effective=info["Effective threads"],
                    allocation=info["CPU allocation"], readers=",".join(map(str, sorted(main))),
                    output=",".join(map(str, sorted(cores))) or "-", samples=count,
                    targets=info.get("BGZF text output CPU targets", "0"), compressed_sha256=digest, cmp="PASS")


def counters():
    # Host-wide non-nice CPU ticks on the 96 physical leaders. The child
    # counter also covers the command's launcher, but not the subsequent cmp.
    import resource

    ticks = [0, 0]
    for line in Path("/proc/stat").read_text().splitlines()[1:97]:
        label, user, _, system, _, _, irq, softirq, *_ = line.split()
        ticks[int(label[3:]) // 48] += int(user) + int(system) + int(irq) + int(softirq)
    return (*ticks, resource.getrusage(resource.RUSAGE_CHILDREN).ru_nivcsw)


def schedule(rounds):
    for scenario in SCENARIOS:
        for rep in range(rounds + 1):
            budgets = ["auto", "96"] if rep else ["96"]
            if rep % 4 in (2, 3):
                budgets.reverse()
            for n in budgets:
                versions = ["inherited", "dev"]
                if (rep % 2 == 0) != (n == "96"):
                    versions.reverse()
                for label in versions:
                    yield scenario, rep, n, label


def protocol():
    return dict(driver=sha(DRIVER), runner=sha(Path(__file__)), commands=BENCH["flags"](),
                locks=BENCH["reference_hashes"]()["small"], cpu_mask=HOST, output="tmpfs",
                counters="Non-nice user, system, IRQ and softirq ticks on host CPUs 0-47 and 48-95. "
                         "Involuntary switches are child deltas. Exclude repeat 0 and all affinity samples.")


def summaries(spec, rows, placements):
    rounds = spec["rounds"]
    require(0 < rounds <= 1000 and rounds % 4 == 0 and len(rows) == len(SCENARIOS) * (2 + 4 * rounds),
            "Missing paired compression trials")
    hashes = set()
    by_case = {}
    for i, (row, (scenario, rep, n, label)) in enumerate(zip(rows, schedule(rounds)), 1):
        fmt = BENCH["FORMATS"][scenario]
        require((row["scenario"], int(row["repeat"]), row["requested"], row["build"], int(row["id"])) ==
                (scenario, rep, n, label, i), f"Unexpected pair at {i}")
        require(row["size"] == "small" and row["task"] == "compressed" and row["cmp"] == "PASS"
                and row["oracle"] == spec["locks"][fmt + "-recode.vcf"] and row["new_csi"] == "0"
                and int(row["sites"]) == BENCH["SITES"]["small"] and int(row["kept"]) == BENCH["KEPT"]["small"]
                and int(row["bytes"]) > 0 and 0 < float(row["wall_s"]) < 86400
                and int(row["involuntary"]) >= 0 and min(int(row["node0"]), int(row["node1"])) > 0,
                f"Invalid output, timing or counters at {i}")
        require(row["effective"] == "96" and row["mask"] == "0-95" and row["writer"] == "1"
                and row["deflate"] == "94" and row["text_output_cpus"] == ("95" if label == "dev" else "-"),
                f"Unexpected compression plan at {i}")
        if i % 2 == 0:
            require(BENCH["stage"](dict(row, text_output_cpus="-")) ==
                    BENCH["stage"](dict(rows[i - 2], text_output_cpus="-")), "Different plans within pair")
        hashes.add(row["compressed_sha256"])
        if rep:
            by_case.setdefault((scenario, label, n), []).append(row)
    cases = [(fmt, case) for fmt in ("vcf", "gzvcf") for case in MASKS]
    require(len(placements) == len(cases), "Missing live affinity checks")
    for row, (fmt, case) in zip(placements, cases):
        visible, n, budget, width, targets = case
        main = mask(row["readers"])
        workers = mask(row["output"]) if row["output"] != "-" else set()
        allocation = mask(row["allocation"])
        require((row["fmt"], row["visible"], row["requested"], int(row["effective"])) ==
                (fmt, visible, n, budget) and int(row["samples"]) > 0 and row["cmp"] == "PASS"
                and len(allocation) == budget and workers <= main <= allocation <= mask(visible)
                and len({cpu % 96 for cpu in main}) == len(main) == width
                and len(workers) == int(row["targets"]) == targets, f"Unexpected placement for {case}")
        hashes.add(row["compressed_sha256"])
    require(len(hashes) == 1 and len(hashes.pop()) == 64, "Non-deterministic text compression")
    for (scenario, label, n), sample in sorted(by_case.items()):
        times = sorted(float(x["wall_s"]) for x in sample)
        gaps = [abs(int(x["node0"]) - int(x["node1"])) / (int(x["node0"]) + int(x["node1"])) for x in sample]
        yield dict(scenario=scenario, requested=n, build=label, rounds=len(times),
                   median_s=f"{median(times):.6f}", p90_s=f"{times[(9 * len(times) - 1) // 10]:.6f}",
                   imbalance_pct=f"{100 * median(gaps):.3f}",
                   median_involuntary=f"{median(int(x['involuntary']) for x in sample):.1f}")


def verify(root, package, write=False):
    spec = BENCH["load"](root / "spread.json")
    require(spec["packages"]["dev"] == package and spec["packages"]["inherited"]["binary"] != package["binary"]
            and all(spec["packages"]["inherited"][k] == package[k] for k in ("launcher", "helper")),
            "Wrong compression builds")
    require(all(spec.get(k) == v for k, v in protocol().items())
            and spec["clock_ticks"] > 0, "Changed spread protocol")
    rows, masks = tsv(root / "spread-runs.tsv"), tsv(root / "spread-placement.tsv")
    summary = list(summaries(spec, rows, masks))
    path = root / "spread-summary.tsv"
    if write:
        BENCH["write_table"](path, summary)
    require(tsv(path) == [{k: str(v) for k, v in row.items()} for row in summary], "Changed spread summary")
    print(f"Verified {len(rows)} compression runs and {len(masks)} live CPU mask checks.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "candidate", "data", "receipt", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--rounds", type=int, default=24)
    args = p.parse_args()
    args.scratch = Path("/dev/shm")
    args.size = "small"
    require(os.sched_getaffinity(0) == mask(HOST) and 0 < args.rounds <= 1000 and args.rounds % 4 == 0,
            "Use the full server and a positive multiple of four rounds")
    receipt = BENCH["load"](args.receipt)
    BENCH["validate_data"](args.data, receipt, args.size)
    exes = {"dev": args.candidate.resolve(), "inherited": args.control.resolve()}
    spec = dict(protocol(), packages={k: BENCH["package"](v) for k, v in exes.items()},
                clock_ticks=os.sysconf("SC_CLK_TCK"), rounds=args.rounds)
    (args.output / "private").mkdir(parents=True)
    BENCH["save"](args.output / "spread.json", spec)
    placements = []
    for fmt in ("vcf", "gzvcf"):
        for case in MASKS:
            print("Checking masks", fmt, case, flush=True)
            placements.append(observe(args, fmt, case))
    BENCH["write_table"](args.output / "spread-placement.tsv", placements)
    with (args.output / "spread-runs.tsv").open("x") as out:
        for i, (scenario, rep, n, label) in enumerate(schedule(args.rounds), 1):
            points = []
            row = BENCH["run_one"](args, spec, i, label, exes[label], scenario, "compressed", rep, n,
                                   probe=lambda: points.append(counters()))
            for name, a, b in zip(("node0", "node1", "involuntary"), *points):
                row[name] = b - a
            if i == 1:
                writer = csv.DictWriter(out, list(row), delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
            print(i, scenario, rep, n, label, row["wall_s"], "PASS", flush=True)
    BENCH["validate_data"](args.data, receipt, args.size)
    require(spec["packages"] == {k: BENCH["package"](v) for k, v in exes.items()}, "Binary changed")
    verify(args.output, spec["packages"]["dev"], write=True)


if __name__ == "__main__":
    main()
