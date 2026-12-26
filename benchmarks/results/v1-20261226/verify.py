#!/usr/bin/env python3
"""Offline check of the EPYC v1 development round. No data files needed."""
import json
from pathlib import Path
import runpy
from statistics import median

ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parents[1]
matrix = runpy.run_path(str(BENCH / "run-v1-matrix.py"))
read, require, sha = (matrix[k] for k in ("read", "require", "sha"))
high = ["auto", "64", "96", "128", "192"]
full = matrix["THREADS"].split(",")


def manifest(folder):
    return json.loads((folder / "manifest.json").read_text())


def verify():
    binaries = manifest(ROOT / "counts")["binaries"]
    require(binaries["candidate"] != binaries["control"], "Identical executables")
    runs = comparisons = 0
    for name in ("counts", "stats", "whole", "high-counts", "high-stats"):
        folder = ROOT / name
        meta = manifest(folder)
        case = name.removeprefix("high-")
        require(meta["binaries"] == binaries and meta["case"] == case
                and meta["affinity"] == list(range(192))
                and meta["threads"] == (full if name in ("counts", "stats") else high)
                and meta["rounds"] == (11 if name.startswith("high-") else 3), "Grid changed")
        matrix["verify"](folder)
        rows = read(folder / "raw.tsv")
        runs += len(rows)
        comparisons += sum(int(r["comparisons"]) for r in rows)
        for r in rows:
            auto = r["threads"] == "auto"
            budget = "192" if case == "whole" and r["variant"] == "candidate" else "96"
            require(r["effective"] == (budget if auto else r["threads"])
                    and r["auto_peers"] == ("1" if auto else "-"), "Unexpected CPU allocation")
        summary = read(folder / "summary.tsv")
        fastest = min(summary[1:], key=lambda r: float(r["candidate_s"]))
        delta = float(summary[0]["candidate_s"]) / float(fastest["candidate_s"]) - 1
        cpu = [median(float(r["user_s"]) + float(r["sys_s"]) for r in rows
                      if r["variant"] == v and r["threads"] == "auto") for v in ("control", "candidate")]
        print(f"{name} default vs best manual ({fastest['threads']}): {delta:+.2%}, "
              f"default CPU-seconds {cpu[0]:.3f} -> {cpu[1]:.3f}")
    print(f"{runs} timed runs, {comparisons} cmp checks")
    candidate = binaries["candidate"]
    for name in ("original", "budgets", "subset", "recode"):
        check = runpy.run_path(str(BENCH / f"check-v1-{name}.py"))["verify"]
        if name == "original":
            check(ROOT / name)
        else:
            check(ROOT / (name + ".tsv"), candidate)
    chart = runpy.run_path(str(BENCH / "plot-v1.py"))
    data = json.dumps(chart["read_archive"](ROOT), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    require(chart["PAGE"].replace("@@DATA@@", data.replace("<", r"\u003c"))
            == (ROOT / "report.html").read_text(), "Plot does not match the measurements")
    print("Interactive report matches the measured data")


if __name__ == "__main__":
    verify()
