#!/usr/bin/env python3
"""Verify the final count sweeps, cross-build trials and reader reservation tests."""
import argparse
from datetime import datetime
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent
PREVIOUS = ROOT.with_name("threads-20261229")
BENCH = ROOT.parents[1]
STARTUP = runpy.run_path(str(BENCH / "check-count-startup.py"))
DRIVER = STARTUP["BENCH"]
load, require, tsv, sha = (DRIVER[k] for k in ("load", "require", "tsv", "sha"))


def check_hashes():
    expected = {str(f.relative_to(ROOT)) for f in ROOT.rglob("*")
                if f.is_file() and f.name != "SHA256SUMS" and "__pycache__" not in f.parts}
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        require(name in expected and (ROOT / name).resolve().is_relative_to(ROOT)
                and sha(ROOT / name) == digest, "Invalid hash for " + name)
        expected.remove(name)
    require(not expected, f"Files missing from SHA256SUMS: {expected}")


def check_collector():
    # Reconstruct the exact collector from before the compatibility fix.
    with tempfile.TemporaryDirectory() as scratch:
        folder = Path(scratch) / "benchmarks"
        folder.mkdir()
        runner = folder / "check-count-startup.py"
        shutil.copyfile(BENCH / runner.name, runner)
        subprocess.run(["git", "apply", "--reverse", "--unidiff-zero", "--whitespace=error",
                        ROOT / "validator.patch"], cwd=scratch, check=True)
        require(sha(runner) == load(ROOT / "startup.json")["comparison"],
                "Cannot reconstruct the original collector")


def check_sweep(name, package, details):
    folder = ROOT / name
    info = load(folder / "manifest.json")
    DRIVER["summarize"](folder)
    require(info["packages"] == {"dev": package}, "Unexpected binary in " + name)
    if name.startswith("counts-"):
        old = load(PREVIOUS / name / "manifest.json")
        for field in ("size", "scenarios", "tasks", "budgets", "rounds", "low_rounds", "seed"):
            require(info[field] == old[field], "Changed count sweep " + name)
    elif name.startswith("recode-"):
        require(info["tasks"] == ["recode", "compressed"] and info["budgets"] == ["auto", "96"]
                and info["size"] == name.split("-")[1] and set(info["scenarios"]) == set(DRIVER["FORMATS"]),
                "Changed recode smoke test")
    elif name == "verify-indexed":
        require(info["size"] == "full" and info["tasks"] == ["counts"] and info["scenarios"] == ["indexed"]
                and info["budgets"] == ["auto", "96", "128", "192"] and info["rounds"] == 63,
                "Changed 96/128 CPU recheck")
    elif name == "verify-small":
        require(info["size"] == "small" and info["tasks"] == ["counts"] and info["scenarios"] == ["plain"]
                and info["budgets"] == ["auto", "64", "96", "128", "192"] and info["rounds"] == 121,
                "Changed short count recheck")
    elif name == "verify-bcf":
        require(info["size"] == "medium" and info["tasks"] == ["compressed"] and info["scenarios"] == ["bcf"]
                and info["budgets"] == ["auto", "96"] and info["rounds"] == 15,
                "Changed BCF recheck")
    elif name == "bcf-budget":
        require(info["size"] == "full" and info["tasks"] == ["counts"] and info["scenarios"] == ["bcf"]
                and info["budgets"] == ["auto", "96"] and info["rounds"] == 63,
                "Changed BCF auto/96 count check")
    else:
        raise RuntimeError("Unknown validation sweep " + name)
    rows = tsv(folder / "runs.tsv")
    for row in rows:
        d = details.pop((name, row["id"]))
        where = f"{name} row {row['id']}"
        startup = (row["task"] == "counts" and row["scenario"] in STARTUP["SCENARIOS"]
                   and row["size"] == "full" and row["requested"] in STARTUP["BUDGETS"])
        require(d["startup_cpus"] == ("192" if startup else "0") and d["skips"] == "0"
                and datetime.fromisoformat(d["start"]) <= datetime.fromisoformat(d["end"]),
                "Unexpected reader placement at " + where)
        if startup:
            require(row["mask"] == "0-191" and row["readers"] == row["effective"] == "192",
                    "Incomplete count plan at " + where)
    if "compressed" in info["tasks"]:
        size = info["size"]
        old = tsv(PREVIOUS / ("compressed-" + size) / "runs.tsv")
        for scenario in info["scenarios"]:
            def compressed(table):
                return {r["compressed_sha256"] for r in table if r["task"] == "compressed"
                        and r["scenario"] == scenario and r["build"] == "dev"}
            require(compressed(rows) == compressed(old), "Compressed output differs " + scenario)
    pairs = tsv(folder / "pairs.tsv")
    require(all(r["same_plan"] == "1" for r in pairs), "Different plans at matched budget")
    return len(rows), len(pairs)


def flags_for(name):
    rows = tsv(ROOT / name / "summary.tsv")
    by_budget = {(r["task"], r["scenario"], r["requested"]): float(r["median_s"]) for r in rows}
    for r in rows:
        lower = r["best_lower"]
        if lower != "-" and float(r["vs_lower_pct"]) > 5:
            yield r, lower, float(r["vs_lower_pct"])
        if r["requested"] == "auto":
            base = by_budget[r["task"], r["scenario"], r["effective"]]
            gap = 100 * (float(r["median_s"]) / base - 1)
            if gap < -5 or (gap > 5 and lower != r["effective"]):
                yield r, r["effective"], gap


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check-source", action="store_true")
    p.add_argument("--strict", action="store_true", help="Fail on any median above 5%%, including 192 CPUs")
    args = p.parse_args()
    check_hashes()
    old = load(PREVIOUS / "build.json")
    build = load(ROOT / "build.json")
    require(build["base"] == old["base"] and build["version"] == old["version"]
            and build["previous"] == old["package"] and build["patch"] == sha(ROOT / "startup.patch")
            and build["previous_source"] == sha(PREVIOUS / "source.sha256")
            and build["earlier_manifest"] == sha(PREVIOUS / "SHA256SUMS"),
            "Inconsistent main study reference")
    if args.check_source:
        STARTUP["check_sources"](PREVIOUS, ROOT, BENCH.parent)
        check_collector()
    require(build["native_tests"] == old["native_tests"] and build["shellcheck"] == "PASS"
            and build["extra_regressions"] == old["extra_regressions"], "Changed QA coverage")
    package = build["package"]
    cultivar = runpy.run_path(str(BENCH / "check-cultivar-counts.py"))
    cultivar["verify"](tsv(ROOT / "cultivar-counts.tsv"), package["binary"])
    print("Verified two independent full count checks, excluded from performance data.")
    STARTUP["verify"](ROOT, old["package"], package)
    require(load(ROOT / "startup.json")["rounds"] == 48, "Changed trial count")
    arrivals = STARTUP["verify_arrivals"](ROOT, package["binary"])
    sweeps = sorted(m.parent.name for m in ROOT.glob("*/manifest.json"))
    require(sweeps == build["sweeps"] and {"counts-small", "counts-medium", "counts-full",
            "counts-high-full", "recode-medium", "recode-full", "verify-indexed",
            "verify-small", "verify-bcf", "bcf-budget"} <= set(sweeps),
            "Missing validation")
    placement = tsv(ROOT / "placement.tsv")
    details = {(d["batch"], d["id"]): d for d in placement}
    require(len(placement) == len(details), "Duplicate placement log")
    trials = len(tsv(ROOT / "startup-runs.tsv")) + arrivals * 2
    pairs = 0
    flags = []
    for name in sweeps:
        n, m = check_sweep(name, package, details)
        trials += n
        pairs += m
        for row, other, pct in flags_for(name):
            flags.append(f"{name} {row['scenario']} {row['task']} "
                         f"{row['requested']} vs {other} {pct:+.3f}%")
    require(not details, "Unmatched placement records")
    render = runpy.run_path(str(BENCH / "plot-count-startup.py"))["render"]
    require((ROOT / "report.html").read_text() == render(ROOT), "Changed offline report")
    print(f"Verified {trials} outputs, {pairs} matched plans, {arrivals} late arrivals.")
    print(f"Screening flags above 5% (including 192 CPUs and single trials): {len(flags)}")
    for item in flags:
        print("Review", item)
    if args.strict and flags:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
