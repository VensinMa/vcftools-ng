#!/usr/bin/env python3
"""Check the dispatch evidence, no private data files or executables required."""
from pathlib import Path
import json
import runpy

ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parents[1]
runner = runpy.run_path(str(BENCH / "run-dispatch.py"))
matrix = runpy.run_path(str(BENCH / "run-v1-matrix.py"))
require, read, sha = (runner[k] for k in ("require", "read", "sha"))
BUILD = "aef302cb5088d25fb873c50d314a2b938d56ed5bd9006947fbba84cd387fa2ff"
PRECEDING = "503af9a9f0cbc02c1f99a69829db52afa218cc33cc2ccdb406116f342ab58a7d"
INITIAL = "c8bf831f940e2f79a8305881c693688e6e2bcee88ac7547cb186d64bf4ff2f7c"
INTEGRATED = "e4a4d5f2a34932400612c679575e5acaf36c6e78e32ef315c76e54ec2e51d6a5"
V1 = BENCH / "results/v1-20261226"
ROUNDS = dict(sustained=5, pressure=5, concurrent=5, reads=3, stability=11)


def validate_schedule(folder, suite, meta):
    expected = []
    for rnd in range(meta["rounds"]):
        cases = list(enumerate(runner["plan"](suite)))
        for index, name in cases[::1 if rnd % 2 == 0 else -1]:
            for variant in runner["variants"](suite)[::1 if (index + rnd) % 2 == 0 else -1]:
                for job in range(len(meta["plan"][name]["inputs"])):
                    expected.append((name, variant, rnd + 1, job + 1))
    rows = read(folder / "raw.tsv")
    actual = [(r["case"], r["variant"], int(r["round"]), int(r["job"])) for r in rows]
    require(actual == expected, f"Changed order in {suite}")
    for r in rows:
        fixed = r["threads"] != "auto"
        if r["variant"] == "candidate":
            if fixed:
                require(int(r["explicit"]) >= 1, "Missing explicit membership")
            else:
                require(int(r["group"]) == int(r["explicit"]) + int(r["peers"]),
                        "Inconsistent group counters")
        if suite in ("reads", "stability"):
            require(r["effective"] == (r["threads"] if fixed else "96"),
                    "Unexpected single-job ceiling")
            if r["variant"] == "candidate":
                # Restricted to cross-socket physical-core jobs on this host.
                groups = {64: 8, 96: 12}.get(int(r["effective"]), 0)
                require(int(r["cache_groups"]) == groups, "Unexpected cache group count")
        if suite == "pressure" and not fixed and r["variant"] == "candidate":
            require(int(r["effective"]) >= 4, "Starved automatic job")
    if suite == "concurrent":
        for b in read(folder / "batches.tsv"):
            case = b["case"]
            if b["variant"] != "candidate" or "-manual-" not in case or "-late-" in case:
                continue
            require(b["startup_physical"] == "96" and b["repeated_physical"] == "0",
                    f"Explicit budgets overlap for {case}")


def verify():
    previous = json.loads((V1 / "stats/manifest.json").read_text())["binaries"]["candidate"]
    runpy.run_path(str(BENCH / "check-v1-original.py"))["verify"](V1 / "original")
    runner["regions"]["verify"](ROOT / "chromosomes")
    binaries = dict(v1=previous, integrated=INTEGRATED, candidate=BUILD)
    require(len(set(binaries.values())) == 3, "Identical controls")
    total = batches = 0
    for suite, rounds in ROUNDS.items():
        folder = ROOT / suite
        meta, nb, nr = runner["verify"](folder)
        require(meta["suite"] == suite and meta["rounds"] == rounds and
                meta["binaries"] == {k: binaries[k] for k in runner["variants"](suite)},
                f"Unexpected control or grid for {suite}")
        validate_schedule(folder, suite, meta)
        total += nr
        batches += nb
    print(f"Dispatch: {batches} batches, {total} processes, {total*5} output comparisons")

    paired = {key: binaries[key] for key in ("integrated", "candidate")}
    for script, label, rounds in (("confirm-dispatch", "confirm", 15), ("run-dispatch-mixed", "mixed", 5)):
        folder = ROOT / label
        require(json.loads((folder / "manifest.json").read_text())["rounds"] == rounds,
                f"Incomplete {label} measurements")
        runpy.run_path(str(BENCH / (script + ".py")))["verify"](folder, paired)

    runpy.run_path(str(BENCH / "compare-dispatch-placement.py"))["verify"](
        ROOT / "placement", dict(initial=INITIAL, candidate=BUILD))
    extra = ROOT / "stability-repeat"
    repeat, _, _ = runner["verify"](extra)
    original = json.loads((ROOT / "stability/manifest.json").read_text())
    require(repeat["suite"] == "stability" and repeat["rounds"] == 11
            and repeat["binaries"] == {"candidate": BUILD} and original["utc"] != repeat["utc"]
            and (extra / "raw.tsv").read_bytes() != (ROOT / "stability/raw.tsv").read_bytes(),
            "High-thread follow-up is not independent")
    validate_schedule(extra, "stability", repeat)
    runpy.run_path(str(BENCH / "compare-dispatch-defaults.py"))["verify"](ROOT / "defaults", BUILD)
    runpy.run_path(str(BENCH / "compare-dispatch-arrivals.py"))["verify"](ROOT / "arrivals", paired)
    runpy.run_path(str(BENCH / "compare-dispatch-arrivals.py"))["verify"](
        ROOT / "siblings", dict(preceding=PRECEDING, candidate=BUILD))
    totals = [read(ROOT / suite / "batches.tsv") for suite in (
        *ROUNDS, "confirm", "mixed", "placement", "stability-repeat", "defaults", "arrivals", "siblings")]
    nb = sum(map(len, totals))
    nr = sum(int(row["processes"]) for suite in totals for row in suite)
    nc = sum(int(row["comparisons"]) for suite in totals for row in suite)
    require((nb, nr, nc) == (3104, 6788, 33660), "Changed dispatch totals")
    print(f"PASS all {nb} batches, {nr} processes and {nc} output checks")
    whole = ROOT / "whole"
    matrix["verify"](whole)
    info = json.loads((whole / "manifest.json").read_text())
    require(info["case"] == "whole" and info["rounds"] == 3 and info["binaries"]["candidate"] == BUILD
            and info["threads"] == ["auto", "64", "96", "128", "192"], "Changed whole-file matrix")
    for task in ("budgets", "subset", "recode"):
        runpy.run_path(str(BENCH / f"check-v1-{task}.py"))["verify"](ROOT / f"{task}.tsv", BUILD)
    runpy.run_path(str(BENCH / "check-dispatch-limits.py"))["verify"](ROOT / "limits.tsv", BUILD)
    runpy.run_path(str(BENCH / "check-dispatch-recovery.py"))["verify"](ROOT / "recovery.tsv", BUILD)
    runpy.run_path(str(BENCH / "check-dispatch-stress.py"))["verify"](ROOT / "stress", binaries)
    chart = runpy.run_path(str(BENCH / "plot-dispatch.py"))
    require(chart["render"](ROOT) == (ROOT / "report.html").read_text(), "Outdated dashboard")
    checks = runner["base"]["read_hashes"](ROOT / "SHA256SUMS")
    present = {str(p.relative_to(ROOT)) for p in ROOT.rglob("*") if p.is_file()
               and "__pycache__" not in p.parts and p != ROOT / "SHA256SUMS"}
    require(present == set(checks) and all(sha(ROOT / k) == v for k, v in checks.items()),
            "Missing, additional or changed evidence")
    print("PASS original references, timing grids, CPU limits, dashboard and manifest")


if __name__ == "__main__":
    verify()
