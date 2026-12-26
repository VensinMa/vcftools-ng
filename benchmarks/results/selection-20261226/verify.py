#!/usr/bin/env python3
"""Audit both published selection sweeps offline, without the private VCFs."""
from itertools import product
import json
from pathlib import Path
import runpy
from statistics import median

ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parents[1]
server = runpy.run_path(str(BENCH / "server-baseline.py"))
chart = runpy.run_path(str(BENCH / "plot-selection.py"))
read, sha, require = server["read_tsv"], server["sha"], server["require"]
variants = ("control", "candidate")
tasks = (("gzvcf", "position"), ("gzvcf", "samples"), ("gzvcf", "hwe"),
         ("vcf", "samples"), ("vcf", "hwe"))


def load_json(path):
    return json.loads(path.read_text())


def check_keys(rows, names, expected):
    left = set(expected)
    for row in rows:
        key = tuple(row[k] for k in names.split())
        require(key in left, f"Unexpected or duplicate entry {key}")
        left.remove(key)
    require(not left, f"Missing entries {sorted(left)[:3]}")


def audit(folder):
    info = load_json(folder / "manifest.json")
    require(info["machine"] == load_json(server["DEFAULT"] / "baseline.json")["machine"],
            "Host mismatch")
    locks = read(folder / "sha256.tsv")
    recovery = ROOT.parent / "adaptive-20261226/recovery"
    gold = {r["path"]: r["sha256"] for r in read(recovery / "golden-status.tsv") if r["status"] == "PASS"}
    inputs = {r["asset"]: r["sha256"] for r in read(recovery / "inputs.tsv") if r["status"] == "PASS"}
    for row in locks:
        name, digest = row["name"], row["sha256"]
        if row["kind"] == "binary":
            require(info["binaries"][name] == digest, name)
        elif row["kind"] == "runner":
            require(sha(BENCH / name) == digest, name)
        elif row["kind"] == "golden":
            require(gold[name] == digest, name)
        elif name.endswith(".txt"):
            require(sha(BENCH.parent / name) == digest, name)
        else:
            key = "plain" if name.endswith(".vcf") else "bgzf_index" if name.endswith(".tbi") else "bgzf"
            require(inputs[key] == digest, name)
    require(len(locks) == 20 and len({r["name"] for r in locks}) == 20, "Incomplete lock list")
    bins = info["binaries"]
    chart["load"](folder)
    rows = read(folder / "raw.tsv")
    check_keys(rows, "format case threads round variant",
               ((fmt, case, n, r, v) for (fmt, case), n, r, v in
                product(tasks, ("32", "64", "128"), "123", variants)))
    for row in rows:
        case = row["case"]
        gz = row["format"] == "gzvcf"
        expected = (0, 0)
        if row["variant"] == "candidate" and gz:
            expected = (2221300, 0) if case == "position" else (0, 2221324)
        require((int(row["rejected_positions"]), int(row["projected_samples"])) == expected
                and row["total"] == "2300000"
                and row["kept"] == dict(position="16", samples="63776", hwe="57595")[case]
                and row["backend"] == ("indexed-regions" if gz else "fast-filter-recode-plain")
                and int(row["files"]) == (6 if case == "samples" else 1)
                and int(row["samples"]) == (412 if case == "position" else 17),
                "Incorrect selection count, backend or projection")

    grid = read(folder / "grid/checks.tsv")
    g = load_json(folder / "grid/manifest.json")
    require(g["candidate"] == bins["candidate"] and g["fixture_lock"] == sha(server["FIRST"] / "inputs.sha256")
            and g["original"] == (server["FIRST"] / "original.sha256").read_text().split()[0],
            "Wrong verification binaries or fixtures")
    check_keys(grid, "format case threads",
               ((fmt, case, str(n)) for fmt, case, n in product(
                   ("gzvcf", "vcf", "bcf"), ("position", "stats"), (1, 2, 4, 8, 16, 32, 64, 128))
                if (fmt, case) != ("bcf", "position")))
    for r in grid:
        expected = ("16", "1") if r["case"] == "position" else ("7505", "5")
        require(r["cmp"] == "PASS" and r["total"] == "230000" and (r["kept"], r["files"]) == expected,
                "Wrong 230k check")

    ld = load_json(folder / "density/manifest.json")
    require(ld["binaries"] == bins, "Wrong LD binaries")
    scans = read(folder / "density/runs.tsv")
    starts = ("1000001", "21000001", "43000001")
    budgets = ("24", "31", "32", "48", "64", "128")
    check_keys(scans, "start threads round variant", product(starts, budgets, "123", variants))
    for row in scans:
        ref = ld["regions"][row["start"]]
        require(row["status"] == "PASS" and row["reference"] == "full-decode-cmp" and
                all(ref[k] == row[k] for k in ("sha256", "bytes", "total", "kept", "backend")),
                "Wrong LD reference")
    summary = read(folder / "density/summary.tsv")
    check_keys(summary, "start threads", product(starts, budgets))
    for row in summary:
        for variant in variants:
            vals = [float(r["wall_s"]) for r in scans if r["variant"] == variant
                    and all(r[k] == row[k] for k in ("start", "threads"))]
            require(median(vals) == float(row[variant + "_s"]), "Wrong LD median")

    repeats = read(folder / "recheck/runs.tsv")
    check_keys(repeats, "case round variant", product(("samples", "hwe"), "123456789", variants))
    for r in repeats:
        require(r["cmp"] == "PASS" and r["total"] == "2300000" and r["threads"] == "128"
                and (r["kept"], r["files"]) == (("63776", "6") if r["case"] == "samples" else ("57595", "1")),
                "Wrong plain VCF result")
    for row in read(folder / "recheck/summary.tsv"):
        for variant in variants:
            vals = [float(r["seconds"]) for r in repeats if r["case"] == row["case"] and r["variant"] == variant]
            require(median(vals) == float(row[variant + "_s"]), "Wrong plain VCF median")
    count = sum(int(r["files"]) for r in rows + grid + repeats) + len(scans)
    print(f"{folder.name}: {len(rows + grid + scans + repeats)} runs, {count} file comparisons verified")
    return bins


if __name__ == "__main__":
    first, final = audit(ROOT / "initial"), audit(ROOT)
    require(first["control"] == final["control"] and first["candidate"] != final["candidate"],
            "Unexpected binary pairing")
    require(read(ROOT / "grid/oracles.tsv") == read(ROOT / "initial/grid/oracles.tsv"),
            "Original 230k references have changed")
