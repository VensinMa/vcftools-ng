#!/usr/bin/env python3
"""Verify the published EPYC sweeps offline from sanitized data and prior locks."""
import json
from itertools import product
from pathlib import Path
import runpy
from statistics import median
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
scale = runpy.run_path(str(BENCH / "run-scaling.py"))
numa = runpy.run_path(str(BENCH / "run-numa.py"))
server = scale["server"]
read, require, sha = server["read_tsv"], server["require"], server["sha"]
versions = ("control", "candidate")
old = HERE.parent / "selection-20261226"
machine = json.loads((server["DEFAULT"] / "baseline.json").read_text())["machine"]
inputs = server["read_hashes"](server["FIRST"] / "inputs.sha256")
original = (server["FIRST"] / "original.sha256").read_text().split()[0]


def manifest(path):
    return json.loads((path / "manifest.json").read_text())


def locks(path):
    rows = read(path / "sha256.tsv")
    result = {r["name"]: r["sha256"] for r in rows}
    require(len(result) == len(rows), f"Duplicate key in {path}")
    return result


def keys(rows, fields, expected):
    wanted = set(expected)
    for r in rows:
        key = tuple(r[field] for field in fields.split())
        require(key in wanted, f"Unexpected or duplicate key {key}")
        wanted.remove(key)
    require(not wanted, f"Missing keys {sorted(wanted)[:3]}")


def large_sweep():
    path = HERE / "large"
    info = manifest(path)
    bins = info["binaries"]
    lock = locks(path)
    previous = locks(old)
    require(machine == info["machine"] and bins["control"] == previous["candidate"]
            and bins["candidate"] != bins["control"], "Unexpected machine or control")
    for k, value in lock.items():
        if k in versions:
            expected = bins[k]
        elif k.endswith(".py"):
            expected = sha(BENCH / k)
        else:
            expected = previous[k]
        require(value == expected, k)
    require(len(lock) == 15, "Incomplete large input or golden lock")
    rows = read(path / "raw.tsv")
    threads = ("48", "64", "96", "128", "192")
    keys(rows, "threads variant round", product(threads, versions, "12345"))
    for r in rows:
        require(r["cmp"] == "PASS" and r["files"] == "6" and r["backend"] == "indexed-regions"
                and r["samples"] == "17" and r["total"] == "2300000" and r["kept"] == "63776"
                and r["projected_samples"] == "2221324", "Large record count or comparison")
    stability = read(path / "stability.tsv")
    keys(stability, "threads variant", product(threads, versions))
    summary = read(path / "summary.tsv")
    keys(summary, "threads", product(threads))
    for row in summary:
        for variant in versions:
            items = [r for r in rows if r["threads"] == row["threads"] and r["variant"] == variant]
            vals = [float(r["wall_s"]) for r in items]
            mid = median(vals)
            result = next(r for r in stability if r["threads"] == row["threads"] and r["variant"] == variant)
            require(min(vals) == float(result["min_s"]) and max(vals) == float(result["max_s"])
                    and mid == float(result["median_s"]) == float(row[variant + "_median_s"])
                    and round(median(abs(x-mid) for x in vals), 6) == float(result["mad_s"])
                    and round(100*(max(vals)-min(vals))/mid, 2) == float(result["spread_pct"])
                    and round(2300000/mid, 2) == float(result["sites_per_s"]), "Stability statistics")
    return bins, len(rows), 6 * len(rows)


def sweep(name, bins):
    path = HERE / name
    info = manifest(path)
    lock = locks(path)
    require(machine == info["machine"] and all(lock[k] == bins[k] for k in versions)
            and all(lock[k] == inputs[k] for k in ("subset.vcf.gz", "subset.vcf.gz.tbi")),
            f"Host, binaries or input changed in {name}")
    for k in ("run-scaling.py", "server-baseline.py", "run-workstation-matrix.py"):
        require(sha(BENCH / k) == lock[k], k)
    layout = name == "layouts"
    args = SimpleNamespace(cases=["layouts"] if layout else ["ratios", "recode", "mask", "edge"],
                           threads=[48, 64, 96, 128, 192], rounds=5 if layout else 3)
    groups, ref = {}, {}
    rows = read(path / "raw.tsv")
    for row, (r, key, label) in zip(rows, scale["schedule"](args), strict=True):
        case, k, dist, n = key
        variant, mode = label
        values = (*key, *label)
        require(list(map(str, (*values, r))) == [row[f] for f in (scale["FIELDS"] + " round").split()],
                f"Wrong sweep order {values}")
        first = key[:3] not in ref
        count = len(scale["workload"](case)[1])
        ref.setdefault(key[:3], (row["kept"], row["bytes"]))
        require((row["kept"], row["bytes"]) == ref[key[:3]] and int(row["files"]) == count
                and int(row["comparisons"]) == (0 if first else count)
                and row["cmp"] == ("REFERENCE" if first else "PASS")
                and row["total"] == "230000" and row["backend"] == "indexed-regions", str(values))
        if variant == "candidate":
            projected = 0 if case == "recode" and k > 206 else 222690
            require(row["placement"] == mode and int(row["projected_samples"]) == projected
                    and int(row["affinity_cpus"]) == (48 if mode == "auto" else n),
                    f"Wrong policy or projection for {values}")
        groups.setdefault(tuple(map(str, values)), []).append(float(row["wall_s"]))
    summary = read(path / "summary.tsv")
    keys(summary, scale["FIELDS"], groups)
    for row in summary:
        key = tuple(row[f] for f in scale["FIELDS"].split())
        vals = groups[key]
        base = groups[key[:4] + (("candidate" if layout else "control"), "auto")]
        mid = median(vals)
        require(mid == float(row["median_s"]) and min(vals) == float(row["min_s"])
                and max(vals) == float(row["max_s"])
                and round(median(abs(x-mid) for x in vals), 6) == float(row["mad_s"])
                and round(median(base)/mid, 4) == float(row["speedup"]), str(key))
    return len(rows), sum(int(r["comparisons"]) for r in rows)


def crosscheck():
    ratios, layouts = locks(HERE / "ratios"), locks(HERE / "layouts")
    for ext in scale["workload"]("ratios")[1]:
        for k in (104, 309):
            require(ratios[f"ratios-{k}-spread-t64-control-auto-r1.{ext}"] ==
                    layouts[f"layouts-{k}-spread-t48-candidate-auto-r1.{ext}"], "Layout oracle")
        require(ratios[f"ratios-104-spread-t64-control-auto-r1.{ext}"] ==
                ratios[f"edge-104-remove-t64-control-auto-r1.{ext}"], "Complementary selectors")
    rec = HERE / "oracles"
    independent = read(rec / "checks.tsv")
    hashes = manifest(rec)["sha256"]
    require(hashes["original"] == original and hashes["sha256.tsv"] == sha(HERE / "ratios/sha256.tsv")
            and hashes["check-scaling-oracles.py"] == sha(BENCH / "check-scaling-oracles.py"),
            "Original oracle lock")
    keys(independent, "samples option",
         [(str(n), "--counts") for n in (17, 103, 104, 206, 309, 391, 412)] +
         list(product(("104", "309"), ("--freq", "--missing-site", "--site-depth", "--site-mean-depth"))))
    for r in independent:
        require(r["status"] == "PASS" and r["original_sha256"] == r["control_sha256"] ==
                ratios[r["artifact"]], r["artifact"])
    return len(independent)


def numa_sweep(bins):
    path = HERE / "numa"
    info = manifest(path)
    require(info["machine"] == machine and info["candidate"] == bins["candidate"]
            and info["runner"] == sha(BENCH / "run-numa.py")
            and info["paired_lock"] == sha(HERE / "large/sha256.tsv"), "NUMA lock")
    rows = read(path / "raw.tsv")
    keys(rows, "threads layout round", ((str(n), mode, r) for n, mode in numa["JOBS"] for r in "123"))
    for row in rows:
        n, mode = int(row["threads"]), row["layout"]
        mask = numa["expected"](n, mode)
        require(sorted(mask) == info["masks"][f"{n}-{mode}"]
                and all(len(node & mask) == int(row[f"node{i}_cpus"]) for i, node in enumerate(numa["NODES"]))
                and len({c % 96 for c in mask}) == int(row["physical_cores"])
                and int(row["tasks"]) >= 2 and row["total"] == "2300000" and row["kept"] == "63776"
                and row["cmp"] == "PASS" and row["files"] == "6", "NUMA mask or counts")
    summary = read(path / "summary.tsv")
    keys(summary, "threads layout", [(str(n), mode) for n, mode in numa["JOBS"]])
    for row in summary:
        vals = [float(r["wall_s"]) for r in rows if r["threads"] == row["threads"]
                and r["layout"] == row["layout"]]
        require(median(vals) == float(row["median_s"]) and min(vals) == float(row["min_s"])
                and max(vals) == float(row["max_s"]), "Incorrect NUMA summary")
    return len(rows), len(rows) * 6


def grid(bins):
    path = HERE / "grid"
    data = read(path / "checks.tsv")
    info = manifest(path)
    require(info["candidate"] == bins["candidate"] and info["original"] == original
            and info["inputs"] == inputs and read(path / "oracles.tsv") == read(old / "grid/oracles.tsv"),
            "Independent 230k grid failed")
    keys(data, "format case threads",
         ((f, c, str(n)) for f, c, n in product(("gzvcf", "vcf", "bcf"), ("position", "stats"),
                                                 (1, 2, 4, 8, 16, 32, 64, 128)) if (f, c) != ("bcf", "position")))
    for r in data:
        require(r["cmp"] == "PASS" and r["total"] == "230000" and (r["kept"], r["files"]) ==
                (("16", "1") if r["case"] == "position" else ("7505", "5")), "Grid counters")
    return len(data), sum(int(r["files"]) for r in data)


if __name__ == "__main__":
    bins, runs, comparisons = large_sweep()
    for count, checks in [sweep("ratios", bins), sweep("layouts", bins), numa_sweep(bins), grid(bins)]:
        runs += count
        comparisons += checks
    print(f"Verified {runs} runs, {comparisons} file comparisons and {crosscheck()} original SHA-256 checks")
