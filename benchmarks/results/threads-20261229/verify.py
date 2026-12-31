#!/usr/bin/env python3
"""Recompute the EPYC thread study, including both placement and timing checks."""
import argparse
import runpy
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parents[1]
plot = runpy.run_path(str(BENCH / "plot-thread-stability.py"))
runner = plot["BENCH"]
tsv, load, sha, require = (runner[k] for k in ("tsv", "load", "sha", "require"))


def check_hashes(manifest, parent):
    files = {}
    for line in manifest.read_text().splitlines():
        digest, path = line.split("  ", 1)
        require(path not in files and (parent / path).resolve().is_relative_to(parent),
                f"Invalid hash entry {path}")
        require(sha(parent / path) == digest, f"Changed file {path}")
        files[path] = digest
    return files


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check-source", action="store_true", help="Also compare runtime sources")
    p.add_argument("--strict", action="store_true", help="Fail on all 5%% screening flags, including 192 CPUs")
    args = p.parse_args()
    files = check_hashes(ROOT / "SHA256SUMS", ROOT)
    require(set(files) == {str(f.relative_to(ROOT)) for f in ROOT.rglob("*")
                           if f.is_file() and f.name != "SHA256SUMS" and "__pycache__" not in f.parts},
            "Incomplete hash manifest")
    if args.check_source:
        # The follow-up changes three runtime files and one regression test.
        # Verify both revisions without touching the working tree.
        latest = ROOT.with_name("count-startup-20261231")
        gate = BENCH.parent / "src/reader_gate.h"
        prior_gate = next(line.split("  ", 1)[0] for line in
                          (ROOT / "source.sha256").read_text().splitlines()
                          if line.endswith("  src/reader_gate.h"))
        if (latest / "startup.patch").exists() and sha(gate) != prior_gate:
            runpy.run_path(str(BENCH / "check-count-startup.py"))["check_sources"](
                ROOT, latest, BENCH.parent)
        else:
            check_hashes(ROOT / "source.sha256", BENCH.parent)
            if (latest / "prior-gate.sha256").exists():
                check_hashes(latest / "prior-gate.sha256", BENCH.parent)
    build = load(ROOT / "build.json")
    require(build["release"] == load(runner["RELEASE"] / "build.json")["package"],
            "Wrong reference package")
    groups = list(plot["read_groups"](ROOT))
    require((ROOT / "report.html").read_text() == plot["render"](ROOT, groups), "Changed HTML report")
    require(tsv(ROOT / "rechecks.tsv") == list(plot["matched_rechecks"](ROOT, groups)),
            "Incomplete follow-up coverage")
    sharing = tsv(ROOT / "sharing.tsv")
    dispatch = runpy.run_path(str(BENCH / "check-thread-sharing.py"))
    dispatch["verify"](sharing)
    dispatch["verify_ranges"](tsv(ROOT / "range-bursts.tsv"), 41)
    require(len(sharing) == build["sharing_jobs"], "Changed sharing coverage")
    placement = tsv(ROOT / "bcf-placement.tsv")
    text_rows = tsv(ROOT / "text-placement.tsv")
    text_stats = runpy.run_path(str(BENCH / "check-text-placement.py"))["verify"](
        text_rows, build["package"]["binary"], 13)
    require(text_stats == tsv(ROOT / "text-placement-summary.tsv"), "Changed NUMA timing summary")
    runpy.run_path(str(BENCH / "check-bcf-placement.py"))["verify"](
        placement, build["package"]["binary"])
    require({r["compressed_sha256"] for r in placement} ==
            {r["compressed_sha256"] for r in tsv(ROOT / "compressed-small/runs.tsv")
             if r["scenario"] == "bcf" and r["build"] == "dev"},
            "Restricted CPU placements changed BCF output")
    spread = load(ROOT / "spread.json")
    require(spread["rounds"] == 24 and build["spread_control"] == spread["packages"]["inherited"]
            and build["spread_patch"] == sha(ROOT / "compression-control.patch"),
            "Different text compression control")
    runpy.run_path(str(BENCH / "check-compression-spread.py"))["verify"](ROOT, build["package"])
    runpy.run_path(str(BENCH / "check-count-windows.py"))["verify"](ROOT, build["package"])
    require({r["compressed_sha256"] for r in tsv(ROOT / "spread-runs.tsv")} ==
            {r["compressed_sha256"] for r in tsv(ROOT / "compressed-small/runs.tsv")
             if r["scenario"] != "bcf" and r["build"] == "dev"},
            "Restricted CPU placements changed text output")
    sweeps = {m.parent.name for m in ROOT.glob("*/manifest.json") if m.parent.name != "multistat"}
    require(sorted(sweeps) == build["sweeps"], "Changed timing coverage")
    windows = {}
    for row in tsv(ROOT / "timing-windows.tsv"):
        k = (row["batch"], row["scenario"], row["task"])
        require(k not in windows and datetime.fromisoformat(row["start"]) <=
                datetime.fromisoformat(row["end"]), "Invalid timing window")
        windows[k] = (int(row["first_id"]), int(row["last_id"]))
    for row in tsv(ROOT / "background-intervals.tsv"):
        require(0 <= float(row["nice_pct"]) <= 100 and abs(
            float(row["nice_pct"]) * 1.92 - float(row["mean_nice_cpus"])) <= .0051,
            "Bad system CPU average")
    for row in tsv(ROOT / "background-minutes.tsv"):
        require(int(row["samples"]) > 0 and 0 <= float(row["min_nice_cpus"]) <=
                float(row["mean_nice_cpus"]) <= float(row["max_nice_cpus"]),
                "Bad minute CPU average")
    reviews = []
    require(load(ROOT / "short-counts.json")["rounds"] == 71, "Incomplete short-count coverage")
    runpy.run_path(str(BENCH / "check-short-counts.py"))["verify"](ROOT, build["package"])
    locality = load(ROOT / "locality.json")
    prefixes = load(ROOT / "short-counts.json")["prefixes"]
    locks = runner["reference_hashes"]()["small"]
    require(locality["rounds"] == 31 and
            all(locality["prefixes"][n] == prefixes[n] for n in ("25000", "150000")) and
            locality["prefixes"]["230000"] == {k: locks[k] for k in ("data.vcf", "vcf-counts.tsv")},
            "Changed locality grid or prefixes")
    runpy.run_path(str(BENCH / "check-count-locality.py"))["verify"](ROOT, build["package"])
    for row in tsv(ROOT / "locality-summary.tsv"):
        if row["best_lower"] != "-" and float(row["vs_lower_pct"]) > 5:
            reviews.append(("locality", row["size"], row["requested"], row["vs_lower_pct"]))
        if row["requested"] == "auto" and float(row["vs_96_pct"]) < -5:
            reviews.append(("locality", row["size"], "vs 96", row["vs_96_pct"]))
    for row in tsv(ROOT / "short-summary.tsv"):
        if row["best_lower"] != "-" and float(row["vs_lower_pct"]) > 5:
            reviews.append(("short-counts", row["size"], row["requested"], row["vs_lower_pct"]))
        if row["requested"] == "auto" and float(row["vs_96_pct"]) < -5:
            reviews.append(("short-counts", row["size"], "vs 96", row["vs_96_pct"]))
    require(load(ROOT / "count-pairs.json")["rounds"] == 120, "Incomplete short-count rechecks")
    runpy.run_path(str(BENCH / "check-count-pairs.py"))["verify"](ROOT, build["package"])
    for row in tsv(ROOT / "count-pair-summary.tsv"):
        change = float(row["change_pct"])
        if change > 5 or (row["target"] == "auto" and row["baseline"] == "96" and change < -5):
            reviews.append(("count-pairs", row["size"], row["target"], row["baseline"], change))
    # Rendering recomputes both controls directly from their paired rows.
    first = load(ROOT / "repeatability.json")
    follow = load(ROOT / "repeat-confirm/repeatability.json")
    require(first["rounds"] == 12 and first == dict(follow, utc=first["utc"])
            and datetime.fromisoformat(first["utc"]) < datetime.fromisoformat(follow["utc"])
            and sha(ROOT / "repeatability.tsv") != sha(ROOT / "repeat-confirm/repeatability.tsv"),
            "Expected two distinct runs of the same repeatability study")
    for label, folder in (("repeatability", ROOT), ("repeat-confirm", ROOT / "repeat-confirm")):
        for row in tsv(folder / "repeat-summary.tsv"):
            change = float(row["vs_manual_pct"])
            if abs(change) > 5:
                reviews.append((label, row["size"], row["scenario"], row["task"], change))
    total = warmup = paired = 0
    manual = []
    for name in sorted(sweeps):
        folder = ROOT / name
        require(load(folder / "manifest.json")["packages"]["dev"] == build["package"],
                f"Different development binary in {name}")
        rows = tsv(folder / "runs.tsv")
        total += len(rows)
        warmup += sum(r["repeat"] == "0" for r in rows)
        for r in tsv(folder / "pairs.tsv"):
            if r["build"] == "dev":
                require(r["same_plan"] == "1", f"Plan differs or matching budget missing in {name}")
                paired += 1
        times = defaultdict(list)
        batches = defaultdict(list)
        for r in rows:
            batches[name, r["scenario"], r["task"]].append(int(r["id"]))
            if r["build"] == "dev" and r["repeat"] != "0":
                times[r["scenario"], r["task"], r["requested"]].append(float(r["wall_s"]))
        for k, ids in batches.items():
            require(windows.pop(k, None) == (ids[0], ids[-1]) and
                    ids == list(range(ids[0], ids[-1] + 1)), "Incomplete timing window")
        for r in tsv(folder / "summary.tsv"):
            if r["build"] != "dev" or r["best_lower"] == "-":
                continue
            scenario, task, n = r["scenario"], r["task"], r["requested"]
            wall = median(times[scenario, task, n])
            best = median(times[scenario, task, r["best_lower"]])
            change = (wall / best - 1) * 100
            if wall > best * 1.05:
                reviews.append((name, scenario, n, round(change, 3)))
            if n != "auto":
                manual.append((change, n))
            else:
                # Also flag a substantially *faster* default with identical
                # resources. Comparing only to the fastest manual run hides it.
                match = median(times[scenario, task, r["effective"]])
                if wall < match * 0.95:
                    reviews.append((name, scenario, "same budget", round((wall / match - 1) * 100, 3)))
    require(not windows, "Unexpected timing windows")
    multi = ROOT / "multistat"
    spec = load(multi / "manifest.json")
    require(spec["binaries"]["candidate"] == build["package"]["launcher"],
            "Changed multistat launcher")
    multi_rows = tsv(multi / "raw.tsv")
    plans = defaultdict(dict)
    for row in multi_rows:
        if row["threads"] in {"auto", "96"}:
            k = (row["source"], row["round"])
            plans[k][row["threads"]] = tuple(row[f] for f in (
                "effective", "backend", "readers", "compute", "shards", "mask", "cache_groups"))
    require(len(plans) == 4 * spec["rounds"] and
            all(group.get("auto") == group.get("96") for group in plans.values()),
            "Missing or different auto and 96-thread multistat plans")
    groups = defaultdict(dict)
    for r in tsv(multi / "summary.tsv"):
        source, n = r["case"].rsplit("-", 1)
        groups[source][n] = float(r["median_ms"])
    for source, med in groups.items():
        for n, ms in med.items():
            prior = [v for k, v in med.items() if k != "auto" and (n == "auto" or int(k) < int(n))]
            if prior and n != "auto":
                manual.append(((ms / min(prior) - 1) * 100, n))
            if prior and ms > min(prior) * 1.05:
                reviews.append(("multistat", source, n, round((ms / min(prior) - 1) * 100, 3)))
            if n == "auto" and ms < med["96"] * .95:
                reviews.append(("multistat", source, "same budget", round((ms / med["96"] - 1) * 100, 3)))
    print(f"Verified {total} outputs ({warmup} warm-ups), {paired} matching development plans.")
    print(f"Verified {len(text_rows)} text-to-VCF outputs with three CPU layouts.")
    print(f"Verified {len(plans)} multistat plan pairs, "
          f"{sum(int(r['comparisons']) for r in multi_rows)} output hashes, {len(sharing)} shared jobs.")
    print(f"Manual comparisons: {len(manual)}, maximum increase {max(manual)[0]:.3f}%, "
          f"above 5%: {sum(change > 5 for change, _ in manual)}.")
    print(f"Timing rows for review: {len(reviews)}")
    for entry in reviews:
        print("REVIEW", *entry)
    require(not args.strict or not reviews, "Review flagged medians before accepting performance")


if __name__ == "__main__":
    main()
