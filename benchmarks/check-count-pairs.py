#!/usr/bin/env python3
"""Recheck flagged cached count timings with both budgets fixed and order balanced."""
import argparse
import os
from pathlib import Path
import random
import runpy
from statistics import median
import tempfile


LOCAL = runpy.run_path(str(Path(__file__).with_name("check-count-locality.py")))
SHORT, BENCH, require = (LOCAL[name] for name in ("SHORT", "BENCH", "require"))
PLAN = ("mask", "readers", "shards", "cache_node", "count_bands")


def cases(short, locality, package):
    """Retain the original denominator even if a different budget wins the retest."""
    result = {}
    for kind, root, manifest in (("short", short, "short-counts.json"),
                                 ("locality", locality, "locality.json")):
        meta = BENCH["load"](root / manifest)
        require(meta["package"] == package, "Mismatched first pass")
        summaries = BENCH["tsv"](root / (kind + "-summary.tsv"))
        nodes = {}
        if kind == "short":
            for row in BENCH["tsv"](root / "short-runs.tsv"):
                if row["requested"] == "96" and row["repeat"] != "0":
                    nodes.setdefault(row["size"], set()).add(row["cache_node"])
        for row in summaries:
            size, target = row["size"], row["requested"]
            base = row["best_lower"]
            flagged = base != "-" and float(row["vs_lower_pct"]) > 5
            mismatch = target == "auto" and abs(float(row["vs_96_pct"])) > 5
            # Keep one dual-socket control even if the first pass is clean.
            if not (flagged or mismatch or (size == "230000-both" and target == "auto")):
                continue
            count, _, writer = size.partition("-")
            if kind == "short":
                # Recreate the observed cache node when it was consistent.
                writer = next(iter(nodes[size])) if len(nodes[size]) == 1 else "-"
            case = result.setdefault(size, dict(writer=writer, locks=meta["prefixes"][count],
                                                comparisons={}))
            if flagged:
                case["comparisons"][target, base] = row["vs_lower_pct"]
            case["comparisons"]["auto", "96"] = next(x["vs_96_pct"] for x in summaries
                                                      if x["size"] == size and x["requested"] == "auto")
    return result


def schedule(case, rounds):
    yield 0, "-", "-", "96"
    rng = random.Random(729115)
    for repeat in range(1, rounds + 1):
        pairs = list(case["comparisons"])
        rng.shuffle(pairs)
        for target, base in pairs:
            for t in ((target, base) if repeat % 2 else (base, target)):
                yield repeat, target, base, t


def measure(args):
    require(args.rounds > 0 and not args.rounds % 2, "Use a positive, even round count")
    require(os.sched_getaffinity(0) == set(range(192)), "Expected full EPYC CPU set")
    receipt = BENCH["load"](args.receipt)
    BENCH["validate_data"](args.data, receipt, "small")
    package = BENCH["package"](args.candidate)
    tests = cases(args.short, args.locality, package)
    require(tests, "No short-count cases require rechecking")
    private = args.output / "private"
    private.mkdir(parents=True)
    spec = dict(rounds=args.rounds, package=package, pages={})
    rows = []
    for size, case in tests.items():
        print("Rechecking", size, list(case["comparisons"]), flush=True)
        with tempfile.TemporaryDirectory(dir=private) as temp:
            root = Path(temp)
            folder = root / size
            path = folder / "data.vcf"
            require(SHORT["prepare"](args.data / "small", folder, int(size.split("-")[0])) ==
                    case["locks"], "Prefix changed")
            if case["writer"] != "-":
                source = path.rename(root / "prefix.vcf")
                LOCAL["copy_vcf"](source, path, case["writer"])
            require(BENCH["sha"](path) == case["locks"][path.name], "Copy changed")
            spec["pages"][size] = [LOCAL["sample"](path)]
            job = argparse.Namespace(size=size, data=root, output=args.output, scratch=Path("/dev/shm"))
            settings = {"locks": case["locks"], "commands": BENCH["flags"]()}
            for rep, target, base, budget in schedule(case, args.rounds):
                row = BENCH["run_one"](job, settings, len(rows) + 1, "dev", args.candidate,
                                       "plain", "counts", rep, budget)
                rows.append(dict(target=target, baseline=base, **{k: row[k] for k in (
                    "id", "size", "repeat", "requested", "effective", *PLAN, "redirected",
                    "backend", "sites", "kept", "wall_s", "oracle", "cmp")}))
            spec["pages"][size].append(LOCAL["sample"](path))
            require(BENCH["sha"](path) == case["locks"][path.name], "Prefix changed during recheck")
    BENCH["validate_data"](args.data, receipt, "small")
    BENCH["save"](args.output / "count-pairs.json", spec)
    BENCH["write_table"](args.output / "count-pairs.tsv", rows)
    verify(args.output, package, args.short, args.locality, write=True)


def verify(folder, package, short=None, locality=None, write=False):
    spec = BENCH["load"](folder / "count-pairs.json")
    tests = cases(short or folder, locality or folder, package)
    rounds = spec["rounds"]
    require(spec["package"] == package and rounds > 0 and not rounds % 2
            and set(spec["pages"]) == set(tests), "Pair protocol changed")
    rows = BENCH["tsv"](folder / "count-pairs.tsv")
    cursor, summary = 0, []
    for size, case in tests.items():
        count = int(size.split("-")[0])
        pages = spec["pages"][size]
        require(len(pages) == 2 and all(len(p) == LOCAL["SAMPLES"] and set(p) <= set("01")
                                       for p in pages), "Invalid page samples")
        groups = {}
        for rep, target, base, budget in schedule(case, rounds):
            row = rows[cursor]
            cursor += 1
            width = int(row["effective"])
            mask = BENCH["mask"](row["mask"])
            require((row["size"], row["target"], row["baseline"], row["requested"],
                     int(row["repeat"]), int(row["id"])) == (size, target, base, budget, rep, cursor)
                    and int(row["sites"]) == int(row["kept"]) == count and row["cmp"] == "PASS"
                    and row["oracle"] == case["locks"]["vcf-counts.tsv"] and float(row["wall_s"]) > 0
                    and row["backend"] == "fast-counts-plain" and mask <= set(range(192))
                    and 0 < int(row["readers"]) <= len(mask) <= width
                    and (width <= 96 if budget == "auto" else width == int(budget)), f"Pair row {cursor}")
            BENCH["check_count_plan"](row)
            if rep:
                groups.setdefault((target, base), {}).setdefault(budget, []).append(row)
        for (target, base), first in case["comparisons"].items():
            pair = groups[target, base]
            values = [[float(r["wall_s"]) for r in pair[k]] for k in (target, base)]
            a, b = map(median, values)
            ratios = [x / y for x, y in zip(*values)]
            aligned = sum(all(x[k] == y[k] for k in PLAN) for x, y in zip(pair[target], pair[base]))
            summary.append(dict(size=size, writer=case["writer"], n0_before=pages[0].count("0"),
                                n0_after=pages[1].count("0"), target=target, baseline=base,
                                pairs=rounds, same_layout=aligned, original_pct=first,
                                target_ms=f"{a*1000:.3f}", baseline_ms=f"{b*1000:.3f}",
                                change_pct=BENCH["percent"](a, b),
                                paired_pct=BENCH["percent"](median(ratios), 1),
                                target_first_pct=BENCH["percent"](median(ratios[::2]), 1),
                                target_last_pct=BENCH["percent"](median(ratios[1::2]), 1),
                                faster=sum(v < .95 for v in ratios), slower=sum(v > 1.05 for v in ratios)))
    require(len(rows) == cursor, "Unexpected extra pairs")
    target = folder / "count-pair-summary.tsv"
    if write:
        BENCH["write_table"](target, summary)
    require(BENCH["tsv"](target) == [{k: str(v) for k, v in r.items()} for r in summary],
            "Inconsistent count pair summary")
    print(f"Verified {cursor} counts, {len(summary) * rounds} additional pairs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "data", "receipt", "output", "short", "locality"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=120)
    measure(parser.parse_args())
