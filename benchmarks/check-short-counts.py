#!/usr/bin/env python3
"""Measure startup-sensitive plain VCF count jobs using locked 230k prefixes."""
import argparse
import os
from pathlib import Path
import random
import runpy
from statistics import median
import tempfile


SHARING = runpy.run_path(str(Path(__file__).with_name("check-thread-sharing.py")))
BENCH = SHARING["BENCH"]
require = BENCH["require"]
SIZES = (1000, 5000, 10000, 23000, 25000, 50000, 100000, 150000)
BURSTS = (1000, 10000, 23000, 25000, 50000, 150000)


def schedule(rounds):
    rng = random.Random(210865)
    for count in SIZES:
        yield count, 0, "96"
        levels = (1, 2, 4, 8, 12, 16, 24, 32, 40, 48, 56, 64, 80, 128, 192)
        for rep in range(1, rounds + 1):
            pairs = [["auto", "96"] if rep % 2 else ["96", "auto"]]
            pairs.extend([str(t)] for t in levels if count < 50000 or t >= 8)
            rng.shuffle(pairs)
            for pair in pairs:
                for budget in pair:
                    yield count, rep, budget


def prepare(source, target, count):
    # Every record in the locked VCF has exactly one row in the counts oracle.
    target.mkdir()
    for name in ("data.vcf", "vcf-counts.tsv"):
        with (source / name).open("rb") as src, (target / name).open("xb") as dst:
            for line in src:
                dst.write(line)
                if name != "data.vcf" or line.startswith(b"#CHROM\t"):
                    break
            for _ in range(count):
                dst.write(next(src))
    return {f.name: BENCH["sha"](f) for f in sorted(target.iterdir())}


def measure(args):
    require(args.rounds > 0 and os.sched_getaffinity(0) == set(range(192)),
            "Use one or more rounds on the full EPYC allocation")
    require(not any(k.startswith("VCFTOOLS_NG_") for k in os.environ), "Unset tuning overrides")
    receipt = BENCH["load"](args.receipt)
    BENCH["validate_data"](args.data, receipt, "small")
    args.output.mkdir()
    private = args.output / "private"
    private.mkdir()
    package = BENCH["package"](args.candidate)
    spec = dict(rounds=args.rounds, package=package, prefixes={})
    runs, bursts = [], []
    with tempfile.TemporaryDirectory(dir=private) as work:
        root = Path(work)
        for number, (count, rep, budget) in enumerate(schedule(args.rounds), 1):
            if rep == 0:
                print("Checking", count, flush=True)
                digests = prepare(args.data / "small", root / str(count), count)
                spec["prefixes"][str(count)] = digests
                job = argparse.Namespace(size=str(count), data=root, output=args.output, scratch=Path("/dev/shm"))
                settings = {"locks": digests, "commands": BENCH["flags"]()}
            result = BENCH["run_one"](job, settings, number, "dev", args.candidate,
                                      "plain", "counts", rep, budget)
            runs.append({k: result[k] for k in ("id", "size", "repeat", "requested", "effective",
                                                "mask", "backend", "readers", "shards", "local_text",
                                                *BENCH["CACHE_FIELDS"], "redirected", "sites", "kept",
                                                "wall_s", "oracle", "cmp")})
        BENCH["write_table"](args.output / "short-runs.tsv", runs)
        for count in BURSTS:
            for rep in range(1, args.rounds + 1):
                for jobs in (2, 4, 8):
                    rows = SHARING["trial"](args.candidate, root / str(count), jobs,
                                            rep, "burst", plain_counts=True)
                    bursts.extend(dict(size=count, **r) for r in rows)
        BENCH["write_table"](args.output / "short-bursts.tsv", bursts)
    BENCH["validate_data"](args.data, receipt, "small")
    require(package == BENCH["package"](args.candidate), "Package changed")
    BENCH["save"](args.output / "short-counts.json", spec)
    verify(args.output, package, write=True)


def verify(folder, package, write=False):
    spec = BENCH["load"](folder / "short-counts.json")
    rounds, digests = spec["rounds"], spec["prefixes"]
    require(rounds > 0 and spec["package"] == package and set(digests) == set(map(str, SIZES)),
            "Incorrect short-count inputs or package")
    runs = BENCH["tsv"](folder / "short-runs.tsv")
    summary, results = [], {count: {} for count in SIZES}
    sequence = list(schedule(rounds))
    require(len(runs) == len(sequence), "Incomplete short-count timing series")
    for i, (r, (count, rep, budget)) in enumerate(zip(runs, sequence), 1):
        width = int(r["effective"])
        require((int(r["id"]), int(r["size"]), int(r["repeat"]), r["requested"]) ==
                (i, count, rep, budget) and 0 < int(r["readers"]) <= len(SHARING["mask"](r["mask"])) <= width
                and (width == int(budget) if budget != "auto" else width <= 96)
                and int(r["sites"]) == int(r["kept"]) == count and r["cmp"] == "PASS"
                and r["oracle"] == digests[str(count)]["vcf-counts.tsv"] and float(r["wall_s"]) > 0,
                f"Invalid short-count row {i}")
        BENCH["check_count_plan"](r)
        if rep:
            results[count].setdefault(budget, []).append(r)
    for count, budgets in results.items():
        times = {k: median(float(x["wall_s"]) for x in group) for k, group in budgets.items()}
        order = sorted((k for k in times if k != "auto"), key=int)
        ref = budgets["auto"][0]
        for k in ("auto", "96", "128", "192"):
            require(all(all(x[f] == ref[f] for f in ("backend", "readers", "shards", "count_bands"))
                        for x in budgets[k]),
                    f"Inconsistent short-count plan at {count}/{k}")
            if count <= 23000:
                require(all(x["mask"] == ref["mask"] for x in budgets[k]),
                        f"Different initial CPU assignment at {count}/{k}")
        lower = []
        for k in order + ["auto"]:
            best = min(lower, key=times.get) if lower else None
            entry = budgets[k][0]
            summary.append(dict(size=count, requested=k, repeats=rounds, readers=entry["readers"],
                                shards=entry["shards"], median_ms=f"{1000*times[k]:.3f}",
                                best_lower=best or "-", vs_lower_pct=(
                                    f"{100*(times[k]/times[best]-1):.3f}" if best else "-"),
                                vs_96_pct=f"{100*(times[k]/times['96']-1):.3f}"))
            lower.append(k)
    target = folder / "short-summary.tsv"
    if write:
        BENCH["write_table"](target, summary)
    require(BENCH["tsv"](target) == [{k: str(v) for k, v in r.items()} for r in summary],
            "Short-count summary differs from timings")
    bursts = BENCH["tsv"](folder / "short-bursts.tsv")
    i = overlap = shared = groups = 0
    for count in BURSTS:
        for rep in range(1, rounds + 1):
            for jobs in (2, 4, 8):
                masks = []
                for job in range(jobs):
                    r = bursts[i]
                    cpus = SHARING["mask"](r["initial"])
                    require(tuple(int(r[k]) for k in ("size", "repeat", "jobs", "job")) ==
                            (count, rep, jobs, job) and r["requested"] == "auto" and r["cmp"] == "PASS"
                            and 1 <= int(r["peers"]) <= jobs and 0 <= int(r["shared"]) <= len(cpus)
                            and (int(r["peers"]) > 1 or r["shared"] == "0")
                            and 0 < int(r["readers"]) <= len(cpus) == int(r["effective"])
                            and cpus <= set(range(192)), f"Short-count burst row {i}")
                    physical = {cpu % 96 for cpu in cpus}
                    require(len(physical) == len(cpus), "Default count selected both siblings")
                    masks.append(physical)
                    i += 1
                # Masks from two very short jobs can cover different times.
                overlap += sum(map(len, masks)) > len(set.union(*masks))
                shared += any(int(r["shared"]) for r in bursts[i - jobs:i])
                groups += 1
    require(i == len(bursts), "Unexpected extra short-count jobs")
    print(f"Verified {len(runs)} short commands, {i} jobs in {groups} bursts, "
          f"{overlap} bursts with overlapping initial masks, {shared} at placement")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("candidate", "data", "receipt", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--rounds", type=int, default=71)
    measure(parser.parse_args())
