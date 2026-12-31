#!/usr/bin/env python3
"""Check cached plain VCF count plans across copies written from either EPYC socket."""
import argparse
import ctypes
import mmap
import os
from pathlib import Path
import random
import runpy
from statistics import median
import tempfile


SHORT = runpy.run_path(str(Path(__file__).with_name("check-short-counts.py")))
BENCH = SHORT["BENCH"]
require = BENCH["require"]
SIZES = (25000, 150000, 230000)
WRITERS = ("0", "1", "both", "mostly0", "mostly1")
LEVELS = ("32", "40", "47", "48", "49", "56", "64", "80", "96", "128", "192", "auto")
SAMPLES = 129


def schedule(rounds):
    rng = random.Random(83105)
    for count in SIZES:
        for writer in WRITERS:
            yield count, writer, 0, "96"
            for rep in range(1, rounds + 1):
                blocks = [["auto", "96"] if rep % 2 else ["96", "auto"]]
                blocks.extend([t] for t in LEVELS if t not in {"auto", "96"})
                rng.shuffle(blocks)
                for block in blocks:
                    for t in block:
                        yield count, writer, rep, t


def copy_vcf(source, target, writer):
    # Change only the CPU of this copy loop. A writer's socket does not
    # determine page placement under memory pressure, so measure it too.
    inherited = os.sched_getaffinity(0)
    first_percent = {"0": 100, "1": 0, "both": 50, "mostly0": 70, "mostly1": 30}
    boundary = source.stat().st_size * first_percent[writer] // 100
    try:
        with source.open("rb") as src, target.open("xb") as dst:
            previous = None
            for block in iter(lambda: src.read(8 << 20), b""):
                node = int(dst.tell() >= boundary)
                if node != previous:
                    os.sched_setaffinity(0, {12 + node * 48})
                    previous = node
                dst.write(block)
    finally:
        os.sched_setaffinity(0, inherited)


def sample(path):
    policy = ctypes.CDLL("libnuma.so.1", use_errno=True).get_mempolicy
    result = []
    with path.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_COPY) as mem:
        for i in range(SAMPLES):
            offset = len(mem) * (2 * i + 1) // (2 * SAMPLES)
            address = ctypes.c_void_p(ctypes.addressof(ctypes.c_char.from_buffer(mem, offset)))
            node = ctypes.c_int(-1)
            if policy(ctypes.byref(node), None, 0, address, 3):  # MPOL_F_NODE | MPOL_F_ADDR
                raise OSError(ctypes.get_errno(), "get_mempolicy")
            result.append(str(node.value))
    return "".join(result)


def measure(args):
    require(args.rounds > 0 and os.sched_getaffinity(0) == set(range(192)), "Expected the full EPYC mask")
    receipt = BENCH["load"](args.receipt)
    BENCH["validate_data"](args.data, receipt, "small")
    private = args.output / "private"
    private.mkdir(parents=True)
    spec = dict(rounds=args.rounds, package=BENCH["package"](args.candidate), prefixes={}, pages={})
    rows = []
    with tempfile.TemporaryDirectory(dir=private) as temp:
        root = Path(temp)
        for i, (count, writer, rep, budget) in enumerate(schedule(args.rounds), 1):
            key = f"{count}-{writer}"
            if rep == 0:
                print("Checking", key, flush=True)
                prefix = root / str(count)
                if not prefix.exists():
                    spec["prefixes"][str(count)] = SHORT["prepare"](args.data / "small", prefix, count)
                folder = root / key
                folder.mkdir()
                path = folder / "data.vcf"
                copy_vcf(prefix / path.name, path, writer)
                (folder / "vcf-counts.tsv").symlink_to((prefix / "vcf-counts.tsv").resolve())
                digests = spec["prefixes"][str(count)]
                require(BENCH["sha"](path) == digests[path.name], "Copy mismatch")
                spec["pages"][key] = [sample(path)]
                job = argparse.Namespace(size=key, data=root, output=args.output, scratch=Path("/dev/shm"))
                settings = {"locks": digests, "commands": BENCH["flags"]()}
            row = BENCH["run_one"](job, settings, i, "dev", args.candidate, "plain", "counts", rep, budget)
            rows.append({k: row[k] for k in ("id", "size", "repeat", "requested", "effective", "mask",
                                              "readers", "shards", *BENCH["CACHE_FIELDS"], "redirected", "backend",
                                              "sites", "kept", "wall_s", "oracle", "cmp")})
            if not i % (1 + args.rounds * len(LEVELS)):
                spec["pages"][key].append(sample(path))
                require(BENCH["sha"](path) == digests[path.name], "Copy changed")
                path.unlink()
    BENCH["validate_data"](args.data, receipt, "small")
    BENCH["save"](args.output / "locality.json", spec)
    BENCH["write_table"](args.output / "locality-runs.tsv", rows)
    verify(args.output, spec["package"], write=True)


def verify(folder, package, write=False):
    spec = BENCH["load"](folder / "locality.json")
    rows = BENCH["tsv"](folder / "locality-runs.tsv")
    rounds = spec["rounds"]
    require(spec["package"] == package and rounds > 0, "Unexpected count locality build or rounds")
    require(len(rows) == len(SIZES) * len(WRITERS) * (1 + rounds * len(LEVELS)), "Incomplete locality test")
    groups = {}
    for i, (row, (count, writer, rep, t)) in enumerate(zip(rows, schedule(rounds)), 1):
        key = f"{count}-{writer}"
        mask = SHORT["SHARING"]["mask"](row["mask"])
        width = int(row["effective"])
        require((int(row["id"]), row["size"], int(row["repeat"]), row["requested"]) == (i, key, rep, t)
                and int(row["sites"]) == int(row["kept"]) == count and row["cmp"] == "PASS"
                and row["oracle"] == spec["prefixes"][str(count)]["vcf-counts.tsv"]
                and 0 < int(row["readers"]) <= len(mask) <= width and mask <= set(range(192))
                and (width == int(t) if t != "auto" else width <= 96)
                and row["backend"] == "fast-counts-plain" and float(row["wall_s"]) > 0,
                f"Incorrect count locality record {i}")
        BENCH["check_count_plan"](row)
        if rep:
            groups.setdefault(key, {}).setdefault(t, []).append(row)
    summary = []
    for key, runs in groups.items():
        pages = spec["pages"][key]
        require(len(pages) == 2 and all(len(x) == SAMPLES and set(x) <= set("01") for x in pages),
                f"Invalid page samples for {key}")
        times = {t: median(float(r["wall_s"]) for r in v) for t, v in runs.items()}
        lower = []
        for t in LEVELS:
            best = min(lower, key=times.get) if lower else None
            plans = {tuple(v[k] for k in ("readers", "shards", *BENCH["CACHE_FIELDS"])) for v in runs[t]}
            summary.append(dict(size=key, requested=t, repeats=rounds, n0_before=pages[0].count("0"),
                                n0_after=pages[1].count("0"), plans=len(plans),
                                cache_node=runs[t][0]["cache_node"] if len(plans) == 1 else "varies",
                                corrected=sum(int(v["redirected"]) > 0 for v in runs[t]),
                                count_bands=runs[t][0]["count_bands"] if len(plans) == 1 else "varies",
                                readers=runs[t][0]["readers"] if len(plans) == 1 else "varies",
                                median_ms=f"{times[t]*1000:.3f}", best_lower=best or "-",
                                vs_lower_pct=BENCH["percent"](times[t], times[best]) if best else "-",
                                vs_96_pct=BENCH["percent"](times[t], times["96"])))
            lower.append(t)
    target = folder / "locality-summary.tsv"
    if write:
        BENCH["write_table"](target, summary)
    else:
        expected = [{k: str(v) for k, v in x.items()} for x in summary]
        require(BENCH["tsv"](target) == expected, "Locality summary changed")
    print(f"Verified {len(rows)} locality commands on {len(groups)} VCF copies.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "data", "receipt", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=31)
    measure(parser.parse_args())
