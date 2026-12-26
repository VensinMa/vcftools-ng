#!/usr/bin/env python3
"""Paired, hash-locked whole-chromosome, whole-file and sample recode benchmarks."""
import argparse
import csv
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import runpy
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
scaling = runpy.run_path(str(HERE / "run-scaling.py"))
server = scaling["server"]
sha, require = scaling["sha"], server["require"]
CHROMS = {"chr1": 820100, "chr3": 463227, "chr7": 371051, "chr23": 365816}
TOTAL = 11230392
KEYS = "case chrom samples dist threads".split()
FIELDS = KEYS + (" round variant wall_s user_s sys_s peak_rss_kib backend input_threads compute_threads "
                 "shards balanced_contigs empty_shards largest_shard shard_cv projected_samples "
                 "total kept files comparisons cmp").split()
UNIFORM = "VCFTOOLS_NG_TEST_UNIFORM"


def grid():
    for chrom in CHROMS:
        for n in (48, 96):
            yield "chrom", chrom, 17, "spread", n
    for k in (206, 207, 227, 247, 268, 288, 309, 310, 329, 330):
        yield "mid", "all", k, "spread", 64
    for dist in ("early", "late"):
        yield "edge", "all", 247, dist, 64
    yield "full", "all", 17, "spread", 96
    yield "counts", "all", 412, "all", 96


def schedule(rounds):
    for r in range(1, rounds + 1):
        for key in (grid() if r % 2 else reversed(list(grid()))):
            for label in (("control", "candidate") if r % 2 else ("candidate", "control")):
                yield key, r, label


def locks():
    large = runpy.run_path(str(HERE / "run-dense-matrix.py"))["definitions"]()["region"]["inputs"]
    small = server["read_hashes"](server["FIRST"] / "inputs.sha256")
    return dict(large, **{k: small[k] for k in ("subset.vcf.gz", "subset.vcf.gz.tbi")})


def summarize(rows):
    groups = {}
    result = []
    for row in rows:
        key = tuple(row[k] for k in KEYS)
        groups.setdefault(key, {}).setdefault(row["variant"], []).append(float(row["wall_s"]))
    for key, by_label in groups.items():
        before, after = (by_label[name] for name in ("control", "candidate"))
        a, b = median(before), median(after)
        result.append(dict(zip(KEYS, key), rounds=str(len(before)), control_s=f"{a:.6f}",
                           candidate_s=f"{b:.6f}", speedup=f"{a/b:.4f}",
                           control_mad_s=f"{median(abs(x-a) for x in before):.6f}",
                           candidate_mad_s=f"{median(abs(x-b) for x in after):.6f}"))
    return result


def verify(out):
    meta = json.loads((out / "manifest.json").read_text())
    for key, expected in locks().items():
        require(meta["hashes"][key] == expected, "Input hash mismatch")
    rows = server["read_tsv"](out / "raw.tsv")
    refs = {}
    for row, (key, r, label) in zip(rows, schedule(meta["rounds"]), strict=True):
        case, chrom, k, dist, n = key
        expected = CHROMS.get(chrom, TOTAL if case in ("full", "counts") else 230000)
        files = 1 if case == "counts" else 2
        first = key[:-1] not in refs
        require([row[f] for f in KEYS] == list(map(str, key)) and row["variant"] == label
                and int(row["round"]) == r and float(row["wall_s"]) > 0
                and int(row["files"]) == files and int(row["total"]) == expected
                and int(row["comparisons"]) == (0 if first else files)
                and row["cmp"] == ("REFERENCE" if first else "PASS")
                and 0 < int(row["kept"]) <= expected and (case != "counts" or int(row["kept"]) == expected)
                and row["kept"] == refs.setdefault(key[:-1], row["kept"]), "Bad run " + str(key))
        if label == "candidate" and case in ("mid", "edge"):
            require((int(row["projected_samples"]) > 0) == (k <= 329), "Wrong recode path")
    require(summarize(rows) == server["read_tsv"](out / "summary.tsv"), "Wrong summary")
    balance = server["read_tsv"](out / "balance.tsv")
    measured = [row for row in rows if row["case"] == "chrom" and row["round"] == "1"
                and row["variant"] == "candidate"]
    for row, b in zip(measured, balance, strict=True):
        require(all(row[k] == b[k] for k in ("chrom", "threads", "shards", "largest_shard",
                                             "empty_shards", "shard_cv"))
                and row["balanced_contigs"] == "1" and b["cmp"] == "PASS"
                and int(b["comparisons"]) == 2 and float(b["uniform_cv"]) >= 0,
                "Bad geometry check")
    print(f"{len(rows)} timed, {len(balance)} geometry checks, "
          f"{sum(int(r['comparisons']) for r in rows+balance)} file comparisons passed")


def header(source):
    with gzip.open(source, "rb") as f:
        return next(s for s in f if s.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]


def run(args):
    server["check_environment"]()
    os.environ.pop(UNIFORM, None)
    os.environ.pop(scaling["PLACEMENT"], None)
    large, small, out = args.input.resolve(), args.subset.resolve(), args.output.resolve()
    require(args.rounds > 0 and not out.is_relative_to(HERE.parent)
            and not any(os.path.lexists(str(p) + ".csi") for p in (large, small)),
            "Require TBI only, private output outside repository and positive repeats")
    bins = dict(control=args.control.resolve(), candidate=args.candidate.resolve())
    paths = dict(**bins, bgzf=large, bgzf_tbi=Path(str(large) + ".tbi"))
    paths.update({"subset.vcf.gz": small, "subset.vcf.gz.tbi": Path(str(small) + ".tbi")})
    for p in (Path(__file__), HERE / "run-scaling.py", HERE / "run-dense-matrix.py",
              scaling["MATRIX"], scaling["BASELINE"]):
        paths[p.name] = p
    hashes = {label: sha(path) for label, path in paths.items()}
    require(all(hashes[k] == v for k, v in locks().items()), "Input lock failed")
    names = header(small)
    require(len(names) == len(set(names)) == 412 and names == header(large), "Sample order mismatch")
    out.mkdir(mode=0o700)
    logs = out / "private"
    logs.mkdir()
    opts, recode_exts = scaling["workload"]("recode")
    meta = dict(utc=datetime.now(timezone.utc).isoformat(), machine=server["machine"](out),
                hashes=hashes, rounds=args.rounds, recode=opts, counts=["--counts"],
                blas=scaling["timing"]["LIMITS"], cache="digest warm-up, no flush or timed fsync",
                timing="perf_counter + wait4, cmp excluded, reverse grid and labels every other round",
                oracle="first control per input, chromosome, selection and task across thread counts",
                geometry="additional candidate with uniform tiles after timing, excluded from raw.tsv")
    refs, balances = {}, []

    def execute(key, r, variant):
        case, chrom, k, dist, n = key
        uniform = variant == "uniform"
        tag = "-".join(map(str, (*key, r, variant)))
        prefix = logs / tag
        source = small if case in ("mid", "edge") else large
        cmd = [bins["candidate" if uniform else variant], "--gzvcf", source, "--threads", str(n)]
        if case == "chrom":
            cmd += ["--chr", chrom]
        if case == "counts":
            cmd += ["--counts"]
            exts = ["frq.count"]
        else:
            keep = scaling["sample_list"](work, names, k, dist)
            hashes[keep[1].name] = sha(keep[1])
            cmd += [*keep, *opts]
            exts = recode_exts
        if uniform:
            os.environ[UNIFORM] = "1"
        try:
            wall, ru = scaling["measure"]([*cmd, "--out", prefix], prefix)
        finally:
            os.environ.pop(UNIFORM, None)
        info = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
                    if ": " in line)
        backend = "fast-counts-indexed-bgzf" if case == "counts" else "indexed-regions"
        require(info["Exit status"] == "success" and int(info["Effective threads"]) == n
                and int(info["Selected samples"]) == k and info["Selected backend"] == backend,
                f"Unexpected execution in {tag}")
        paths_out = [prefix.with_suffix("." + ext) for ext in exts]
        ref = refs.get(key[:-1])
        if ref:
            for actual, expected in zip(paths_out, ref, strict=True):
                subprocess.run(["cmp", "--", expected, actual], check=True)
                actual.unlink()
        else:
            require(variant == "control", "Missing control")
            refs[key[:-1]] = [p.rename(work / p.name) for p in paths_out]
            for p in refs[key[:-1]]:
                hashes[p.name] = sha(p)
        metrics = [info.get(name, "NA") for name in (
            "Planned input shards", "Density-balanced contigs", "Indexed sample empty shards",
            "Indexed sample largest shard", "Indexed sample shard CV")]
        print(tag, f"{wall:.4f}", "PASS" if ref else "REFERENCE", flush=True)
        return dict(zip(FIELDS, [*key, r, variant, f"{wall:.6f}", f"{ru.ru_utime:.6f}",
                    f"{ru.ru_stime:.6f}", ru.ru_maxrss, backend, info["Input threads"],
                    info["Compute threads"], *metrics, info.get("Indexed VCF sample-projected records", 0),
                    info["Total sites"], info["Kept sites"], len(exts), len(exts) if ref else 0,
                    "PASS" if ref else "REFERENCE"], strict=True))

    with tempfile.TemporaryDirectory(dir=logs) as temp, (out / "raw.tsv").open("x", buffering=1) as stream:
        work = Path(temp)
        writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        samples = {}
        for key, r, variant in schedule(args.rounds):
            row = execute(key, r, variant)
            writer.writerow(row)
            if key[0] == "chrom" and r == 1 and variant == "candidate":
                samples[key] = row
        for key, row in samples.items():
            uniform = execute(key, 0, "uniform")
            require(uniform["balanced_contigs"] == "0" and uniform["shards"] == row["shards"],
                    "Different shard counts or uniform override failed")
            balances.append(dict({k: row[k] for k in ("chrom", "threads", "shards", "empty_shards",
                                                      "largest_shard", "shard_cv")},
                                 uniform_empty=uniform["empty_shards"], uniform_largest=uniform["largest_shard"],
                                 uniform_cv=uniform["shard_cv"], comparisons=uniform["comparisons"], cmp=uniform["cmp"]))
    require(all(sha(p) == hashes[k] for k, p in paths.items()), "Input, driver or binary changed")
    server["write_json"](out / "manifest.json", meta)
    server["save"](out / "balance.tsv", balances)
    server["save"](out / "summary.tsv", summarize(server["read_tsv"](out / "raw.tsv")))
    verify(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path)
    for name in ("control", "candidate", "input", "subset", "output"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--rounds", type=int, default=3)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    elif all((args.control, args.candidate, args.input, args.subset, args.output)):
        run(args)
    else:
        parser.error("provide --verify DIR or all five input/output options")
