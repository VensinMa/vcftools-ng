#!/usr/bin/env python3
"""Serial, warm, paired thread sweeps on the locked 412-sample server data.

Keep logs, inputs and the preflight receipt private. Only the manifest, timing
table and derived summaries belong in the repository. No privileged cache flush.
"""
import argparse
import concurrent.futures
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import random
import shutil
import statistics
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
RELEASE = RESULTS / "v101-20261227"
SITES = {"small": 230000, "medium": 2300000, "full": 11230392}
KEPT = {"small": 118305, "medium": 1121342, "full": 5425725}
FORMATS = {"plain": "vcf", "indexed": "gzvcf", "unindexed": "gzvcf", "bcf": "bcf"}
EXT = {"vcf": ".vcf", "gzvcf": ".vcf.gz", "bcf": ".bcf"}
REFERENCE = {"vcf": "plain", "gzvcf": "bgzf", "bcf": "bcf"}
TASKS = ("recode", "counts", "compressed")
SUFFIX = {"counts": ".frq.count", "recode": ".recode.vcf", "compressed": ".recode.vcf.gz"}
DEFAULT_THREADS = ("auto", "1", "2", "4", "8", "16", "32", "48", "64", "96", "128", "192")
# Allow additional measurements immediately on either side of a policy change.
THREADS = ("auto", *map(str, range(1, 193)))
PAIR = ("auto", "96")


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def load(path):
    return json.loads(path.read_text())


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n")


def write_table(path, rows):
    with path.open("w", newline="") as out:
        w = csv.DictWriter(out, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def reference_hashes():
    small = {}
    for line in (RESULTS / "epyc-20261226/inputs.sha256").read_text().splitlines():
        digest, name = line.split()
        small[name.replace("subset.", "data.")] = digest
    for r in tsv(RESULTS / "server-20261226/runs.tsv"):
        name = r["format"] + "-" + r["workload"] + (".tsv" if r["workload"] == "counts" else ".vcf")
        require(small.setdefault(name, r["oracle_sha256"]) == r["oracle_sha256"]
                and r["cmp"] == "PASS", "Inconsistent 230k oracle")
    lock = {r["key"]: r["value"] for r in tsv(RESULTS / "v0114-real-filter-subset/baseline.lock.tsv")}
    large = {r["asset"]: r["sha256"] for r in tsv(RELEASE / "qualification-inputs.tsv")}
    originals = {r["source"]: r["sha256"] for r in tsv(RELEASE / "qualification/original.tsv")}
    middle_counts = load(RESULTS / "launch-20261227/text-repeat/manifest.json")["locks"]["expected"]
    full_counts = load(RESULTS / "dispatch-20261226/whole/manifest.json")["workload"]["outputs"]
    medium, full = {}, {}
    for fmt, source in REFERENCE.items():
        name = "data" + EXT[fmt]
        medium[name] = lock[source + "_sha256"]
        full[name] = large[source]
        if fmt != "vcf":
            suffix = "tbi" if fmt == "gzvcf" else "csi"
            medium[name + "." + suffix] = lock[source + "_index_sha256"]
            full[name + "." + suffix] = large[suffix]
        medium[fmt + "-counts.tsv"] = middle_counts["large-vcf-counts"]
        full[fmt + "-counts.tsv"] = full_counts["frq.count"]
        medium[fmt + "-recode.vcf"] = lock["golden_" + source + "_sha256"]
        full[fmt + "-recode.vcf"] = originals[source]
    require(len(small) == len(medium) == len(full) == 11, "Invalid input set")
    return {"small": small, "medium": medium, "full": full}


def stamp(path):
    s = path.stat()
    return [s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns]


def prepare(data, receipt):
    """Check every unique inode once. Include metadata to reject changes on reuse."""
    spec = reference_hashes()
    records, jobs = {}, {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for tier, entries in spec.items():
            for name, digest in entries.items():
                rel = tier + "/" + name
                path = data / rel
                metadata = stamp(path)
                key = tuple(metadata)
                if key not in jobs:
                    jobs[key] = pool.submit(sha, path)
                records[rel] = dict(stamp=metadata, sha256=digest)
        for rel, r in records.items():
            digest = jobs[tuple(r["stamp"])].result()
            require(digest == r["sha256"] and stamp(data / rel) == r["stamp"], "Changed asset " + rel)
            print("PASS", rel, flush=True)
    save(receipt, records)


def validate_data(data, receipt, size):
    # The receipt contains private, filesystem-specific identities.
    for name, digest in reference_hashes()[size].items():
        rel = size + "/" + name
        require(receipt[rel] == {"stamp": stamp(data / rel), "sha256": digest},
                "Input changed after preflight: " + rel)
    for sidecar in ("data.vcf.gz.csi", "data.bcf.tbi"):
        require(not os.path.lexists(data / size / sidecar), "Unexpected index " + sidecar)


def package(exe):
    root = exe.parent.parent
    return {"launcher": sha(exe), "helper": sha(root / "libexec/bcftools.bin"),
            "binary": sha(root / "libexec/vcftools-ng.bin")}


def byte_compare(reference, target, compressed):
    # This entire step is outside the wall and CPU measurements.
    size = reference.stat().st_size
    if compressed:
        with subprocess.Popen(["bgzip", "-dc", "-@", "8", target], stdout=subprocess.PIPE) as p:
            status = subprocess.run(["cmp", "--silent", reference, "-"], stdin=p.stdout).returncode
            p.stdout.close()
            require(p.wait() == 0 and status == 0, "Decompressed bytes differ")
        return sha(target)
    require(target.stat().st_size == size, "Wrong output size")
    step = max((size + 11) // 12, 256 * 1024**2)
    jobs = []
    try:
        for offset in range(0, size, step):
            jobs.append(subprocess.Popen(["cmp", "--silent", "--bytes", str(min(step, size - offset)),
                                          "--ignore-initial", str(offset), reference, target]))
    finally:
        status = [job.wait() for job in jobs]
    require(status and not any(status), "Output differs from VCFtools 0.1.17")
    return "-"


def flags():
    recode = load(RELEASE / "qualification/manifest.json")["candidate"]
    return {"recode": recode, "counts": ["--counts", "--no-log-file"],
            "compressed": ["--recode" if f == "--recode-vcf" else f for f in recode]}


def schedule(spec):
    """Group by input to avoid evicting one format while reading another."""
    rng = random.Random(spec["seed"])
    labels = list(sorted(spec["packages"]))
    budgets = spec["budgets"]
    for scenario in spec["scenarios"]:
        for task in spec["tasks"]:
            for label in labels:
                yield scenario, task, 0, label, "96"
            for rep in range(1, spec["rounds"] + 1):
                groups = [[t] for t in budgets if t not in PAIR and
                          (int(t) >= 16 or rep <= spec["low_rounds"])]
                groups.append(list(PAIR if rep % 2 else reversed(PAIR)))
                rng.shuffle(groups)
                for i, group in enumerate(groups):
                    for label in (labels if (i + rep) % 2 else labels[::-1]):
                        for budget in group:
                            yield scenario, task, rep, label, budget


def run_one(args, spec, row_id, label, exe, scenario, task, rep, requested, probe=None,
            *, map_counts=False):
    fmt = FORMATS[scenario]
    src = args.data / args.size / ("data" + EXT[fmt])
    gold = fmt + ("-counts.tsv" if task == "counts" else "-recode.vcf")
    reference = args.data / args.size / gold
    log = args.output / "private" / f"{row_id:05d}.log"
    env = {k: v for k, v in os.environ.items() if not k.startswith("VCFTOOLS_NG_")}
    if map_counts:
        require((args.size, scenario, task) == ("full", "plain", "counts"), "Invalid mapping control")
        env["VCFTOOLS_NG_TEST_PLAIN_ACCESS"] = "mmap"
    env.update(LC_ALL="C", BLIS_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    need = reference.stat().st_size if task != "compressed" else reference.stat().st_size // 2
    require(shutil.disk_usage(args.scratch).free >= need + 1024**3, "Insufficient scratch space")
    with tempfile.TemporaryDirectory(dir=args.scratch) as scratch, tempfile.TemporaryDirectory(
            dir=args.output / "private") as isolated:
        prefix = Path(scratch) / "out"
        if scenario == "unindexed":
            source = Path(isolated) / "fresh.vcf.gz"
            source.symlink_to(src.resolve())
            src = source
        cmd = [exe, "--" + fmt, src, *spec["commands"][task], "--out", prefix]
        if requested != "auto":
            cmd.extend(["--threads", requested])
        with log.open("xb") as err:
            if probe:
                probe()
            start = time.monotonic_ns()
            proc = subprocess.Popen(cmd, stderr=err, stdout=subprocess.DEVNULL, env=env)
            _, status, usage = os.wait4(proc.pid, 0)
            wall = (time.monotonic_ns() - start) / 1e9
            proc.returncode = os.waitstatus_to_exitcode(status)
            if probe:
                probe()
        require(proc.returncode == 0, f"Failed command, see {log}")
        info = dict(line.split(": ", 1) for line in log.read_text().splitlines() if ": " in line)
        require(info["Exit status"] == "success" and info["CPU group jobs"] == "1"
                and info["Selected samples"] == "412" and info["CPU placement"] == "auto"
                and int(info.get("Count reader affinity skips", 0)) == 0
                and int(info.get("Adaptive reader changes", 0)) == 0
                and "BGZF output workers retaining inherited CPUs" not in info,
                f"Concurrency or run error, see {log}")
        new_index = (scenario == "unindexed" and Path(str(src) + ".csi").is_file())
        target = prefix.with_suffix(SUFFIX[task])
        result_hash = byte_compare(reference, target, task == "compressed")
        get = lambda name: info.get(name, "-").split()[0]
        return dict(id=row_id, size=args.size, scenario=scenario, task=task, repeat=rep,
                    build=label, requested=requested, effective=get("Effective threads"),
                    wall_s=f"{wall:.6f}", user_s=f"{usage.ru_utime:.6f}", system_s=f"{usage.ru_stime:.6f}",
                    rss_kib=usage.ru_maxrss, mask=get("CPU allocation"), backend=get("Selected backend"),
                    readers=get("Input threads"), compute=get("Compute threads"),
                    hts_io=get("HTSlib I/O threads"), deflate=get("Output compression threads"),
                    writer=get("BGZF writer threads"), stats_writers=get("Statistics writer budget"),
                    output_cpus=get("BGZF output CPU group"),
                    text_output_cpus=get("BGZF text output CPU targets"),
                    min_readers=get("Compression readers min"), cache_node=get("Count cache node"),
                    count_targets=get("Count reader CPU targets"),
                    redirected=info.get("Count readers redirected", "0"), count_bands=get("Count shard bands"),
                    changes=get("Compression reader changes"),
                    shards=get("Planned input shards"), local_text=get("Text CPUs on one NUMA node"),
                    local_bcf=get("BCF stream CPUs on one NUMA node"), cache_groups=get("Reader cache groups"),
                    physical=get("Physical reader CPUs"), index=get("Index type") if get("Index used") == "yes" else "-",
                    build_index_s=get("Index build time"), new_csi=int(new_index),
                    indexed_ranges=get("Indexed BGZF block ranges"), plan_s=get("BGZF range planning"),
                    sites=get("Total sites"), kept=get("Kept sites"), bytes=target.stat().st_size,
                    oracle=spec["locks"][gold], compressed_sha256=result_hash, cmp="PASS")


def measure(args):
    receipt = load(args.receipt)
    validate_data(args.data, receipt, args.size)
    require(os.sched_getaffinity(0) == set(range(192)), "Expected this server's full CPU allocation")
    exes = {"dev": args.candidate.resolve()}
    if args.control:
        exes["v1.0.1"] = args.control.resolve()
    packages = {k: package(v) for k, v in exes.items()}
    spec = dict(utc=now(), seed=28121926, size=args.size, runner=sha(Path(__file__)),
                scenarios=args.scenarios.split(","), tasks=args.tasks.split(","),
                budgets=args.budgets.split(","), packages=packages, commands=flags(),
                locks=reference_hashes()[args.size], rounds=args.rounds,
                low_rounds=min(args.low_rounds, args.rounds), affinity="0-191",
                timing="monotonic_ns to wait4. Sequential, warmup repeat 0 excluded. cmp after each exit.",
                output="tmpfs", original="VCFtools 0.1.17")
    validate_spec(spec)
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "private").mkdir()
    save(args.output / "manifest.json", spec)
    with (args.output / "runs.tsv").open("x", newline="") as out:
        for i, (scenario, task, rep, label, n) in enumerate(schedule(spec), start=1):
            record = run_one(args, spec, i, label, exes[label], scenario, task, rep, n)
            if i == 1:
                writer = csv.DictWriter(out, list(record), delimiter="\t", lineterminator="\n")
                writer.writeheader()
            writer.writerow(record)
            out.flush()
            print(i, scenario, task, rep, label, n, record["wall_s"], "PASS", flush=True)
    validate_data(args.data, receipt, args.size)
    require(packages == {k: package(v) for k, v in exes.items()}, "Executable changed during sweep")
    summarize(args.output, write=True)


def validate_spec(spec):
    for name, allowed in (("scenarios", FORMATS), ("tasks", TASKS), ("budgets", THREADS)):
        values = spec[name]
        require(values and len(set(values)) == len(values) and all(v in allowed for v in values),
                "Invalid " + name)
    require(0 < spec["low_rounds"] <= spec["rounds"] and set(PAIR) <= set(spec["budgets"]),
            "Missing auto/96 pair or invalid repeats")
    known = load(RELEASE / "build.json")["package"]
    packages = spec["packages"]
    require("dev" in packages and packages.get("v1.0.1", known) == known
            and all(packages["dev"][name] == known[name] for name in ("launcher", "helper")),
            "Different portable runtime")
    require(spec["locks"] == reference_hashes()[spec["size"]] and spec["commands"] == flags()
            and spec["runner"] == sha(Path(__file__)), "Changed protocol")


def percent(value, base):
    return f"{(value / base - 1) * 100:.3f}"


def stage(row):
    fields = ("mask", "effective", "readers", "compute", "hts_io", "deflate",
              "backend", "shards", "index", "local_text", "local_bcf", "cache_groups",
              "min_readers", "changes", "writer", "stats_writers", "output_cpus")
    return tuple(row.get(k, "-") for k in (*CACHE_FIELDS, "count_targets", "text_output_cpus")) + tuple(
        row[k] for k in fields)


CACHE_FIELDS = ("cache_node", "count_bands")


def mask(text):
    result = set()
    for span in text.split(","):
        a, _, b = span.partition("-")
        result.update(range(int(a), int(b or a) + 1))
    return result


def check_count_plan(row):
    node, bands = (row.get(k, "-") for k in CACHE_FIELDS)
    message = f"Inconsistent count plan at row {row['id']}"
    require(node == "-" or bands == "-", message)
    large = (row.get("size") in ("medium", "full") and row.get("scenario") == "plain"
             and row.get("task") == "counts" and row.get("build") in ("dev", "mapped"))
    if large and int(row["effective"]) >= 8:
        require(row.get("count_targets", "-") != "-"
                and int(row["readers"]) == min(64, int(row["effective"])), message)
    if row.get("count_targets", "-") != "-":
        # CPU numbering is part of this server-specific test. Each socket
        # has six visible L3 caches, each with eight physical cores.
        ordered = [base + group * 8 + offset for offset in range(8)
                   for group in range(6) for base in (0, 48)]
        readers = int(row["readers"])
        require(node == bands == "-" and large
                and int(row.get("redirected", 0)) == 0 and 1 < readers <= 96
                and mask(row["count_targets"]) == set(ordered[:readers]) <= mask(row["mask"]), message)
    if int(row.get("redirected", 0)):
        require(node == "-" and 0 < int(row["redirected"]) < int(row["readers"]), message)
    if bands != "-":
        require(bands == "4" and 32 <= int(row["readers"]) < int(row["shards"]) <= 4 * int(row["readers"]),
                message)
    if node != "-":
        leading = int(node)
        actual = mask(row["mask"])
        start = 48 * leading
        leaders = list(range(start, start + 48))
        require(leading in (0, 1) and 0 < int(row["readers"]) <= len(actual) <= int(row["effective"])
                and actual == set(leaders[:len(actual)]), message)


def summaries(spec, rows):
    by_case = {}
    expected = list(schedule(spec))
    require(len(rows) == len(expected), "Incomplete timing grid")
    size = spec["size"]
    for i, (row, (scenario, task, rep, label, budget)) in enumerate(zip(rows, expected), 1):
        key = (scenario, task, label)
        gold = FORMATS[scenario] + ("-counts.tsv" if task == "counts" else "-recode.vcf")
        require((row["scenario"], row["task"], row["build"], row["requested"]) == (*key, budget)
                and int(row["repeat"]) == rep and row["size"] == size and int(row["id"]) == i,
                f"Wrong schedule at row {i}")
        require(row["cmp"] == "PASS" and row["oracle"] == spec["locks"][gold]
                and int(row["sites"]) == SITES[size] and 0 < float(row["wall_s"]) < 86400
                and int(row["kept"]) == (SITES[size] if task == "counts" else KEPT[size])
                and int(row["bytes"]) > 0, f"Invalid result at row {i}")
        cached = row.get("cache_node", "-")
        if row.get("text_output_cpus", "-") != "-":
            require(label == "dev" and scenario in ("plain", "indexed", "unindexed")
                    and task == "compressed" and row["writer"] == "1" and row["output_cpus"] == "-"
                    and 0 < int(row["deflate"]) + 1 <= int(row["text_output_cpus"]) < len(mask(row["mask"])),
                    f"Unexpected text compression targets at row {i}")
        if int(row.get("redirected", 0)):
            require(label == "dev" and scenario == "plain" and task == "counts"
                    and 0 < int(row["redirected"]) < int(row["readers"]), "Unexpected reader redirection")
        if any(row.get(k, "-") != "-" for k in CACHE_FIELDS):
            require((label, scenario, task, size) == ("dev", "plain", "counts", "small"),
                    f"Unexpected cached count placement at row {i}")
        if (scenario == "plain" and task == "counts") or row.get("count_targets", "-") != "-":
            check_count_plan(row)
        default_budgets = ("48",) if cached != "-" else ("96", "192")
        require(row["effective"] in (default_budgets if budget == "auto" else (budget,))
                and (label != "dev" or row["new_csi"] == "0"), f"Unexpected policy at row {i}")
        if rep:
            by_case.setdefault(key, {}).setdefault(budget, []).append(row)
    result, pairs = [], []
    for (scenario, task, label), group in sorted(by_case.items()):
        common = dict(size=size, scenario=scenario, task=task, build=label)
        if task == "compressed":
            hashes = {r["compressed_sha256"] for sample in group.values() for r in sample}
            require(len(hashes) == 1 and len(hashes.pop()) == 64, "Compressed bytes vary")
        for a, b in zip(group["auto"], group["96"]):
            match = group[a["effective"]][int(a["repeat"]) - 1] if a["effective"] in group else None
            pairs.append(dict(**common, repeat=a["repeat"], first="auto" if int(a["id"]) < int(b["id"]) else "96",
                              auto_effective=a["effective"], auto_s=a["wall_s"], t96_s=b["wall_s"],
                              vs96_pct=percent(float(a["wall_s"]), float(b["wall_s"])),
                              same_plan="-" if match is None else str(int(stage(a) == stage(match))),
                              matching_s=match["wall_s"] if match else "-"))
        med = {n: statistics.median(float(r["wall_s"]) for r in sample) for n, sample in group.items()}
        best = min((n for n in med if n != "auto"), key=med.get)
        for n in THREADS:
            if n not in group:
                continue
            sample = group[n]
            times = [float(r["wall_s"]) for r in sample]
            lower = [t for t in med if t != "auto" and (n == "auto" or int(t) < int(n))]
            fastest = min(lower, key=med.get) if lower else None
            slower = med[n] / med[fastest] if fastest else 1.0
            r = sample[0]
            result.append(dict(**common, requested=n, effective=r["effective"], runs=len(times),
                               median_s=f"{med[n]:.6f}", min_s=f"{min(times):.6f}", max_s=f"{max(times):.6f}",
                               mad_pct=f"{100 * statistics.median(abs(t - med[n]) for t in times)/med[n]:.3f}",
                               sites_per_s=round(SITES[size] / med[n]), backend=r["backend"],
                               readers=r["readers"], compute=r["compute"], shards=r["shards"],
                               plans=len({stage(row) for row in sample}), best_manual=best,
                               vs_best_pct=percent(med[n], med[best]), best_lower=fastest or "-",
                               vs_lower_pct=percent(slower, 1) if fastest else "-",
                               check="review" if slower > (1.10 if n == "192" else 1.05) else "ok"))
    return result, pairs


def summarize(folder, write=False):
    spec = load(folder / "manifest.json")
    validate_spec(spec)
    rows = tsv(folder / "runs.tsv")
    summary, pairs = summaries(spec, rows)
    for name, table in (("summary.tsv", summary), ("pairs.tsv", pairs)):
        if write:
            write_table(folder / name, table)
        require(tsv(folder / name) == [{k: str(v) for k, v in r.items()} for r in table],
                "Inconsistent " + name)
    mismatches = sum(p["build"] == "dev" and p["same_plan"] == "0" for p in pairs)
    reviews = sum(r["build"] == "dev" and r["check"] == "review" for r in summary)
    print(f"Verified {len(rows)} comparisons, {len(pairs)} paired trials. "
          f"Dev plan mismatches {mismatches}, timing rows for review {reviews}.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    pre = actions.add_parser("prepare")
    run = actions.add_parser("run")
    for p in (pre, run):
        p.add_argument("--data", type=Path, required=True)
        p.add_argument("--receipt", type=Path, required=True)
    run.add_argument("--candidate", type=Path, required=True)
    run.add_argument("--control", type=Path)
    run.add_argument("--output", type=Path, required=True)
    run.add_argument("--scratch", type=Path, default=Path("/dev/shm"))
    run.add_argument("--size", choices=SITES, required=True)
    run.add_argument("--scenarios", default=",".join(FORMATS))
    run.add_argument("--tasks", default="recode,counts")
    run.add_argument("--budgets", default=",".join(DEFAULT_THREADS))
    run.add_argument("--rounds", type=int, default=5)
    run.add_argument("--low-rounds", type=int, default=1)
    verify = actions.add_parser("verify")
    verify.add_argument("folders", type=Path, nargs="+")
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.data, args.receipt)
    elif args.action == "run":
        measure(args)
    else:
        for folder in args.folders:
            summarize(folder)


if __name__ == "__main__":
    main()
