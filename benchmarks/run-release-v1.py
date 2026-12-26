#!/usr/bin/env python3
"""Strict serial v1 release matrix, with retained independent VCFtools outputs."""

import argparse
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import runpy
import shutil
from statistics import median
import subprocess
import tarfile
import tempfile
import time

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/launch-20261227"
LOCK = OUT / "qualification-inputs.tsv"
HISTORY = HERE / "results/full-unified-v0142-ab/asset-validation.tsv"
BASE = runpy.run_path(str(HERE / "server-baseline.py"))
require, read, sha = BASE["require"], BASE["read_tsv"], BASE["sha"]
WORKLOAD = ["--min-alleles", "2", "--max-alleles", "2", "--minGQ", "10", "--minQ", "30",
            "--min-meanDP", "7", "--max-missing", "0.9", "--maf", "0.1"]
NG = [*WORKLOAD, "--recode-vcf", "--recode-INFO-all", "--no-log-file"]
ORIGINAL = [*WORKLOAD, "--recode", "--recode-INFO-all", "--stdout"]
SOURCES = dict(bgzf_tbi="bgzf", bgzf_auto_csi="bgzf", plain_vcf="plain", bcf="bcf")
FLAGS = dict(bgzf="--gzvcf", plain="--vcf", bcf="--bcf")
THREADS = ("auto", "1", "2", "4", "8", "16", "32", "48", "64", "96", "128", "192")
VERSION = "1.0.0"
TOTAL, KEPT = 11230392, 5425725
GIB = 1 << 30
CPUS = set(range(192))


def identity():
    return {r["asset"]: (int(r["bytes"]), r["sha256"]) for r in read(LOCK)}


def check_file(path, spec):
    require(path.is_file() and path.stat().st_size == spec[0] and sha(path) == spec[1],
            f"Missing or changed artifact {path}")


def fixed(path):
    s = path.stat()
    # An isolated auto-CSI hard link changes ctime and nlink.
    return s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns


def check_package(archive, exe):
    require(exe.name == "vcftools-ng" and exe.parent.name == "bin", "Use the packaged launcher")
    root = exe.parent.parent
    names = set()
    with tarfile.open(archive, "r:gz") as bundle:
        for item in bundle:
            if not item.isfile():
                continue
            parts = Path(item.name).parts
            require(parts[0] == f"vcftools-ng-v{VERSION}-linux-x86_64" and ".." not in parts,
                    "Incorrect archive layout")
            path = root.joinpath(*parts[1:])
            require(path.is_file() and not path.is_symlink() and
                    sha(path) == hashlib.sha256(bundle.extractfile(item).read()).hexdigest(),
                    f"Extracted file differs from archive {item.name}")
            names.add(path)
    require({p for p in root.rglob("*") if not p.is_dir()} == names,
            "Unexpected package file")
    require(subprocess.check_output([exe, "--version"], text=True).strip() == "vcftools-ng " + VERSION,
            "Wrong portable version")
    return {"launcher": sha(exe), "binary": sha(root / "libexec/vcftools-ng.bin"),
            "helper": sha(root / "libexec/bcftools.bin")}


def prepare(args):
    BASE["check_environment"]()
    require(os.sched_getaffinity(0) == CPUS and not any(os.environ.get(k) for k in
            ("SLURM_CPUS_PER_TASK", "PBS_NP", "NSLOTS", "LSB_DJOB_NUMPROC",
             "VCFTOOLS_NG_CPU_PLACEMENT", "LD_PRELOAD")), "Expected unrestricted EPYC allocation")
    require(all(Path(f"/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list")
                .read_text().strip() == f"{i},{i+96}" for i in range(96)), "Unexpected CPU topology")
    assets = identity()
    files = {k: getattr(args, k).resolve() for k in ("bgzf", "plain", "bcf", "archive", "vcftools")}
    files.update(tbi=Path(str(files["bgzf"]) + ".tbi"), csi=Path(str(files["bcf"]) + ".csi"))
    require(not any(os.path.lexists(str(files[k]) + e) for k, e in
                    (("bgzf", ".csi"), ("bcf", ".tbi"), ("plain", ".csi"), ("plain", ".tbi"))),
            "Unexpected competing index")
    require(args.output.stat().st_dev == files["bgzf"].stat().st_dev,
            "Keep the private work directory on the same filesystem as the BGZF input")
    stamps = {k: fixed(p) for k, p in files.items()}
    for k, p in files.items():
        check_file(p, assets[k])
        print("LOCK", k, "PASS", flush=True)
    package = check_package(files["archive"], args.candidate)
    require(assets["vcftools"][1] == (HERE / "results/epyc-20261226/original.sha256")
            .read_text().split()[0], "Wrong Original lock")
    manifest = dict(version=VERSION, runner=sha(Path(__file__)), locks=sha(LOCK), history=sha(HISTORY),
                    package=package, cpu_count=len(CPUS), original=ORIGINAL, candidate=NG,
                    commands=FLAGS, scenarios=SOURCES, threads=list(THREADS), sites=TOTAL, kept=KEPT,
                    scratch="tmpfs" if args.scratch == Path("/dev/shm") else "custom",
                    timing="monotonic_ns through wait4. Includes automatic CSI when used. "
                    "Hash, byte comparison and copying to retained storage are outside timing.")
    path = args.output / "manifest.json"
    if path.exists():
        require(json.loads(path.read_text()) == manifest, "Different run identity. Preserve the prior run")
    else:
        BASE["write_json"](path, manifest)
    return files, stamps, manifest


def repeat_reason(times):
    if not times:
        return None
    if times[0] > 1800:
        return "first-over-1800"
    if len(times) > 1 and max(times[:2]) > 600:
        a, b = times[:2]
        if 2 * abs(a - b) / (a + b) < 0.10:
            return "stable-over-600"
    return None


def allocation(n):
    return 96 if n == "auto" else int(n)


def rows_for_round(rep):
    # Each first pass finishes before the second pass starts. Rotate
    # scenarios and reverse the thread order to avoid a fixed warm-up bias.
    for i, n in enumerate(THREADS if rep != 2 else reversed(THREADS)):
        keys = list(SOURCES)
        offset = (i + rep - 1) % len(keys)
        for scenario in keys[offset:] + keys[:offset]:
            yield scenario, n


def measure(cmd, work, output=None):
    log = work / "stderr.txt"
    require(not log.exists(), "Refusing to overwrite an existing trial")
    with log.open("xb") as stderr, (output.open("xb") if output else open(os.devnull, "wb")) as stdout:
        start = time.monotonic_ns()
        proc = subprocess.Popen(cmd, cwd=work, stdout=stdout, stderr=stderr)
        try:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        finally:
            if proc.returncode is None:
                proc.kill()
                proc.wait()
        elapsed = time.monotonic_ns() - start
    require(proc.returncode == 0, f"Exit {proc.returncode}, retain {log} for inspection")
    wall = elapsed / 1e9
    cpu = usage.ru_utime + usage.ru_stime
    metrics = dict(wall_s=round(wall, 6), user_s=round(usage.ru_utime, 6),
                   system_s=round(usage.ru_stime, 6), cpu_pct=round(100 * cpu / wall, 2),
                   rss_kib=usage.ru_maxrss)
    text = log.read_text(errors="replace")
    require(re.search(rf"After filtering, kept {KEPT} out of (?:a possible )?{TOTAL} sites\b",
                      text, re.I), "Site counts differ")
    return metrics, dict(s.split(": ", 1) for s in text.splitlines() if ": " in s)


def load_record(work):
    proof = work / "record.sha256"
    require(proof.is_file() and (work / "record.json").is_file()
            and (work / "stderr.txt").is_file(), f"Inspect incomplete run {work}")
    require(proof.read_text().splitlines() == [sha(work / name) for name in ("record.json", "stderr.txt")],
            f"Run record or log changed at {work}")
    return json.loads((work / "record.json").read_text())


def write_record(work, row):
    tmp = work / "record.pending"
    BASE["write_json"](tmp, row)
    with tmp.open() as handle:
        os.fsync(handle.fileno())
    tmp.rename(work / "record.json")
    with (work / "record.sha256").open("x") as proof:
        for name in ("record.json", "stderr.txt"):
            print(sha(work / name), file=proof)
        proof.flush()
        os.fsync(proof.fileno())
    print("PASS", work.name, row.get("wall_s", "-"), flush=True)


def oracle_identity(row):
    return int(row["bytes"]), row["sha256"]


def check_original(key, row):
    require(row["source"] == key and row["check"] == "PASS" and int(row["kept"]) == KEPT
            and int(row["sites"]) == TOTAL and float(row["wall_s"]) > 0
            and row["input_sha256"] == identity()[key][1]
            and len(row["sha256"]) == 64 and int(row["bytes"]) > 0, "Invalid oracle metadata")
    if key in ("bgzf", "plain"):
        historical = next(r for r in read(HISTORY) if r["asset"] == "bgzf_oracle")
        # The new Plain VCF is a lossless gunzip, with no added header.
        require(oracle_identity(row) == oracle_identity(historical),
                "Original differs from locked unmodified BGZF output")


def space(path, size):
    require(shutil.disk_usage(path).free >= size, f"Insufficient free space under {path}")
    if path == Path("/dev/shm"):
        available = next(int(s.split()[1]) for s in Path("/proc/meminfo").read_text().splitlines()
                         if s.startswith("MemAvailable:"))
        require(available * 1024 > size + 40 * GIB, "Insufficient safe memory headroom")


def original(args, files, key):
    work = args.output / ("original-" + key)
    golden = work / "reference.vcf"
    if work.exists():
        row = load_record(work)
        check_original(key, row)
        check_file(golden, oracle_identity(row))
        print("REUSE", work.name, flush=True)
        return row, golden
    space(args.scratch, 66 * GIB)
    space(args.output, 72 * GIB)
    work.mkdir()
    stage = Path(tempfile.mkdtemp(prefix="v1-original-", dir=args.scratch))
    target = stage / "reference.vcf"
    print("START", work.name, datetime.now(timezone.utc).isoformat(), stage, flush=True)
    metrics, _ = measure([files["vcftools"], FLAGS[key], files[key], *ORIGINAL, "--out", work / "log"],
                         work, target)
    row = dict(source=key, input_sha256=identity()[key][1], **metrics, kept=KEPT, sites=TOTAL,
               bytes=target.stat().st_size, sha256=sha(target), check="PASS")
    check_original(key, row)
    with target.open("rb") as src, golden.open("xb") as dst:
        shutil.copyfileobj(src, dst, length=8 << 20)
        dst.flush()
        os.fsync(dst.fileno())
    check_file(golden, oracle_identity(row))
    target.unlink()
    stage.rmdir()
    write_record(work, row)
    return row, golden


def check_candidate(r, scenario, n, rep, original_row):
    require((r["scenario"], r["requested"], int(r["repeat"])) == (scenario, n, rep)
            and int(r["effective"]) == allocation(n) and r["check"] == "PASS"
            and int(r["kept"]) == KEPT and int(r["sites"]) == TOTAL
            and float(r["wall_s"]) > 0 and float(r["cpu_pct"]) > 0 and int(r["rss_kib"]) > 0
            and r["backend"] and oracle_identity(r) == oracle_identity(original_row),
            f"Invalid result for {scenario} {n} r{rep}")
    created = r["new_csi"] != "-"
    require(not created or (scenario == "bgzf_auto_csi" and n != "1"
                           and r["index"] == "CSI" and len(r["new_csi"]) == 64),
            "Unexpected generated CSI")
    if scenario == "bgzf_tbi":
        require(r["index"] == ("-" if n == "1" else "TBI") and not created, "Unexpected TBI use")
    if scenario == "bgzf_auto_csi":
        require((r["index"] == "CSI") == created and r["index"] in ("CSI", "-"),
                "Missing automatic CSI provenance")
    if scenario in ("plain_vcf", "bcf"):
        require(r["index"] == "-", "Unexpected index use on full recode")


def candidate(args, files, scenario, n, rep, reference):
    oracle, golden = reference
    work = args.output / f"{scenario}-t{n}-r{rep}"
    sidecar = work / "isolated.vcf.gz.csi"
    if work.exists():
        row = load_record(work)
        check_candidate(row, scenario, n, rep, oracle)
        require(row["new_csi"] == (sha(sidecar) if sidecar.exists() else "-"),
                f"CSI changed after {work.name}")
        print("REUSE", work.name, flush=True)
        return row
    space(args.scratch, 66 * GIB)
    work.mkdir()
    key = SOURCES[scenario]
    path = files[key]
    if scenario == "bgzf_auto_csi":
        path = work / "isolated.vcf.gz"
        os.link(files[key], path)
        require(path.samefile(files[key]) and not any(os.path.lexists(str(path) + suffix)
                for suffix in (".csi", ".tbi")), "Unexpected sidecar before auto-index")
    stage = Path(tempfile.mkdtemp(prefix="v1-recode-", dir=args.scratch))
    output = stage / "out.recode.vcf"
    cmd = [args.candidate, FLAGS[key], path, *NG, "--out", stage / "out"]
    if n != "auto":
        cmd.extend(["--threads", n])
    print("START", work.name, datetime.now(timezone.utc).isoformat(), stage, flush=True)
    metrics, info = measure(cmd, work)
    require(info.get("CPU group jobs") == "1" and info["Selected samples"] == "412"
            and info.get("CPU group explicit") == str(int(n != "auto"))
            and "CPU coordination unavailable" not in (work / "stderr.txt").read_text(),
            "Unrelated simultaneous command or sample change")
    require(info["Effective threads"] == str(allocation(n)), "Missing full requested CPU budget")
    require(output.stat().st_size == oracle["bytes"], f"Output size differs for {work.name}")
    subprocess.run(["cmp", "--silent", output, golden], check=True)
    value = sha(output)
    require(value == oracle["sha256"], f"Output hash differs for {work.name}")
    index = info.get("Index type", "-") if info.get("Index used") == "yes" else "-"
    if sidecar.exists() or "Index build result" in info:
        require(info.get("Index build result") == "PASS" and sidecar.is_file() and sidecar.stat().st_size,
                "Unexpected automatic index")
    row = dict(scenario=scenario, requested=n, effective=int(info["Effective threads"]),
               repeat=rep, **metrics, backend=info["Selected backend"], index=index,
               input_threads=info["Input threads"], compute=info["Compute threads"],
               hts_io=info["HTSlib I/O threads"], shards=info["Planned input shards"],
               index_s=info.get("Index build time", "-").split()[0],
               new_csi=sha(sidecar) if sidecar.exists() else "-", kept=KEPT, sites=TOTAL,
               bytes=output.stat().st_size, sha256=value, check="PASS")
    check_candidate(row, scenario, n, rep, oracle)
    write_record(work, row)
    output.unlink()
    stage.rmdir()
    if scenario == "bgzf_auto_csi":
        require(path.samefile(files[key]), "Isolated path was changed")
        path.unlink()
    return row


def summary(runs):
    for scenario in SOURCES:
        rows = []
        for n in THREADS:
            selected = [r for r in runs if r["scenario"] == scenario and r["requested"] == n]
            times = [float(r["wall_s"]) for r in selected]
            middle = median(times)
            rows.append(dict(scenario=scenario, requested=n, effective=allocation(n),
                             backend=selected[0]["backend"], index=selected[0]["index"],
                             runs=len(times), median_s=round(middle, 6), min_s=min(times), max_s=max(times),
                             median_cpu_pct=round(median(float(r["cpu_pct"]) for r in selected), 2),
                             peak_rss_kib=max(int(r["rss_kib"]) for r in selected),
                             sites_per_s=round(TOTAL / middle), exact="PASS"))
        fastest = min(rows[1:], key=lambda r: r["median_s"])
        for row in rows:
            yield dict(**row, fastest_manual=fastest["requested"],
                       vs_fastest_s=round(row["median_s"] - fastest["median_s"], 6),
                       vs_fastest_pct=round(100 * (row["median_s"] / fastest["median_s"] - 1), 3))


def check_runs(originals, rows, skipped, gate_only):
    require([r["source"] for r in originals] == list(FLAGS), "Incorrect Original set")
    references = {r["source"]: r for r in originals}
    for key, r in references.items():
        check_original(key, r)
    index = 0
    skips = []
    timings = {}
    for rep in range(1, 2 if gate_only else 4):
        for scenario, n in rows_for_round(rep):
            times = timings.setdefault((scenario, n), [])
            reason = repeat_reason(times)
            if reason:
                skips.append(dict(scenario=scenario, requested=n, repeat=rep, reason=reason))
                continue
            require(index < len(rows), "Missing release result")
            r = rows[index]
            check_candidate(r, scenario, n, rep, references[SOURCES[scenario]])
            times.append(float(r["wall_s"]))
            index += 1
    require(index == len(rows) and skip_text(skips) == skip_text(skipped),
            "Additional release results or changed adaptive decisions")
    require(len(timings) == 48 and min(map(len, timings.values())) > 0, "Incomplete first pass")


def skip_text(rows):
    return [(r["scenario"], r["requested"], int(r["repeat"]), r["reason"]) for r in rows]


def verify(dest):
    manifest = json.loads((dest / "manifest.json").read_text())
    require(manifest["version"] == VERSION and manifest["runner"] == sha(Path(__file__))
            and manifest["commands"] == FLAGS and manifest["cpu_count"] == len(CPUS)
            and manifest["sites"] == TOTAL and manifest["kept"] == KEPT
            and isinstance(manifest["gate_only"], bool)
            and manifest["locks"] == sha(LOCK) and manifest["history"] == sha(HISTORY)
            and manifest["threads"] == list(THREADS) and manifest["scenarios"] == SOURCES
            and manifest["original"] == ORIGINAL and manifest["candidate"] == NG,
            "Changed release manifest")
    originals, runs, skipped, summaries = (read(dest / f"{k}.tsv") for k in
                                           ("original", "runs", "skipped", "summary"))
    check_runs(originals, runs, skipped, manifest["gate_only"])
    require(summaries == [{k: str(v) for k, v in r.items()} for r in summary(runs)],
            "Changed release summary")
    print("QUALIFICATION PASS", len(summaries), "rows", len(runs), "candidate comparisons,",
          len(skipped), "adaptive skips, gate_only", manifest["gate_only"])


def publish_tables(out, manifest, originals, results, skips, gate_only):
    check_runs(originals, results, skips, gate_only)
    dest = out / ("first" if gate_only else "complete")
    if dest.exists():
        verify(dest)
        require(read(dest / "runs.tsv") == [{k: str(v) for k, v in r.items()} for r in results],
                "Published and retained metadata differ")
        return
    new = Path(tempfile.mkdtemp(prefix=".evidence-", dir=out))
    BASE["write_json"](new / "manifest.json", dict(**manifest, gate_only=gate_only))
    for name, rows in (("original", originals), ("runs", results), ("summary", list(summary(results)))):
        BASE["save"](new / (name + ".tsv"), rows)
    with (new / "skipped.tsv").open("x") as f:
        writer = csv.DictWriter(f, ("scenario", "requested", "repeat", "reason"),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(skips)
    verify(new)
    new.rename(dest)


def run(args):
    for name in ("output", "scratch", "candidate"):
        setattr(args, name, getattr(args, name).resolve())
    require(not any(path.is_relative_to(HERE.parent) for path in (args.output, args.scratch)),
            "Use private scratch and retained storage outside the checkout")
    require(os.environ.get("GATE_ONLY", "1") in ("0", "1"), "Invalid GATE_ONLY setting")
    args.output.mkdir(mode=0o700, exist_ok=True)
    gate_only = os.environ.get("GATE_ONLY", "1") == "1"
    lock = os.open(args.output, os.O_DIRECTORY)
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    files, stamps, manifest = prepare(args)
    # A missing retained file after a completed phase is a failed lock.
    # Never silently replace it with a new measurement.
    previous = args.output / "oracles.tsv"
    if previous.exists() or (args.output / "first").exists():
        require(previous.is_file(), "Missing retained Original inventory")
        for key in FLAGS:
            require((args.output / ("original-" + key) / "record.json").is_file(),
                    f"Missing retained Original {key}")
    for suffix in ("first", "complete"):
        published = args.output / suffix
        if published.exists():
            verify(published)
            for row in read(published / "runs.tsv"):
                run_name = f"{row['scenario']}-t{row['requested']}-r{row['repeat']}"
                recorded = load_record(args.output / run_name)
                require(row == {k: str(v) for k, v in recorded.items()}, "Changed retained measurement")
    controls = {key: original(args, files, key) for key in FLAGS}
    inventory = [entry[0] for entry in controls.values()]
    if previous.exists():
        require(read(previous) == [{k: str(v) for k, v in r.items()} for r in inventory],
                "Original inventory differs")
    else:
        BASE["save"](previous, inventory)
    stamps.update({key + "-golden": fixed(entry[1]) for key, entry in controls.items()})
    protected = {**files, **{key + "-golden": entry[1] for key, entry in controls.items()}}

    def intact():
        require(stamps == {k: fixed(p) for k, p in protected.items()}
                and not os.path.lexists(str(files["bgzf"]) + ".csi"), "Locked artifact changed")
        require(sha(LOCK) == manifest["locks"] and sha(Path(__file__)) == manifest["runner"]
                and check_package(files["archive"], args.candidate) == manifest["package"],
                "Candidate changed")

    intact()
    if args.original_only:
        os.close(lock)
        return
    results, skips, timings = [], [], {}
    for rep in range(1, 2 if gate_only else 4):
        for scenario, n in rows_for_round(rep):
            times = timings.setdefault((scenario, n), [])
            reason = repeat_reason(times)
            if reason:
                skips.append(dict(scenario=scenario, requested=n, repeat=rep, reason=reason))
                continue
            intact()
            r = candidate(args, files, scenario, n, rep, controls[SOURCES[scenario]])
            results.append(r)
            times.append(r["wall_s"])
        intact()
        if rep == 1:
            publish_tables(args.output, manifest, inventory, results, skips, True)
    if not gate_only:
        publish_tables(args.output, manifest, inventory, results, skips, False)
    os.close(lock)


if __name__ == "__main__":
    os.umask(0o077)
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("output", "candidate", "archive", "vcftools", "bgzf", "plain", "bcf", "verify"):
        cli.add_argument("--" + name, type=Path)
    cli.add_argument("--scratch", default=Path("/dev/shm"), type=Path)
    cli.add_argument("--original-only", action="store_true")
    args = cli.parse_args()
    if args.verify:
        verify(args.verify)
    elif all((args.output, args.candidate, args.archive, args.vcftools, args.bgzf, args.plain, args.bcf)):
        run(args)
    else:
        cli.error("Specify --verify DIR or supply the inputs, original, package paths and private output")
