#!/usr/bin/env python3
"""Compare the v1.0.1 package with VCFtools 0.1.17 on two private 157-sample sets."""
import argparse
import gzip
import json
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import time

HERE = Path(__file__).resolve().parent
RUNNER = runpy.run_path(str(HERE / "run-release-v101.py"))
M = RUNNER["matrix"]
need, sha, read = M.require, M.sha, M.read
LOCK = M.OUT / "cultivar-inputs.tsv"
FORMATS = {"bgzf": ("--gzvcf", "subset.vcf.gz"), "plain": ("--vcf", "subset.vcf"),
           "bcf": ("--bcf", "subset.bcf")}
STATS = {"frq.count": "--counts", "frq": "--freq", "ldepth": "--site-depth",
         "ldepth.mean": "--site-mean-depth", "lmiss": "--missing-site"}
PAIR = ("frq.count", "recode.vcf")
OUTPUTS = {"plain": PAIR, "stats": tuple(STATS), "compressed": ("recode.vcf",), "counts": ("frq.count",)}
SIZES = {"25": 39, "50": 79, "75": 118}
FULL = {"snp": 74075993, "indel": 9879473}
DATASETS = tuple(FULL)
BUDGETS = ("original", "auto", "32", "128")
SAMPLES, RECORDS = 157, 23000


def plan():
    for fmt in FORMATS:
        for n in M.THREADS:
            yield fmt, "seven", "plain", "all", n
        for n in ("auto", "1", "32"):
            yield fmt, "all", "plain", "all", n
            yield fmt, "stats", "stats", "all", n
        yield fmt, "seven", "compressed", "all", "auto"
        yield fmt, "seven", "counts", "all", "16"
        for ratio in SIZES:
            for how in ("keep", "remove"):
                for n in (("auto", "1", "64") if fmt == "bgzf" else ("auto",)):
                    yield fmt, ratio, "plain", how, n
                if fmt == "bgzf":
                    yield fmt, ratio, "compressed", how, "auto"


def fixtures(dataset):
    files = {r["input"]: (int(r["bytes"]), r["sha256"])
             for r in read(LOCK) if r["set"] == dataset}
    need(set(files) == {"subset.vcf", "subset.vcf.gz", "subset.vcf.gz.tbi", "subset.bcf",
                        "subset.bcf.csi", "source.vcf.gz", "source.vcf.gz.csi"}, "Incomplete fixture lock")
    return files


def metadata(dataset):
    return dict(dataset=dataset, files=sha(LOCK), runner=sha(Path(__file__)),
                controller=sha(HERE / "run-release-v101.py"), cases=len(list(plan())),
                filters=M.WORKLOAD, selections=SIZES, archive=M.identity()["archive"][1],
                original=M.identity()["vcftools"][1], samples=SAMPLES, sites=RECORDS)


def masks(root, work):
    with (root / "subset.vcf").open("rb") as f:
        names = next(line for line in f if line.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    need(len(set(names)) == len(names) == SAMPLES and all(names), "Invalid sample names")
    for ratio, k in SIZES.items():
        chosen = {i * (SAMPLES - 1) // (k - 1) for i in range(k)}
        for how in ("keep", "remove"):
            with (work / (how + ratio)).open("xb") as f:
                for i, name in enumerate(names):
                    if (i in chosen) == (how == "keep"):
                        f.write(name + b"\n")


def flags(root, work, fmt, case, how):
    opt, name = FORMATS[fmt]
    args = [opt, root / name]
    if case not in ("stats", "all"):
        args.extend(M.WORKLOAD)
    if case in SIZES:
        args.extend(["--" + how, work / (how + case)])
    return args


def run_one(program, options, prefix):
    with prefix.with_suffix(".stderr").open("xb") as log:
        start = time.monotonic()
        subprocess.run([program, *options, "--out", prefix], cwd=prefix.parent, check=True,
                       stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=log)
        return round(time.monotonic() - start, 6)


def reference_jobs():
    for fmt in FORMATS:
        for case in ("seven", "all", "stats", *SIZES):
            for suffix in (STATS if case == "stats" else PAIR):
                yield fmt, case, suffix


def generate(args, root, work):
    baseline = {}
    rows = []
    for fmt, case, suffix in reference_jobs():
        prefix = work / ("original-" + fmt + "-" + case + "-" + suffix.replace(".", "-"))
        opts = flags(root, work, fmt, case, "keep")
        opts += [STATS[suffix]] if suffix in STATS else ["--recode", "--recode-INFO-all"]
        seconds = run_one(args.vcftools, opts, prefix)
        data = Path(str(prefix) + "." + suffix)
        with data.open("rb") as f:
            kept = (sum(1 for line in f if not line.startswith(b"#")) if suffix == "recode.vcf"
                    else sum(1 for _ in f) - 1)
        need(0 < kept <= RECORDS, "Empty or oversized Original output")
        row = dict(format=fmt, case=case, output=suffix, kept=kept, seconds=seconds,
                   bytes=data.stat().st_size, sha256=sha(data))
        rows.append(row)
        baseline[fmt, case, suffix] = data, row
    return baseline, rows


def compare(args, root, work, baseline):
    request = {"plain": ["--counts", "--recode-vcf", "--recode-INFO-all"],
               "stats": list(STATS.values()), "compressed": ["--recode", "--recode-INFO-all"],
               "counts": ["--counts"]}
    rows, matches = [], []
    for number, (fmt, case, out, how, n) in enumerate(plan(), 1):
        prefix = work / f"test-{number}"
        opts = flags(root, work, fmt, case, how) + request[out]
        if n != "auto":
            opts.extend(["--threads", n])
        seconds = run_one(args.candidate, opts, prefix)
        log = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
                   if ": " in line)
        need(log["Exit status"] == "success", "Candidate stopped early")
        if out == "compressed":
            with gzip.open(prefix.with_suffix(".recode.vcf.gz"), "rb") as src, \
                    prefix.with_suffix(".recode.vcf").open("xb") as dst:
                shutil.copyfileobj(src, dst, 4 << 20)
        for suffix in OUTPUTS[out]:
            actual = prefix.with_suffix("." + suffix)
            ref, info = baseline[fmt, case, suffix]
            subprocess.run(["cmp", "--silent", actual, ref], check=True)
            digest = sha(actual)
            need(info["bytes"] == actual.stat().st_size and digest == info["sha256"]
                 and int(log["Kept sites"]) == info["kept"], "Changed result")
            matches.append(dict(trial=number, output=suffix, bytes=actual.stat().st_size,
                                sha256=digest, check="PASS"))
        rows.append(dict(trial=number, format=fmt, case=case, mode=out, selection=how, requested=n,
                         effective=log["Effective threads"], samples=log["Selected samples"],
                         kept=log["Kept sites"], backend=log["Selected backend"], seconds=seconds))
        for suffix in OUTPUTS[out]:
            prefix.with_suffix("." + suffix).unlink()
        if out == "compressed":
            prefix.with_suffix(".recode.vcf.gz").unlink()
    return rows, matches


def full_counts(args, root, work):
    """Unfiltered counts exercise every record, including rare multiallelic sites."""
    opts = ["--gzvcf", root / "source.vcf.gz", "--counts"]
    ref = work / "full-original.frq.count"
    rows = []
    for n in BUDGETS:
        print("Full counts", args.dataset, n, flush=True)
        prefix = work / ("full-" + n)
        target = prefix.with_suffix(".frq.count")
        if n == "original":
            sec = run_one(args.vcftools, opts, prefix)
            with ref.open("rb") as f:
                need(next(f).startswith(b"CHROM\tPOS\tN_ALLELES\tN_CHR"), "Unexpected counts header")
            sites = int(subprocess.check_output(["wc", "-l", ref]).split()[0]) - 1
            effective, backend = "1", "VCFtools 0.1.17"
        else:
            threads = [] if n == "auto" else ["--threads", n]
            sec = run_one(args.candidate, opts + threads, prefix)
            log = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
                       if ": " in line)
            effective, backend = log["Effective threads"], log["Selected backend"]
            need(log["Exit status"] == "success" and int(log["Selected samples"]) == SAMPLES
                 and int(log["Total sites"]) == FULL[args.dataset], "Incomplete counts scan")
            sites = int(log["Kept sites"])
            subprocess.run(["cmp", "--silent", ref, target], check=True)
        need(sites == FULL[args.dataset], "Unexpected record count")
        row = dict(requested=n, effective=effective, backend=backend, seconds=sec, records=sites,
                   bytes=target.stat().st_size, sha256=sha(target), check="PASS")
        if n != "original":
            need(row["sha256"] == rows[0]["sha256"], "Counts digest differs")
            target.unlink()
        rows.append(row)
    need(sha(ref) == rows[0]["sha256"], "Changed count reference")
    return rows


def verify(folder, package=None):
    summary = json.loads((folder / "manifest.json").read_text())
    dataset = summary["locks"]["dataset"]
    need(dataset in DATASETS and summary["locks"] == metadata(dataset)
         and (package is None or package == summary["package"]), "Input or program changed")
    fixtures(dataset)
    refs = read(folder / "original.tsv")
    rows = read(folder / "runs.tsv")
    matches = read(folder / "matches.tsv")
    need(len(rows) == len(list(plan())) and len(refs) == len(list(reference_jobs()))
         and len(matches) == sum(len(OUTPUTS[j[2]]) for j in plan()), "Incomplete comparison set")
    gold = {}
    for job, r in zip(reference_jobs(), refs):
        fmt, case, suffix = job
        need(job == (r["format"], r["case"], r["output"]) and int(r["bytes"]) > 0
             and 0 < int(r["kept"]) <= RECORDS and float(r["seconds"]) > 0
             and len(r["sha256"]) == 64, "Invalid Original reference")
        if case in ("all", "stats"):
            need(int(r["kept"]) == RECORDS, "Lost unfiltered sites")
        if fmt == "plain":
            need(gold["bgzf", case, suffix]["sha256"] == r["sha256"], "Text references differ")
        gold[job] = r
    index = 0
    for number, (job, row) in enumerate(zip(plan(), rows), 1):
        fmt, case, out, how, n = job
        need(job == tuple(row[k] for k in ("format", "case", "mode", "selection", "requested"))
             and int(row["trial"]) == number and int(row["effective"]) == M.allocation(n)
             and int(row["samples"]) == SIZES.get(case, SAMPLES) and row["backend"]
             and float(row["seconds"]) > 0, "Unexpected thread or sample budget")
        for suffix in OUTPUTS[out]:
            ref = gold[fmt, case, suffix]
            match = matches[index]
            need(int(match["trial"]) == number and match["output"] == suffix and match["check"] == "PASS"
                 and match["bytes"] == ref["bytes"] and match["sha256"] == ref["sha256"]
                 and row["kept"] == ref["kept"], "Unexpected output identity")
            index += 1
    full = read(folder / "full-counts.tsv")
    need([r["requested"] for r in full] == list(BUDGETS), "Missing full counts comparison")
    for r in full:
        ceiling = 1 if r["requested"] == "original" else M.allocation(r["requested"])
        allowed = (ceiling, 192) if r["requested"] == "auto" else (ceiling,)
        need(int(r["records"]) == FULL[dataset] and int(r["effective"]) in allowed and r["backend"]
             and float(r["seconds"]) > 0 and r["check"] == "PASS" and int(r["bytes"]) > 0
             and len(r["sha256"]) == 64 and all(r[k] == full[0][k] for k in ("bytes", "sha256")),
             "Invalid full counts comparison")
    print(dataset, "PASS", len(refs), "Original references,", len(rows), "commands,", index,
          "subset files and", len(full) - 1, "full counts comparisons")


def run(args):
    M.BASE["check_environment"]()
    need(os.sched_getaffinity(0) == M.CPUS, "Use the full EPYC CPU set")
    root, out = args.input.resolve(), args.output.resolve()
    need(not out.is_relative_to(HERE.parent) and not out.is_relative_to(root),
         "Use a new private output directory outside the checkout and the input set")
    args.vcftools = args.vcftools.resolve()
    args.candidate = args.candidate.resolve()
    files = {root / name: record for name, record in fixtures(args.dataset).items()}
    files.update({args.vcftools: M.identity()["vcftools"], args.archive: M.identity()["archive"]})
    need(not (root / "subset.vcf.gz.csi").exists() and not (root / "source.vcf.gz.tbi").exists(),
         "Unexpected competing index")
    for path, spec in files.items():
        M.check_file(path, spec)
    package = M.check_package(args.archive, args.candidate)
    locks = metadata(args.dataset)
    out.mkdir(mode=0o700)
    work = out / "work"
    work.mkdir()
    masks(root, work)
    baseline, reference = generate(args, root, work)
    print("Original references ready", args.dataset, len(reference), flush=True)
    trials, results = compare(args, root, work, baseline)
    print("Subset PASS", len(trials), "commands", len(results), "files", flush=True)
    full = full_counts(args, root, work)
    for data, row in baseline.values():
        M.check_file(data, (row["bytes"], row["sha256"]))
    for path, spec in files.items():
        M.check_file(path, spec)
    need(locks == metadata(args.dataset) and M.check_package(args.archive, args.candidate) == package,
         "Release identity changed")
    evidence = out / "evidence"
    evidence.mkdir()
    M.BASE["write_json"](evidence / "manifest.json", dict(locks=locks, package=package))
    for name, rows in (("original", reference), ("runs", trials), ("matches", results)):
        M.BASE["save"](evidence / (name + ".tsv"), rows)
    M.BASE["save"](evidence / "full-counts.tsv", full)
    verify(evidence, package)


if __name__ == "__main__":
    os.umask(0o077)
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("input", "output", "candidate", "archive", "vcftools", "verify"):
        cli.add_argument("--" + key, type=Path)
    cli.add_argument("--dataset", choices=DATASETS)
    args = cli.parse_args()
    RUNNER["checks"]()
    if args.verify:
        verify(args.verify)
    elif all((args.input, args.output, args.candidate, args.archive, args.vcftools, args.dataset)):
        run(args)
    else:
        cli.error("Specify --verify DIR or supply both program paths, archive, dataset, input and output")
