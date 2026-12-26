#!/usr/bin/env python3
"""Untimed VCFtools 0.1.17 comparison for default recode and filtered counts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import re
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
RUNNER = BENCH / "check-default-recode.py"
runner = runpy.run_path(str(RUNNER))
server, require, sha = runner["server"], runner["require"], runner["sha"]
require(runner["OPTS"][-2:] == ["--counts", "--recode"], "Unexpected default recode flags")
OPTIONS = {name: runner["OPTS"][:-2] + ["--" + name] for name in ("counts", "recode")}
ARTIFACTS = {"counts": ("frq.count", "counts_sha256"), "recode": ("recode.vcf", "vcf_sha256")}
JOBS = [(k, name) for k in runner["SIZES"] for name in OPTIONS]


def locks(compressed):
    root = server["FIRST"]
    baseline = server["read_hashes"](root / "oracle.sha256")
    for name in ("inputs.sha256", "original.sha256"):
        require(sha(root / name) == baseline[name], f"Changed lock {name}")
    expected = {"original": (root / "original.sha256").read_text().split()[0],
                "subset.vcf.gz": server["read_hashes"](root / "inputs.sha256")["subset.vcf.gz"]}
    prior = runner["locks"]()
    for k in runner["SIZES"]:
        name = f"spread-{k}.txt"
        expected[name] = prior[name]
    for p in (Path(__file__), RUNNER, BENCH / "run-scaling.py", compressed / "raw.tsv"):
        expected[p.name] = sha(p)
    return expected


def references(compressed):
    runner["verify"](compressed)
    return {int(row["samples"]): row for row in server["read_tsv"](compressed / "raw.tsv")
            if row["cmp"] == "REFERENCE"}


def verify(out, compressed):
    refs = references(compressed)
    meta = json.loads((out / "manifest.json").read_text())
    require(meta["hashes"] == dict(locks(compressed), **{"checks.tsv": sha(out / "checks.tsv")})
            and meta["options"] == OPTIONS and meta["original"] == "VCFtools 0.1.17"
            and meta["jobs"] == 8 and not meta["timed"], "Changed inputs, script, table or settings")
    failures = []
    for row, (k, name) in zip(server["read_tsv"](out / "checks.tsv"), JOBS, strict=True):
        ext, field = ARTIFACTS[name]
        require(row["samples"] == str(k) and row["artifact"] == ext
                and row["expected_kept"] == refs[k]["kept"] and row["expected_sha256"] == refs[k][field],
                f"Invalid reference for {k} {name}")
        if (row["status"] != "PASS" or row["kept"] != refs[k]["kept"]
                or row["original_sha256"] != refs[k][field] or int(row["bytes"]) <= 0):
            failures.append(f"{k} {name} {row['status']}")
    require(not failures, "Original checks failed: " + ", ".join(failures))
    print(f"Original VCFtools 0.1.17: {len(JOBS)} matching outputs")


def run(args):
    server["check_environment"]()
    source, out = args.input.resolve(), args.output.resolve()
    compressed, binary = args.compressed.resolve(), args.original.resolve()
    require(not out.is_relative_to(BENCH.parent), "Use a new private output outside the repository")
    refs = references(compressed)
    hashes = locks(compressed)
    require(sha(binary) == hashes["original"] and sha(source) == hashes["subset.vcf.gz"],
            "Expected locked VCFtools 0.1.17 and 230k input")
    with gzip.open(source, "rb") as stream:
        names = next(line for line in stream if line.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    require(len(names) == len(set(names)) == 412, "Unexpected sample header")
    out.mkdir(mode=0o700)
    private = out / "private"
    private.mkdir(mode=0o700)
    masks = {k: runner["scaling"]["sample_list"](private, names, k, "spread")[1] for k in refs}
    require(all(sha(p) == hashes[p.name] for p in masks.values()), "Changed spread masks")

    def check(job):
        k, name = job
        ext, field = ARTIFACTS[name]
        prefix = private / f"{name}-{k}"
        log, result = prefix.with_suffix(".stderr"), prefix.with_suffix("." + ext)
        row = dict(samples=k, artifact=ext, kept=-1, expected_kept=refs[k]["kept"], bytes=0,
                   original_sha256="", expected_sha256=refs[k][field], status="EXECUTION_ERROR")
        try:
            with log.open("xb") as err:
                rc = subprocess.run([binary, "--gzvcf", source, "--keep", masks[k], *OPTIONS[name],
                                     "--out", prefix], cwd=private, stdout=err, stderr=subprocess.STDOUT,
                                    env={**os.environ, **runner["scaling"]["timing"]["LIMITS"]}).returncode
            if rc or not result.is_file() or not result.stat().st_size:
                return row
            text = log.read_bytes()
            match = re.search(rb"After filtering, kept (\d+) out of a possible 230000 Sites", text)
            row.update(kept=int(match[1]) if match else -1, bytes=result.stat().st_size,
                       original_sha256=sha(result))
            if (f"After filtering, kept {k} out of 412 Individuals".encode() not in text
                    or str(row["kept"]) != row["expected_kept"]):
                row["status"] = "COUNTER_MISMATCH"
            elif row["original_sha256"] != row["expected_sha256"]:
                row["status"] = "DIFFERENT"
            else:
                row["status"] = "PASS"
                result.unlink()
        except OSError as exc:
            row["status"] = "IO_ERROR"
            prefix.with_suffix(".error").write_text(str(exc))
        return row

    with ThreadPoolExecutor(max_workers=8) as pool:
        rows = list(pool.map(check, JOBS))
    for row in rows:
        print(row["samples"], row["artifact"], row["status"], flush=True)
    server["save"](out / "checks.tsv", rows)
    hashes["checks.tsv"] = sha(out / "checks.tsv")
    server["write_json"](out / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), timed=False, original="VCFtools 0.1.17",
        options=OPTIONS, jobs=8, hashes=hashes, comparison="SHA-256 of counts and decoded VCF, no normalization"))
    require(sha(binary) == hashes["original"] and sha(source) == hashes["subset.vcf.gz"]
            and all(sha(p) == hashes[p.name] for p in masks.values()), "Changed executable, input or masks")
    verify(out, compressed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "original", "compressed", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    os.umask(0o077)
    run(parser.parse_args())
