#!/usr/bin/env python3
"""Make independent five-output chromosome references from the locked full BGZF."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import runpy
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
V1 = HERE / "results/v1-20261226"
baseline = runpy.run_path(str(HERE / "server-baseline.py"))
require, sha, read = (baseline[k] for k in ("require", "sha", "read_tsv"))
CHROMOSOMES = {"chr1": 820100, "chr3": 463227}
ARTIFACTS = {row["option"]: row["artifact"] for row in read(V1 / "original/checks.tsv")}
INPUTS = json.loads((V1 / "whole/manifest.json").read_text())["workload"]["inputs"]
ORIGINAL = json.loads((V1 / "original/manifest.json").read_text())["hashes"]["original"]


def verify(out):
    meta = json.loads((out / "manifest.json").read_text())
    require(meta["checker"] == sha(Path(__file__)) and meta["inputs"] == INPUTS
            and meta["original"] == ORIGINAL and meta["records"] == CHROMOSOMES,
            "Wrong reference provenance")
    result = {chrom: {} for chrom in CHROMOSOMES}
    for row in read(out / "original.tsv"):
        chrom, suffix = row["chromosome"], row["artifact"]
        n = CHROMOSOMES[chrom]
        require(row["sites"] == row["rows"] == str(n) and row["samples"] == "412"
                and suffix == ARTIFACTS[row["option"]] and suffix not in result[chrom]
                and row["status"] == "PASS" and int(row["bytes"]) > 0
                and len(row["sha256"]) == 64, f"Invalid reference for {chrom} {suffix}")
        result[chrom][suffix] = row["sha256"]
    require(all(set(r) == set(ARTIFACTS.values()) for r in result.values()), "Missing references")
    return result


def run(args):
    source, original, bcftools = (p.resolve() for p in (args.input, args.original, args.bcftools))
    out = args.output.resolve()
    require(not out.is_relative_to(HERE.parent), "Use private scratch storage outside the repository")
    require(sha(original) == ORIGINAL and not os.path.lexists(str(source) + ".csi")
            and sha(Path(str(source) + ".tbi")) == INPUTS["tbi"] and sha(source) == INPUTS["bgzf"],
            "Wrong Original, BGZF, TBI or unexpected CSI")
    out.mkdir(mode=0o700)
    meta = dict(utc=datetime.now(timezone.utc).isoformat(), inputs=INPUTS, original=ORIGINAL,
                bcftools=sha(bcftools), checker=sha(Path(__file__)), records=CHROMOSOMES,
                extraction="bcftools view --no-version -r CHR -Ov", reference="VCFtools 0.1.17 --vcf",
                extracted_sha256={})
    rows = []
    for chrom, n in CHROMOSOMES.items():
        print(f"Checking {chrom} with VCFtools 0.1.17", flush=True)
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            private = Path(tmp)
            plain = private / "region.vcf"
            subprocess.run([bcftools, "view", "--no-version", "-r", chrom, "-Ov", "-o", plain, source],
                           check=True)
            meta["extracted_sha256"][chrom] = sha(plain)

            def check(option):
                suffix = ARTIFACTS[option]
                prefix = private / option[2:]
                run = subprocess.run([original, "--vcf", plain, option, "--out", prefix], cwd=tmp,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True)
                output = prefix.with_suffix("." + suffix)
                with output.open("rb") as f:
                    count = sum(1 for _ in f) - 1
                require(f"After filtering, kept {n} out of a possible {n} Sites".encode() in run.stdout
                        and b"After filtering, kept 412 out of 412 Individuals" in run.stdout and count == n,
                        f"Unexpected {chrom} {option} counts")
                return dict(chromosome=chrom, option=option, artifact=suffix, samples=412, sites=n,
                            rows=count, bytes=output.stat().st_size, sha256=sha(output), status="PASS")

            with ThreadPoolExecutor(max_workers=5) as pool:
                rows.extend(pool.map(check, ARTIFACTS))
    baseline["save"](out / "original.tsv", rows)
    baseline["write_json"](out / "manifest.json", meta)
    verify(out)
    print(f"PASS {len(rows)} chromosome references")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "bcftools", "original", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    run(parser.parse_args())
