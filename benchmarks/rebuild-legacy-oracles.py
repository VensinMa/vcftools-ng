#!/usr/bin/env python3
"""Rebuild the three VCFtools 0.1.17 references for run-development-gate.sh."""
import argparse
import csv
import os
from pathlib import Path
import runpy
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
LOCK = HERE / "results/v0114-real-filter-subset/baseline.lock.tsv"
ORIGINAL = HERE / "results/epyc-20261226/original.sha256"
server = runpy.run_path(str(HERE / "server-baseline.py"))
sha, require = server["sha"], server["require"]


def check(path, spec, key):
    require(path.is_file() and path.stat().st_size == int(spec[key+"_bytes"])
            and sha(path) == spec[key+"_sha256"], f"Missing or changed {key}")


def run(args):
    with LOCK.open() as f:
        spec = dict(csv.reader(f, delimiter="\t"))
    expected, executable = ORIGINAL.read_text().strip().split(maxsplit=1)
    binary = (args.original or Path(executable)).resolve()
    require(sha(binary) == expected, "Expected the locked VCFtools 0.1.17 executable")
    prefix = args.archive.resolve() / "tests/fixtures/osmanthus412.23chr_100k"
    bgzf = Path(str(prefix)+".vcf.gz")
    competing = Path(str(bgzf)+".csi")
    require(not (competing.exists() or competing.is_symlink()), "Unexpected VCF CSI")
    inputs = dict(bgzf=bgzf, plain=args.archive.resolve() / "data/osmanthus412.subset.vcf",
                  bcf=Path(str(prefix)+".bcf"))
    for key, path in inputs.items():
        check(path, spec, key)
    check(Path(str(bgzf)+".tbi"), spec, "bgzf_index")
    check(Path(str(prefix)+".bcf.csi"), spec, "bcf_index")
    dest = args.out.absolute()
    dest.mkdir(mode=0o700)
    stage = dest / "work"
    stage.mkdir()
    checks = []
    for key, kind in (("bgzf", "gzvcf"), ("plain", "vcf"), ("bcf", "bcf")):
        output = stage / (kind+".vcf")
        with output.open("xb") as out, (dest / (kind+".stderr")).open("xb") as err:
            subprocess.run([binary, "--"+kind, inputs[key], *spec["workload"].split(),
                            "--out", dest / kind], cwd=dest, stdout=out, stderr=err, check=True)
        check(output, spec, "golden_"+key)
        check(inputs[key], spec, key)
        checks.append(dict(format=kind, original=expected, input=spec[key+"_sha256"],
                           bytes=output.stat().st_size, sha256=spec["golden_"+key+"_sha256"],
                           status="PASS"))
        print(kind, "PASS", flush=True)
    require(sha(binary) == expected, "Original changed during recovery")
    server["save"](dest / "verification.tsv", checks)
    shutil.copyfile(LOCK, dest / LOCK.name)
    stage.rename(dest / "golden")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="root created by rebuild-legacy-fixtures.sh")
    parser.add_argument("out", type=Path, help="new private BASELINE_ROOT")
    parser.add_argument("--original", type=Path)
    os.umask(0o077)
    run(parser.parse_args())
