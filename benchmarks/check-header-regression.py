#!/usr/bin/env python3
"""Reproduce the FILTER-order change on the same files with both portable releases."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
C = runpy.run_path(str(HERE / "check-v101-cultivar.py"))
M, need, sha = (C[k] for k in ("M", "need", "sha"))
old = runpy.run_path(str(HERE / "run-release-v1.py"))


def package(driver, path):
    binary = path.parent / path.name.removesuffix(".tar.gz") / "bin/vcftools-ng"
    driver["check_file"](path, driver["identity"]()["archive"])
    return binary, driver["check_package"](path, binary)


def verify_pair(original, before, after):
    a, b = original.read_bytes(), before.read_bytes()
    need(after.read_bytes() == a, "v1.0.1 differs from VCFtools")
    lines = a.split(b"\n", 3)
    need(len(lines) == 4 and lines[1].startswith(b"##FILTER=<ID=MONOALLELIC,")
         and lines[2].startswith(b"##FILTER=<ID=PASS,")
         and b == b"\n".join([lines[0], lines[2], lines[1], lines[3]]),
         "Difference is not limited to the two FILTER declarations")
    head, one, two, tail = b.split(b"\n", 3)
    return sha256(b"\n".join([head, two, one, tail])).hexdigest()


def run(args):
    C["RUNNER"]["checks"]()
    M.check_file(args.vcftools, M.identity()["vcftools"])
    before = package(old, args.previous)
    after = package(vars(M), args.archive)
    need(not args.output.is_relative_to(HERE.parent) and not args.output.is_relative_to(args.input),
         "Use a private work directory outside the dataset and source tree")
    args.output.mkdir(mode=0o700)
    results = []
    for name in C["DATASETS"]:
        root = args.input / name
        work = args.output / name
        work.mkdir()
        locks = C["fixtures"](name)
        for file in ("subset.vcf", "subset.vcf.gz", "subset.vcf.gz.tbi"):
            M.check_file(root / file, locks[file])
        need(not (root / "subset.vcf.gz.csi").exists(), "Unexpected competing index")
        C["masks"](root, work)
        for pct in C["SIZES"]:
            selected = C["flags"](root, work, "bgzf", pct, "keep")
            ref = work / ("original-" + pct)
            C["run_one"](args.vcftools, selected + ["--recode", "--recode-INFO-all"], ref)
            C["run_one"](args.vcftools, selected + ["--counts"], work / ("counts-" + pct))
            counts = work / ("counts-" + pct + ".frq.count")
            original = ref.with_suffix(".recode.vcf")
            for how in ("keep", "remove"):
                opts = C["flags"](root, work, "bgzf", pct, how)
                opts.extend(["--counts", "--recode-vcf", "--recode-INFO-all", "--threads", "4"])
                outputs = []
                for label, binary in (("v100", before[0]), ("v101", after[0])):
                    prefix = work / (label + "-" + pct + "-" + how)
                    C["run_one"](binary, opts, prefix)
                    log = prefix.with_suffix(".log").read_text().splitlines()
                    need("Effective threads: 4" in log and "Exit status: success" in log
                         and "Selected backend: indexed-regions" in log, "Wrong backend or CPU limit")
                    subprocess.run(["cmp", "--silent", counts, prefix.with_suffix(".frq.count")], check=True)
                    outputs.append(prefix.with_suffix(".recode.vcf"))
                restored = verify_pair(original, *outputs)
                results.append({"set": name, "percent": pct, "selection": how, "threads": 4,
                                "original": sha(original), "v101": sha(outputs[1]),
                                "v100_with_lines_2_3_restored": restored, "v100": sha(outputs[0]),
                                "counts": sha(counts), "check": "PASS"})
    need(before == package(old, args.previous) and after == package(vars(M), args.archive),
         "Package changed during comparison")
    M.BASE["save"](args.output / "header-regression.tsv", results)
    print("PASS", len(results), "pairs. Only lines 2 and 3 differed in v1.0.0. Counts agree.")


if __name__ == "__main__":
    os.umask(0o077)
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ("input", "output", "vcftools", "archive", "previous"):
        cli.add_argument("--" + key, type=lambda p: Path(p).resolve(), required=True)
    run(cli.parse_args())
