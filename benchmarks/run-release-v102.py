#!/usr/bin/env python3
"""Qualify v1.0.2 with the frozen v1 EPYC runner and new package hashes.

The original v1.0.0 scripts participate in their own recorded SHA-256
identities. Load private module instances so previous matrices remain verifiable.
"""
import argparse
import importlib.util
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "results/v102-20261231"
VERSION = "1.0.2"


def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


matrix = load("run-release-v1")
matrix.VERSION = VERSION
matrix.OUT = OUT
matrix.LOCK = OUT / "qualification-inputs.tsv"
differential = load("check-launch-differential")
differential.RELEASE = vars(matrix)
differential.DRIVER = Path(__file__).resolve()


def checks():
    pinned = matrix.identity()
    for filename in ("run-release-v1.py", "run-release-v101.py", "run-release-v102.py", "check-launch-differential.py",
                     "server-baseline.py", "run-development-gate.sh",
                     "check-v101-cultivar.py", "check-header-regression.py"):
        matrix.check_file(HERE / filename, pinned[filename])
    prior = {r["asset"]: (int(r["bytes"]), r["sha256"]) for r in matrix.read(
        HERE / "results/v101-20261227/qualification-inputs.tsv")}
    matrix.require(all(pinned[k] == v for k, v in prior.items() if k != "archive")
                   and pinned["archive"] != prior["archive"], "Unexpected change in release inputs")


def verify(dest):
    checks()
    matrix.verify(dest)
    current = json.loads((dest / "manifest.json").read_text())
    matrix.require(current["scratch"] == "tmpfs", "Expected tmpfs output")
    original = matrix.read(HERE / "results/v101-20261227/qualification/original.tsv")
    rows = matrix.read(dest / "original.tsv")
    matrix.require(len(original) == len(rows) == len(matrix.FLAGS), "Missing Original reference")
    for before, after in zip(original, rows):
        matrix.require(all(before[k] == after[k] for k in
                           ("source", "input_sha256", "sites", "kept", "bytes", "sha256", "check")),
                       "New Original outputs differ from the previous release")


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("output", "candidate", "archive", "vcftools", "bgzf", "plain", "bcf", "fixtures", "verify"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--scratch", default=Path("/dev/shm"), type=Path)
    parser.add_argument("--original-only", action="store_true")
    parser.add_argument("--differential", action="store_true", help="Run the cumulative portable checks")
    args = parser.parse_args()
    checks()
    if args.verify:
        if args.differential:
            differential.verify(args.verify)
        else:
            verify(args.verify)
        return
    if not all((args.output, args.candidate, args.archive)):
        parser.error("Supply --output, --candidate and --archive, or --verify DIR")
    if args.differential:
        if not args.fixtures or args.original_only:
            parser.error("The differential suite requires --fixtures and runs against the candidate")
        differential.run(args)
        return
    if not all((args.vcftools, args.bgzf, args.plain, args.bcf)):
        parser.error("Supply --vcftools, --bgzf, --plain and --bcf")
    matrix.run(args)
    if not args.original_only:
        verify(args.output / ("first" if os.environ.get("GATE_ONLY", "1") == "1" else "complete"))


if __name__ == "__main__":
    main()
