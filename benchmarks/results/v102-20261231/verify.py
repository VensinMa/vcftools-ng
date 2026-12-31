#!/usr/bin/env python3
"""Verify the v1.0.2 release from compact records, optionally with the Linux tarball."""
import argparse
import importlib.util
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parents[1]
REPO = BENCH.parent
V = runpy.run_path(str(BENCH / "run-release-v102.py"))
M = V["matrix"]
need, sha, read = M.require, M.sha, M.read


def verify(check_source=False, archive=None):
    hashes = M.BASE["read_hashes"](ROOT / "SHA256SUMS")
    files = {str(p.relative_to(ROOT)) for p in ROOT.rglob("*") if p.is_file()
             and p != ROOT / "SHA256SUMS" and "__pycache__" not in p.parts}
    need(files == set(hashes) and all(sha(ROOT / k) == v for k, v in hashes.items()),
         "Evidence changed")
    info = json.loads((ROOT / "build.json").read_text())
    # Reuse the v1.0.1 build and package checks on our own paths and locks.
    spec = importlib.util.spec_from_file_location("v101", BENCH / "results/v101-20261227/verify.py")
    prior = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(prior)
    prior.ROOT = ROOT
    prior.M = M
    prior.verify_build(info)
    common = prior.previous_checks()
    need(info["version"] == M.VERSION and info["archive"] == M.identity()["archive"][1]
         and info["native"] == info["clean"] and info["release_tests"] == 31
         and info["sanitized_tests"] == 30, "Unexpected build")
    if archive is not None:
        prior.package_identity(archive, info)
    if check_source:
        common.verify_source()
        tests = M.BASE["read_hashes"](ROOT / "tests.sha256")
        need(set(tests) == {"tests/recode_header.sh", "tests/differential.sh",
                            "tests/golden/SHA256SUMS", "tests/bgzf_ranges.py", "tests/bgzf_planner.cpp"},
             "Unexpected test lock")
        need(all(sha(REPO / f) == digest for f, digest in tests.items()), "Changed tests")
    dev = BENCH / "results/count-startup-20261231"
    previous = M.BASE["read_hashes"](dev / "source.sha256")
    current = M.BASE["read_hashes"](ROOT / "source.sha256")
    need(previous.keys() == current.keys()
         and {f for f in previous if previous[f] != current[f]} == {"VERSION"},
         "Development and release source differ")
    common.development(info)
    meta = {r["key"]: r["value"] for r in read(ROOT / "development/manifest.tsv")}
    need(meta["git_tree_state"] == "clean", "Development checkout changed")
    V["differential"].verify(ROOT / "differential", info["package"])
    q = ROOT / "qualification"
    V["verify"](q)
    manifest = json.loads((q / "manifest.json").read_text())
    need(manifest["package"] == info["package"], "Wrong package identity")
    need((q / "original.tsv").read_bytes() ==
         (BENCH / "results/v101-20261227/qualification/original.tsv").read_bytes(),
         "Changed VCFtools reference")
    rows = read(q / "runs.tsv")
    need(len(rows) == (48 if manifest["gate_only"] else 144) and not read(q / "skipped.tsv"),
         "Unexpected run count")
    for row in rows:
        if row["scenario"] == "bgzf_auto_csi" and row["requested"] != "1":
            need(row["backend"] == "fast-filter-recode-bgzf-blocks" and row["new_csi"] == "-",
                 "Expected independent BGZF block scan")
    chart = runpy.run_path(str(BENCH / "plot-launch.py"))
    need(chart["render"](ROOT) == (ROOT / "report.html").read_text(), "Changed interactive report")
    print("PASS v1.0.2 release evidence,", len(rows), "full comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-source", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    verify(args.check_source, args.archive)
