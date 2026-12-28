#!/usr/bin/env python3
"""Verify the archived v1.0.1 results without private plant data."""
import argparse
from datetime import datetime
import importlib.util
import json
import re
from pathlib import Path
import runpy
import tarfile
from hashlib import sha256

ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parents[1]
REPO = BENCH.parent
V = runpy.run_path(str(BENCH / "run-release-v101.py"))
M = V["matrix"]
need, sha, read = M.require, M.sha, M.read


def previous_checks():
    # Reuse the exact 2.3 million record and source-list checks from v1.0.0.
    p = BENCH / "results/launch-20261227/verify.py"
    spec = importlib.util.spec_from_file_location("launch", p)
    verifier = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verifier)
    verifier.ROOT = ROOT
    return verifier


def package_identity(archive, info):
    M.check_file(archive, M.identity()["archive"])
    folder = "vcftools-ng-v" + M.VERSION + "-linux-x86_64/"
    entries = {"launcher": "bin/vcftools-ng", "binary": "libexec/vcftools-ng.bin",
               "helper": "libexec/bcftools.bin"}
    with tarfile.open(archive, "r:gz") as tf:
        for k, path in entries.items():
            item = tf.getmember(folder + path)
            need(item.isfile() and item.mode & 0o111 and
                 sha256(tf.extractfile(item).read()).hexdigest() == info["package"][k],
                 "Executable identity changed")
    print("PASS archive and bundled executables")


def validate_regression():
    rows = read(ROOT / "header-regression.tsv")
    expected = {(label, k, how) for label in ("snp", "indel") for k in ("25", "50", "75")
                for how in ("keep", "remove")}
    for label in ("snp", "indel"):
        gold = {(r["case"], r["output"]): r for r in read(ROOT / label / "original.tsv")
                if r["format"] == "bgzf"}
        for r in rows:
            if r["set"] != label:
                continue
            key = label, r["percent"], r["selection"]
            need(key in expected and r["threads"] == "4", "Unexpected subset comparison")
            expected.remove(key)
            need(r["original"] == gold[r["percent"], "recode.vcf"]["sha256"]
                 and r["original"] == r["v101"] == r["v100_with_lines_2_3_restored"]
                 and r["v100"] != r["v101"] and len(r["v100"]) == 64
                 and r["counts"] == gold[r["percent"], "frq.count"]["sha256"]
                 and r["check"] == "PASS", "Invalid header regression record")
    need(not expected, "Missing subset comparison")
    print("PASS 12 checks of header order and unchanged counts")


def verify_build(info):
    need(re.fullmatch(r"[0-9a-f]{40}", info["commit"]) and re.fullmatch(r"[0-9a-f]{40}", info["tree"])
         and info["containers"] == ["CentOS 7", "Ubuntu 20.04"]
         and info["header_oracle"] == "PASS"
         and all(re.fullmatch(r"[0-9a-f]{64}", value) for value in
                 [info["sanitized"], info["clean"], *info["package"].values()]),
         "Unexpected build metadata")
    tests = read(ROOT / "tests.tsv")
    names = {}
    need(len(tests) == info["release_tests"] + info["sanitized_tests"], "Unexpected CTest total")
    for label, limit in (("Release", info["release_tests"]), ("ASan+UBSan", info["sanitized_tests"])):
        rows = [r for r in tests if r["build"] == label]
        names[label] = {r["name"] for r in rows}
        need(len(rows) == len(names[label]) == limit and "recode_header" in names[label]
             and all(int(r["number"]) == i and float(r["seconds"]) >= 0 and r["result"] == "PASS"
                     for i, r in enumerate(rows, 1)), "Invalid CTest evidence")
    need(names["Release"] == names["ASan+UBSan"] | {"thread_budget"}, "Inconsistent test coverage")
    need((ROOT / "host.tsv").read_bytes() ==
         (BENCH / "results/launch-20261227/host.tsv").read_bytes(), "Changed server configuration")
    print("PASS release and sanitizer coverage")


def verify(check_source=False, archive=None):
    hashes = M.BASE["read_hashes"](ROOT / "SHA256SUMS")
    present = {str(p.relative_to(ROOT)) for p in ROOT.rglob("*") if p.is_file()
               and p != ROOT / "SHA256SUMS" and "__pycache__" not in p.parts}
    need(present == set(hashes) and all(sha(ROOT / k) == v for k, v in hashes.items()),
         "Evidence changed")
    info = json.loads((ROOT / "build.json").read_text())
    need(info["version"] == M.VERSION and info["archive"] == M.identity()["archive"][1]
         and info["native"] == info["clean"] and len(info["commit"]) == 40
         and info["release_tests"] == 29 and info["sanitized_tests"] == 28,
         "Wrong build record")
    verify_build(info)
    prior = previous_checks()
    if check_source:
        prior.verify_source()
        tests = M.BASE["read_hashes"](ROOT / "tests.sha256")
        need(set(tests) == {"tests/recode_header.sh", "tests/differential.sh", "tests/golden/SHA256SUMS"},
             "Unexpected test lock")
        for filename, value in tests.items():
            need(sha(REPO / filename) == value, "Different regression tests")
    if archive is not None:
        package_identity(archive, info)
    manifest = json.loads((ROOT / "qualification/manifest.json").read_text())
    need(not manifest["gate_only"] and manifest["package"] == info["package"], "Incomplete release")
    V["verify"](ROOT / "qualification")
    need(len(read(ROOT / "qualification/runs.tsv")) == 144
         and not read(ROOT / "qualification/skipped.tsv"), "Expected three complete passes")
    timing = json.loads((ROOT / "elapsed.json").read_text())
    elapsed = (datetime.fromisoformat(timing["end"]) - datetime.fromisoformat(timing["begin"])).total_seconds()
    runs = read(ROOT / "qualification/runs.tsv")
    original = sum(float(x["wall_s"]) for x in read(ROOT / "qualification/original.tsv"))
    candidate = sum(float(x["wall_s"]) for x in runs)
    need(timing["elapsed_s"] == elapsed and timing["original_s"] == round(original, 6)
         and timing["candidate_s"] == round(candidate, 6)
         and timing["other_s"] == round(elapsed - original - candidate, 6) >= 0
         and timing["candidate_bytes"] == sum(int(x["bytes"]) for x in runs), "Changed timing totals")
    prior.development(info)
    dev = {r["key"]: r["value"] for r in read(ROOT / "development/manifest.tsv")}
    need(dev["git_tree_state"] == "clean", "Development test checkout had local changes")
    V["differential"].verify(ROOT / "differential", info["package"])
    checks = runpy.run_path(str(BENCH / "check-v101-cultivar.py"))
    for label in checks["DATASETS"]:
        need(json.loads((ROOT / label / "manifest.json").read_text())["locks"]["dataset"] == label,
             "Wrong cultivar data set")
        checks["verify"](ROOT / label, info["package"])
    validate_regression()
    chart = runpy.run_path(str(BENCH / "plot-launch.py"))
    need(chart["render"](ROOT) == (ROOT / "report.html").read_text(), "Changed interactive report")
    print("PASS v1.0.1 proof, median times and report")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-source", action="store_true", help="check the measured source checkout")
    parser.add_argument("--archive", type=Path, help="also check the downloaded Linux archive")
    a = parser.parse_args()
    verify(a.check_source, a.archive)
