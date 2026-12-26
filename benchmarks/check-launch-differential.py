#!/usr/bin/env python3
"""Audit the existing cumulative real-data comparisons on a portable build.

The test itself still invokes cmp and retains its error handling. Keep the
Bash trace and diagnostics private. Export only the checked fixture names,
sizes, SHA-256 digests and package identity after successful completion.
"""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import runpy
import shlex
import subprocess

HERE = Path(__file__).resolve().parent
DRIVER = HERE / "run-release-v1.py"
RELEASE = runpy.run_path(str(DRIVER))
BASE = RELEASE["BASE"]
require, read, sha = (RELEASE[k] for k in ("require", "read", "sha"))
TESTS = HERE.parent / "tests"
TEST = TESTS / "differential.sh"
HISTORY = HERE / "results/adaptive-20261226/recovery/inputs.tsv"
GOLD = TESTS / "golden/SHA256SUMS"


def assets():
    names = {"bgzf": "23chr_100k.vcf.gz", "bgzf_index": "23chr_100k.vcf.gz.tbi",
             "bcf": "23chr_100k.bcf", "bcf_index": "23chr_100k.bcf.csi"}
    expected = {}
    for r in read(HISTORY):
        key = r["asset"]
        if key.startswith("flags.") and key != "flags.vcf":
            names[key] = key.replace("flags.", "flags.23chr_1k.")
        if key in names:
            expected["osmanthus412." + names[key]] = r["sha256"]
    require(len(expected) == 8, "Missing large fixture identities")
    for name in re.findall(r'\$project_root/tests/fixtures/([\w.-]+)', TEST.read_text()):
        if name not in expected:
            expected[name] = sha(TESTS / "fixtures" / name)
    return expected


def meta():
    return dict(fixtures=assets(), checker=sha(Path(__file__)), driver=sha(DRIVER),
                test=sha(TEST), gold=sha(GOLD), archive=RELEASE["identity"]()["archive"][1])


def verify(folder, package=None):
    manifest = json.loads((folder / "manifest.json").read_text())
    require(manifest["locks"] == meta() and manifest["exit"] == 0
            and (package is None or manifest["package"] == package), "Changed test or build")
    gold = BASE["read_hashes"](GOLD)
    checks = read(folder / "comparisons.tsv")
    require(len(checks) == 69 and len({r["output"] for r in checks}) == len(checks),
            "Unexpected number of cumulative comparisons")
    require(sum(r["against"] == "golden" for r in checks) == 64,
            "Expected 64 direct and five cross-thread checks")
    verified = {}
    for index, r in enumerate(checks, 1):
        require(r["against"] == "golden" or verified.get(r["against"]) == r["reference"],
                "Missing prior comparison")
        verified[r["output"]] = r["reference"]
        require(r["check"] == "PASS" and r["index"] == str(index)
                and r["sha256"] == gold[r["reference"]] and int(r["bytes"]) >= 0,
                "Changed cumulative comparison")
    for mode in ("pca", "pca-no-norm"):
        require(any(r["reference"] == f"tests/golden/v010-{mode}.pca" for r in checks),
                "Missing PCA result")
    print("PASS", len(checks), "portable comparisons,", len(manifest["locks"]["fixtures"]), "inputs")


def run(args):
    BASE["check_environment"]()
    out, root = args.output.resolve(), args.fixtures.resolve()
    require(not out.is_relative_to(HERE.parent) and not root.is_relative_to(HERE.parent),
            "Use fresh private storage and an assembled fixture tree outside the checkout")
    out.mkdir(mode=0o700)
    records = out / "evidence"
    records.mkdir()
    archive, exe = args.archive.resolve(), args.candidate.resolve()
    RELEASE["check_file"](archive, RELEASE["identity"]()["archive"])
    package = RELEASE["check_package"](archive, exe)
    meta1 = meta()
    files = {root / "tests/fixtures" / name: digest for name, digest in meta1["fixtures"].items()}
    golden = BASE["read_hashes"](GOLD)
    for name, digest in golden.items():
        if (root / name).is_file():
            files[root / name] = digest
    states = {f: RELEASE["fixed"](f) for f in files}
    for f, wanted in files.items():
        require(sha(f) == wanted, "Input or reference differs " + f.name)
    print("PASS input verification", len(files), flush=True)
    start = datetime.now(timezone.utc)
    trace_path = out / "private.trace"
    with trace_path.open("xb") as trace, (out / "test.log").open("xb") as log:
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", BLIS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", BASH_XTRACEFD=str(trace.fileno()), PS4="+ ")
        run = subprocess.run(["bash", "-x", TEST, exe, root], env=env, pass_fds=(trace.fileno(),),
                             stdout=log, stderr=subprocess.STDOUT)
    require(run.returncode == 0, f"Test failed. Inspect {out / 'test.log'}")
    require(states == {f: RELEASE["fixed"](f) for f in files} and meta1 == meta()
            and package == RELEASE["check_package"](archive, exe), "Changed test artifacts")
    rows = []
    verified = {}
    for line in trace_path.read_text().splitlines():
        if line.startswith("+ cmp "):
            _, ref, actual = shlex.split(line[2:])
            # Five serial results are checked against filtered files
            # already compared to their individual VCFtools references.
            name = verified.get(ref)
            against = Path(ref).name if name else "golden"
            if not name:
                name = str(Path(ref).relative_to(root))
                require(files[Path(ref)] == golden[name], "Comparison against an unlocked reference")
            verified[actual] = name
            rows.append(dict(index=len(rows)+1, reference=name, against=against, output=Path(actual).name,
                             bytes=(root/name).stat().st_size, sha256=golden[name], check="PASS"))
    BASE["save"](records / "comparisons.tsv", rows)
    BASE["write_json"](records / "manifest.json", dict(locks=meta1, package=package,
                       utc=start.isoformat(), exit=run.returncode))
    verify(records, package)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("output", "candidate", "fixtures", "archive", "verify"):
        parser.add_argument("--" + key, type=Path)
    args = parser.parse_args()
    if args.verify:
        verify(args.verify)
    elif all((args.output, args.candidate, args.fixtures, args.archive)):
        run(args)
    else:
        parser.error("Supply all input paths and an output directory, or --verify DIR")
