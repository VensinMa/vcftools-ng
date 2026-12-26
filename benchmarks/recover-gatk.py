#!/usr/bin/env python3
"""Recover the locked 205-sample GATK fixtures and run the Original compatibility gate.

recover-gatk.py CANDIDATE NEW_DIRECTORY (--source FULL.vcf.gz | --backup OLD_TREE)
The backup may also be the directory containing the four original fixture files.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = "osmanthus205.gatk.23chr_1k"
GOLDEN = "gatk205-seven-filter"
PROVENANCE = ROOT / "tests/fixtures" / (FIXTURE + ".provenance.txt")
PROVENANCE_SHA = "38d5b09f573a437331443e736ddc73ff5fb9e2ff88dbc8713071795fab8f642a"
ORIGINAL = ROOT / "benchmarks/results/epyc-20261226/original.sha256"
BUILDER = ROOT / "tests/create-gatk-fixture.sh"
GATE = ROOT / "tests/gatk_fixture_compatibility.sh"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path, opener=open):
    h = hashlib.sha256()
    with opener(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def field(text, key):
    values = [line[len(key)+2:] for line in text.splitlines() if line.startswith(key + ": ")]
    require(len(values) == 1, "Missing or ambiguous " + key)
    return values[0]


def checksum(text, name):
    values = re.findall(r"^([0-9a-f]{64})  " + re.escape(name) + "$", text, re.M)
    require(len(values) == 1, "Missing or ambiguous hash for " + name)
    return values[0]


def locks(provenance=PROVENANCE, sums=ROOT / "tests/golden/SHA256SUMS"):
    require(sha(provenance) == PROVENANCE_SHA, "GATK provenance changed")
    text = provenance.read_text()
    files = {FIXTURE+s: checksum(text, FIXTURE+s)
             for s in (".vcf.gz", ".vcf.gz.tbi", ".bcf", ".bcf.csi")}
    goldens = {GOLDEN+".counts.frq.count": field(text, "Counts golden SHA-256"),
               GOLDEN+".recode.recode.vcf": field(text, "Recode INFO-all golden SHA-256")}
    for name, expected in goldens.items():
        require(checksum(sums.read_text(), "tests/golden/"+name) == expected,
                "Golden locks disagree for " + name)
    original, path = ORIGINAL.read_text().strip().split(maxsplit=1)
    require(original == field(text, "Binary SHA-256"), "Original binary locks disagree")
    environment = ROOT / "benchmarks/results/v0132-development-gate/environment.txt"
    return dict(files=files, goldens=goldens, original=original, path=Path(path),
                source_bytes=int(field(text, "Source bytes")), source=field(text, "Source SHA-256"),
                filters=field(text, "Filters").split(), plain=checksum(environment.read_text(), FIXTURE+".vcf"))


def verify_files(folder, expected, checked):
    for name, digest in expected.items():
        path = folder / name
        require(path.is_file(), "Missing " + name)
        require(sha(path) == digest, "SHA-256 mismatch for " + name)
        checked[name] = digest


def invoke(work, env, label, command):
    with (work / (label+".txt")).open("xb") as log:
        subprocess.run(command, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)


def historical_compression(work, env, fixtures, expected):
    """Reproduce zlib BGZF blocks only after the full source hash matched.

    A different deflater changes virtual offsets. Regenerate both sidecars
    against the restored containers, then validate all four historical locks.
    Never repair or re-encode a supplied backup.
    """
    if all(sha(fixtures / name) == digest for name, digest in expected.items()):
        return
    initial = work / "extracted"
    fixtures.rename(initial)
    fixtures.mkdir()
    encoder = ROOT / "benchmarks/restore-bgzf.py"
    for ext, sidecar in ((".vcf.gz", ".tbi"), (".bcf", ".csi")):
        name = FIXTURE + ext
        path = fixtures / name
        if sha(initial / name) == expected[name]:
            shutil.copyfile(initial / name, path)
        else:
            invoke(work, env, "compress"+ext, [sys.executable, encoder, "-j", "1", initial / name, path])
        require(sha(path) == expected[name], "SHA-256 mismatch for " + name)
        if sidecar == ".tbi":
            command = [env.get("TABIX") or "tabix", "-p", "vcf", path]
        else:
            command = [env.get("BCFTOOLS") or "bcftools", "index", "--csi", path]
        invoke(work, env, "index"+ext, command)
        idx = fixtures / (name+sidecar)
        if sha(idx) != expected[idx.name]:
            raw_idx = work / idx.name
            idx.rename(raw_idx)
            invoke(work, env, "compress"+sidecar, [sys.executable, encoder, "-j", "1", raw_idx, idx])


def prepare(args, work, env, lock, checked):
    fixtures = work / "tests/fixtures"
    fixtures.mkdir(parents=True)
    if args.backup:
        folder = args.backup
        if (folder / "tests/fixtures").is_dir():
            folder = folder / "tests/fixtures"
        missing = [name for name in lock["files"] if not (folder/name).is_file()]
        require(not missing, "Missing backup files: " + ", ".join(missing))
        for name in lock["files"]:
            shutil.copyfile(folder/name, fixtures/name)
    else:
        source = args.source.resolve()
        require(source.is_file(), "Missing GATK source")
        require(source.stat().st_size == lock["source_bytes"], "Wrong GATK source size")
        # The builder hashes the entire compressed source while extracting.
        # Run a private copy so its tests/output directory is also isolated.
        builder = work / "tests" / BUILDER.name
        shutil.copyfile(BUILDER, builder)
        invoke(work, dict(env, RECORDS_PER_CONTIG="1000", WRITE_PLAIN_VCF="0"),
               "extract", ["bash", builder, source, fixtures/FIXTURE, str(args.threads)])
        report = (fixtures / PROVENANCE.name).read_text()
        require(field(report, "Source SHA-256") == lock["source"] and
                field(report, "Source bytes") == str(lock["source_bytes"]),
                "GATK source digest does not match historical provenance")
        checked["source"] = lock["source"]
        builder.unlink()
        historical_compression(work, env, fixtures, lock["files"])
    verify_files(fixtures, lock["files"], checked)
    plain = sha(fixtures / (FIXTURE+".vcf.gz"), gzip.open)
    require(plain == lock["plain"], "Decompressed VCF SHA-256 mismatch")
    checked["decompressed_vcf"] = plain


def recover(args):
    out = args.out.absolute()
    out.mkdir(mode=0o700)  # never reuse a directory, including a failed recovery
    checked = {}
    status = dict(status="FAIL", step="locks", mode="backup" if args.backup else "source",
                  verified_sha256=checked)
    try:
        lock = locks()
        require(args.threads > 0, "Threads must be positive")
        original = (args.original or lock["path"]).resolve()
        candidate = args.candidate.resolve()
        work = out / "work"
        work.mkdir()
        env = {k: v for k, v in os.environ.items() if not k.startswith("VCFTOOLS_NG_TEST_")}
        env.update(TMPDIR=str(work), LC_ALL="C")
        status["step"] = "binaries"
        require(original.is_file() and os.access(original, os.X_OK) and
                sha(original) == lock["original"], "Missing or wrong Original VCFtools 0.1.17")
        checked["original"] = lock["original"]
        require(candidate.is_file() and os.access(candidate, os.X_OK), "Missing candidate")
        checked["candidate"] = sha(candidate)
        require(checked["candidate"] != lock["original"], "Candidate must differ from Original")
        status["step"] = "fixtures"
        prepare(args, work, env, lock, checked)
        goldens = work / "tests/golden"
        goldens.mkdir()
        source = work / "tests/fixtures" / (FIXTURE+".vcf.gz")
        status["filters"] = lock["filters"]
        for label, options in (("counts", ["--counts"]), ("recode", ["--recode", "--recode-INFO-all"])):
            status["step"] = label
            prefix = goldens / (GOLDEN+"."+label)
            invoke(work, env, label, [original, "--gzvcf", source, *lock["filters"], *options,
                                      "--out", prefix])
        status["step"] = "goldens"
        verify_files(goldens, lock["goldens"], checked)
        require(sha(original) == checked["original"], "Original binary changed")
        status["step"] = "compatibility"
        invoke(work, env, "gate", ["bash", GATE, candidate, work])
        require(b"GATK 23,000-record Original compatibility gate passed" in
                (work / "gate.txt").read_bytes().splitlines(), "No gate completion marker")
        require(sha(candidate) == checked["candidate"], "Candidate binary changed")
        verify_files(source.parent, lock["files"], checked)
        verify_files(goldens, lock["goldens"], checked)
        (work / "tests").rename(out / "tests")
        status.update(status="PASS", step="complete", samples=205, records=23000, kept=1059)
    except ValueError as error:
        status["reason"] = str(error)
        raise
    except subprocess.CalledProcessError as error:
        status["exit_code"] = error.returncode
        raise
    finally:
        with (out / "status.json").open("x") as f:
            json.dump(status, f, indent=2)
            f.write("\n")
        print(status["status"], status["step"], "status.json", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("out", type=Path, help="new private recovery directory")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--source", type=Path)
    mode.add_argument("--backup", type=Path)
    parser.add_argument("--original", type=Path, help="locked Original VCFtools 0.1.17 executable")
    parser.add_argument("--threads", type=int, default=16, help="fixture creation threads")
    os.umask(0o077)
    try:
        recover(parser.parse_args())
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
