#!/usr/bin/env python3
"""Untimed checks of 230k BGZF recodes against the previous default build."""
import argparse
from contextlib import redirect_stdout
import gzip
import hashlib
from itertools import product
import os
from pathlib import Path
import re
import runpy
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
BASE = HERE / "results/defaults-20261226/compressed"
prior = runpy.run_path(str(HERE / "check-default-recode.py"))
server, scaling, sha, require = (prior[k] for k in ("server", "scaling", "sha", "require"))
LOCK = prior["locks"]()
GRID = list(product(prior["SIZES"], ("auto", "8", "96", "128", "192")))


def references():
    # Verify the old evidence independently, including its raw table and mask locks.
    with redirect_stdout(None):
        prior["verify"](BASE)
    return {int(r["samples"]): r for r in server["read_tsv"](BASE / "raw.tsv")
            if r["variant"] == "candidate" and r["round"] == "1"}


def check(row, k, n, ref, build):
    expected = dict(samples=str(k), threads=n, total="230000", kept=ref["kept"],
                    counts_sha256=ref["counts_sha256"], vcf_sha256=ref["vcf_sha256"],
                    gz_same=str(int(row["gz_sha256"] == ref["gz_sha256"])),
                    comparisons="2", cmp="PASS", candidate_sha256=build,
                    mask_sha256=LOCK[f"spread-{k}.txt"])
    require(all(row[key] == value for key, value in expected.items())
            and re.fullmatch("[a-f0-9]{64}", build) and re.fullmatch("[a-f0-9]{64}", row["gz_sha256"])
            and int(row["effective"]) > 0 and (n == "auto" or int(row["effective"]) <= int(n)),
            f"Unexpected recode result for {k} samples, threads={n}")


def verify(path, candidate_sha256=None):
    rows = server["read_tsv"](Path(path))
    require(len(rows) == len(GRID), "Incomplete recode matrix")
    refs = references()
    if candidate_sha256 is None:
        candidate_sha256 = rows[0]["candidate_sha256"]
    for row, (k, n) in zip(rows, GRID):
        check(row, k, n, refs[k], candidate_sha256)
    print(f"{len(rows)} recodes, {2*len(rows)} SHA-256 checks passed, "
          f"{sum(int(r['gz_same']) for r in rows)}/{len(rows)} identical BGZF hashes")
    return rows


def decoded_sha256(path):
    digest = hashlib.sha256()
    with gzip.open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run(args):
    server["check_environment"]()
    src, exe, out = (p.resolve() for p in (args.input, args.candidate, args.output))
    require(not os.path.lexists(out) and not os.environ.get(scaling["PLACEMENT"]),
            "Use a new output file and inherited CPU placement")
    refs, build = references(), sha(exe)
    inputs = {"subset.vcf.gz": src, "subset.vcf.gz.tbi": Path(str(src)+".tbi")}

    def locked():
        return not os.path.lexists(str(src)+".csi") and all(sha(p) == LOCK[k] for k, p in inputs.items())

    require(locked(), "Expected locked 230k BGZF and TBI only")
    with gzip.open(src, "rb") as f:
        names = next(s for s in f if s.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    require(len(names) == len(set(names)) == 412, "Unexpected sample count")
    rows = []
    for k, n in GRID:
        with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
            prefix = Path(tmp) / "result"
            keep = scaling["sample_list"](Path(tmp), names, k, "spread")
            mask = sha(keep[1])
            require(mask == LOCK[keep[1].name], "Changed sample mask")
            threads = [] if n == "auto" else ["--threads", n]
            cmd = [exe, "--gzvcf", src, *keep, *threads, *prior["OPTS"], "--out", prefix]
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            info = dict(s.split(": ", 1) for s in prefix.with_suffix(".log").read_text().splitlines()
                        if ": " in s)
            require(info["Exit status"] == "success" and not prefix.with_suffix(".recode.vcf").exists(),
                    "Expected successful default compressed recode")
            gz = prefix.with_suffix(".recode.vcf.gz")
            raw = sha(gz)
            row = dict(samples=info["Selected samples"], threads=n, effective=info["Effective threads"],
                       total=info["Total sites"], kept=info["Kept sites"],
                       counts_sha256=sha(prefix.with_suffix(".frq.count")), vcf_sha256=decoded_sha256(gz),
                       gz_sha256=raw, gz_same=str(int(raw == refs[k]["gz_sha256"])),
                       comparisons="2", cmp="PASS", candidate_sha256=build, mask_sha256=mask)
            check(row, k, n, refs[k], build)
            rows.append(row)
            print(f"{len(rows)}/{len(GRID)} samples={k} threads={n} PASS", flush=True)
    require(locked() and sha(exe) == build, "Input, index or binary changed")
    server["save"](out, rows)
    verify(out, build)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input", "candidate", "output", "verify"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    if args.verify:
        verify(args.verify)
    elif args.input and args.candidate and args.output:
        run(args)
    else:
        parser.error("Provide --input FILE --candidate EXE --output FILE or --verify FILE")
