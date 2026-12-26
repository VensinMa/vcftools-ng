#!/usr/bin/env python3
"""Compare BCF text compatibility to the pre-formatter build, including binary NULs."""
import argparse
import gzip
import hashlib
from pathlib import Path
import random
import runpy
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE / "run-launch-recode.py"))
require, sha, read, save = (BASE[k] for k in ("require", "sha", "read", "save"))
CONTROL = BASE["CONTROL"]
OPTIONS = {
    "unfiltered": ["--recode-INFO-all"],
    "masked": ["--minGQ", "13", "--minDP", "5"],
    "selected": ["--minGQ", "9", "--recode-INFO-all", "--keep", "keep"],
    "excluded": ["--minDP", "3", "--remove", "remove", "--thin", "4"],
}
# Include an incomplete final batch, a batch too small to share, and indexed reads.
PLANS = (("stream", "1", 1), ("stream", "2", 17), ("stream", "3", 39),
         ("stream", "4", 128), ("stream", "7", 13), ("stream", "auto", 64),
         ("indexed", "8", 67), ("both", "6", 117))


def fixture(directory, count):
    rng = random.Random(43895 + count)
    samples = [f"s{i}" for i in range(count)]
    (directory / "keep").write_text("".join(f"{s}\n" for s in samples[::2]))
    (directory / "remove").write_text("".join(f"{s}\n" for s in samples[::4]))
    with (directory / "input.vcf").open("w") as out:
        print("##fileformat=VCFv4.2", file=out)
        for key in ("chr1", "chr2"):
            print(f"##contig=<ID={key},length=500>", file=out)
        for key in ("Z", "A"):
            print(f'##FILTER=<ID={key},Description="Test">', file=out)
        print('##INFO=<ID=V,Number=1,Type=Integer,Description="Value">', file=out)
        for key in ("GT", "FT", "S", "T", "DP", "GQ"):
            kind = "Integer" if key in ("DP", "GQ") else "String"
            print(f'##FORMAT=<ID={key},Number=1,Type={kind},Description="Test">', file=out)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
              *samples, sep="\t", file=out)
        for i in range(514):
            keys = rng.sample(["S", "T", "FT", "GQ", "DP"], i % 6)
            keys.insert(0, "GT")
            fields = []
            for _ in samples:
                values = dict(GT=rng.choice(["./.", "0|.", "0/1", "1/.", ".|.", "1", ".", "0", "1/1"]),
                              S=rng.choice([".", "same", "AB", "Z", "a" * 31]),
                              T=rng.choice(["00", "w", "2b", "XY"]), FT=rng.choice(["PASS", "Low", "."]),
                              DP=str(rng.randrange(26)), GQ=str(rng.randrange(40)))
                fields.append(":".join(values[k] for k in keys))
            print("chr1" if i < 257 else "chr2", i % 257 + 1, ".", "G", "T", 45,
                  "PASS" if i % 5 else "Z;A", f"V={i}", ":".join(keys), *fields, sep="\t", file=out)
    for cmd in (["view", "--no-version", "-Ob", "-o", "input.bcf", "input.vcf"],
                ["index", "--csi", "input.bcf"]):
        subprocess.run(["bcftools", *cmd], check=True, cwd=directory)


def run(binary, directory, options, plan):
    backend, n, batch = plan
    cmd = [binary, "--bcf", "input.bcf", "--input-backend", "stream" if backend == "both" else backend,
           "--batch-size", str(batch), "--no-log-file", "--recode-vcf", "--out", "out", *options]
    if n != "auto":
        cmd.extend(["--threads", n])
    if backend == "both":
        cmd.append("--recode-vcf-gz")
    result = subprocess.run(cmd, cwd=directory, stderr=subprocess.PIPE, timeout=60)
    require(not result.returncode, result.stderr.decode(errors="replace")[-1600:])
    data = (directory / "out.recode.vcf").read_bytes()
    if backend == "both":
        require(gzip.decompress((directory / "out.recode.vcf.gz").read_bytes()) == data,
                "BGZF content differs from plain output")
    return data


def exercise(control, binary):
    require(sha(control) == CONTROL, "Wrong comparison executable")
    digest = sha(binary)
    for count in (4, 67, 412):
        with tempfile.TemporaryDirectory() as scratch:
            directory = Path(scratch)
            fixture(directory, count)
            source = sha(directory / "input.vcf")
            for name, options in OPTIONS.items():
                ref = run(control, directory, options, ("stream", "1", 23))
                require(b"\x00" in ref and b"-1" in ref, "Test did not exercise both legacy conversions")
                for plan in PLANS:
                    require(run(binary, directory, options, plan) == ref, f"Mismatch {name} {count} {plan}")
                yield dict(control=CONTROL, candidate=digest, samples=count, scenario=name,
                           source=source, comparisons=len(PLANS) + 1, bytes=len(ref),
                           sha256=hashlib.sha256(ref).hexdigest(), result="PASS")
    require(sha(control) == CONTROL and sha(binary) == digest, "Executable changed")


def verify(path, digest):
    rows = read(path)
    expect = [(n, key) for n in (4, 67, 412) for key in OPTIONS]
    for row, (n, key) in zip(rows, expect, strict=True):
        require(row["control"] == CONTROL and row["candidate"] == digest and int(row["samples"]) == n
                and row["scenario"] == key and int(row["comparisons"]) == len(PLANS) + 1
                and int(row["bytes"]) > 0 and len(row["sha256"]) == len(row["source"]) == 64
                and row["result"] == "PASS", "Bad formatting evidence")
    print("BCF FORMAT PASS", sum(int(r["comparisons"]) for r in rows), "comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("candidate", "control", "output"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    require(not args.output.exists(), "Use a new result file")
    save(args.output, list(exercise(args.control.resolve(), args.candidate.resolve())))
    verify(args.output, sha(args.candidate))
