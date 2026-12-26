#!/usr/bin/env python3
"""Run real BCF sample subsets against a per-selection Original VCF, including binary padding."""
import argparse
import json
import os
from pathlib import Path
import runpy
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
REL = runpy.run_path(str(HERE / "run-release-v1.py"))
REC = runpy.run_path(str(HERE / "run-launch-recode.py"))
require, sha, read, save = (REC[k] for k in ("require", "sha", "read", "save"))
COUNTS = (17, 103, 206, 309)
PLANS = (("auto", "--keep"), ("auto", "--remove"), ("2", "--keep"),
         ("3", "--remove"), ("6", "--keep"), ("8", "--remove"), ("32", "--keep"))


def identity():
    locks = REL["identity"]()
    return dict(bcf=REC["identity"]()["input"], index=REC["identity"]()["index"],
                vcftools=locks["vcftools"][1], bcftools=locks["bcftools"][1],
                flags=REL["WORKLOAD"], runner=sha(Path(__file__)))


def verify(folder, package):
    meta = json.loads((folder / "manifest.json").read_text())
    require(meta == dict(package=package, locks=identity()), "Changed BCF subset test")
    references = read(folder / "original.tsv")
    for count, row in zip(COUNTS, references, strict=True):
        require(int(row["samples"]) == count and int(row["bytes"]) > 0 and len(row["sha256"]) == 64
                and float(row["wall_s"]) > 0, "Unexpected Original result")
    runs = read(folder / "runs.tsv")
    order = ((ref, *plan) for ref in references for plan in PLANS)
    for (ref, n, flag), row in zip(order, runs, strict=True):
        require(row["requested"] == n and int(row["effective"]) == REL["allocation"](n)
                and row["selection"] == flag and row["samples"] == ref["samples"]
                and int(row["sites"]) == 230000 and int(row["kept"]) > 0 and float(row["wall_s"]) > 0
                and row["bytes"] == ref["bytes"] and row["sha256"] == ref["sha256"]
                and row["cmp"] == "PASS", "Invalid BCF subset result")
    print("SUBSETS PASS", len(runs), "matching files")


def run(args):
    args.output = args.output.resolve()
    require(not args.output.is_relative_to(HERE.parent), "Retain references outside the source tree")
    REL["BASE"]["check_environment"]()
    args.output.mkdir(mode=0o700)
    out = args.output / "evidence"
    out.mkdir()
    files = {k: getattr(args, k).resolve() for k in ("bcf", "vcftools", "bcftools", "candidate", "archive")}
    files["index"] = Path(str(files["bcf"]) + ".csi")
    locks = identity()
    REL["check_file"](files["archive"], REL["identity"]()["archive"])
    package = REL["check_package"](files["archive"], files["candidate"])
    for key in ("bcf", "index", "vcftools", "bcftools"):
        require(sha(files[key]) == locks[key], "Wrong " + key)
    before = {k: REL["fixed"](f) for k, f in files.items()}
    samples = subprocess.check_output([files["bcftools"], "query", "-l", files["bcf"]]).splitlines()
    require(len(samples) == len(set(samples)) == 412, "Wrong sample inventory")
    originals, runs = [], []
    for count in COUNTS:
        selected = {i*411//(count-1) for i in range(count)}
        work = args.output / str(count)
        work.mkdir()
        for flag in ("--keep", "--remove"):
            names = (s + b"\n" for i, s in enumerate(samples) if (i in selected) == (flag == "--keep"))
            (work / flag[2:]).write_bytes(b"".join(names))
        prefix = work / "reference"
        ref = prefix.with_suffix(".recode.vcf")
        original = [files["vcftools"], "--bcf", files["bcf"], "--keep", work / "keep",
                    *REL["WORKLOAD"], "--recode", "--recode-INFO-all", "--out", prefix]
        print("START", count, "VCFtools", flush=True)
        wall, usage = REC["work"]["measure"](original, prefix)
        digest = sha(ref)
        originals.append(dict(samples=count, bytes=ref.stat().st_size, sha256=digest, wall_s=round(wall, 6),
                              user_s=usage.ru_utime, system_s=usage.ru_stime, rss_kib=usage.ru_maxrss))
        for n, flag in PLANS:
            with tempfile.TemporaryDirectory(dir="/dev/shm") as scratch:
                prefix = Path(scratch) / "out"
                cmd = [files["candidate"], "--bcf", files["bcf"], flag, work / flag[2:],
                       *REL["NG"], "--out", prefix]
                if n != "auto":
                    cmd.extend(["--threads", n])
                wall, usage = REC["work"]["measure"](cmd, prefix)
                log = prefix.with_suffix(".stderr").read_text()
                info = dict(s.split(": ", 1) for s in log.splitlines() if ": " in s)
                require(int(info["Selected samples"]) == count and info["CPU group jobs"] == "1"
                        and info["Exit status"] == "success", "Wrong sample count or competing job")
                actual = prefix.with_suffix(".recode.vcf")
                subprocess.run(["cmp", ref, actual], check=True)
                require(sha(actual) == digest, "Wrong result hash")
                runs.append(dict(samples=count, selection=flag, requested=n, effective=info["Effective threads"],
                                 sites=info["Total sites"], kept=info["Kept sites"], wall_s=round(wall, 6),
                                 user_s=usage.ru_utime, system_s=usage.ru_stime, rss_kib=usage.ru_maxrss,
                                 bytes=actual.stat().st_size, sha256=digest, cmp="PASS"))
                print("PASS", count, flag, n, round(wall, 3), flush=True)
        require(sha(ref) == digest, "Original output changed")
    require(before == {k: REL["fixed"](f) for k, f in files.items()} and locks == identity()
            and package == REL["check_package"](files["archive"], files["candidate"]), "Artifacts changed")
    save(out / "original.tsv", originals)
    save(out / "runs.tsv", runs)
    REL["BASE"]["write_json"](out / "manifest.json", dict(package=package, locks=locks))
    verify(out, package)


if __name__ == "__main__":
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "archive", "vcftools", "bcftools", "bcf", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    run(parser.parse_args())
