#!/usr/bin/env python3
"""Untimed validation of 15 sample-ratio artifacts against VCFtools 0.1.17."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import gzip
import os
from pathlib import Path
import re
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "run-scaling.py"
scaling = runpy.run_path(str(RUNNER))
server, sha = scaling["server"], scaling["sha"]
SAMPLES = (17, 103, 104, 206, 309, 391, 412)
EXTRA = {"freq": "frq", "missing-site": "lmiss", "site-depth": "ldepth",
         "site-mean-depth": "ldepth.mean"}


def main(args):
    binary, source, out = args.original.resolve(), args.input.resolve(), args.output.resolve()
    archive = args.archive.resolve() / "sha256.tsv"
    if out.is_relative_to(HERE.parent):
        raise ValueError("Use a new private output directory outside the repository")
    lock = server["FIRST"]
    baseline = server["read_hashes"](lock / "oracle.sha256")
    for name in ("original.sha256", "inputs.sha256"):
        if sha(lock / name) != baseline[name]:
            raise ValueError(f"Changed baseline lock {name}")
    inputs = server["read_hashes"](lock / "inputs.sha256")
    files = {"original": binary, "subset.vcf.gz": source, "sha256.tsv": archive,
             RUNNER.name: RUNNER, Path(__file__).name: Path(__file__)}
    hashes = {key: sha(path) for key, path in files.items()}
    if hashes["original"] != (lock / "original.sha256").read_text().split()[0]:
        raise ValueError("Expected the locked original VCFtools 0.1.17 executable")
    refs = {}
    for number, row in enumerate(server["read_tsv"](archive), 2):
        if row["name"] in refs or not re.fullmatch(r"[0-9a-f]{64}", row["sha256"]):
            raise ValueError(f"Duplicate or invalid digest at sha256.tsv row {number}")
        refs[row["name"]] = row["sha256"]
    if not (hashes["subset.vcf.gz"] == inputs["subset.vcf.gz"] == refs.get("subset.vcf.gz")):
        raise ValueError("BGZF input must match both the baseline and the scaling archive")
    with gzip.open(source, "rb") as stream:
        names = next(s for s in stream if s.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    if len(names) != 412 or len(set(names)) != 412:
        raise ValueError("Unexpected sample header")

    out.mkdir(mode=0o700)
    private = out / "private"
    private.mkdir(mode=0o700)
    jobs, masks = [], {}
    for k in SAMPLES:
        _, mask = scaling["sample_list"](private, names, k, "spread")
        masks[k] = mask
        files[mask.name] = mask
        hashes[mask.name] = sha(mask)
        jobs.append((k, "counts", "frq.count"))
        if k in (104, 309):
            jobs.extend((k, flag, ext) for flag, ext in EXTRA.items())

    def check(job):
        k, flag, ext = job
        artifact = f"ratios-{k}-spread-t64-control-auto-r1.{ext}"
        expected = refs.get(artifact, "")
        row = dict(samples=k, option="--" + flag, artifact=artifact, control_sha256=expected,
                   original_sha256="", bytes=0, status="MASK_MISMATCH")
        mask = masks[k]
        if hashes[mask.name] != refs.get(mask.name):
            return row
        prefix = private / f"original-{k}-{flag}"
        result = prefix.with_suffix("." + ext)
        log = prefix.with_suffix(".stderr")
        cmd = [binary, "--gzvcf", source, "--keep", mask, "--" + flag, "--out", prefix]
        try:
            with log.open("xb") as err:
                proc = subprocess.run(cmd, cwd=private, stdout=err, stderr=subprocess.STDOUT,
                                      env={**os.environ, **scaling["timing"]["LIMITS"]})
            if proc.returncode or not result.is_file():
                row["status"] = "EXECUTION_ERROR"
                return row
            text = log.read_bytes()
            row.update(original_sha256=sha(result), bytes=result.stat().st_size)
            if (f"After filtering, kept {k} out of 412 Individuals".encode() not in text or
                    b"After filtering, kept 230000 out of a possible 230000 Sites" not in text):
                row["status"] = "COUNTER_MISMATCH"
            elif not expected:
                row["status"] = "MISSING_CONTROL"
            else:
                row["status"] = "PASS" if row["original_sha256"] == expected else "DIFFERENT"
        except OSError as exc:
            row["status"] = "IO_ERROR"
            prefix.with_suffix(".error").write_text(str(exc))
        return row

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows = list(pool.map(check, jobs))
    changed = [name for name, path in files.items() if not path.is_file() or sha(path) != hashes[name]]
    failures = [r for r in rows if r["status"] != "PASS"]
    server["save"](out / "checks.tsv", rows)
    server["write_json"](out / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), timed=False, jobs=args.jobs,
        reference="VCFtools 0.1.17, one output per invocation",
        comparison="ratios, spread, first control at 64 threads, auto placement, SHA-256",
        sha256=hashes, checks=len(rows), failed=len(failures), changed=changed))
    for row in failures:
        print(row["artifact"], row["status"])
    print(f"{len(rows)-len(failures)}/{len(rows)} independent output checks passed")
    if failures or changed:
        raise SystemExit(f"Failed checks: {len(failures)}, changed files: {changed}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "input", "archive", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--jobs", type=int, choices=range(1, 13), default=12)
    os.umask(0o077)
    main(parser.parse_args())
