#!/usr/bin/env python3
"""Compare filtered counts and raw recoded VCFs with VCFtools 0.1.17, untimed."""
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
CASES = [(k, "spread") for k in (206, 207, 247, 288, 309, 310)] + [(247, "early"), (247, "late")]
THREADS, JOBS = 64, 8


def execute(binary, opts, prefix):
    with prefix.with_suffix(".stderr").open("xb") as log:
        return subprocess.run(
            [binary, *opts, "--out", prefix], cwd=prefix.parent, stdout=log,
            stderr=subprocess.STDOUT, env={**os.environ, **scaling["timing"]["LIMITS"],
                                          scaling["PLACEMENT"]: "auto"}).returncode


def candidate_info(prefix, samples):
    log = prefix.with_suffix(".log")
    if not log.exists():
        return None
    info = dict(s.split(": ", 1) for s in log.read_text(errors="replace").splitlines() if ": " in s)
    kept = int(info.get("Kept sites", -1))
    projected = int(info.get("Indexed VCF sample-projected records", 0))
    backend = info.get("Selected backend", "")
    if (info.get("Exit status") == "success" and info.get("Total sites") == "230000"
            and info.get("Selected samples") == str(samples) and 0 < kept <= 230000
            and info.get("Effective threads") == str(THREADS) and 0 <= projected <= 230000
            and re.fullmatch(r"[a-zA-Z0-9_-]+", backend)):
        return backend, kept, projected
    return None


def main(args):
    server["check_environment"]()
    source, out = args.input.resolve(), args.output.resolve()
    if out.is_relative_to(HERE.parent) or os.path.lexists(str(source) + ".csi"):
        raise ValueError("Use a private output outside the repository and the TBI-only input")
    lock = server["FIRST"]
    baseline = server["read_hashes"](lock / "oracle.sha256")
    for name in ("original.sha256", "inputs.sha256"):
        if sha(lock / name) != baseline[name]:
            raise ValueError(f"Changed lock {name}")
    files = {"original": args.original.resolve(), "candidate": args.candidate.resolve(),
             "subset.vcf.gz": source, "subset.vcf.gz.tbi": Path(str(source) + ".tbi"),
             RUNNER.name: RUNNER, Path(__file__).name: Path(__file__)}
    hashes = {key: sha(p) for key, p in files.items()}
    if hashes["original"] != (lock / "original.sha256").read_text().split()[0]:
        raise ValueError("Expected the locked VCFtools 0.1.17 executable")
    locked = server["read_hashes"](lock / "inputs.sha256")
    if any(hashes[key] != locked[key] for key in ("subset.vcf.gz", "subset.vcf.gz.tbi")):
        raise ValueError("Expected the locked 230k BGZF input and its TBI")
    with gzip.open(source, "rb") as stream:
        names = next(s for s in stream if s.startswith(b"#CHROM\t")).rstrip(b"\r\n").split(b"\t")[9:]
    if len(names) != 412 or len(set(names)) != 412:
        raise ValueError("Unexpected sample header")

    opts, exts = scaling["workload"]("recode")
    if opts[-3:] != ["--counts", "--recode-vcf", "--recode-INFO-all"] or exts != ["frq.count", "recode.vcf"]:
        raise ValueError("The scaling recode workload changed")
    original_opts = {"frq.count": [*opts[:-3], "--counts"],
                     "recode.vcf": [*opts[:-3], "--recode", "--recode-INFO-all"]}
    out.mkdir(mode=0o700)
    private = out / "private"
    private.mkdir(mode=0o700)
    inputs = {}
    for k, dist in CASES:
        flag, mask = scaling["sample_list"](private, names, k, dist)
        inputs[k, dist] = ["--gzvcf", source, flag, mask]
        files[mask.name] = mask
        hashes[mask.name] = sha(mask)

    def original(job):
        k, dist, ext = job
        prefix = private / f"original-{dist}-{k}-{ext.split('.')[0]}"
        rc = execute(files["original"], [*inputs[k, dist], *original_opts[ext]], prefix)
        text = prefix.with_suffix(".stderr").read_bytes()
        match = re.search(rb"After filtering, kept (\d+) out of a possible 230000 Sites", text)
        valid = not rc and match and f"After filtering, kept {k} out of 412 Individuals".encode() in text
        return prefix.with_suffix("." + ext), int(match[1]) if valid else -1

    jobs = [(k, dist, ext) for k, dist in CASES for ext in exts]
    with ThreadPoolExecutor(max_workers=JOBS) as pool:
        references = dict(zip(jobs, pool.map(original, jobs)))

    rows = []
    for k, dist in CASES:
        prefix = private / f"candidate-{dist}-{k}"
        rc = execute(files["candidate"], [*inputs[k, dist], "--threads", str(THREADS), *opts], prefix)
        info = candidate_info(prefix, k) if not rc else None
        backend, kept, projected = info or ("unknown", -1, -1)
        for ext in exts:
            ref, original_kept = references[k, dist, ext]
            result = prefix.with_suffix("." + ext)
            row = dict(samples=k, distribution=dist, artifact=ext, threads=THREADS,
                       backend=backend, projected_samples=projected, original_kept=original_kept,
                       candidate_kept=kept, original_bytes=0, candidate_bytes=0,
                       original_sha256="", candidate_sha256="", cmp="NOT_RUN")
            if original_kept < 0 or not ref.is_file():
                status = "ORIGINAL_ERROR"
            elif not info or not result.is_file():
                status = "CANDIDATE_ERROR"
            else:
                with Path(str(result) + ".cmp").open("xb") as log:
                    code = subprocess.run(["cmp", "--", ref, result], stdout=log,
                                          stderr=subprocess.STDOUT).returncode
                row.update(original_bytes=ref.stat().st_size, candidate_bytes=result.stat().st_size,
                           original_sha256=sha(ref), candidate_sha256=sha(result),
                           cmp={0: "PASS", 1: "DIFFERENT"}.get(code, "CMP_ERROR"))
                status = row["cmp"] if kept == original_kept else "COUNTER_MISMATCH"
                if status == "PASS" and (not row["original_bytes"] or row["original_sha256"] != row["candidate_sha256"]):
                    status = "HASH_OR_SIZE_ERROR"
                if status == "PASS":
                    ref.unlink()
                    result.unlink()
            rows.append(dict(row, status=status))
            print(k, dist, ext, status, flush=True)

    changed = [key for key, path in files.items() if not path.is_file() or sha(path) != hashes[key]]
    failed = sum(row["status"] != "PASS" for row in rows)
    server["save"](out / "checks.tsv", rows)
    server["write_json"](out / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), timed=False, original="VCFtools 0.1.17",
        original_jobs=JOBS, original_options=original_opts, candidate_threads=THREADS,
        candidate_options=opts, comparison="raw cmp and SHA-256, no normalization",
        sha256=hashes, checks=len(rows), failed=failed, changed=changed))
    if failed or changed:
        raise SystemExit(f"Failed checks: {failed}, changed files: {changed}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "original", "input", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    os.umask(0o077)
    main(parser.parse_args())
