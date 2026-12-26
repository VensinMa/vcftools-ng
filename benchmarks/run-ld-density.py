#!/usr/bin/env python3
"""Check the shared FORMAT scanner against full decoding in three equal spans."""
import argparse
import csv
from datetime import datetime, timezone
import os
from pathlib import Path
import runpy
from statistics import median
import subprocess

HERE = Path(__file__).resolve().parent
dense = runpy.run_path(str(HERE / "run-dense-matrix.py"))
server, matrix, sha = dense["server"], dense["matrix"], dense["sha"]
THREADS = [24, 31, 32, 48, 64, 128]  # 31 -> 32 activates the 24-reader policy.
STARTS = (1000001, 21000001, 43000001)
SPAN = 3000000


def run(args):
    server["check_environment"]()
    lab, out = args.lab.resolve(), args.output.resolve()
    if out.is_relative_to(HERE.parent) or args.rounds < 1:
        raise ValueError("Choose a private output folder and positive round count")
    baseline = server["verify"](server["DEFAULT"])
    if server["machine"](lab) != baseline["machine"]:
        raise RuntimeError("Server differs from the EPYC baseline")
    spec = dense["definitions"]()["region"]
    path, _ = dense["check_input"](lab, "region", spec)
    binaries = {"control": args.control.resolve(), "candidate": args.candidate.resolve()}
    hashes = {k: sha(v) for k, v in binaries.items()}
    out.mkdir(mode=0o700)
    logs = out / "private"
    logs.mkdir()
    regions, references = {}, {}
    for start in STARTS:
        opts = list(spec["options"])
        opts[opts.index("--from-bp") + 1] = str(start)
        opts[opts.index("--to-bp") + 1] = str(start + SPAN - 1)
        prefix = logs / f"full-{start}"
        with prefix.with_suffix(".stderr").open("xb") as err:
            subprocess.run([binaries["control"], "--gzvcf", path, "--threads", "32",
                            "--input-backend", "indexed", *opts, "--out", prefix],
                           stderr=err, check=True, env={**os.environ, **matrix["LIMITS"],
                                                       "VCFTOOLS_NG_TEST_LD_INPUT_GENERIC": "1"})
        info = dict(s.split(": ", 1) for s in prefix.with_suffix(".log").read_text().splitlines()
                    if ": " in s)
        if ("LD GT-only projected records" in info or info["Selected backend"] != "indexed-regions"
                or info["Selected samples"] != "412" or int(info["Kept sites"]) < 1):
            raise RuntimeError("Expected a nonempty full FORMAT reference")
        ref = references[start] = prefix.with_suffix(".geno.ld")
        regions[start] = dict(options=opts, backend="indexed-regions", total=info["Total sites"],
                              kept=info["Kept sites"], sha256=sha(ref), bytes=str(ref.stat().st_size))
    server["write_json"](out / "manifest.json", dict(
        utc=datetime.now(timezone.utc).isoformat(), inputs=spec["inputs"], regions=regions,
        binaries=hashes, threads=THREADS, rounds=args.rounds, blas=matrix["LIMITS"],
        server_baseline=sha(server["DEFAULT"] / "SHA256SUMS"),
        reference="control with VCFTOOLS_NG_TEST_LD_INPUT_GENERIC=1 at 32 threads",
        scripts={p.name: sha(p) for p in (Path(__file__), HERE / "run-dense-matrix.py",
                                         HERE / "run-workstation-matrix.py")}))
    jobs = [(start, n) for start in STARTS for n in THREADS]
    times = {key: {label: [] for label in binaries} for key in jobs}
    with (out / "runs.tsv").open("x", buffering=1) as f:
        writer = None
        for r in range(1, args.rounds + 1):
            for start, n in jobs if r % 2 else reversed(jobs):
                labels = list(binaries)
                if (jobs.index((start, n)) + r) % 2 == 0:
                    labels.reverse()
                for label in labels:
                    prefix = logs / f"chr1-{start}-t{n}-r{r}-{label}"
                    row, artifact = dense["measure"](binaries[label], prefix, path,
                                                     references[start], "region", regions[start], n)
                    row.update(start=start, threads=n, round=r, variant=label)
                    if writer is None:
                        writer = csv.DictWriter(f, list(row), delimiter="\t", lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    times[start, n][label].append(float(row["wall_s"]))
                    artifact.unlink()
                    print(prefix.name, row["wall_s"], "PASS", flush=True)
    if hashes != {k: sha(v) for k, v in binaries.items()} or server["machine"](lab) != baseline["machine"]:
        raise RuntimeError("Environment or binary changed")
    rows = []
    for (start, n), values in times.items():
        control, candidate = map(median, values.values())
        rows.append(dict(start=start, end=start + SPAN - 1, records=regions[start]["total"],
                         threads=n, rounds=args.rounds, control_s=f"{control:.6f}",
                         candidate_s=f"{candidate:.6f}", change_pct=f"{100*(candidate/control-1):.2f}"))
    server["save"](out / "summary.tsv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "candidate", "lab", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--rounds", type=int, default=3)
    os.umask(0o077)
    run(parser.parse_args())
