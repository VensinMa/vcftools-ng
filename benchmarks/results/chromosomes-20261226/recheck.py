#!/usr/bin/env python3
"""Repeat the unfiltered whole-file control separately, alternating which runs first."""
import argparse
import os
from pathlib import Path
import runpy
import subprocess
from statistics import median
import tempfile

HERE = Path(__file__).resolve().parent
pair = runpy.run_path(str(HERE.parents[1] / "run-chromosomes.py"))
server, scaling = pair["server"], pair["scaling"]
sha, require = pair["sha"], pair["require"]


def check(args):
    import json
    server["check_environment"]()
    os.environ.pop(scaling["PLACEMENT"], None)
    frozen = json.loads((HERE / "paired" / "manifest.json").read_text())
    hashes = frozen["hashes"]
    paths = dict(control=args.control, candidate=args.candidate, bgzf=args.input,
                 bgzf_tbi=Path(str(args.input) + ".tbi"))
    require(not os.path.lexists(str(args.input) + ".csi") and
            all(sha(p) == hashes[k] for k, p in paths.items()), "Changed input or binary")
    require(not args.output.resolve().is_relative_to(HERE.parents[2]), "Use private output")
    args.output.mkdir(mode=0o700)
    require(server["machine"](args.output) == frozen["machine"], "Environment changed")
    rows = []
    with tempfile.TemporaryDirectory(dir=args.output) as temp:
        reference = None
        for r in range(1, 9):
            for variant in (("candidate", "control") if r % 2 else ("control", "candidate")):
                prefix = Path(temp) / f"{variant}-{r}"
                cmd = [paths[variant], "--gzvcf", args.input, "--threads", "96", "--counts", "--out", prefix]
                wall, ru = scaling["measure"](cmd, prefix)
                info = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
                            if ": " in line)
                require(info["Exit status"] == "success" and info["Effective threads"] == "96" and
                        info["Selected backend"] == "fast-counts-indexed-bgzf" and
                        info["Total sites"] == info["Kept sites"] == str(pair["TOTAL"]), "Changed counts")
                counts = prefix.with_suffix(".frq.count")
                require(sha(counts) == hashes["counts-all-412-all-96-1-control.frq.count"], "Different output")
                if reference:
                    subprocess.run(["cmp", "--", reference, counts], check=True)
                    counts.unlink()
                else:
                    reference = counts
                rows.append(dict(round=r, variant=variant, threads=96, wall_s=f"{wall:.6f}",
                                 user_s=f"{ru.ru_utime:.6f}", sys_s=f"{ru.ru_stime:.6f}",
                                 balanced_contigs=info.get("Density-balanced contigs", "NA"),
                                 total=info["Total sites"], sha256="PASS", cmp="REFERENCE" if counts == reference else "PASS"))
                print(r, variant, rows[-1]["wall_s"], flush=True)
    require(all(sha(p) == hashes[k] for k, p in paths.items()), "Files changed")
    server["save"](args.output / "counts.tsv", rows)
    for variant in ("control", "candidate"):
        print(variant, median(float(row["wall_s"]) for row in rows if row["variant"] == variant))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "candidate", "input", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    check(parser.parse_args())
