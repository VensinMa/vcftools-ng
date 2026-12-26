#!/usr/bin/env python3
"""Repeat bare --counts on the locked 11,230,392-site BGZF, alternating defaults."""
import argparse
import json
import os
from pathlib import Path
import runpy
from statistics import median
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
runner = runpy.run_path(str(BENCH / "check-default-recode.py"))
server, require, sha = runner["server"], runner["require"], runner["sha"]
reference = json.loads((HERE.parent / "chromosomes-20261226/paired/manifest.json").read_text())
prior = reference["hashes"]
expected = prior["counts-all-412-all-96-1-control.frq.count"]


def schedule():
    for r in range(1, 4):
        for label in (("control", "candidate") if r % 2 else ("candidate", "control")):
            yield r, label


def verify(out):
    meta = json.loads((out / "manifest.json").read_text())
    hashes = meta["hashes"]
    require(meta["machine"] == reference["machine"] and hashes["control"] == prior["candidate"]
            and all(hashes[k] == prior[k] for k in ("bgzf", "bgzf_tbi"))
            and hashes["whole.py"] == sha(Path(__file__))
            and hashes["check-default-recode.py"] == sha(BENCH / "check-default-recode.py"),
            "Unexpected machine, scripts, input or control")
    rows = server["read_tsv"](out / "raw.tsv")
    for row, (r, label) in zip(rows, schedule(), strict=True):
        require(row["variant"] == label and int(row["round"]) == r and float(row["wall_s"]) > 0
                and row["total"] == "11230392" and row["sha256"] == expected
                and row["cmp"] == ("REFERENCE" if r == 1 and label == "control" else "PASS"),
                "Unexpected run or differing count output")
    for label in ("control", "candidate"):
        print("Whole --counts", label, median(float(x["wall_s"]) for x in rows if x["variant"] == label))


def run(args):
    server["check_environment"]()
    require(not os.environ.get("VCFTOOLS_NG_CPU_PLACEMENT") and not os.path.lexists(str(args.input)+".csi")
            and not args.output.resolve().is_relative_to(BENCH.parent), "Expected defaults and TBI-only input")
    paths = dict(control=args.control, candidate=args.candidate, bgzf=args.input,
                 bgzf_tbi=Path(str(args.input) + ".tbi"))
    paths.update({p.name: p for p in (Path(__file__), BENCH / "check-default-recode.py")})
    hashes = {k: sha(p) for k, p in paths.items()}
    require(all(hashes[k] == prior[k] for k in ("bgzf", "bgzf_tbi"))
            and hashes["control"] == prior["candidate"], "Input, TBI or binary does not match")
    args.output.mkdir(mode=0o700)
    machine = server["machine"](args.output)
    require(machine == reference["machine"], "Machine changed")
    rows, ref = [], None
    with tempfile.TemporaryDirectory(dir=args.output) as tmp:
        for r, label in schedule():
            prefix = Path(tmp) / f"{label}-{r}"
            cmd = [paths[label], "--gzvcf", args.input, "--counts", "--out", prefix]
            wall, ru = runner["measure"](cmd, prefix)
            info = dict(line.split(": ", 1) for line in prefix.with_suffix(".log").read_text().splitlines()
                        if ": " in line)
            require(info["Exit status"] == "success" and info["Selected backend"] == "fast-counts-indexed-bgzf"
                    and info["Total sites"] == info["Kept sites"] == "11230392", "Changed outputs")
            result = prefix.with_suffix(".frq.count")
            require(sha(result) == expected, "Changed counts")
            if ref:
                subprocess.run(["cmp", "--", ref, result], check=True)
                result.unlink()
            else:
                ref = result
            rows.append(dict(round=r, variant=label, threads=info["Effective threads"], wall_s=f"{wall:.6f}",
                             user_s=f"{ru.ru_utime:.6f}", sys_s=f"{ru.ru_stime:.6f}", total=info["Total sites"],
                             sha256=expected, cmp="REFERENCE" if result == ref else "PASS"))
            print(r, label, rows[-1]["wall_s"], flush=True)
    require(all(sha(p) == hashes[k] for k, p in paths.items()), "Files changed")
    server["save"](args.output / "raw.tsv", rows)
    server["write_json"](args.output / "manifest.json", dict(hashes=hashes, machine=machine, args=["--counts"]))
    verify(args.output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "candidate", "input", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    run(parser.parse_args())
