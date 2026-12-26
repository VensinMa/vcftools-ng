"""Nine extra pairs per plain VCF workload. Run from the repository root."""
import csv
import json
import os
from pathlib import Path
import runpy
from statistics import median
import subprocess
import sys


def repeat(lab, out):
    runner = runpy.run_path("benchmarks/run-selection.py")
    server, sha = runner["server"], runner["digest"]
    server["check_environment"]()
    base = lab / "selection-20261226/cache"
    matrix = base / "matrix"
    meta = json.loads((matrix / "manifest.json").read_text())
    reference = lab / "adaptive-20261226"
    bins = {"control": reference / "final/candidate", "candidate": base / "candidate"}
    root = reference / "fixtures/recovered"
    source = root / "data/osmanthus412.subset.vcf"
    hashes = {r["name"]: r["sha256"] for r in server["read_tsv"](matrix / "sha256.tsv")}
    for name, binary in bins.items():
        if hashes[name] != sha(binary):
            raise RuntimeError(name)
    if server["machine"](lab) != meta["machine"]:
        raise RuntimeError("Different machine")
    for name, h in hashes.items():
        if name.startswith(("data/", "tests/")) and sha(root / name) != h:
            raise RuntimeError(name)
    out.mkdir(mode=0o700)
    summary = []
    with (out / "runs.tsv").open("x", buffering=1) as log:
        writer = csv.writer(log, delimiter="\t", lineterminator="\n")
        writer.writerow("case round variant threads seconds user_s sys_s total kept files cmp".split())
        for case in ("hwe", "samples"):
            opts, refs = runner["workload"](root, case)
            times = {v: [] for v in bins}
            for i in range(1, 10):
                for name in (list(bins) if i % 2 else reversed(list(bins))):
                    prefix = out / f"{case}-{i}-{name}"
                    cmd = [bins[name], "--vcf", source, "--threads", "128", *opts, "--out", prefix]
                    seconds, usage = runner["measure"](cmd, prefix)
                    lines = prefix.with_suffix(".log").read_text().splitlines()
                    info = dict(s.split(": ", 1) for s in lines if ": " in s)
                    expected = {"Total sites": "2300000", "Selected samples": "17",
                                "Selected backend": "fast-filter-recode-plain",
                                "Kept sites": str(runner["CASES"][case][1]),
                                "Effective threads": "128", "Exit status": "success"}
                    if any(info[k] != v for k, v in expected.items()):
                        raise RuntimeError(prefix)
                    for ext, ref in refs.items():
                        p = prefix.with_suffix("." + ext)
                        subprocess.run(["cmp", "--", ref, p], check=True)
                        p.unlink()
                    writer.writerow([case, i, name, 128, f"{seconds:.6f}", usage.ru_utime,
                                     usage.ru_stime, 2300000, info["Kept sites"], len(refs), "PASS"])
                    times[name].append(seconds)
            old, new = map(median, times.values())
            summary.append(dict(case=case, rounds=9, control_s=f"{old:.6f}", candidate_s=f"{new:.6f}",
                                change_pct=f"{100*(new/old-1):+.2f}",
                                wins=sum(a > b for a, b in zip(*times.values()))))
            print(summary[-1], flush=True)
    server["save"](out / "summary.tsv", summary)


if __name__ == "__main__":
    os.umask(0o077)
    lab = Path(sys.argv[1]).resolve()
    repeat(lab, Path(sys.argv[2]) if len(sys.argv) > 2 else lab / "selection-20261226/cache/recheck")
