#!/usr/bin/env python3
"""Integration check for the actual NUMA launcher and three midrange chr3 recodes."""
import argparse
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
TOOL = HERE.parent / "tools/numa_batch.py"
paired = runpy.run_path(str(HERE / "run-chromosomes.py"))
server, scaling = paired["server"], paired["scaling"]
sha, require = paired["sha"], paired["require"]
SIZES = (206, 247, 309)


def check(args):
    server["check_environment"]()
    source, out = args.input.resolve(), args.output.resolve()
    require(not out.is_relative_to(HERE.parent) and not os.path.lexists(str(source) + ".csi"),
            "Expected private output outside repository and TBI-only input")
    paths = dict(control=args.control.resolve(), candidate=args.candidate.resolve(),
                 bgzf=source, bgzf_tbi=Path(str(source) + ".tbi"), launcher=TOOL, script=Path(__file__))
    hashes = {k: sha(p) for k, p in paths.items()}
    require(all(hashes[k] == paired["locks"]()[k] for k in ("bgzf", "bgzf_tbi")), "Wrong input")
    names = paired["header"](source)
    require(len(names) == len(set(names)) == 412, "Wrong header")
    opts, exts = scaling["workload"]("recode")
    out.mkdir(mode=0o700)
    env = {**os.environ, **scaling["timing"]["LIMITS"], scaling["PLACEMENT"]: "auto"}
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        work = Path(tmp)
        jobs = []
        for k in SIZES:
            keep = scaling["sample_list"](work, names, k, "spread")
            jobs.append(list(map(str, ["--gzvcf", source, "--chr", "chr3", *keep, *opts])))
        (work / "jobs.json").write_text(json.dumps(jobs))
        cmd = [sys.executable, TOOL, "--binary", paths["candidate"], "--policy", "local",
               "--jobs-file", work / "jobs.json", "--out-dir", work / "outputs"]
        plan = json.loads(subprocess.check_output([*cmd, "--plan"], env=env))
        masks = [job["cpus"] for job in plan]
        used = set().union(*masks)
        require(len(masks) == len(SIZES) and len(used) == sum(map(len, masks))
                and used <= os.sched_getaffinity(0), "Overlapping or inaccessible CPUs")
        subprocess.run(cmd, check=True, env=env, timeout=300)
        for i, (k, job, mask) in enumerate(zip(SIZES, jobs, masks, strict=True), 1):
            prefix = work / "outputs" / f"job-{i}"
            log = prefix.with_suffix(".log").read_text()
            info = dict(line.split(": ", 1) for line in log.splitlines() if ": " in line)
            require(info["Selected backend"] == "indexed-regions" and info["Exit status"] == "success"
                    and int(info["Total sites"]) == paired["CHROMS"]["chr3"]
                    and int(info["Selected samples"]) == k and int(info["Effective threads"]) == len(mask)
                    and int(info["Density-balanced contigs"]) == 1
                    and int(info["Indexed VCF sample-projected records"]) > 0, "Expected both optimizations")
            ref = work / f"control-{i}"
            subprocess.run([paths["control"], "--threads", str(len(mask)), "--out", ref, *job],
                           check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=300)
            for ext in exts:
                actual = prefix.with_suffix("." + ext)
                subprocess.run(["cmp", "--", ref.with_suffix("." + ext), actual], check=True)
                rows.append(dict(job=i, samples=k, threads=len(mask), cpus=",".join(map(str, mask)),
                                 total=info["Total sites"], kept=info["Kept sites"], shards=info["Planned input shards"],
                                 shard_cv=info["Indexed sample shard CV"], artifact=ext,
                                 bytes=actual.stat().st_size, sha256=sha(actual), cmp="PASS"))
                print(i, k, ext, "PASS", flush=True)
    require(all(sha(p) == hashes[k] for k, p in paths.items()), "Files changed")
    server["save"](out / "checks.tsv", rows)
    server["write_json"](out / "manifest.json", dict(timed=False, policy="local", chrom="chr3",
                         options=opts, hashes=hashes, affinity=sorted(os.sched_getaffinity(0))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("control", "candidate", "input", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    check(parser.parse_args())
