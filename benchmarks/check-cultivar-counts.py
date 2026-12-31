#!/usr/bin/env python3
"""One correctness-only count per 157-sample source. No timing or warm-up."""
import argparse
from pathlib import Path
import os
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
DRIVER = runpy.run_path(str(HERE / "run-thread-stability.py"))
tsv, sha, require = (DRIVER[k] for k in ("tsv", "sha", "require"))
BASE = DRIVER["RELEASE"]
THREADS = {"snp": 192, "indel": 96}


def fixtures(dataset):
    inputs = {r["input"]: r for r in tsv(BASE / "cultivar-inputs.tsv")
              if r["set"] == dataset and r["input"].startswith("source.")}
    require(set(inputs) == {"source.vcf.gz", "source.vcf.gz.csi"}, "Missing locked input")
    reference, = (r for r in tsv(BASE / dataset / "full-counts.tsv") if r["requested"] == "original")
    require(reference["backend"] == "VCFtools 0.1.17" and reference["check"] == "PASS",
            "Missing independent count reference")
    return inputs, reference


def verify(rows, binary):
    require([r["dataset"] for r in rows] == list(THREADS), "Expected exactly one check per dataset")
    for r in rows:
        dataset = r["dataset"]
        inputs, ref = fixtures(dataset)
        require(r["binary"] == binary and r["threads"] == str(THREADS[dataset])
                and r["samples"] == "157" and r["records"] == ref["records"]
                and r["source_sha256"] == inputs["source.vcf.gz"]["sha256"]
                and r["index_sha256"] == inputs["source.vcf.gz.csi"]["sha256"]
                and r["bytes"] == ref["bytes"] and r["sha256"] == ref["sha256"]
                and r["cmp"] == "PASS", "Wrong full count result for " + dataset)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("candidate", "inputs", "references", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    args = p.parse_args()
    package = DRIVER["package"](args.candidate.resolve())
    require(os.sched_getaffinity(0) == set(range(192)), "Expected this server's full allocation")
    env = {k: v for k, v in os.environ.items() if not k.startswith("VCFTOOLS_NG_")}
    env.update(LC_ALL="C", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    args.output.mkdir(mode=0o700, parents=True)
    ready = {}
    for dataset in THREADS:
        files, ref = fixtures(dataset)
        folder = args.inputs / dataset
        source = folder / "source.vcf.gz"
        require(not os.path.lexists(folder / "source.vcf.gz.tbi"), "Use only the locked CSI")
        reference = args.references / dataset / "work" / "full-original.frq.count"
        for path, lock in [(folder / key, value) for key, value in files.items()] + [(reference, ref)]:
            require(path.stat().st_size == int(lock["bytes"]) and sha(path) == lock["sha256"],
                    f"Changed {dataset} input or reference: {path.name}")
        ready[dataset] = source, reference
        print("Verified source, CSI and VCFtools 0.1.17 reference for", dataset, flush=True)
    rows = []
    for dataset, budget in THREADS.items():
        source, reference = ready[dataset]
        prefix = args.output / dataset
        cmd = [args.candidate, "--gzvcf", source, "--counts", "--threads", str(budget),
               "--out", prefix, "--no-log-file"]
        result = subprocess.run(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                stderr=subprocess.PIPE, text=True, check=True, env=env)
        info = dict(line.split(": ", 1) for line in result.stderr.splitlines() if ": " in line)
        fields = ("Exit status", "Total sites", "Kept sites", "Selected samples", "Effective threads",
                  "Index type", "Index used", "Selected backend")
        DRIVER["save"](prefix.with_suffix(".json"), {k: info.get(k) for k in fields})
        require(info["Exit status"] == "success" and info["Total sites"] == info["Kept sites"]
                and int(info["Effective threads"]) == budget and info["Index type"] == "CSI",
                "Incomplete count scan")
        target = prefix.with_suffix(".frq.count")
        subprocess.run(["cmp", "--silent", reference, target], check=True)
        files, ref = fixtures(dataset)
        digest = sha(target)
        require(digest == ref["sha256"], "Changed reference")
        rows.append(dict(dataset=dataset, binary=package["binary"], threads=str(budget),
                         samples=info["Selected samples"], records=info["Total sites"],
                         bytes=str(target.stat().st_size), sha256=digest, cmp="PASS",
                         source_sha256=files["source.vcf.gz"]["sha256"],
                         index_sha256=files["source.vcf.gz.csi"]["sha256"]))
        print(dataset, info["Total sites"], "records, byte match", flush=True)
    require(DRIVER["package"](args.candidate.resolve()) == package, "Changed binary")
    verify(rows, package["binary"])
    DRIVER["write_table"](args.output / "cultivar-counts.tsv", rows)


if __name__ == "__main__":
    main()
