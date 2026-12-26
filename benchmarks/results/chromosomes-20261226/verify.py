#!/usr/bin/env python3
"""Audit the published tables, recompute aggregates and cross-check file identities."""
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
pair = runpy.run_path(str(BENCH / "run-chromosomes.py"))
batch = runpy.run_path(str(BENCH / "run-batch-placement.py"))
oracle = runpy.run_path(str(BENCH / "check-midrange.py"))
integration = runpy.run_path(str(BENCH / "check-chromosome-batch.py"))
s, require = pair["server"], pair["require"]
sha, read = s["sha"], s["read_tsv"]


def manifest(name):
    return json.loads((HERE / name / "manifest.json").read_text())


def verify():
    pair["verify"](HERE / "paired")
    batch["verify"](HERE / "concurrent")
    p, b, o, c = map(manifest, ("paired", "concurrent", "original", "combined"))
    hashes = p["hashes"]
    previous = {row["name"]: row["sha256"] for row in
                read(HERE.parent / "scaling-20261226" / "large" / "sha256.tsv")}
    expected = json.loads((s["DEFAULT"] / "baseline.json").read_text())["machine"]
    require(hashes["control"] == previous["candidate"] != hashes["candidate"]
            and p["machine"] == expected and p["machine"]["affinity"] == b["affinity"] == c["affinity"]
            and p["rounds"] == b["rounds"] == 3 and b["budget"] == 96 and b["jobs"] == [2, 4, 8]
            and p["recode"] == b["options"] == o["candidate_options"] == c["options"]
            and p["recode"] == pair["scaling"]["workload"]("recode")[0], "Unexpected workload or host")
    for k in ("candidate", "control"):
        require(hashes[k] == b["hashes"][k] == c["hashes"][k], "Changed binary")
    for key, digest in hashes.items():
        if key.endswith(".py"):
            require(sha(BENCH / key) == digest, "Changed script " + key)
    for key, digest in o["sha256"].items():
        if key == "original":
            want = (s["FIRST"] / "original.sha256").read_text().split()[0]
        elif key.endswith(".py"):
            want = sha(BENCH / key)
        else:
            want = hashes[key]
        require(want == digest, "Changed oracle identity " + key)
    for k in ("frq.count", "recode.vcf"):
        require(b["hashes"][k] == hashes[f"mid-all-247-spread-64-1-control.{k}"],
                "Concurrent output and single process reference differ")
    require(b["hashes"]["keep"] == hashes["spread-247.txt"], "Wrong concurrent samples")
    rows = read(HERE / "original" / "checks.tsv")
    require(not o["failed"] and not o["changed"] and o["checks"] == len(rows) == 16, "Oracle run failed")
    cases = [(str(k), d, ext) for k, d in oracle["CASES"] for ext in ("frq.count", "recode.vcf")]
    for r, (k, d, ext) in zip(rows, cases, strict=True):
        case = "mid" if d == "spread" else "edge"
        require((r["samples"], r["distribution"], r["artifact"]) == (k, d, ext)
                and r["status"] == r["cmp"] == "PASS" and r["original_kept"] == r["candidate_kept"]
                and r["original_bytes"] == r["candidate_bytes"] and int(r["original_bytes"]) > 0
                and r["original_sha256"] == r["candidate_sha256"] == hashes[f"{case}-all-{k}-{d}-64-1-control.{ext}"],
                "Original, control and candidate mismatch")
    print("Verified 16 VCFtools 0.1.17 comparisons against both binaries")
    for k, digest in c["hashes"].items():
        want = {"launcher": sha(integration["TOOL"]), "script": sha(BENCH / "check-chromosome-batch.py")}.get(k)
        require(digest == (want or hashes[k]), "Changed launcher identity")
    rows = read(HERE / "combined" / "checks.tsv")
    plan = runpy.run_path(str(integration["TOOL"]))["plan"](b["cores"], 96, 3, "local")
    require(c["policy"] == "local" and c["chrom"] == "chr3" and len(rows) == 6, "Incomplete batch")
    for i, r in enumerate(rows):
        job = i // 2
        require(int(r["job"]) == job + 1 and int(r["samples"]) == integration["SIZES"][job]
                and list(map(int, r["cpus"].split(","))) == plan[job]
                and int(r["threads"]) == len(plan[job]) and int(r["total"]) == pair["CHROMS"]["chr3"]
                and r["artifact"] == ("frq.count", "recode.vcf")[i % 2]
                and int(r["bytes"]) > 0 and r["cmp"] == "PASS", "Launcher mismatch")
    print("Verified 3 simultaneous chr3 jobs and 6 comparisons")
    legacy = [r["output_sha256"] for r in read(HERE.parent / "final-full-v0113" / "all-runs.tsv")
              if r["case"] == "bgzf_tbi" and r["engine"] == "original" and r["exact"] == "ORACLE"]
    require(legacy == [hashes["counts-all-412-all-96-1-control.frq.count"]],
            "Whole-file counts differ from the historical original output")
    print("Full 11,230,392-site counts match the historical original BGZF oracle digest")
    counts = read(HERE / "counts.tsv")
    require(len(counts) == 16, "Incomplete count recheck")
    for i, r in enumerate(counts):
        require(int(r["round"]) == i // 2 + 1 and r["threads"] == "96"
                and r["variant"] == ("candidate", "control", "control", "candidate")[i % 4]
                and float(r["wall_s"]) > 0 and int(r["total"]) == pair["TOTAL"]
                and r["sha256"] == "PASS" and r["cmp"] == ("REFERENCE" if i == 0 else "PASS"),
                "Unexpected counts recheck")
    print("Verified 16 count checksums and 15 additional comparisons")


if __name__ == "__main__":
    verify()
