#!/usr/bin/env python3
"""Interleaved EPYC comparison for indexed LD and deterministic BGZF output."""
import argparse
import csv
import fcntl
import json
from pathlib import Path
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE / "results/bgzf-20261226"
server = runpy.run_path(str(HERE / "server-baseline.py"))
matrix = runpy.run_path(str(HERE / "run-workstation-matrix.py"))
sha, require, read = server["sha"], server["require"], server["read_tsv"]
THREADS = server["THREADS"]


def definitions():
    meta = json.loads((PREVIOUS / "supplement.json").read_text())
    out = {}
    for name in ("region", "layout"):
        ref = next(r for r in read(PREVIOUS / "final-checks.tsv") if r["case"] == name)
        out[name] = dict(options=meta[name]["options"], inputs=meta[name]["inputs"],
                         sha256=ref["sha256"], total=ref["total"], kept=ref["kept"],
                         bytes=ref["bytes"], backend="indexed-regions")
    opts = json.loads((server["DEFAULT"] / "coverage-manifest.json").read_text())["options"]
    ref = next(r for r in read(PREVIOUS / "coverage.tsv") if r["case"] == "W11_bgzf_output")
    inputs = server["read_hashes"](server["FIRST"] / "inputs.sha256")
    out["write"] = dict(options=opts["W11_bgzf_output"], inputs={"vcf": inputs["subset.vcf"]},
                        sha256=ref["artifact_sha256"], original=ref["reference_sha256"],
                        total=ref["total"], kept=ref["kept"], bytes=ref["bytes"],
                        backend="fast-filter-recode-plain")
    return out


def check_input(lab, name, spec):
    if name == "write":
        path = lab / "data/real230k/subset.vcf"
        reference = lab / "oracle230k/vcf-recode.recode.vcf"
        require(sha(path) == spec["inputs"]["vcf"] and sha(reference) == spec["original"],
                "VCF input or Original reference changed")
        return path, reference
    if name == "region":
        path = lab / "data/osmanthus412.snps.vcf.gz"
        tbi = spec["inputs"]["bgzf_tbi"]
    else:
        path = lab / "bgzf-20261226/spread/spread.vcf.gz"
        tbi = spec["inputs"]["tbi"]
    require(sha(path) == spec["inputs"]["bgzf"] and sha(Path(str(path)+".tbi")) == tbi,
            "BGZF input or index changed")
    require(not Path(str(path)+".csi").exists(), "Unexpected CSI sidecar")
    reference = lab / "bgzf-20261226/cross" / (name+".geno.ld")
    require(sha(reference) == spec["sha256"], "Full-decode LD reference changed")
    return path, reference


def measure(binary, prefix, path, reference, name, spec, threads):
    write = name == "write"
    wall, usage = matrix["measure"](
        [binary, "--vcf" if write else "--gzvcf", path, "--threads", str(threads),
         *spec["options"], "--out", prefix], prefix)
    log = dict(s.split(": ", 1) for s in prefix.with_suffix(".log").read_text().splitlines()
               if ": " in s)
    expected = {"Effective threads": str(threads), "Selected backend": spec["backend"],
                "Kept sites": spec["kept"], "Total sites": spec["total"],
                "Selected samples": "412", "Exit status": "success", "  Output bytes": spec["bytes"]}
    for key, value in expected.items():
        require(log.get(key) == value, f"{prefix.name}: {key} expected {value}, got {log.get(key)}")
    artifact = Path(str(prefix)+(".recode.vcf.gz" if write else ".geno.ld"))
    digest = sha(artifact)
    require(digest == spec["sha256"] and str(artifact.stat().st_size) == spec["bytes"],
            f"{prefix.name}: output changed")
    if write:
        with subprocess.Popen(["bgzip", "-@", "8", "-dc", artifact], stdout=subprocess.PIPE) as proc:
            subprocess.run(["cmp", reference, "-"], stdin=proc.stdout, check=True)
            require(proc.wait() == 0, f"{prefix.name}: decompression failed")
    else:
        subprocess.run(["cmp", reference, artifact], check=True)
    stages = {k[12:-1]: v.split()[0] for k, v in log.items() if k.startswith("Stage time [")}
    row = dict(wall_s=f"{wall:.6f}", user_s=usage.ru_utime, sys_s=usage.ru_stime,
               peak_rss_kib=usage.ru_maxrss, backend=log["Selected backend"],
               input_threads=log["Input threads"], compute_threads=log["Compute threads"],
               compression_threads=log.get("Output compression threads", 0),
               shards=log["Planned input shards"], setup_s=stages.get("input/index planning", "-"),
               pipeline_s=stages["fused scan/filter/output" if write else "ordered input/compute/commit"],
               finalize_s=stages["output finalization"], total=log["Total sites"], kept=log["Kept sites"],
               samples=log["Selected samples"], bytes=artifact.stat().st_size, sha256=digest,
               reference="decompress-cmp" if write else "full-decode-cmp", status="PASS")
    return row, artifact


def run(args):
    lab, out = args.lab.resolve(), args.out.resolve()
    bins = {"control": args.control.resolve(), "dev": args.dev.resolve()}
    server["check_environment"]()
    baseline = server["verify"](server["DEFAULT"])
    require(server["machine"](lab) == baseline["machine"], "Server changed")
    require(out.parent.stat().st_dev == lab.stat().st_dev, "Expected output on the baseline SSD")
    spec = definitions()[args.case]
    path, reference = check_input(lab, args.case, spec)
    # The strict one-thread backend streams the whole file even for a
    # region. Compare only indexed backends in the LD experiments.
    threads = args.threads or (THREADS if args.case == "write" else THREADS[1:])
    require(args.case == "write" or 1 not in threads, "Indexed LD requires at least two threads")
    require(threads and len(set(threads)) == len(threads) and set(threads) <= set(THREADS)
            and args.repeats > 0, "Invalid threads or repeats")
    out.mkdir(mode=0o700)
    logs = out / "logs"
    logs.mkdir()
    hashes = {k: sha(path) for k, path in bins.items()}
    server["write_json"](out / "manifest.json", dict(
        case=args.case, threads=threads, repeats=args.repeats, binaries=hashes, workload=spec,
        runner=sha(Path(__file__)), timing=sha(HERE / "run-workstation-matrix.py"),
        blas=matrix["LIMITS"], server_baseline=sha(server["DEFAULT"] / "SHA256SUMS"),
        previous=sha(PREVIOUS / "SHA256SUMS"), cache=baseline["cache"]))
    with (out / "runs.tsv").open("x", buffering=1) as file:
        writer = None
        for r in range(1, args.repeats+1):
            for i, n in enumerate(threads if r % 2 else threads[::-1]):
                for label in (list(bins) if (r+i) % 2 else list(bins)[::-1]):
                    prefix = logs / f"{args.case}-{label}-t{n}-r{r}"
                    data, artifact = measure(bins[label], prefix, path, reference, args.case, spec, n)
                    row = dict(case=args.case, variant=label, threads=n, repeat=r, **data)
                    if writer is None:
                        writer = csv.DictWriter(file, fieldnames=list(row), delimiter="\t", lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(row)
                    artifact.unlink()
                    print(prefix.name, data["wall_s"], data["setup_s"], "PASS", flush=True)
    require(hashes == {k: sha(path) for k, path in bins.items()}, "Binary changed")
    require(server["machine"](lab) == baseline["machine"], "Environment changed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("control", "dev", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--case", choices=list(definitions()), required=True)
    parser.add_argument("--lab", type=Path, default=server["LAB"])
    parser.add_argument("--threads", type=int, nargs="+")
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    with (args.lab / ".server-benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args)
