#!/usr/bin/env python3
"""Compare actual BGZF worker counts at high selectivity on the EPYC host."""
import argparse
import fcntl
import os
from pathlib import Path
import runpy
import tempfile

HERE = Path(__file__).resolve().parent
dense = runpy.run_path(str(HERE / "run-dense-matrix.py"))
server, require, sha = dense["server"], dense["require"], dense["sha"]
ORIGINAL_VCF = "fd8976ec9c71599530ebe5d8e94cf6ab411cd31a8e2b09b663d4d16dd6ed65e4"


def definition():
    spec = dense["definitions"]()["write"]
    spec["options"][spec["options"].index("--maf")+1] = "0.49"
    prev = dense["read"](HERE / "results/dense-20261226/recheck/runs.tsv")
    for k in ("kept", "total", "bytes", "sha256"):
        require(len({r[k] for r in prev}) == 1, f"Unstable historical {k}")
        spec[k] = prev[0][k]
    spec["original"] = ORIGINAL_VCF
    return spec


def run(args):
    lab = args.lab.resolve()
    out = args.out.resolve()
    server["check_environment"]()
    baseline = server["verify"](server["DEFAULT"])
    require(server["machine"](lab) == baseline["machine"], "Server changed")
    require(out.parent.stat().st_dev == lab.stat().st_dev, "Use the baseline SSD")
    spec = definition()
    path = lab / "data/real230k/subset.vcf"
    require(sha(path) == spec["inputs"]["vcf"] and sha(args.original) == ORIGINAL_VCF,
            "Input or decompressed Original oracle changed")
    threads = args.threads
    require(len(threads) == len(set(threads)) and set(threads) <= set(dense["THREADS"])
            and args.repeats > 0, "Invalid grid")
    bins = dict(control=args.control.resolve(), dev=args.dev.resolve())
    hashes = {k: sha(p) for k, p in bins.items()}
    out.mkdir(mode=0o700)
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as temp:
        for r in range(1, args.repeats+1):
            # Reverse both the sweep and the order for each particular CPU count.
            sweep = list(enumerate(threads))
            for i, n in (sweep if r % 2 else reversed(sweep)):
                for label in list(bins) if (i+r) % 2 else list(bins)[::-1]:
                    prefix = Path(temp) / f"{label}-{n}-{r}"
                    data, artifact = dense["measure"](bins[label], prefix, path, args.original,
                                                      "write", spec, n)
                    artifact.unlink()
                    rows.append(dict(case="selective", variant=label, threads=n, repeat=r, **data))
                    print(prefix.name, data["wall_s"], data["compression_threads"], "PASS", flush=True)
    require(hashes == {k: sha(p) for k, p in bins.items()}, "Binary changed")
    require(server["machine"](lab) == baseline["machine"], "Server changed")
    server["write_json"](out / "manifest.json", dict(
        case="selective", threads=threads, repeats=args.repeats, binaries=hashes, workload=spec,
        runner=sha(Path(__file__)), dense_runner=sha(HERE / "run-dense-matrix.py"),
        timing=sha(HERE / "run-workstation-matrix.py"), blas=dense["matrix"]["LIMITS"],
        server_baseline=sha(server["DEFAULT"] / "SHA256SUMS"), cache=baseline["cache"]))
    server["save"](out / "runs.tsv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("control", "dev", "original", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--lab", type=Path, default=server["LAB"])
    parser.add_argument("--threads", type=int, nargs="+", default=[16, 48, 128, 192])
    parser.add_argument("--repeats", type=int, default=15)
    args = parser.parse_args()
    os.umask(0o077)
    with (args.lab / ".server-benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args)
