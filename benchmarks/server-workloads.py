#!/usr/bin/env python3
"""Serial coverage sweep on the unannotated 230k server dataset (one pass)."""
import argparse
import csv
import fcntl
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
MATRIX = runpy.run_path(str(HERE/"run-workstation-matrix.py"))
SERVER = runpy.run_path(str(HERE/"server-baseline.py"))
OLD = HERE / "results/workload-matrix-230k-v0130"
sha, require = SERVER["sha"], SERVER["require"]
FILTERS, measure = MATRIX["FILTERS"], MATRIX["measure"]
W02 = "3699c4c996fbfca6c78d8c4865283b890a3a44f728a7b427143c24cb8cb49992"
LD = "d15d43a67e2365bdb1d308cdb61050a93ab71f7b735ca54d749ed469f95de7c5"
PCA = "a4594785ba45172d625ec5dab5a9adc73a0979b54f284938f6279f66335bb5e4"


def cases(fixtures, lab, extra):
    """Reuse output identities only. No timings are read from historical runs."""
    f = fixtures
    large = ["--weir-fst-pop", f/"pop-large-wild-166.txt",
             "--weir-fst-pop", f/"pop-large-cultivated-243.txt"]
    small = ["--weir-fst-pop", f/"pop-small-ancient-12.txt",
             "--weir-fst-pop", f/"pop-small-asiaticus-13.txt"]
    locked = SERVER["read_hashes"](extra/"SHA256SUMS")
    yield ("W02_seven_filter_counts", FILTERS+["--counts"], ".frq.count",
           locked["W02_seven_filter_counts.frq.count"], "original-cmp")
    yield ("W06_keep_50pct_recode",
           FILTERS+["--keep",f/"keep-50pct.samples.txt","--recode-vcf","--recode-INFO-all"],
           ".recode.vcf",locked["W06_keep_50pct_recode.recode.vcf"],"original-cmp")
    yield ("W02_ten_filter_counts", FILTERS+["--minDP","5","--maxDP","30","--mac","2","--counts"],
           ".frq.count", W02, "legacy-digest")
    for key, expected in SERVER["read_hashes"](OLD/"oracles/SHA256SUMS").items():
        name, filename = key.split("/")
        suffix = filename.removeprefix("oracle")
        parts = name.split("_")
        if name.startswith("W03_"):
            opt = ["--positions", f/f"positions-{parts[2]}.{parts[3]}.txt", "--counts"]
        elif name.startswith("W04_"):
            opt = ["--exclude-positions", f/f"exclude-{parts[2]}.duplicates-and-absent.txt", "--counts"]
        elif name.startswith("W05_"):
            opt = ["--keep", f/f"keep-{parts[2]}.samples.txt", "--counts"]
        elif name.startswith("W07_"):
            opt = ["--window-pi","100000","--window-pi-step",
                   "10000" if parts[-1]=="overlap" else "100000"]
        elif name.startswith("W08_"):
            opt = ["--TajimaD", "100000"]
        elif name.startswith("W09_"):
            opt = small if "small" in name else large
        elif name.startswith("W10_"):
            opt = FILTERS[:4]+large+["--fst-window-size","100000","--fst-window-step","10000"]
        else:
            sys.exit(f"Unrecognized historical case: {name}")
        yield name, opt, suffix, expected, "legacy-digest"
    yield ("W12_multiallelic_smoke", ["--min-alleles","3","--counts"], ".frq.count",
           "e4c641bb39c6c2339c7505aebd5411c4a35f1b2c539ad2d9b4729875c8e389fb", "synthetic-smoke")
    yield ("W13_genotype_ld", ["--geno-r2","--ld-window","200","--ld-window-bp",
           "1000000000","--min-r2","0.99"], ".geno.ld", LD, "legacy-digest")
    yield ("W14_pca_64", ["--keep", HERE/"fixtures/v0132-pca-keep-64.txt","--max-missing","1","--pca"],
           ".pca", PCA, "server-v0.14.3")
    gold = SERVER["read_hashes"](lab/"oracle230k/SHA256SUMS")["vcf-recode.recode.vcf"]
    yield ("W11_bgzf_output", FILTERS+["--recode-vcf-gz","--recode-INFO-all"],
           ".recode.vcf.gz", gold, "decompress-cmp")


def sweep(args):
    SERVER["check_environment"]()
    lab, out = args.lab.resolve(), args.out.resolve()
    fixture_root = args.fixture_root.resolve()
    fixture_dir = fixture_root/"fixtures"
    source = lab/"data/real230k/subset.vcf"
    server = SERVER["verify"](SERVER["DEFAULT"])
    require(server["machine"] == SERVER["machine"](lab), "Host mismatch")
    require(out.parent.stat().st_dev == source.stat().st_dev == lab.stat().st_dev,
            "Workloads must run on the baseline SSD")
    require(sha(source) == SERVER["read_hashes"](SERVER["FIRST"]/"inputs.sha256")["subset.vcf"],
            "Unrecognized plain VCF")
    require(sha(lab/"oracle230k/SHA256SUMS") == server["oracles"], "Oracle drift")
    require(sha(lab/"installed-test/control.pca") == PCA, "Control PCA drift")
    if not fixture_dir.exists():
        subprocess.run([HERE/"create-workload-fixtures.sh", source, fixture_root,
                        args.selectors.resolve()], check=True)
    subprocess.run(["sha256sum", "-c", "--strict", OLD/"fixtures/SHA256SUMS"],
                   cwd=fixture_dir, check=True)
    extra = args.extra.resolve()
    extra_lock = SERVER["DEFAULT"]/"extra-oracles.sha256"
    require(sha(extra/"SHA256SUMS") == sha(extra_lock), "Unrecognized Original outputs")
    subprocess.run(["sha256sum", "-c", "--strict", extra_lock], cwd=extra, check=True)
    synthetic = HERE.parent/"tests/fixtures/multiallelic-cutovers.vcf"
    require(sha(synthetic) == "dbf49b37f9fbc842104ad216612920534a15f2faf6ae87b924cf46804286d224"
            and sha(HERE/"fixtures/v0132-pca-keep-64.txt") ==
            "c2e52125ff4ee610a1a904822732be024a7684c99e47828453a68c9fabda372b",
            "Unexpected synthetic input or PCA selection")
    jobs = [j for j in cases(fixture_dir,lab,extra) if args.cases is None or j[0] in args.cases]
    require(jobs and (not args.cases or len(jobs)==len(args.cases)), "Unknown or duplicate case")
    out.mkdir()
    logs = out/"logs"
    logs.mkdir()
    definition = {name: [str(o).replace(str(fixture_dir),"$FIXTURES").replace(str(HERE),"$BENCH")
                         for o in opt] for name,opt,*_ in jobs}
    meta = dict(binary=sha(args.binary), input=sha(source), synthetic=sha(synthetic),
                original=sha(SERVER["FIRST"]/"original.sha256"), blas=MATRIX["LIMITS"],
                extra_lock=sha(extra/"SHA256SUMS"),
                selectors_lock=sha(OLD/"fixtures/SHA256SUMS"),
                historical_outputs_lock=sha(OLD/"oracles/SHA256SUMS"),
                pca_samples=sha(HERE/"fixtures/v0132-pca-keep-64.txt"),
                server_baseline=sha(SERVER["DEFAULT"]/"SHA256SUMS"),
                options=definition, threads=args.threads, repeats=1,
                runner=sha(Path(__file__)), timing=sha(HERE/"run-workstation-matrix.py"))
    SERVER["write_json"](out/"manifest.json",meta)
    with (out/"runs.tsv").open("x",buffering=1) as stream:
        writer = csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow("case threads wall_s user_s sys_s peak_rss_kib backend kernel samples "
                        "kept total bytes artifact_sha256 reference_sha256 reference status "
                        "components concurrency stages".split())
        for name,opt,suffix,expected,mode in jobs:
            work_input = synthetic if mode=="synthetic-smoke" else source
            if mode=="original-cmp":
                golden=extra/(name+suffix)
                require(sha(golden)==expected, "Original reference changed")
            if mode=="decompress-cmp":
                golden=lab/"oracle230k/vcf-recode.recode.vcf"
                require(sha(golden)==expected, "Recode reference changed")
            for n in args.threads:
                prefix=logs/f"{name}-t{n}"
                wall,r=measure([args.binary.resolve(),"--vcf",work_input,"--threads",str(n),*opt,
                                "--out",prefix],prefix)
                info=dict(line.split(": ",1) for line in prefix.with_suffix(".log").read_text().splitlines()
                          if ": " in line)
                require(info["Effective threads"]==str(n) and info["Exit status"]=="success",
                        f"Allocation or status changed: {prefix}")
                if mode=="original-cmp":
                    kept, samples = ("118305","412") if name.startswith("W02") else ("102019","206")
                    require((info["Kept sites"],info["Selected samples"]) == (kept,samples),
                            f"Incorrect selection for {prefix}")
                artifact=Path(str(prefix)+suffix)
                actual = sha(artifact)
                if mode=="original-cmp":
                    subprocess.run(["cmp",golden,artifact],check=True)
                elif mode=="decompress-cmp":
                    with subprocess.Popen(["bgzip","-@","8","-dc",artifact],stdout=subprocess.PIPE) as unzip:
                        subprocess.run(["cmp",golden,"-"],stdin=unzip.stdout,check=True)
                        require(unzip.wait()==0,"Invalid BGZF output")
                else:
                    require(actual==expected, f"Stopped at {prefix}: got {actual}, expected {expected}")
                writer.writerow([name,n,f"{wall:.6f}",r.ru_utime,r.ru_stime,r.ru_maxrss,
                                 info["Selected backend"],info["Execution kernel"],
                                 info["Selected samples"],info["Kept sites"],info["Total sites"],
                                 artifact.stat().st_size,actual,expected,mode,"PASS",
                                 info["Execution components"], info.get("Stage concurrency","-"),
                                 json.dumps({k[12:-1]:v for k,v in info.items()
                                             if k.startswith("Stage time [")}, separators=(",",":"))])
                artifact.unlink()
            print(f"{name}: {len(args.threads)} PASS",flush=True)
    require(sha(args.binary)==meta["binary"],"Binary changed during run")
    require(server["machine"] == SERVER["machine"](lab), "Environment changed during run")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("selectors",type=Path)
    p.add_argument("fixture_root",type=Path)
    p.add_argument("extra",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--lab",type=Path,default=SERVER["LAB"])
    p.add_argument("--cases",nargs="+")
    p.add_argument("--threads",nargs="+",type=int,choices=SERVER["THREADS"],default=SERVER["THREADS"])
    args=p.parse_args()
    os.umask(0o077)
    require(len(args.threads)==len(set(args.threads)),"Duplicate thread count")
    with (args.lab/".server-benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        sweep(args)
