#!/usr/bin/env python3
"""Freeze, verify and replay the paired EPYC development matrix. Python >= 3.9."""
import argparse
import csv
import fcntl
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DEFAULT = HERE / "results/server-20261226"
LAB = HERE.parents[1] / "vcftools-ng-lab"
FORMATS = ("gzvcf", "vcf", "bcf")
THREADS = [1, 2, 4, 8, 16, 32, 48, 64, 96, 128, 192]
WORKS = ("counts", "recode")
SHARED = ("kernel", "affinity", "cache", "blas", "inputs", "oracles", "workloads")
FIRST = HERE / "results/epyc-20261226"


def require(ok, detail):
    if not ok:
        raise SystemExit(detail)


def check_environment():
    overrides = sorted(k for k, v in os.environ.items() if k.startswith("VCFTOOLS_NG_TEST_") and v)
    require(not overrides, f"Unset test overrides before benchmarking: {overrides}")


def sha(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
        return h.hexdigest()


def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(path, rows):
    with path.open("x") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_json(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2)
        f.write("\n")


def machine(lab):
    topology = Path("/sys/devices/system/cpu")
    models = {s.split(":", 1)[1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
              if s.startswith("model name")}
    governors = sorted({p.read_text().strip() for p in topology.glob("cpu*/cpufreq/scaling_governor")})
    nodes = {p.parent.name: p.read_text().strip() for p in
             sorted(Path("/sys/devices/system/node").glob("node[0-9]*/cpulist"))}
    device = subprocess.check_output(["findmnt", "-T", lab, "-n", "-o", "SOURCE,FSTYPE"],
                                     text=True).split()
    return dict(host=platform.node(), kernel=platform.release(), models=sorted(models),
                affinity=sorted(os.sched_getaffinity(0)), nodes=nodes, governor=governors,
                device=device)


def expected_index(fmt, work, n):
    return (fmt == "gzvcf" and n >= (4 if work == "counts" else 2)
            or fmt == "bcf" and work == "counts" and n >= 4)


def validate_rows(rows, formats, threads, repeats, variants, hashes):
    expected = set(itertools.product(formats, WORKS, threads, range(1, repeats+1), variants))
    for r in rows:
        f, w = r["format"], r["workload"]
        key = f, w, int(r["threads"]), int(r["repeat"]), r["variant"]
        require(key in expected, f"Duplicate or unexpected row {key}")
        expected.remove(key)
        if "index_used" in r:
            index = "yes" if expected_index(f, w, key[2]) else "no"
            require(r["index_used"] == index, f"Unexpected index policy: {key}")
        suffix = ".frq.count" if w == "counts" else ".recode.vcf"
        require(r["cmp"] == "PASS" and r["oracle_sha256"] == hashes[f+"-"+w+suffix]
                and int(r["total"]) == 230000
                and int(r["kept"]) == (230000 if w == "counts" else 118305)
                and int(r["bytes"]) == (6895988 if w == "counts" else
                                        1247245616 if f == "bcf" else 1295742307)
                and 0 < float(r["wall_s"]) < 86400 and int(r["peak_rss_kib"]) > 0,
                f"Invalid result {key}")
    require(not expected, f"Incomplete matrix: {len(expected)} rows missing")


def read_hashes(oracle):
    return {name.lstrip("./"): value for value, name in
            (line.split() for line in oracle.read_text().splitlines())}


def expand(folder, rows):
    for r in rows:
        tag = "{format}-{workload}-{variant}-t{threads}-r{repeat}".format(**r)
        log = (folder / "logs" / (tag+".log")).read_text()
        d = dict(line.split(": ", 1) for line in log.splitlines() if ": " in line)
        require(d.get("Exit status") == "success" and d["Effective threads"] == r["threads"]
                and d["Selected samples"] == "412" and d["Selected backend"] == r["backend"]
                and d["Kept sites"] == r["kept"] and d["Total sites"] == r["total"]
                and d["  Output bytes"] == r["bytes"],
                f"Inconsistent execution log: {tag}")
        fmt = r["format"]
        if fmt != "vcf":
            require(d["Index type"] == ("TBI" if fmt == "gzvcf" else "CSI")
                    and d["Index validation"].startswith("PASS"),
                    f"Unexpected or invalid index: {tag}")
        indexed = expected_index(fmt, r["workload"], int(r["threads"]))
        require(d["Index used"] == ("yes" if indexed else "no"),
                f"Index policy changed, compare separately: {tag}")
        if fmt == "bcf" and not indexed:
            require(r["backend"] == "stream", f"Unexpected BCF stream path: {tag}")
        r["kernel"] = d["Execution kernel"]
        r["components"] = d["Execution components"]
        r["index_used"] = d.get("Index used", "-")
        r["input_threads"] = d.get("Input threads", "-")
        r["compute_threads"] = d.get("Compute threads", "-")
        r["stages"] = json.dumps({k[12:-1]: v for k, v in d.items()
                                  if k.startswith("Stage time [")}, separators=(",", ":"))


def summarize(rows):
    def med(values, field):
        return statistics.median(float(r[field]) for r in values)
    result = []
    for fmt, work, n in itertools.product(FORMATS, WORKS, THREADS):
        selection = [r for r in rows if (r["format"], r["workload"], int(r["threads"]))
                     == (fmt, work, n)]
        ctrl, dev = ([r for r in selection if r["variant"] == label] for label in ("control", "dev"))
        ref = med(ctrl, "wall_s")
        wall = med(dev, "wall_s")
        result.append(dict(format=fmt, workload=work, threads=n, repeats=len(dev),
                           v0143_s=f"{ref:.6f}", dev_s=f"{wall:.6f}",
                           change_pct=f"{100*(wall/ref-1):+.2f}",
                           min_s=min((r["wall_s"] for r in dev), key=float),
                           max_s=max((r["wall_s"] for r in dev), key=float),
                           peak_mib=f'{max(int(r["peak_rss_kib"]) for r in dev)/1024:.1f}',
                           cpu_pct=f'{med(dev, "cpu_pct"):.1f}',
                           backend=",".join(sorted({r["backend"] for r in dev}))))
    return result


def freeze(lab, dest):
    new = lab / "server-baseline-20261226"
    folders = [lab/"epyc-230k", new/"vcf", new/"bcf"]
    platform_info = machine(lab)
    require(platform_info["host"] == "Vensin-Server" and
            platform_info["affinity"] == list(range(192)), "Unexpected EPYC host/allocation")
    ref = json.loads((FIRST / "indexed-manifest.json").read_text())
    require(sha(lab/"data/real230k/SHA256SUMS") == ref["inputs"] and
            sha(lab/"oracle230k/SHA256SUMS") == ref["oracles"], "Dataset or oracle drift")
    require(sha(FIRST/"initial-runner.py.txt") == ref["runner_sha256"], "Initial runner drift")
    require(sha(folders[0]/"runs.tsv") == sha(FIRST/"indexed-runs.tsv"), "BGZF evidence changed")
    for label, identity in ref["binaries"].items():
        require(sha(lab/("build-"+label)/"vcftools-ng") == identity, f"Binary changed: {label}")
    rows, runs = [], {}
    oracle = FIRST/"oracle.sha256"
    require(sha(oracle) == ref["oracles"], "Unrecognized oracle manifest")
    for fmt, folder in zip(FORMATS, folders):
        m = json.loads((folder/"manifest.json").read_text())
        require(all(m[k] == ref[k] for k in (*SHARED, "binaries", "threads", "repeats"))
                and m.get("formats", ["gzvcf"]) == [fmt]
                and m["affinity"] == platform_info["affinity"]
                and m["kernel"] == platform_info["kernel"]
                and m["runner_sha256"] == (ref["runner_sha256"] if fmt=="gzvcf" else
                                            sha(HERE/"run-workstation-matrix.py")),
                f"Incompatible measurement: {fmt}")
        part = read_tsv(folder/"runs.tsv")
        validate_rows(part, [fmt], THREADS, 3, ("control", "dev"), read_hashes(oracle))
        expand(folder, part)
        rows.extend(part)
        runs[fmt] = dict(utc=m["utc"], runner=m["runner_sha256"], raw=sha(folder/"runs.tsv"))
    dest.mkdir(mode=0o700)
    save(dest/"runs.tsv", rows)
    save(dest/"summary.tsv", summarize(rows))
    write_json(dest/"baseline.json", dict(schema=1, machine=platform_info, measurements=runs,
               **{k:ref[k] for k in (*SHARED, "binaries", "threads", "repeats")}))
    with (dest/"SHA256SUMS").open("x") as fd:
        for name in ("baseline.json","runs.tsv","summary.tsv"):
            print(sha(dest/name), " "+name, file=fd)


def verify(dest):
    hashes = read_hashes(dest/"SHA256SUMS")
    for name in ("runs.tsv", "summary.tsv", "baseline.json"):
        require(sha(dest/name) == hashes[name], f"Modified baseline: {name}")
    m = json.loads((dest/"baseline.json").read_text())
    initial = json.loads((FIRST/"indexed-manifest.json").read_text())
    require(all(m[k] == initial[k] for k in (*SHARED, "binaries", "threads", "repeats"))
            and set(m["measurements"]) == set(FORMATS)
            and m["machine"]["affinity"] == m["affinity"]
            and m["machine"]["kernel"] == m["kernel"], "Paired measurement identity changed")
    require(m["schema"] == 1 and m["threads"] == THREADS and m["repeats"] == 3 and
            m["oracles"] == sha(FIRST/"oracle.sha256") and m["inputs"] == sha(FIRST/"inputs.sha256"),
            "Inconsistent baseline manifest")
    rows = read_tsv(dest/"runs.tsv")
    references = read_hashes(FIRST/"oracle.sha256")
    for name in ("original.tsv", "inputs.sha256", "original.sha256"):
        require(sha(FIRST/name) == references[name], f"Modified reference: {name}")
    validate_rows(rows, FORMATS, THREADS, 3, ("control", "dev"), references)
    expect = [{k:str(v) for k,v in r.items()} for r in summarize(rows)]
    require(expect == read_tsv(dest/"summary.tsv"), "Summary does not match raw observations")
    print(f"{len(rows)} verified runs, {len(expect)} paired medians", flush=True)
    return m


def replay(args, lab, base):
    """Time a new binary on the same workstation, leaving frozen data untouched."""
    data, oracle = lab/"data/real230k", lab/"oracle230k"
    require(machine(lab) == base["machine"], "Host, CPU allocation, kernel or storage changed")
    require(sha(data/"SHA256SUMS") == base["inputs"] and
            sha(oracle/"SHA256SUMS") == base["oracles"], "Input or oracle ID changed")
    require(all(os.stat(path).st_dev == lab.stat().st_dev
                for path in [args.out.resolve().parent, *data.glob("subset.*")]),
            "Use the same SSD for input and output")
    require(args.repeats > 0 and len(set(args.threads)) == len(args.threads)
            and len(set(args.formats)) == len(args.formats), "Check repeats and duplicate options")
    runner = HERE/"run-workstation-matrix.py"
    subprocess.run([sys.executable, runner, data, oracle, args.binary.resolve(), args.out,
                    "--formats", *args.formats, "--threads", *map(str, args.threads),
                    "--repeats", str(args.repeats)], check=True)
    measured = json.loads((args.out/"manifest.json").read_text())
    require(all(measured[k] == base[k] for k in SHARED)
            and measured["binaries"]["dev"] == sha(args.binary)
            and machine(lab) == base["machine"], "Measurement environment or binary changed")
    rows = read_tsv(args.out/"runs.tsv")
    validate_rows(rows, args.formats, args.threads, args.repeats, ["dev"], read_hashes(FIRST/"oracle.sha256"))
    expand(args.out, rows)
    save(args.out/"details.tsv", rows)
    prior = read_tsv(args.baseline/"summary.tsv")
    results = []
    for ref in prior:
        f, work, n = ref["format"], ref["workload"], ref["threads"]
        if f not in args.formats or int(n) not in args.threads:
            continue
        group = [r for r in rows if (r["format"],r["workload"],r["threads"]) == (f,work,n)]
        median = statistics.median(float(r["wall_s"]) for r in group)
        delta = 100*(median/float(ref["dev_s"])-1)
        backends = ",".join(sorted({r["backend"] for r in group}))
        verdict = "tie" if abs(delta) <= 5 else ("slower" if delta > 0 else "faster")
        if ref["backend"] != backends:
            verdict = "backend-changed"
        results.append(dict(format=f, workload=work, threads=n, repeats=len(group),
                            server_dev_s=ref["dev_s"], candidate_s=f"{median:.6f}",
                            delta_pct=f"{delta:+.2f}", trend=verdict if len(group)>=3 else "screen",
                            baseline_backend=ref["backend"],
                            measured_backend=backends))
    save(args.out/"comparison.tsv", results)
    write_json(args.out/"comparison.json", {"machine":base["machine"],
               "baseline_sha256":sha(args.baseline/"SHA256SUMS"),
               "baseline_dev":base["binaries"]["dev"], "candidate":sha(args.binary)})
    print(args.out/"comparison.tsv")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--baseline", type=Path, default=DEFAULT)
    ap.add_argument("--lab", type=Path, default=LAB)
    sub = ap.add_subparsers(dest="action", required=True)
    sub.add_parser("verify", help="Verify frozen measurements, no benchmark")
    sub.add_parser("freeze", help="Import the three original server matrices into a new directory")
    rp = sub.add_parser("run", help="Measure a new candidate against the frozen server development build")
    rp.add_argument("binary", type=Path)
    rp.add_argument("out", type=Path)
    rp.add_argument("--threads", nargs="+", type=int, choices=THREADS, default=THREADS)
    rp.add_argument("--formats", nargs="+", choices=FORMATS, default=FORMATS)
    rp.add_argument("--repeats", type=int, default=3)
    args = ap.parse_args()
    os.umask(0o077)
    if args.action=="freeze":
        freeze(args.lab, args.baseline)
    base=verify(args.baseline)
    if args.action=="run":
        check_environment()
        with (args.lab/".server-benchmark.lock").open("a") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                ap.error("Another server benchmark is running")
            replay(args, args.lab, base)


if __name__ == "__main__":
    main()
