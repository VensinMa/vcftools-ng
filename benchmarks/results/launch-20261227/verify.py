#!/usr/bin/env python3
"""Recompute all v1 launch summaries and validate proof files without the private data."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy
import tarfile

ROOT = Path(__file__).resolve().parent
BENCH = ROOT.parents[1]
REPO = BENCH.parent
RUN = runpy.run_path(str(BENCH / "run-launch.py"))
BASE = RUN["base"]
require, read, sha = (RUN[k] for k in ("require", "read", "sha"))
V1 = "fe6d36502194293f0e6fdf0a6f7eb0322ddbc6592eb669c77d0d7a669818d926"


def tool(name):
    return runpy.run_path(str(BENCH / (name + ".py")))


def verify_files():
    checks = BASE["read_hashes"](ROOT / "SHA256SUMS")
    present = {str(f.relative_to(ROOT)) for f in ROOT.rglob("*") if f.is_file()
               and f != ROOT / "SHA256SUMS" and "__pycache__" not in f.parts}
    require(set(checks) == present and all(sha(ROOT / name) == value for name, value in checks.items()),
            "Changed, missing or unexpected measurement evidence")


def verify_source():
    for label, paths, folder in (("source", {"CMakeLists.txt", "VERSION"}, "src"),
                                 ("packaging", {"NOTICE", "LICENSE"}, "packaging/linux-x86_64")):
        hashes = BASE["read_hashes"](ROOT / (label + ".sha256"))
        files = paths | {str(path.relative_to(REPO)) for path in (REPO / folder).iterdir()
                         if path.is_file()}
        require(files == set(hashes) and all(sha(REPO / name) == hashes[name] for name in files),
                f"This checkout differs from the measured {label} files")
        print(label.upper(), "PASS", len(files), "files")


def verify_archive(archive):
    release = tool("run-release-v1")
    info = json.loads((ROOT / "build.json").read_text())
    release["check_file"](archive, release["identity"]()["archive"])
    tasks = {"launcher": "bin/vcftools-ng", "binary": "libexec/vcftools-ng.bin",
             "helper": "libexec/bcftools.bin"}
    prefix = f'vcftools-ng-v{info["version"]}-linux-x86_64/'
    actual = {}
    with tarfile.open(archive, "r:gz") as package:
        for key, name in tasks.items():
            entry = package.getmember(prefix + name)
            require(entry.isfile() and entry.mode & 0o111, "Missing executable in portable archive")
            with package.extractfile(entry) as data:
                actual[key] = hashlib.sha256(data.read()).hexdigest()
    require(actual == info["package"], "The portable executables differ from the measured programs")
    print("ARCHIVE PASS", archive.name, "and three executable identities")


def development(info):
    items = read(ROOT / "development/manifest.tsv")
    identity = {row["key"]: row["value"] for row in items}
    require(len(items) == len(identity) and "baseline_root" not in identity
            and identity["git_commit"] == info["commit"]
            and identity["ng_version"] == "vcftools-ng " + info["version"]
            and identity["ng_binary_sha256"] == info["package"]["launcher"]
            and identity["driver_sha256"] == sha(BENCH / "run-development-gate.sh")
            and identity["archive_sha256"] == info["archive"]
            and identity["baseline_lock_sha256"] == sha(
                BENCH / "results/v0114-real-filter-subset/baseline.lock.tsv")
            and identity["threads"].split() == ["1", "2", "4", "8", "16", "32"],
            "Wrong development inputs or executable")
    gold = {r["key"]: r["value"] for r in read(
        BENCH / "results/v0114-real-filter-subset/baseline.lock.tsv")}
    kind = {"bgzf_tbi": "bgzf", "plain_vcf": "plain", "bcf_adaptive_stream": "bcf"}
    requirements = {(k, str(n)) for k in kind for n in (1, 2, 4, 8, 16, 32)}
    rows = read(ROOT / "development/all-runs.tsv")
    require(len(rows) == 18, "Wrong number of development runs")
    summary = []
    for row in rows:
        requirements.remove((row["case"], row["threads"]))
        key = "golden_" + kind[row["case"]]
        require(row["output_bytes"] == gold[key + "_bytes"] and row["output_sha256"] == gold[key + "_sha256"]
                and float(row["wall_s"]) > 0 and int(row["max_rss_kb"]) > 0
                and row["original_wall_s"] == "NA" and row["exact"] == "PASS", "Invalid development result")
        summary.append(dict(case=row["case"], threads=row["threads"], original_wall_s="NA",
                            ng_wall_s=f'{float(row["wall_s"]):.2f}', speedup="NA",
                            cpu_pct=f'{float(row["cpu_pct"]):.1f}', max_rss_kb=row["max_rss_kb"],
                            exact="PASS"))
    require(not requirements, "Missing development row")
    summary.sort(key=lambda row: (row["case"], int(row["threads"])))
    require(summary == read(ROOT / "development/summary.tsv"), "Development summary differs")
    print("DEVELOPMENT PASS 18 comparisons on 2,300,000 records")


def screening(info):
    previous = "c1e3712005288b3e924caae3cab06d1991ade9f5ada5d9679b63ee2cb2b4b859"
    references = read(BENCH / "results/epyc-20261226/formats-runs.tsv")

    def expected(fmt):
        match, = {(int(r["bytes"]), r["oracle_sha256"]) for r in references
                  if r["format"] == fmt and r["workload"] == "recode" and r["cmp"] == "PASS"}
        return match

    smoke = read(ROOT / "portable-smoke.tsv")
    cases = tool("run-release-v1")["SOURCES"]
    order = [(label, archive, key, n)
             for label, archive in (("previous", previous), ("candidate", info["archive"]))
             for key in cases for n in (("auto", "1", "2") if key in ("bcf", "bgzf_auto_csi")
                                         else ("auto", "1"))]
    for row, (label, archive, key, n) in zip(smoke, order, strict=True):
        fmt = "bcf" if key == "bcf" else "vcf"
        require((row["variant"], row["archive"], row["scenario"], row["requested"]) ==
                (label, archive, key, n) and (int(row["bytes"]), row["sha256"]) == expected(fmt)
                and int(row["effective"]) == (96 if n == "auto" else int(n))
                and row["sites"] == "230000" and row["kept"] == "118305"
                and row["check"] == "PASS" and float(row["wall_s"]) > 0, "Bad package rehearsal")

    # These stages varied only on a private development binary. Keep this
    # table separate from the accepted candidate and its full release grid.
    gold = {r["key"]: r["value"] for r in read(
        BENCH / "results/v0114-real-filter-subset/baseline.lock.tsv")}
    locks = {230000: expected("bcf")[1], 2300000: gold["golden_bcf_sha256"]}
    short = {(15, 3), (16, 3), (16, 4), (17, 3), (18, 3), (18, 4), (18, 5),
             (20, 4), (20, 5), (22, 4), (24, 4), (24, 5), (28, 5), (32, 5)}
    long = {(16, 4), (20, 5), (24, 4), (24, 5), (32, 5)}
    trials = {(sites, i+1, n, d) for sites, repeats, pairs in
              [(230000, 5, short), (2300000, 3, long)]
              for i in range(repeats) for n, d in pairs}
    for row in read(ROOT / "tuning.tsv"):
        sites, rnd, n, d = (int(row[k]) for k in ("sites", "round", "n", "hts"))
        trials.remove((sites, rnd, n, d))
        require(int(row["workers"]) == n-d-3 and row["sha256"] == locks[sites]
                and row["cmp"] == "PASS" and float(row["wall_s"]) > 0, "Wrong screening row")
    require(not trials, "Incomplete screening sweep")
    text = tool("run-launch-text")
    full = text["R"]
    original = next(r for r in read(full["HISTORY"]) if r["asset"] == "bgzf_oracle")
    orders = [("bgzf", "32"), ("plain", "auto"), ("bgzf", "auto"), ("plain", "32"),
              ("plain", "48"), ("bgzf", "48")]
    for row, (src, n) in zip(read(ROOT / "text-screening.tsv"), orders, strict=True):
        require(row["archive"] == text["CONTROL"] and row["binary"] == text["CONTROL_BIN"]
                and (row["source"], row["requested"]) == (src, n)
                and int(row["sites"]) == full["TOTAL"] and int(row["kept"]) == full["KEPT"]
                and int(row["readers"]) == int(row["effective"]) == full["allocation"](n)
                and int(row["shards"]) > 0 and int(row["rss_kib"]) > 0 and float(row["wall_s"]) > 0
                and row["check"] == "PASS" and row["sha256"] == original["sha256"]
                and row["bytes"] == original["bytes"], "Unexpected text screening measurement")
    print("SCREENING PASS 20 portable trials, 85 development trials, 6 full text pilots")


def verify_text_pilot():
    # Both suites used the same control and driver. The intermediate build
    # is pinned separately and does not count toward release qualification.
    short = tool("run-launch-text")
    spec = short["identities"]()
    spec["candidate"] = "9948f86b3faf4d7b3a9c50a2c15b1e6df4198eae99c7ef8ecbff1356f684c871"
    for study in ("text", "text-repeat"):
        runner = tool("run-launch-" + study)
        folder = ROOT / (study + "-prefit")
        manifest = json.loads((folder / "manifest.json").read_text())
        require(manifest["locks"] == spec and manifest["control"]["binary"] == short["CONTROL_BIN"]
                and manifest["candidate"]["binary"] ==
                "4bd035d2170328547680f369058d065e74a5ca9e2f670c5dde2f8abd386627ae",
                "Wrong intermediate VCF build")
        if study == "text-repeat":
            require(manifest["runner"] == sha(BENCH / "run-launch-text-repeat.py"),
                    "Repeat driver changed")
        rows = read(folder / "runs.tsv")
        for row, job in zip(rows, runner["schedule"](), strict=True):
            short["validate"](row, job, spec)
        require([{k: str(v) for k, v in row.items()} for row in runner["summaries"](rows)] ==
                read(folder / "summary.tsv"), "Incorrect intermediate VCF timing")
    print("PILOT PASS 464 intermediate text checks")


def verification():
    verify_files()
    info = json.loads((ROOT / "build.json").read_text())
    jobs = read(ROOT / "ci.tsv")
    require(len(jobs) == 6 and len({j["job"] for j in jobs}) == 6
            and len({j["workflow"] for j in jobs}) == 1
            and all(int(j["job"]) > 0 and int(j["workflow"]) > 0 for j in jobs)
            and all(j["commit"] == info["commit"] and j["result"] == "success" for j in jobs)
            and {j["name"] for j in jobs} == {"sanitizers", "shellcheck"} |
                {f"build-and-test (ubuntu-{v}, {cc})" for v in ("22.04", "24.04")
                 for cc in ("gcc", "clang")}, "Missing source CI checks")
    screening(info)
    verify_text_pilot()
    build = info["native"]
    release = tool("run-release-v1")
    require(release["identity"]()["archive"][1] == info["archive"]
            and len(build) == 64 and info["version"] == release["VERSION"],
            "Wrong candidate")
    binaries = dict(v1=V1, integrated=RUN["CONTROL"], candidate=build)
    tool("check-dispatch-stress")["verify"](ROOT / "stress", binaries)
    tool("check-dispatch-limits")["verify"](ROOT / "limits.tsv", build)
    for name, digest in (("recovery", build), ("portable-recovery", info["package"]["launcher"])):
        tool("check-launch-recovery")["verify"](ROOT / (name + ".tsv"), digest)
    for name, digest in (("formats", build), ("portable-formats", info["package"]["launcher"])):
        tool("check-launch-formats")["verify"](ROOT / (name + ".tsv"), digest)
    tests = read(ROOT / "tests.tsv")
    require({r["test"] for r in tests} >= {
        "Release", "ASan-UBSan", "clean-Release", "ShellCheck", "storage", "input_backends",
        "adaptive_counts", "adaptive_index_policy", "auto_cpu", "switch", "CentOS-7", "Ubuntu-20.04",
        "bcf_stream_recode", "release-smoke"}
        and all(r["result"] == "PASS" for r in tests), "Incomplete acceptance results")
    require({(r["test"], r["build"]) for r in tests if r["test"] == "fast_genotypes"} ==
            {("fast_genotypes", "native"), ("fast_genotypes", "portable")},
            "Missing depth parser or overflow check")
    require({(r["test"], r["build"]) for r in tests if r["test"] == "indexed_recode"} ==
            {("indexed_recode", "native"), ("indexed_recode", "portable")},
            "Missing TBI/CSI recode check")
    require(info["studies"] == dict(burst=21, mixed=9, stream=5)
            and info["prior"] == tool("run-launch-recode")["CONTROL"], "Changed study or control")
    for suite, rounds in info["studies"].items():
        previous = RUN["verify"](ROOT / "previous" / suite)
        require(previous["binaries"]["candidate"] == info["prior"] and previous["rounds"] == rounds
                and previous["suite"] == suite, "Wrong previous candidate or repeat count")
        prior = RUN["verify"](ROOT / "prior" / suite)
        require(prior["binaries"]["candidate"] == RUN["CONFIRM_CONTROL"]
                and prior["rounds"] == rounds and prior["suite"] == suite,
                "Wrong pre-revision candidate or repeat count")
        meta = RUN["verify"](ROOT / suite)
        require(meta["binaries"]["candidate"] == build and meta["rounds"] == rounds and meta["suite"] == suite,
                "Candidate or repeat count changed")
    confirm = RUN["verify"](ROOT / "confirm")
    require(confirm["suite"] == "confirm" and confirm["rounds"] == 31
            and confirm["binaries"] == dict(control=RUN["CONFIRM_CONTROL"], candidate=build),
            "Wrong confirmation study or repeat count")
    boundary = tool("run-launch-boundary")["verify"](ROOT / "boundary")
    require(boundary["binaries"] == dict(control=RUN["CONTROL"], candidate=build),
            "Wrong programs in the scheduling follow-up")
    recode = tool("run-launch-recode")["verify"](ROOT / "recode")
    require(recode["binaries"]["candidate"] == build and recode["rounds"] == 3,
            "Recode experiment changed")
    development(info)
    placement = tool("check-launch-locality")
    for role, digest in (("native", build), ("portable", info["package"]["launcher"])):
        placement["verify"](ROOT / f"locality-{role}.tsv", digest)
        placement["verify_pairs"](ROOT / f"locality-{role}.pairs.tsv", digest)
        placement["verify"](ROOT / f"stats-{role}.tsv", digest, counts=True)
        placement["verify_pairs"](ROOT / f"stats-{role}.pairs.tsv", digest, counts=True)
        tool("check-launch-text")["verify"](ROOT / f"text-{role}.tsv", digest)
        tool("check-launch-text")["verify_pairs"](ROOT / f"text-{role}.pairs.tsv", digest)
    tool("run-launch-text")["verify"](ROOT / "text", info["package"])
    tool("run-launch-text-repeat")["verify"](ROOT / "text-repeat", info["package"])
    tool("run-launch-numa")["verify"](ROOT / "numa", ROOT / "subsets", info["package"])
    tool("run-launch-upgrade")["verify"](ROOT / "upgrade", info["package"])
    tool("check-launch-differential")["verify"](ROOT / "differential", info["package"])
    release["verify"](ROOT / "qualification")
    status = json.loads((ROOT / "qualification/manifest.json").read_text())
    # The release workflow permits a first-pass record only after every
    # workload and every budget has one complete, byte-verified result.
    measured = read(ROOT / "qualification/runs.tsv")
    require(status["package"] == info["package"] and status["gate_only"] is True
            and status["scratch"] == "tmpfs" and len(measured) == 48
            and all(row["repeat"] == "1" and row["check"] == "PASS" for row in measured)
            and not read(ROOT / "qualification/skipped.tsv"),
            "Missing first-pass gates, unexpected repeats or package mismatch")
    print("FIRST PASS ONLY. 48 verified comparisons. Follow-up measurements pending.")
    require(tool("plot-launch")["render"](ROOT) == (ROOT / "report.html").read_text(),
            "Outdated report")
    print("PASS timing grids, independent reference hashes, placement and dashboard")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-source", action="store_true", help="also require the measured source tree")
    parser.add_argument("--archive", type=Path, help="also verify the Linux release tarball")
    args = parser.parse_args()
    if args.check_source:
        verify_source()
    if args.archive:
        verify_archive(args.archive)
    verification()
