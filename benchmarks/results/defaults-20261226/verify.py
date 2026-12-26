#!/usr/bin/env python3
"""Offline verification of the default CLI runs and startup CPU assignments."""
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BENCH = HERE.parents[1]
auto = runpy.run_path(str(BENCH / "run-defaults.py"))
compressed = runpy.run_path(str(BENCH / "check-default-recode.py"))
whole = runpy.run_path(str(HERE / "whole.py"))
original = runpy.run_path(str(HERE / "original.py"))
server, require, sha = auto["server"], auto["require"], auto["sha"]


def manifest(case):
    return json.loads((HERE / case / "manifest.json").read_text())


def verify():
    binaries = manifest("counts")["binaries"]
    require(binaries["control"] != binaries["candidate"], "Same executable")
    machine = manifest("compressed")["machine"]
    for case in ("counts", "recode", "single"):
        folder = HERE / case
        auto["verify"](folder)
        meta = manifest(case)
        require(meta["binaries"] == binaries and meta["affinity"] == machine["affinity"]
                and meta["case"] == ("counts" if case == "counts" else "recode")
                and meta["jobs"] == ([1] if case == "single" else [1, 2, 4, 8])
                and meta["rounds"] == (8 if case == "single" else 3), "Different binaries or grid")
        cpus = {min(core["cpus"]) for core in meta["cores"]}
        require(len(cpus) == 96 and meta["cores"] == manifest("counts")["cores"], "Topology changed")
        for row in server["read_tsv"](folder / "raw.tsv"):
            if row["variant"] == "candidate":
                n = row["jobs"]
                require(row["min_peers"] == row["max_peers"] == n
                        and row["sum_threads"] == row["unique_cpus"] == "96"
                        and row["duplicate_assignments"] == "0",
                        f"Unexpected allocation in {case} wave {row['wave']}")
        for row in server["read_tsv"](folder / "tasks.tsv"):
            if row["variant"] == "control":
                require(row["threads"] == "128", "Unexpected control thread count")
                continue
            mask = auto["cpu_mask"](row["cpu_allocation"], cpus)
            require(len(mask) == int(row["threads"]) == 96 // int(row["jobs"]), "Wrong CPU share")
            if int(row["jobs"]) > 1:
                require(len({core["node"] for core in meta["cores"] if min(core["cpus"]) in mask}) == 1,
                        "Unexpected cross-node task")
    for case in ("compressed", "whole"):
        info = manifest(case)
        require(all(info["hashes"][k] == digest for k, digest in binaries.items())
                and info["machine"] == machine, "Different host or version")
        for key, value in info["hashes"].items():
            if key.endswith(".py"):
                require(sha((HERE if key == "whole.py" else BENCH) / key) == value,
                        "Changed script " + key)
    require(manifest("compressed")["rounds"] == 3, "Wrong number of rounds")
    for row in server["read_tsv"](HERE / "compressed" / "raw.tsv"):
        require((int(row["projected_samples"]) > 0) == (row["variant"] == "candidate"),
                "Default BGZF projection changed")
    original["verify"](HERE / "original", HERE / "compressed")
    whole["verify"](HERE / "whole")
    print("Verified disjoint, single-node startup assignments in the concurrent tests")


if __name__ == "__main__":
    verify()
