#!/usr/bin/env python3
"""Exercise elastic readers when a wide explicit process joins a running scan."""

import argparse
from pathlib import Path
import runpy

# Reuse the original real-TID and SIGKILL checks without modifying the
# archived driver, its historical policy, or previously sealed results.
BASE = Path(__file__).with_name("check-dispatch-recovery.py")
probe = runpy.run_path(str(BASE))
probe["WIDTH"].update({64: 64, 80: 80, 88: 88})
probe["CASES"][:] = [(src, n) for src in probe["SOURCES"] for n in probe["WIDTH"]]


def verify(path, binary):
    probe["verify"](path, binary)
    for row in probe["read"](path):
        if row["peer"] not in {"64", "80", "88"}:
            continue
        explicit = probe["mask"](row["peer_cpus"])
        elastic = probe["mask"](row["narrowed"])
        width = int(row["peer"])
        probe["require"](not (explicit & elastic) and
                         len({cpu % 96 for cpu in explicit | elastic}) == 96,
                         "Unused physical core or shared logical CPU")
        for cpus in (explicit, elastic):
            probe["require"](sum(cpu % 96 < 48 for cpu in cpus) == width // 2,
                             "Unbalanced placement after the explicit job joined")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("candidate", "recovered", "output"):
        parser.add_argument("--" + k, type=Path, required=True)
    args = parser.parse_args()
    probe["run"](args)
    verify(args.output, probe["sha"](args.candidate))
    print("PASS late NUMA placement, disjoint masks and physical coverage")
