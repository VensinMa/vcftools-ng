#!/usr/bin/env python3
"""Check repeat selection, serial row ordering and corruption rejection."""

import copy
import runpy
import unittest
import tempfile
from pathlib import Path

D = runpy.run_path(str(Path(__file__).resolve().parents[1] / "benchmarks/run-release-v1.py"))


class ReleasePolicy(unittest.TestCase):
    def test_boundaries(self):
        reason = D["repeat_reason"]
        for times in ([], [10], [1800], [600, 600], [950, 1050], [610, 1000]):
            self.assertIsNone(reason(times))
        self.assertEqual(reason([1800.01]), "first-over-1800")
        self.assertEqual(reason([610, 601]), "stable-over-600")
        self.assertEqual(reason([601, 610]), "stable-over-600")

    def test_retained_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "stderr.txt").write_text("actual log")
            row = {"wall_s": 10, "sample": "a"}
            D["write_record"](folder, row)
            self.assertEqual(D["load_record"](folder), row)
            (folder / "stderr.txt").write_text("changed")
            with self.assertRaises(SystemExit):
                D["load_record"](folder)
            (folder / "stderr.txt").write_text("actual log")
            (folder / "record.json").write_text("{}")
            with self.assertRaises(SystemExit):
                D["load_record"](folder)

    def test_layout(self):
        for rep in (1, 2, 3):
            matrix = list(D["rows_for_round"](rep))
            self.assertEqual(len(matrix), 48)
            self.assertEqual(set(matrix), {(case, n) for case in D["SOURCES"] for n in D["THREADS"]})
        self.assertEqual(D["allocation"]("auto"), 96)
        self.assertEqual(D["allocation"]("192"), 192)

    def test_reject_corruption(self):
        old = next(r for r in D["read"](D["HISTORY"]) if r["asset"] == "bgzf_oracle")
        fixture = {k: old[k] for k in ("sha256", "bytes")}
        base = dict(**fixture, sites=D["TOTAL"], kept=D["KEPT"], check="PASS", cpu_pct=99,
                    wall_s=100, rss_kib=123)
        sources = [dict(**base, source=k, input_sha256=D["identity"]()[k][1]) for k in D["FLAGS"]]
        rows = [dict(**base, scenario=case, requested=n, effective=D["allocation"](n),
                     repeat=1, index="TBI" if case == "bgzf_tbi" and n != "1" else "-", backend="test",
                     new_csi="-") for case, n in D["rows_for_round"](1)]
        check = D["check_runs"]
        check(sources, rows, [], True)
        for field, invalid in (("effective", 192), ("kept", 0), ("sha256", "0"*64),
                               ("new_csi", "a"*64), ("repeat", 2), ("check", "FAIL")):
            altered = copy.deepcopy(rows)
            altered[0][field] = invalid
            with self.assertRaises(SystemExit):
                check(sources, altered, [], True)
        with self.assertRaises(SystemExit):
            check(sources, rows[:-1], [], True)
        with self.assertRaises(SystemExit):
            check(sources, rows, [], False)


if __name__ == "__main__":
    unittest.main()
