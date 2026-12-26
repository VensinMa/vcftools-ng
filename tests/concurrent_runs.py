"""Small Linux tests for the concurrent runner. No real benchmark inputs needed."""
import os
from pathlib import Path
import runpy
import sys
import tempfile
import unittest

tool = runpy.run_path(str(Path(__file__).resolve().parents[1] / "benchmarks/run-concurrent.py"))
cores = [dict(node=i//48, socket=i//48, core=i, cpus=[i, i+96]) for i in range(96)]


def metadata():
    return dict(cores=cores, budgets=[96, 192], cases=["region", "write", "mixed"],
                jobs=[1, 2, 4, 8], repeats=2, workloads=tool["workloads"](["mixed"]))


class SchedulerTests(unittest.TestCase):
    def test_physical_first_and_locality(self):
        for budget in (96, 192):
            for jobs in (1, 2, 4, 8):
                masks = tool["allocation"](cores, budget, jobs)
                self.assertEqual(sorted(cpu for mask in masks for cpu in mask), list(range(budget)))
                for mask in masks:
                    self.assertEqual(len(mask), budget//jobs)
                    self.assertEqual(len({cpu % 96 for cpu in mask}), 96//jobs)
                    if jobs > 1:
                        self.assertEqual(len({cpu % 96//48 for cpu in mask}), 1)

    def test_invalid_allocations(self):
        for bad in (dict(jobs=[0]), dict(jobs=[5]), dict(budgets=[48]),
                    dict(cores=cores[:-1]), dict(cores=[cores[0]]*96),
                    dict(jobs=[1], cases=["mixed"]), dict(repeats=0)):
            with self.subTest(bad=bad), self.assertRaises(SystemExit):
                list(tool["schedule"](dict(metadata(), **bad)))

    def test_pair_order_and_mixed_rotation(self):
        plan = list(tool["schedule"](metadata()))
        self.assertEqual(len(plan), 88)
        for (a, jobs), (b, other) in zip(plan[::2], plan[1::2]):
            self.assertEqual(jobs, other)
            self.assertEqual({a["variant"], b["variant"]}, {"control", "dev"})
            if a["case"] == "mixed":
                self.assertEqual(sum(w == "write" for w, _ in jobs), len(jobs)//2)
                self.assertEqual(jobs[0][0], "region" if a["repeat"] == 1 else "write")
        self.assertNotEqual(plan[0][0]["variant"], plan[-2][0]["variant"])

    def test_batch_math_and_tampering(self):
        meta = dict(metadata(), cases=["mixed"], budgets=[96], jobs=[2], repeats=1)
        rows = []
        for n, (key, tasks) in enumerate(tool["schedule"](meta), 1):
            for slot, (name, mask) in enumerate(tasks):
                spec = meta["workloads"][name]
                rows.append(dict(batch=n, **key, slot=slot, cpus=",".join(map(str, mask)),
                                 workload=name, status="PASS", samples="412", peak_rss_kib=7,
                                 user_s=2, sys_s=0.5, wall_s=(slot+1)*n,
                                 **{k: spec[k] for k in ("total", "kept", "bytes", "backend", "sha256")}))
        data = list(tool["batches"](meta, rows))
        self.assertEqual(float(data[0]["wall_s"]), 2)
        self.assertEqual(float(data[0]["cpu_s"]), 5)
        summary, = tool["summarize"](data)
        self.assertEqual(float(summary["control_jobs_s"]), 1)
        self.assertEqual(float(summary["jobs_s_change_pct"]), -50)
        for broken in (rows[:-1], rows + [rows[0]], rows[::-1]):
            with self.assertRaises(SystemExit):
                list(tool["batches"](meta, broken))
        for k, v in (("sha256", "x"), ("cpus", "0,0"), ("wall_s", "nan"), ("status", "FAIL"),
                     ("bytes", "0"), ("samples", "1"), ("backend", "stream")):
            with self.subTest(field=k), self.assertRaises(SystemExit):
                list(tool["batches"](meta, [dict(rows[0], **{k: v}), *rows[1:]]))


@unittest.skipUnless(hasattr(os, "sched_getaffinity") and len(os.sched_getaffinity(0)) >= 2,
                     "Needs two available Linux CPUs")
class ChildTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.cpus = sorted(os.sched_getaffinity(0))[:2]

    def commands(self, scripts):
        return [([Path(sys.executable), "-B", "-c", script, str(cpu)], [cpu], self.root / str(cpu))
                for cpu, script in zip(self.cpus, scripts)]

    def test_exec_affinity(self):
        script = ("import os,sys; assert os.sched_getaffinity(0)=={int(sys.argv[1])}; "
                  "assert os.environ['OPENBLAS_NUM_THREADS']=='1'")
        result = tool["measure"](self.commands([script, script]), 5)
        self.assertEqual(set(result), {0, 1})
        self.assertTrue(all(float(r["wall_s"]) > 0 for r in result.values()))

    def test_failed_peer_is_reaped(self):
        with self.assertRaisesRegex(RuntimeError, "status 9"):
            tool["measure"](self.commands(["raise SystemExit(9)", "import time; time.sleep(30)"]), 5)
        with self.assertRaises(ChildProcessError):
            os.waitpid(-1, os.WNOHANG)


if __name__ == "__main__":
    unittest.main()
