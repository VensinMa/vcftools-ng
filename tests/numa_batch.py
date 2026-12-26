"""Tiny allocation and process tests for tools/numa_batch.py."""
import json
import os
from pathlib import Path
import runpy
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest

TOOL = Path(__file__).resolve().parents[1] / "tools/numa_batch.py"
module = runpy.run_path(str(TOOL))
plan = module["plan"]
EPYC = [dict(node=i//48, socket=i//48, core=i, cpus=[i, i+96]) for i in range(96)]


class AllocationTests(unittest.TestCase):
    def check_masks(self, cores, budget, jobs, policy):
        masks = plan(cores, budget, jobs, policy)
        self.assertEqual(len(masks), jobs)
        self.assertTrue(all(m and m == sorted(m) for m in masks))
        used = [cpu for m in masks for cpu in m]
        self.assertEqual(len(used), budget)
        self.assertEqual(len(set(used)), budget)
        self.assertTrue(set(used) <= {cpu for c in cores for cpu in c["cpus"]})
        touched = 0
        for c in cores:
            owners = sum(bool(set(c["cpus"]).intersection(m)) for m in masks)
            self.assertLessEqual(owners, 1)
            touched += owners
        self.assertEqual(touched, min(len(cores), budget))
        return masks

    def test_local_and_spread(self):
        for budget in (48, 95, 96, 128, 192):
            for jobs in (2, 3, 4, 8):
                for policy in ("local", "spread"):
                    masks = self.check_masks(EPYC, budget, jobs, policy)
                    widths = list(map(len, masks))
                    self.assertLessEqual(max(widths) - min(widths), 1)
                    left = [sum(cpu % 96 < 48 for cpu in m) for m in masks]
                    if policy == "spread":
                        for n, size in zip(left, widths):
                            self.assertLessEqual(abs(2*n - size), 1)
                    else:
                        mixed = sum(0 < n < size for n, size in zip(left, widths))
                        self.assertEqual(mixed, int(jobs == 3 and budget > 72))
                        self.assertIn(0, left)
                        self.assertIn(widths[0], left)

    def test_sparse_asymmetric_masks(self):
        sparse = [dict(node=n, socket=n, core=i, cpus=cpus)
                  for i, (n, cpus) in enumerate([
                      (3, [201]), (3, [9, 41, 73, 105]), (3, [29, 61]),
                      (8, [202]), (8, [16, 48])])]
        for budget in range(1, 11):
            for jobs in range(1, min(len(sparse), budget) + 1):
                for policy in ("local", "spread"):
                    masks = self.check_masks(sparse, budget, jobs, policy)
                    self.assertEqual(plan(sparse[::-1], budget, jobs, policy), masks)
        self.assertEqual(plan(sparse, 5, 1), [[9, 16, 29, 201, 202]])

    def test_invalid_inputs(self):
        for b, j in ((0, 1), (1, 0), (193, 1), (2, 3), (100, 97)):
            with self.assertRaises(ValueError):
                plan(EPYC, b, j)
        with self.assertRaises(ValueError):
            plan(EPYC, 96, 2, "other")
        for cpus in ([], [-2], [3, 3], [96]):
            with self.assertRaises(ValueError):
                plan([EPYC[0], dict(EPYC[1], cpus=cpus)], 1, 1)


@unittest.skipUnless(hasattr(os, "sched_getaffinity") and shutil.which("lscpu"),
                     "requires Linux affinity and lscpu")
class LauncherTests(unittest.TestCase):
    def setUp(self):
        cores = module["topology"]()
        if len(cores) < 2:
            self.skipTest("requires two physical cores")
        self.allowed = {c["cpus"][-1] for c in cores[:2]}
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "new results"
        self.jobs = self.root / "jobs.json"
        binary = self.root / "stub executable"
        binary.write_text(f"#!{sys.executable}\n" + """
import json, os, sys, time
from pathlib import Path
prefix = Path(sys.argv[sys.argv.index("--out") + 1])
tmp = prefix.with_suffix(".tmp")
tmp.write_text(json.dumps([os.getpid(), sorted(os.sched_getaffinity(0)), sys.argv[1:]]))
tmp.rename(prefix)
if "sleep" in sys.argv:
    time.sleep(10)
if "fail" in sys.argv:
    while not (prefix.parent / "job-1").exists():
        time.sleep(0.01)
    sys.exit(7)
""")
        binary.chmod(0o700)
        self.cmd = [sys.executable, TOOL, "--jobs-file", self.jobs,
                    "--binary", binary, "--out-dir", self.out]
        self.opts = dict(preexec_fn=lambda: os.sched_setaffinity(0, self.allowed),
                         cwd=self.root, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def launch(self, jobs, *extra):
        self.jobs.write_text(json.dumps(jobs))
        return subprocess.run([*self.cmd, *extra], timeout=5, **self.opts)

    def test_plan_exec_and_collision(self):
        jobs = [["--vcf", "a; touch unwanted", "--freq"], ["--bcf", "b", "--counts"]]
        preview = self.launch(jobs, "--plan")
        self.assertEqual(preview.returncode, 0, preview.stderr)
        self.assertFalse(self.out.exists())
        tasks = json.loads(preview.stdout)
        self.assertEqual({cpu for t in tasks for cpu in t["cpus"]}, self.allowed)
        result = self.launch(jobs)
        self.assertEqual(result.returncode, 0, result.stderr)
        for i, (job, task) in enumerate(zip(jobs, tasks), 1):
            prefix = self.out / f"job-{i}"
            _, mask, args = json.loads(prefix.read_text())
            self.assertEqual(mask, task["cpus"])
            self.assertEqual(args, task["argv"][1:])
            self.assertEqual(args, ["--threads", "1", "--out", str(prefix), *job])
        self.assertFalse((self.root / "unwanted").exists())
        self.assertNotEqual(self.launch(jobs).returncode, 0)

    def test_reject_conflicts_before_launch(self):
        for bad in ("--out", "--out=p", "--threads", "-t", "-t2", "--log-file", "--stdout"):
            self.assertNotEqual(self.launch([["ok"], [bad, "2"]]).returncode, 0)
            self.assertFalse(self.out.exists())

    def test_failure_cancels_peer(self):
        result = self.launch([["sleep"], ["fail"]])
        self.assertEqual(result.returncode, 7, result.stderr)
        self.check_reaped()

    def test_interrupt(self):
        self.jobs.write_text(json.dumps([["sleep"], ["sleep"]]))
        with subprocess.Popen(self.cmd, **self.opts) as parent:
            deadline = time.monotonic() + 4
            while time.monotonic() < deadline:
                if all((self.out / f"job-{i}").exists() for i in (1, 2)):
                    break
                time.sleep(0.01)
            parent.send_signal(signal.SIGINT)
            _, err = parent.communicate(timeout=5)
            self.assertEqual(parent.returncode, 130, err)
        self.check_reaped()

    def check_reaped(self):
        for i in (1, 2):
            pid, _, _ = json.loads((self.out / f"job-{i}").read_text())
            with self.assertRaises(ProcessLookupError):
                os.kill(pid, 0)


if __name__ == "__main__":
    unittest.main()
