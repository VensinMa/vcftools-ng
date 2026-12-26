"""Fail-closed GATK recovery checks without the private data or real binaries."""
import contextlib
import gzip
import io
import json
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

tool = runpy.run_path(str(Path(__file__).resolve().parents[1] / "benchmarks/recover-gatk.py"))


class RecoveryTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.lock = tool["locks"]()
        self.args = SimpleNamespace(backup=self.root/"archive", source=None, threads=1,
                                    candidate=Path(sys.executable), original=None, out=self.root/"new")

    def test_independent_locks(self):
        self.assertEqual(len(self.lock["files"]), 4)
        self.assertEqual(len(self.lock["goldens"]), 2)
        sums = self.root / "SHA256SUMS"
        text = (tool["ROOT"] / "tests/golden/SHA256SUMS").read_text()
        name, digest = next(iter(self.lock["goldens"].items()))
        for bad in (text.replace(digest, "0"*64), text+f"{digest}  tests/golden/{name}\n"):
            sums.write_text(bad)
            with self.assertRaises(ValueError):
                tool["locks"](sums=sums)
        forged = self.root / "provenance.txt"
        forged.write_text(tool["PROVENANCE"].read_text().replace(self.lock["source"], "a"*64))
        with self.assertRaisesRegex(ValueError, "provenance changed"):
            tool["locks"](provenance=forged)

    def test_refuses_existing_directory(self):
        self.args.out.mkdir()
        existing = self.args.out / "status.json"
        existing.write_text("previous")
        with self.assertRaises(FileExistsError):
            tool["recover"](self.args)
        self.assertEqual(existing.read_text(), "previous")

    def test_unlocked_oracle_never_runs(self):
        self.args.original = self.args.candidate
        with patch("subprocess.run") as call, contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(ValueError, "wrong Original"):
                tool["recover"](self.args)
            call.assert_not_called()
        status = json.loads((self.args.out / "status.json").read_text())
        self.assertEqual((status["status"], status["step"]), ("FAIL", "binaries"))
        self.assertFalse((self.args.out / "tests").exists())

    def test_missing_or_substituted_archive(self):
        fixtures = self.args.backup / "tests/fixtures"
        fixtures.mkdir(parents=True)
        with self.assertRaisesRegex(ValueError, "Missing backup files"):
            tool["prepare"](self.args, self.root/"missing", {}, self.lock, {})
        for name in self.lock["files"]:
            (fixtures / name).write_bytes(b"not authentic")
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
            tool["prepare"](self.args, self.root/"altered", {}, self.lock, {})

    def test_source_size_and_inflight_hash(self):
        self.args.backup = None
        self.args.source = self.root / "source.vcf.gz"
        self.args.source.write_bytes(b"wrong source")
        with patch("subprocess.run") as call, self.assertRaisesRegex(ValueError, "source size"):
            tool["prepare"](self.args, self.root/"short", {}, self.lock, {})
        call.assert_not_called()
        # Simulate an extractor reporting a different digest after the size check.
        work = self.root / "extract"

        def wrong_hash(*args, **kwargs):
            report = work / "tests/fixtures" / tool["PROVENANCE"].name
            report.write_text("Source SHA-256: " + "0"*64 + "\nSource bytes: 12\n")

        with patch("subprocess.run", side_effect=wrong_hash):
            with self.assertRaisesRegex(ValueError, "source digest"):
                tool["prepare"](self.args, work, {}, dict(self.lock, source_bytes=12), {})

    @unittest.skipUnless(sys.platform == "linux" and all(shutil.which(cmd) for cmd in
                         ("bgzip", "bcftools", "tabix", "sha256sum")), "Linux and HTSlib required")
    def test_builder_waits_for_hash_after_extractor_stops(self):
        # Exercise only the stream plumbing, without changing any GATK locks.
        source = self.root / "tiny.vcf.gz"
        with gzip.open(source, "wt") as out:
            out.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n')
            for i in range(1, 24):
                out.write(f"##contig=<ID=Chr{i:02},length=100000>\n")
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT" +
                      "".join(f"\tS{i}" for i in range(205)) + "\n")
            for i in range(1, 24):
                # Enough trailing records to close the extraction pipe early.
                for pos in range(1, 2 if i < 23 else 10000):
                    out.write(f"Chr{i:02}\t{pos}\t.\tA\tC\t40\tPASS\t.\tGT" + "\t0/1"*205 + "\n")
        builder = self.root / "tests" / tool["BUILDER"].name
        builder.parent.mkdir()
        shutil.copyfile(tool["BUILDER"], builder)
        wrapper = self.root / "sha256sum"
        wrapper.write_text("""#!/bin/bash
if (( $# )); then exec "$REAL_SHA" "$@"; fi
result=$("$REAL_SHA") || exit 1
sleep 0.3
echo "$result"
exit "$DIGEST_EXIT"
""")
        wrapper.chmod(0o700)
        env = dict(os.environ, PATH=str(self.root)+":"+os.environ["PATH"],
                   REAL_SHA=shutil.which("sha256sum"), RECORDS_PER_CONTIG="1")
        for code in (0, 13):
            prefix = self.root / f"example{code}"
            proc = subprocess.run(["bash", builder, source, prefix, "1"],
                                  env=dict(env, DIGEST_EXIT=str(code)), timeout=15,
                                  text=True, capture_output=True)
            if code == 0:
                self.assertEqual(proc.returncode, 0, proc.stderr)
                report = prefix.with_suffix(".provenance.txt").read_text()
                self.assertEqual(tool["field"](report, "Source SHA-256"), tool["sha"](source))
                self.assertEqual(tool["field"](report, "Records"), "23")
            else:
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("Source SHA-256 was not completed", proc.stderr)
                self.assertFalse(prefix.with_suffix(".vcf.gz").exists())

    def test_golden_mismatch_blocks_gate(self):
        # Mock only the prerequisites. Neither the candidate nor Original runs.
        keys = tool["recover"].__globals__
        mock_original = self.root / "original"
        mock_original.write_bytes(b"test only")
        mock_original.chmod(0o700)
        lock = dict(self.lock, path=mock_original, original=tool["sha"](mock_original))

        def prepare(args, work, *unused):
            (work / "tests/fixtures").mkdir(parents=True)

        def simulate(work, env, label, command):
            self.assertIn(label, ("counts", "recode"))
            self.assertEqual(command[0], mock_original)
            self.assertIn("--"+label, command)
            self.assertNotIn("--recode" if label == "counts" else "--counts", command)
            suffix = ".frq.count" if label == "counts" else ".recode.vcf"
            Path(str(command[-1]) + suffix).write_bytes(b"wrong output")

        with patch.dict(keys, locks=lambda: lock, prepare=prepare, invoke=simulate), \
             contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                tool["recover"](self.args)
        status = json.loads((self.args.out / "status.json").read_text())
        self.assertEqual((status["status"], status["step"]), ("FAIL", "goldens"))
        self.assertFalse((self.args.out / "tests").exists())


if __name__ == "__main__":
    unittest.main()
