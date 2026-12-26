#!/usr/bin/env python3
"""Exercise the shared Linux shim switch without changing host paths."""

import hashlib
import io
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest

INSTALL = Path(__file__).resolve().parents[1] / "packaging/linux-x86_64/install-shared.py"
NAME = "vcftools-ng-v1.0.0-linux-x86_64"
PRIOR = b'#!/bin/sh\nexec /example/prior "$@"\n'


def sha(data):
    return hashlib.sha256(data).hexdigest()


@unittest.skipIf(os.geteuid() == 0, "run isolated deployment tests as an ordinary user")
class Deploy(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.path = self.root / "usr/local/bin/vcftools-ng"
        self.path.parent.mkdir(parents=True)
        (self.root / "opt").mkdir()
        self.path.write_bytes(PRIOR)
        self.path.chmod(0o755)
        self.archive = self.root / "package.tar.gz"
        self.build()

    def build(self, addition=None):
        with tarfile.open(self.archive, "w:gz") as tar:
            names = ["bin/vcftools-ng", "libexec/vcftools-ng.bin", "libexec/bcftools.bin", "README.md"]
            for name in names:
                item = tarfile.TarInfo(NAME + "/" + name)
                data = b"test"
                item.size = len(data)
                item.mode = 0o755 if not name.endswith("md") else 0o644
                tar.addfile(item, io.BytesIO(data))
            if addition:
                tar.addfile(addition)
        self.digest = sha(self.archive.read_bytes())

    def call(self, action, ok=True):
        saved = self.path.read_bytes()
        result = subprocess.run([sys.executable, "-I", INSTALL, action, "--version", "1.0.0",
                                 "--archive", self.archive, "--previous", sha(PRIOR),
                                 "--sha256", self.digest, "--root", self.root],
                                capture_output=True, check=False, text=True)
        self.assertEqual(result.returncode == 0, ok, result.stderr)
        if not ok:
            self.assertEqual(self.path.read_bytes(), saved)
            self.assertIn("Refusing", result.stderr)

    def test_update_and_rollback(self):
        for _ in range(2):
            self.call("install")
            self.assertIn(f'/opt/vcftools-ng/1.0.0-{self.digest[:16]}/bin/vcftools-ng "$@"',
                          self.path.read_text())
        for _ in range(2):
            self.call("rollback")
            self.assertEqual(self.path.read_bytes(), PRIOR)
        self.path.write_bytes(b"someone else installed a new program")
        self.call("rollback", False)
        self.call("install", False)

    def test_untrusted_payload(self):
        self.digest = "0" * 64
        self.call("install", False)
        self.build(tarfile.TarInfo(NAME + "/../escape"))
        self.call("install", False)
        link = tarfile.TarInfo(NAME + "/link")
        link.type = tarfile.SYMTYPE
        link.linkname = "README.md"
        self.build(link)
        self.call("install", False)
        self.assertFalse((self.root / "opt/vcftools-ng/escape").exists())

    def test_drift(self):
        self.call("install")
        target = self.root / "opt/vcftools-ng" / ("1.0.0-" + self.digest[:16])
        (target / "README.md").write_bytes(b"drift")
        self.call("install", False)
        (target.parent / ("prior-" + sha(PRIOR))).write_bytes(b"other")
        self.call("rollback", False)


if __name__ == "__main__":
    os.umask(0o022)
    unittest.main()
