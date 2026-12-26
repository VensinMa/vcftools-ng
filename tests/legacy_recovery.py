"""Small local tests of recovery helpers. No private fixture files required."""
import gzip
import hashlib
import io
import os
from pathlib import Path
import runpy
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib

HERE = Path(__file__).resolve().parents[1] / "benchmarks"
gatk = runpy.run_path(str(HERE / "recover-gatk.py"))
large = runpy.run_path(str(HERE / "rebuild-legacy-oracles.py"))
encoder = runpy.run_path(str(HERE / "restore-bgzf.py"))
archive = runpy.run_path(str(HERE / "recover-archive.py"))
sha = gatk["sha"]


def block(content, level):
    codec = zlib.compressobj(level, zlib.DEFLATED, -15)
    encoded = codec.compress(content) + codec.flush()
    header = bytes.fromhex("1f8b08040000000000ff060042430200")
    return (header + struct.pack("<H", 25+len(encoded)) + encoded
            + struct.pack("<II", zlib.crc32(content), len(content)))


class LegacyRecoveryTests(unittest.TestCase):
    def test_member_boundaries_and_corruption(self):
        chunks = [b"example\n"*4000, bytes(range(256))*64, b""]
        source = b"".join(block(data, 1) for data in chunks)
        result = encoder["compress"](list(encoder["blocks"](io.BytesIO(source))))
        self.assertEqual(gzip.decompress(result), b"".join(chunks))
        self.assertEqual(result, b"".join(block(data, 6) for data in chunks))
        for invalid in [source[:-1], b"bad", b"A"+source[1:]]:
            with self.assertRaises(ValueError):
                list(encoder["blocks"](io.BytesIO(invalid)))
        with self.assertRaises(zlib.error):
            encoder["compress"]([block(b"word", 1)[:-8]+bytes(8)])

    def test_archive_requires_complete_member_and_size(self):
        for content, expected in [(b"blob 2\0ab", hashlib.sha256(b"ab").hexdigest()),
                                  (b"tree 2\0ab", None), (b"blob 9\0ab", None)]:
            member = zlib.compress(content)
            self.assertEqual(archive["unpack"](io.BytesIO(member), io.BytesIO(), True), expected)
            self.assertIsNone(archive["unpack"](io.BytesIO(member[:-1]), io.BytesIO(), True))

    def test_large_check_requires_size_and_hash(self):
        with tempfile.TemporaryDirectory() as root:
            path = Path(root)/"file"
            path.write_bytes(b"ab")
            lock = dict(plain_bytes="2", plain_sha256=sha(path))
            large["check"](path, lock, "plain")
            for data in (b"abx", b"ba"):
                path.write_bytes(data)
                with self.assertRaises(SystemExit):
                    large["check"](path, lock, "plain")

    @unittest.skipUnless(shutil.which("bcftools") and shutil.which("tabix"), "HTSlib required")
    def test_reindex_after_recompression(self):
        # Local synthetic transport test only. No GATK identities are used.
        with tempfile.TemporaryDirectory() as root:
            work = Path(root)
            folder = work/"fixtures"
            folder.mkdir()
            source = work/"tiny.vcf"
            source.write_text("##fileformat=VCFv4.2\n##contig=<ID=a,length=30000>\n"
                              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" +
                              "".join(f"a\t{i}\t.\tA\tC\t42\tPASS\t.\n" for i in range(1, 20001)))
            expected = {}
            for suffix, mode, index in [(".vcf.gz", "-Oz1", ".tbi"), (".bcf", "-Ob1", ".csi")]:
                name = gatk["FIXTURE"]+suffix
                original, target = folder/name, work/("check"+suffix)
                subprocess.run(["bcftools", "view", "--no-version", mode, "-o", original, source], check=True)
                subprocess.run([sys.executable, HERE/"restore-bgzf.py", "-j", "2", original, target], check=True)
                if index == ".tbi":
                    subprocess.run(["tabix", "-p", "vcf", target], check=True)
                else:
                    subprocess.run(["bcftools", "index", "--csi", target], check=True)
                expected[name] = sha(target)
                expected[name+index] = sha(Path(str(target)+index))
            self.assertTrue(any(sha(p) != expected[p.name] for p in folder.iterdir()))
            gatk["historical_compression"](work, os.environ.copy(), folder, expected)
            checked = {}
            gatk["verify_files"](folder, expected, checked)
            self.assertEqual(checked, expected)


if __name__ == "__main__":
    unittest.main()
