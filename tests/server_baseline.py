"""Check benchmark evidence without the workstation, raw data, or candidate."""
import itertools
import json
from pathlib import Path
import runpy
import shutil
from tempfile import TemporaryDirectory
import unittest

baseline = runpy.run_path(str(Path(__file__).resolve().parents[1]/"benchmarks/server-baseline.py"))


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        for name in ("SHA256SUMS", "baseline.json", "summary.tsv", "runs.tsv"):
            shutil.copyfile(baseline["DEFAULT"]/name, self.root/name)

    def change(self, file, edit, update_digest=True):
        path = self.root/file
        before = baseline["sha"](path)
        lines = path.read_text().splitlines()
        edit(lines)
        path.write_text("\n".join(lines) + "\n")
        if update_digest:
            sums = self.root/"SHA256SUMS"
            sums.write_text(sums.read_text().replace(before, baseline["sha"](path)))

    def test_complete(self):
        baseline["verify"](self.root)

    def test_missing_row(self):
        self.change("runs.tsv", lambda lines: lines.pop())
        with self.assertRaisesRegex(SystemExit, "Incomplete matrix"):
            baseline["verify"](self.root)

    def test_duplicate_row(self):
        self.change("runs.tsv", lambda lines: lines.append(lines[1]))
        with self.assertRaisesRegex(SystemExit, "Duplicate"):
            baseline["verify"](self.root)

    def test_unverified_output(self):
        def change_cmp(lines):
            lines[1] = lines[1].replace("\tPASS\t", "\tFAIL\t")
        self.change("runs.tsv", change_cmp)
        with self.assertRaisesRegex(SystemExit, "Invalid result"):
            baseline["verify"](self.root)

    def test_tampered_data(self):
        self.change("runs.tsv", lambda lines: lines.pop(), update_digest=False)
        with self.assertRaisesRegex(SystemExit, "Modified baseline"):
            baseline["verify"](self.root)

    def test_incorrect_summary(self):
        self.change("summary.tsv", lambda lines: lines.pop())
        with self.assertRaisesRegex(SystemExit, "Summary does not match"):
            baseline["verify"](self.root)


class AdditionalEvidenceTests(unittest.TestCase):
    def test_server_sweeps(self):
        root = baseline["DEFAULT"]
        sha = baseline["sha"]
        for name, digest in baseline["read_hashes"](root/"additional.sha256").items():
            self.assertEqual(sha(root/name), digest, name)
        base = json.loads((root/"baseline.json").read_text())
        meta = json.loads((root/"coverage-manifest.json").read_text())
        self.assertEqual(meta["server_baseline"], sha(root/"SHA256SUMS"))
        self.assertEqual(meta["binary"], base["binaries"]["dev"])
        self.assertEqual(meta["extra_lock"], sha(root/"extra-oracles.sha256"))
        self.assertEqual(len(meta["options"]), 22)
        self.assertEqual(meta["threads"], base["threads"])
        remaining = set(itertools.product(meta["options"], meta["threads"]))
        for r in baseline["read_tsv"](root/"coverage.tsv"):
            remaining.remove((r["case"], int(r["threads"])))
            self.assertEqual(r["status"], "PASS")
            self.assertGreater(float(r["wall_s"]), 0)
            if r["reference"] == "decompress-cmp":
                hashes = baseline["read_hashes"](baseline["FIRST"]/"oracle.sha256")
                self.assertEqual(r["reference_sha256"], hashes["vcf-recode.recode.vcf"])
            else:
                self.assertEqual(r["artifact_sha256"], r["reference_sha256"])
        self.assertFalse(remaining)

    def test_rechecks(self):
        root = baseline["DEFAULT"]
        base = json.loads((root/"baseline.json").read_text())
        manifests = json.loads((root/"recheck-manifests.json").read_text())
        remaining = set(itertools.product([("vcf", 192), ("bcf", 128)],
                                          range(1, 9), ("control", "dev")))
        hashes = baseline["read_hashes"](baseline["FIRST"]/"oracle.sha256")
        for r in baseline["read_tsv"](root/"recheck.tsv"):
            fmt = r["format"]
            remaining.remove(((fmt, int(r["threads"])), int(r["repeat"]), r["variant"]))
            self.assertEqual(r["cmp"], "PASS")
            self.assertEqual(r["workload"], "recode")
            self.assertEqual(r["oracle_sha256"], hashes[fmt+"-recode.recode.vcf"])
            for k in ("binaries", "kernel", "affinity", "blas", "inputs", "oracles"):
                self.assertEqual(manifests[fmt][k], base[k])
        self.assertFalse(remaining)


class LdMatrixTests(unittest.TestCase):
    def setUp(self):
        tool = runpy.run_path(str(baseline["HERE"] / "summarize-ld-matrix.py"))
        self.summarize = tool["summarize"]
        reference = json.loads((baseline["DEFAULT"] / "coverage-manifest.json").read_text())
        self.meta = dict(formats=["gzvcf"], threads=[8], repeats=3,
                         binaries={"control": "a" * 64, "dev": "b" * 64},
                         inputs=baseline["sha"](baseline["FIRST"] / "inputs.sha256"),
                         server_baseline=baseline["sha"](baseline["DEFAULT"] / "SHA256SUMS"),
                         blas=reference["blas"], options=reference["options"]["W13_genotype_ld"],
                         oracle_sha256=tool["jobs"]["LD"])
        self.rows = [dict(format="gzvcf", threads="8", repeat=str(i), variant=version,
                          user_s="2", sys_s="1", backend="indexed-regions", wall_s=str(wall),
                          status="PASS", samples="412", kept="230000", total="230000",
                          artifact_sha256=self.meta["oracle_sha256"], bytes="12967649")
                     for version, times in [("control", [5, 4, 6]), ("dev", [1, 2, 8])]
                     for i, wall in enumerate(times, 1)]

    def test_ld_medians_and_backend_change(self):
        row, = self.summarize(self.meta, self.rows)
        self.assertEqual(row[5:9], ["5.000000", "2.000000", "-60.00", "2.500"])
        for r in self.rows:
            if r["variant"] == "dev":
                r["backend"] = "stream"
        self.assertEqual(self.summarize(self.meta, self.rows)[0][-1], "backend-change")

    def test_ld_incomplete_or_modified(self):
        for bad in [self.rows[:-1], self.rows + self.rows[:1]]:
            with self.assertRaises(SystemExit):
                self.summarize(self.meta, bad)
        for field, value in [("status", "FAIL"), ("artifact_sha256", "0" * 64),
                             ("wall_s", "nan"), ("backend", "stream"), ("total", "1")]:
            with self.subTest(field=field), self.assertRaises(SystemExit):
                self.summarize(self.meta, [dict(self.rows[0], **{field: value}), *self.rows[1:]])


class DenseMatrixTests(unittest.TestCase):
    def setUp(self):
        self.tool = runpy.run_path(str(baseline["HERE"] / "summarize-dense-matrix.py"))
        self.root = baseline["HERE"] / "results/dense-20261226"

    def test_recorded_pairs(self):
        versions = None
        for batch, n in [("region", 10), ("layout", 3), ("write", 8), ("small", 3)]:
            with self.subTest(batch=batch):
                case = self.root / batch
                meta = json.loads((case / "manifest.json").read_text())
                if versions is None:
                    versions = meta["binaries"]
                self.assertEqual(meta["binaries"], versions)
                data = self.tool["summarize"](meta, baseline["read_tsv"](case / "runs.tsv"))
                self.assertEqual(len(data), n)
                self.assertEqual([{k: str(v) for k, v in r.items()} for r in data],
                                 baseline["read_tsv"](case / "summary.tsv"))
                if batch == "small":
                    self.assertTrue(all(r["trend"] == "screen" for r in data))

    def test_variable_compression_threads(self):
        case = self.root / "write"
        meta = json.loads((case / "manifest.json").read_text())
        rows = baseline["read_tsv"](case / "runs.tsv")
        trial = next(r for r in rows if r["variant"] == "dev" and r["threads"] == "8")
        trial["compression_threads"] = "5"
        result = self.tool["summarize"](meta, rows)
        self.assertEqual(result[0]["dev_compression_threads"], "5-8")
        trial["compression_threads"] = "9"
        with self.assertRaises(SystemExit):
            self.tool["summarize"](meta, rows)

    def test_selective_bgzf_output(self):
        primary = json.loads((self.root / "write/manifest.json").read_text())
        opts = primary["workload"]["options"].copy()
        opts[opts.index("--maf") + 1] = "0.49"
        expected = baseline["read_tsv"](self.root / "first/selective/runs.tsv")[0]
        for name, threads, repeats in (("selective", [16, 48, 128], 5),
                                       ("recheck", [48, 128], 15)):
            folder = self.root / name
            meta = json.loads((folder / "manifest.json").read_text())
            self.assertEqual(meta["binaries"], primary["binaries"])
            self.assertEqual(meta["input"], primary["workload"]["inputs"]["vcf"])
            self.assertEqual(meta["options"], opts)
            self.assertEqual(meta["runner"], baseline["sha"](folder / "driver.py.txt"))
            self.assertEqual((meta["threads"], meta["repeats"]), (threads, repeats))
            remaining = set(itertools.product(threads, meta["binaries"], range(1, repeats+1)))
            for row in baseline["read_tsv"](folder / "runs.tsv"):
                remaining.remove((int(row["threads"]), row["variant"], int(row["repeat"])))
                self.assertEqual(row["status"], "PASS")
                for key in ("sha256", "bytes", "total", "kept"):
                    self.assertEqual(row[key], expected[key])
            self.assertFalse(remaining)

    def test_reject_corrupt_pairs(self):
        for batch in ("region", "write"):
            case = self.root / batch
            meta = json.loads((case / "manifest.json").read_text())
            rows = baseline["read_tsv"](case / "runs.tsv")
            for bad in [rows[:-1], rows + rows[:1]]:
                with self.assertRaises(SystemExit):
                    self.tool["summarize"](meta, bad)
            for field, value in [("sha256", "0" * 64), ("reference", "unknown"), ("samples", "1"),
                                 ("backend", "stream"), ("wall_s", "inf"), ("status", "FAIL")]:
                with self.subTest(batch=batch, field=field), self.assertRaises(SystemExit):
                    self.tool["summarize"](meta, [dict(rows[0], **{field: value}), *rows[1:]])
            with self.assertRaises(SystemExit):
                bad_meta = dict(meta, workload=dict(meta["workload"], options=[]))
                self.tool["summarize"](bad_meta, rows)


class AdaptiveEvidenceTests(unittest.TestCase):
    root = baseline["HERE"] / "results/adaptive-20261226"

    def test_server_sweeps(self):
        summarize = runpy.run_path(str(baseline["HERE"] / "summarize-dense-matrix.py"))["summarize"]
        previous = json.loads((self.root.parent/"dense-20261226/write/manifest.json").read_text())
        versions = json.loads((self.root/"region-high/manifest.json").read_text())["binaries"]
        self.assertEqual(previous["binaries"]["dev"], versions["control"])
        for group, repeats, count in (("region-low", 3, 42), ("region-high", 5, 50),
                                      ("write-low", 3, 30), ("write-high", 5, 50),
                                      ("write-recheck", 9, 54), ("selective", 15, 120),
                                      ("recheck", 15, 120)):
            with self.subTest(group=group):
                folder = self.root/group
                meta = json.loads((folder/"manifest.json").read_text())
                self.assertEqual(meta["binaries"], versions)
                self.assertEqual(meta["repeats"], repeats)
                rows = baseline["read_tsv"](folder/"runs.tsv")
                self.assertEqual(len(rows), count)
                actual = [{k: str(v) for k, v in r.items()} for r in summarize(meta, rows)]
                self.assertEqual(actual, baseline["read_tsv"](folder/"summary.tsv"))
        concurrent = self.root/"concurrent"
        self.assertEqual(json.loads((concurrent/"manifest.json").read_text())["binaries"], versions)
        self.assertEqual(len(baseline["read_tsv"](concurrent/"runs.tsv")), 528)
        runpy.run_path(str(baseline["HERE"] / "run-concurrent.py"))["verify"](concurrent)

    def test_independent_large_results(self):
        folder = self.root/"large"
        meta = json.loads((folder/"manifest.json").read_text())
        lock = self.root.parent/"v0114-real-filter-subset/baseline.lock.tsv"
        self.assertEqual(meta["lock_sha256"], baseline["sha"](lock))
        expected = dict(line.split("\t") for line in lock.read_text().splitlines())
        self.assertEqual(meta["options"], expected["workload"].split())
        self.assertEqual(meta["candidate"],
                         json.loads((self.root/"write-high/manifest.json").read_text())["binaries"]["dev"])
        tags = {"vcf": "plain", "gzvcf": "bgzf", "bcf": "bcf"}
        remaining = set(itertools.product(tags, (1, 2, 4, 8, 16, 32, 64, 128)))
        for row in baseline["read_tsv"](folder/"results.tsv"):
            remaining.remove((row["format"], int(row["threads"])))
            self.assertEqual(row["original_cmp"], "PASS")
            self.assertEqual(row["total"], expected["records"])
            self.assertEqual(row["samples"], expected["samples"])
            for key in ("bytes", "sha256"):
                self.assertEqual(row[key], expected["golden_"+tags[row["format"]]+"_"+key])
        self.assertFalse(remaining)
        checks = baseline["read_tsv"](self.root/"recovery/golden-status.tsv")
        files = {line.split()[1]: line.split()[0] for line in
                 (baseline["HERE"].parent/"tests/golden/SHA256SUMS").read_text().splitlines()}
        self.assertEqual(len(files), 110)
        for row in checks:
            digest = files.pop(row["path"])
            if row["status"] == "MISSING":
                self.assertTrue(row["path"].startswith("tests/golden/gatk205-seven-filter."))
                self.assertEqual(row["sha256"], "-")
            else:
                self.assertEqual(row["status"], "PASS")
                self.assertEqual(row["sha256"], digest)
        self.assertFalse(files)

    def test_archive_and_recovery(self):
        recovery = self.root / "recovery"
        hashes = baseline["read_hashes"](self.root / "SHA256SUMS")
        for name, digest in hashes.items():
            path = self.root / name
            self.assertIn(self.root.resolve(), path.resolve().parents)
            self.assertEqual(baseline["sha"](path), digest, name)
        lock = self.root.parent / "v0114-real-filter-subset/baseline.lock.tsv"
        expected = dict(line.split("\t") for line in lock.read_text().splitlines())
        original = (self.root.parent / "epyc-20261226/original.sha256").read_text().split()[0]
        formats = {"vcf": "plain", "gzvcf": "bgzf", "bcf": "bcf"}
        for row in baseline["read_tsv"](recovery / "goldens.tsv"):
            tag = formats.pop(row["format"])
            self.assertEqual(row["status"], "PASS")
            self.assertEqual(row["original"], original)
            self.assertEqual(row["input"], expected[tag + "_sha256"])
            for field in ("bytes", "sha256"):
                self.assertEqual(row[field], expected["golden_" + tag + "_" + field])
        self.assertFalse(formats)
        inputs = baseline["read_tsv"](recovery / "inputs.tsv")
        for key in ("plain", "bgzf", "bgzf_index", "bcf", "bcf_index"):
            row, = (row for row in inputs if row["asset"] == key)
            self.assertEqual(row["status"], "PASS")
            for field in ("bytes", "sha256"):
                self.assertEqual(row[field], expected[key + "_" + field])
        self.assertEqual(sum(row["status"] == "PASS" for row in inputs), 7)
        replay = baseline["read_tsv"](recovery / "rebuild.tsv")
        self.assertEqual(replay[2:], inputs)
        full = self.root.parent / "full-unified-v0142-ab/asset-validation.tsv"
        self.assertEqual(replay[:2], [dict(x, asset="source." + x["asset"])
                                     for x in baseline["read_tsv"](full)[:2]])
        cases = {"plain_vcf": "plain", "bgzf_tbi": "bgzf", "bcf_adaptive_stream": "bcf"}
        for row in baseline["read_tsv"](self.root / "large/gate-32.tsv"):
            key = cases.pop(row["case"])
            self.assertEqual(row["threads"], "32")
            self.assertEqual(row["status"], "PASS")
            self.assertEqual(row["sha256"], expected["golden_" + key + "_sha256"])
        self.assertFalse(cases)
        tests = {"tests/" + name + ".sh" for name in
                 ("input_backends", "adaptive_counts", "adaptive_index_policy", "differential")}
        for row in baseline["read_tsv"](recovery / "additional-tests.tsv"):
            tests.remove(row["script"])
            self.assertEqual(row["status"], "PASS")
        self.assertFalse(tests)
        versions = json.loads((self.root / "region-high/manifest.json").read_text())["binaries"]
        for row in baseline["read_tsv"](recovery / "original/candidate-pca.tsv"):
            self.assertEqual(row["candidate_sha256"], versions["dev"])
            self.assertEqual(row["locked_sha256"], row["output_sha256"])
            self.assertEqual(row["status"], "PASS")
        default = baseline["read_tsv"](recovery / "pca-default.tsv")
        self.assertEqual({r["mode"] for r in default}, {"pca", "pca-no-norm"})
        for row in default:
            self.assertEqual(row["original"], row["dev"])
            self.assertEqual(row["original"], row["control"])
            self.assertEqual(row["status"], "PASS")


if __name__ == "__main__":
    unittest.main()
