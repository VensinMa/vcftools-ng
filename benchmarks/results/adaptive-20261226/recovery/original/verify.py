#!/usr/bin/env python3
"""Independently check the 18 historical outputs from regenerate.sh."""
import csv
from hashlib import sha256
from pathlib import Path
import sys

def digest(path):
    acc = sha256()
    with path.open("rb") as data:
        for part in iter(lambda: data.read(8 << 20), b""):
            acc.update(part)
    return acc.hexdigest()

lock = Path(sys.argv[1]) / "tests/golden/SHA256SUMS"
if digest(lock) != "874044e30a8493c49188d46872203e4785d0b0f1f15d14628895d0ca6fb09ecf":
    raise SystemExit("Historical lock differs")
targets = {}
for row in lock.read_text().splitlines():
    expected, filename = row.split(maxsplit=1)
    if Path(filename).name.startswith(("v010-", "subset-freq2.", "subset-filtered-bcf-recode")):
        targets[filename] = expected
if len(targets) != 18:
    raise SystemExit("Expected exactly 18 targets")
writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
writer.writerow("path status exit_code bytes expected_sha256 actual_sha256 original_binary_sha256".split())
failed = 0
for filename, expected in sorted(targets.items()):
    prefix = Path(filename).name.split(".")[0]
    record = Path("status") / (prefix + ".tsv")
    path = Path(filename)
    state, code, size, actual, binary = "MISSING", "-", "-", "-", "-"
    if record.is_file():
        saved, state, code, size, prior, actual, binary = record.read_text().strip().split("\t")
        if saved != filename or prior != expected:
            raise SystemExit("Inconsistent status for " + filename)
        if prefix.startswith("v010-pca"):
            if binary != digest(Path("pca-build/vcftools-pca")):
                state = "PCA_BINARY_CHANGED"
        elif binary != "8950bcdc1900e6c86df93c39502d46752ec5bdaa01426b86f56cbe94c14fae15":
            state = "WRONG_ORIGINAL"
        if state == "OK" and (code != "0" or actual != expected or not path.is_file()
                              or str(path.stat().st_size) != size or digest(path) != expected):
            state = "INVALID"
    writer.writerow((filename, state, code, size, expected, actual, binary))
    failed += state != "OK"
raise SystemExit(int(bool(failed)))
