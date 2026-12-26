#!/usr/bin/env python3
"""Create a synthetic, uniformly spaced control for the real230k indexed scan.

Only POS changes. IDs still contain the original coordinates. This fixture is
for measuring scheduling and validating program versions, not biological use.
"""

import argparse
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path


CONTIGS = tuple(f"chr{i}".encode() for i in range(1, 24))
PER_CONTIG = 10_000
SAMPLES = 412
DECLARATION = re.compile(rb"##contig=<ID=([^,]+),length=([0-9]+)(?:,[^>]*)?>")


def rewrite(source, sink):
    """Stream bytes without parsing or reformatting the 412 sample columns."""
    lengths = {}
    digest = hashlib.sha256()
    with source.open("rb") as src:
        for line in src:
            digest.update(line)
            if line.startswith(b"##contig="):
                match = DECLARATION.fullmatch(line.rstrip(b"\r\n"))
                if not match or match[1] in lengths:
                    raise ValueError("Malformed or duplicate contig declaration")
                length = int(match[2])
                if not PER_CONTIG <= length <= (1 << 29):
                    raise ValueError("Contig cannot support unique TBI coordinates")
                lengths[match[1]] = length
            if line.startswith(b"#CHROM\t"):
                if line.count(b"\t") != 8 + SAMPLES or tuple(lengths) != CONTIGS:
                    raise ValueError("Expected chr1 to chr23 and 412 samples")
                sink.write(line)
                break
            if not line.startswith(b"##"):
                raise ValueError("Missing #CHROM header")
            sink.write(line)
        else:
            raise ValueError("No sample header found")

        for chrom in CONTIGS:
            length = lengths[chrom]
            prev_old = prev_new = 0
            for i in range(PER_CONTIG):
                line = src.readline()
                digest.update(line)
                start = len(chrom) + 1
                stop = line.find(b"\t", start)
                if (not line.startswith(chrom + b"\t") or stop < 0 or
                        not line[start:stop].isdigit()):
                    raise ValueError(f"Unexpected record at {chrom.decode()} #{i + 1}")
                old = int(line[start:stop])
                # Rank interpolation maps the first and last records exactly
                # to 1 and length. Adjacent gaps differ by at most one base.
                new = 1 + i * (length - 1) // (PER_CONTIG - 1)
                if not (prev_old <= old <= length and old > 0 and
                        prev_new < new <= length):
                    raise ValueError(f"Unsorted or out-of-range position at {chrom!r} #{i + 1}")
                sink.write(line[:start] + str(new).encode("ascii") + line[stop:])
                prev_old, prev_new = old, new
        if src.read(1):
            raise ValueError("Unexpected records after chr23")
    return lengths, digest.hexdigest()


def prepare(source, out):
    if out.exists() or out.is_symlink():
        raise FileExistsError(f"Choose a new output directory: {out}")
    expected = (Path(__file__).resolve().parent / "results/epyc-20261226/inputs.sha256").read_text()
    locked = next(line.split()[0] for line in expected.splitlines() if line.split()[1] == "subset.vcf")
    with tempfile.TemporaryDirectory(prefix=".spread-", dir=out.parent) as tmp:
        stage = Path(tmp) / "ready"
        stage.mkdir(mode=0o700)
        vcf = stage / "spread.vcf.gz"
        with vcf.open("xb") as dest:
            with subprocess.Popen(["bgzip", "-@", "12", "-c"],
                                  stdin=subprocess.PIPE, stdout=dest) as proc:
                with proc.stdin as sink:
                    lengths, source_sha = rewrite(source, sink)
                if proc.wait():
                    raise subprocess.CalledProcessError(proc.returncode, proc.args)

        if source_sha != locked:
            raise ValueError("Source differs from the locked EPYC subset")
        subprocess.run(["tabix", "-p", "vcf", vcf], check=True)
        stats = subprocess.check_output(["bcftools", "index", "-s", vcf])
        expected = [(c, lengths[c], PER_CONTIG) for c in CONTIGS]
        actual = [(c, int(length), int(n)) for c, length, n in
                  (line.split(b"\t") for line in stats.splitlines())]
        if actual != expected or not Path(str(vcf) + ".tbi").is_file():
            raise ValueError("TBI contig order, lengths or record counts differ")
        if out.exists() or out.is_symlink():
            raise FileExistsError(out)
        stage.rename(out)
    print(json.dumps(dict(source_sha256=source_sha, contigs=len(CONTIGS),
                          records=len(CONTIGS) * PER_CONTIG,
                          samples=SAMPLES, output=str(out / vcf.name))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path, help="real230k/subset.vcf")
    parser.add_argument("--out", required=True, type=Path, help="new directory")
    args = parser.parse_args()
    prepare(args.source, args.out)
