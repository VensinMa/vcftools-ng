"""Exercise real BGZF block boundaries independently of tabix or bgzip."""
from pathlib import Path
import os
import struct
import subprocess
import sys
import tempfile
import zlib


HEADER = (
    b"##fileformat=VCFv4.2\n"
    b"##contig=<ID=chr1,length=999999>\n"
    b'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    b'##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
    b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
)


def block(data):
    encoder = zlib.compressobj(1, zlib.DEFLATED, -15)
    payload = encoder.compress(data) + encoder.flush()
    return (bytes.fromhex("1f8b08040000000000ff060042430200")
            + struct.pack("<H", len(payload) + 25) + payload
            + struct.pack("<II", zlib.crc32(data), len(data)))


def row(i, name=None):
    marker = name if name else str(i).encode()
    return (b"chr1\t%d\t%s\tA\tC\t%d\tPASS\t.\tGT:GQ\t0/1:35\t1/1:2\n"
            % (i // 2 + 1, marker, 50 if i % 3 else 10))


def check(exe, root):
    path = root / "split.vcf.gz"
    env = dict(os.environ, VCFTOOLS_NG_BCFTOOLS=str(root / "unused"))
    env["VCFTOOLS_NG_TEST_AVAILABLE_THREADS"] = "8"

    def recode(n, broken=False):
        prefix = root / ("out-" + str(n))
        out = prefix.with_suffix(".recode.vcf")
        out.write_bytes(b"previous result")
        cmd = [exe, "--gzvcf", path, "--threads", str(n), "--recode-vcf",
               "--recode-INFO-all", "--no-log-file", "--minGQ", "10",
               "--minQ", "30", "--out", prefix]
        proc = subprocess.run(cmd, env=env, stdout=subprocess.PIPE,
                              stderr=subprocess.PIPE, timeout=10)
        assert not proc.stdout and not Path(str(path) + ".csi").exists()
        assert b"Decision: build CSI" not in proc.stderr
        if broken:
            assert proc.returncode and out.read_bytes() == b"previous result", proc.stderr
            assert not list(root.glob("*.vcftools-ng.tmp.*"))
        else:
            assert proc.returncode == 0, proc.stderr
            if n > 1:
                assert b"Selected backend: fast-filter-recode-bgzf-blocks\n" in proc.stderr, proc.stderr
            return out.read_bytes()

    def stats(n, counts_only):
        prefix = root / ("stats-" + str(n))
        args = [exe, "--gzvcf", path, "--threads", str(n), "--counts",
                "--no-log-file", "--out", prefix]
        if not counts_only:
            args.extend(["--freq", "--missing-site", "--minGQ", "10"])
        proc = subprocess.run(args, env=env, capture_output=True, timeout=10)
        assert not proc.stdout and not Path(str(path) + ".csi").exists()
        assert proc.returncode == 0, proc.stderr
        if n >= 2:
            label = "counts" if counts_only else "site-stats"
            expected = f"Selected backend: fast-{label}-bgzf-blocks\n".encode()
            assert expected in proc.stderr, proc.stderr
        suffixes = [".frq.count"] if counts_only else [".frq.count", ".frq", ".lmiss"]
        return [prefix.with_suffix(ext).read_bytes() for ext in suffixes]

    records = [row(i) for i in range(900)]
    data = b"".join(records)
    # Covers a cut between records, inside a record, in a CRLF pair,
    # through a long ID, and multiple boundaries inside a single line.
    long_line = row(901, b"q" * 32000)
    layouts = [
        [HEADER, *records],
        # #CHROM itself can end in the middle of a non-initial block.
        [HEADER[:100], HEADER[100:-4], HEADER[-4:] + records[0], *records[1:]],
        [HEADER + data[:25]] + [data[i:i+49] for i in range(25, len(data), 49)],
        [HEADER.replace(b"\n", b"\r\n")] +
        [b"\n" + record[:-1] + b"\r" if i else record[:-1] + b"\r"
         for i, record in enumerate(records)] + [b"\n"],
        [HEADER, *records[:128], *[long_line[i:i+61] for i in range(0, len(long_line), 61)],
         row(902).rstrip(b"\n")],
        [HEADER, *records[:128], b"", *records[128:]],
        [HEADER, *records[:128], row(129).rstrip(b"\n")],
        [HEADER, *records[:128]],
        [HEADER],
    ]
    for parts in layouts:
        path.write_bytes(b"".join(map(block, parts)) + block(b""))
        reference = recode(1)
        for n in (2, 8):
            assert recode(n) == reference, (n, len(parts))
        for only in (True, False):
            expected = stats(1, only)
            for n in (2, 3, 8):
                assert stats(n, only) == expected

    # Send many unequal, full and entirely filtered shards through the
    # plain writer. A returned buffer must never retain an earlier row.
    varying = [block(row(3 * i + int(i % 5 < 3), b"v" * (16 + i % 167))) * 128
               for i in range(80)]
    path.write_bytes(block(HEADER) + b"".join(varying) + block(b""))
    reference = recode(1)
    assert len(reference.splitlines()) - len(HEADER.splitlines()) == 48 * 128
    for n in (2, 4, 8):
        assert recode(n) == reference

    damaged = bytearray(block(row(400)))
    damaged[-8] ^= 1  # CRC error after earlier shards have committed to staging.
    path.write_bytes(block(HEADER) + b"".join(varying)
                     + damaged + block(row(401)) + block(b""))
    recode(8, broken=True)


def check_compression_gate(exe, root):
    # Alternate full and empty groups of ranges. A parked reader must
    # relinquish only future work and wake again after a sparse window.
    path = root / "varying.vcf.gz"
    env = dict(os.environ, VCFTOOLS_NG_TEST_AVAILABLE_THREADS="48")
    with path.open("wb") as f:
        f.write(block(HEADER))
        for i in range(192):
            record = row(3 * i + int(i // 8 % 2 == 0), b"id" + b"x" * 4096)
            f.write(block(record) * 128)
        f.write(block(b""))
    for n in (1, 4, 40, 42, 48):
        prefix = root / f"compressed-{n}"
        cmd = [exe, "--gzvcf", path, "--threads", str(n), "--minQ", "30",
               "--recode", "--recode-INFO-all", "--no-log-file", "--out", prefix]
        run = subprocess.run(cmd, env=env, capture_output=True, timeout=25)
        assert run.returncode == 0, run.stderr
        info = dict(line.split(": ", 1) for line in run.stderr.decode().splitlines() if ": " in line)
        assert int(info["Total sites"]) == 192 * 128 and int(info["Kept sites"]) == 96 * 128
        assert int(info["BGZF writer threads"]) == int(int(info["Effective threads"]) >= 42)
        data = prefix.with_suffix(".recode.vcf.gz").read_bytes()
        if n == 1:
            reference = data
        else:
            assert data == reference
            if int(info["Input threads"]) > 32:  # Low file descriptor limits can constrain the pool.
                assert int(info["Compression readers min"]) == 32
                assert int(info["Compression reader changes"]) >= 8
    # Exercise ring reuse and count physical blocks even when a large pool
    # compresses several blocks in a single job. The last two faults occur
    # after the 48-thread plan fills its ring at 736 blocks.
    for n, failure, limit in ((4, "COMPRESSOR_AFTER_JOBS", 90),
                              (4, "WRITER_AFTER_BLOCKS", 90),
                              (40, "WRITER_AFTER_BLOCKS", 253),
                              (48, "COMPRESSOR_AFTER_JOBS", 187),
                              (48, "WRITER_AFTER_BLOCKS", 757)):
        target = root / "wrapped.recode.vcf.gz"
        target.write_bytes(b"prior output")
        run = subprocess.run(
            [exe, "--gzvcf", path, "--threads", str(n), "--minQ", "30",
             "--recode", "--no-log-file", "--out", root / "wrapped"],
            env={**env, "VCFTOOLS_NG_TEST_FAIL_" + failure: str(limit)},
            capture_output=True, timeout=20)
        assert run.returncode != 0 and b"Injected BGZF" in run.stderr, run.stderr
        assert target.read_bytes() == b"prior output"


def check_compressed_shards(exe, root):
    # Move the same sequence of VCF rows across different shard boundaries.
    # At wide budgets one shard can supply several full compression jobs.
    # Sparse output and tiny shards use the ordinary byte accumulator.
    path = root / "irregular.vcf"
    with path.open("wb") as stream:
        stream.write(HEADER)
        for i in range(7500):
            stream.write(row(i, str(i).encode() + b"x" * (600 + (i * 113) % 2048)))
    job = 4 * 0xff00
    for quality in ("30", "100"):
        reference = None
        for n, width in ((1, 4 * job), (48, job - 7), (64, 3 * job + 1), (96, 16 * job)):
            env = dict(os.environ, VCFTOOLS_NG_TEST_AVAILABLE_THREADS="96",
                       VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES=str(width))
            prefix = root / "irregular-out"
            command = [exe, "--vcf", path, "--threads", str(n), "--minQ", quality,
                       "--recode", "--recode-INFO-all", "--no-log-file", "--out", prefix]
            proc = subprocess.run(command, env=env, capture_output=True, timeout=15)
            assert proc.returncode == 0, proc.stderr
            assert (b"Kept sites: 5000\n" if quality == "30" else b"Kept sites: 0\n") in proc.stderr
            data = prefix.with_suffix(".recode.vcf.gz").read_bytes()
            if reference is None:
                reference = data
            assert data == reference, (quality, n, width)


def check_budgets(exe, root):
    # Force many shards on a small CI fixture. Disable placement to verify
    # that a single NUMA node is not a prerequisite for the reader ceiling.
    env = dict(os.environ, VCFTOOLS_NG_TEST_AVAILABLE_THREADS="96",
               VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES="4096")
    path = root / "plain.vcf"
    path.write_bytes(HEADER + b"".join(row(i) for i in range(6200)))
    for counts in (True, False):
        reference = None
        for budget in (1, 2, 4, 8, 16, 32, 48, 64, None, 96, 128, 192):
            prefix = root / "plain-out"
            cmd = [exe, "--vcf", path, "--no-log-file", "--out", prefix]
            cmd.extend(["--counts"] if counts else ["--recode-vcf", "--minGQ", "10"])
            if budget:
                cmd.extend(["--threads", str(budget)])
            env["VCFTOOLS_NG_TEST_AVAILABLE_THREADS"] = str(max(96, budget or 0))
            proc = subprocess.run(cmd, env=env, capture_output=True, timeout=10)
            assert proc.returncode == 0, proc.stderr
            info = dict(line.split(": ", 1) for line in proc.stderr.decode().splitlines()
                        if ": " in line)
            limit = budget or 96
            assert int(info["Effective threads"]) == limit, info
            assert int(info["Input threads"]) == min(8 if counts else 32, limit), info
            assert int(info["Planned input shards"]) > 32, info
            out = prefix.with_suffix(".frq.count" if counts else ".recode.vcf").read_bytes()
            if reference is None:
                reference = out
            assert out == reference


def check_plain_cuts(exe, root):
    # The header is excluded from the cut arithmetic. Put starts on a
    # cut, one byte to either side and many cuts past a long record.
    def sized(i, length, ending):
        padding = length - len(row(i, b"x")[:-1]) - len(ending)
        result = row(i, b"x" + b"a" * padding)[:-1] + ending
        assert len(result) == length
        return result

    path = root / "cuts.vcf"
    rows = [sized(i, (127, 129, 128)[i % 3], b"\r\n" if i % 2 else b"\n")
            for i in range(3000)]
    rows.insert(1500, sized(1500, 128 * 1193, b"\n"))
    rows.append(sized(3001, 128 * 741, b""))
    path.write_bytes(HEADER + b"".join(rows))
    prefix = root / "cut-out"
    target = prefix.with_suffix(".frq.count")
    recode = prefix.with_suffix(".recode.vcf")
    cmd = [exe, "--vcf", path, "--counts", "--recode-vcf", "--recode-INFO-all",
           "--no-log-file", "--out", prefix]
    env = dict(os.environ, VCFTOOLS_NG_TEST_AVAILABLE_THREADS="16")
    reference = None
    for threads, width, access in ((1, 1 << 20, "pread"), (16, 128, "mmap"),
                                   (8, 173, "pread"), (4, 65536, "mmap")):
        env.update(VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES=str(width),
                   VCFTOOLS_NG_TEST_PLAIN_ACCESS=access)
        proc = subprocess.run([*cmd, "--threads", str(threads)], env=env,
                              capture_output=True, timeout=15)
        assert proc.returncode == 0, proc.stderr
        assert b"Selected backend: fast-filter-recode-plain\n" in proc.stderr
        out = target.read_bytes(), recode.read_bytes()
        if reference is None:
            assert len(out[0].splitlines()) == len(rows) + 1
            assert [r for r in out[1].splitlines() if not r.startswith(b"#")] == [
                r.rstrip(b"\r\n") for r in rows]
            reference = out
        assert out == reference, (threads, width)

    # Count without a recode sink. Each worker can release the interior
    # pages of its own range while the shared edges remain readable.
    env["VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES"] = "13001"
    proc = subprocess.run([exe, "--vcf", path, "--threads", "8", "--counts",
                           "--out", prefix, "--no-log-file"],
                          env=env, capture_output=True, timeout=15)
    assert proc.returncode == 0 and target.read_bytes() == reference[0], proc.stderr
    assert b"zero-copy mapped aligned ranges" in proc.stderr

    if b"Storage: rotational\n" not in proc.stderr:
        env.update(VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES="128",
                   VCFTOOLS_NG_TEST_FAIL_THREAD_START="plain-planner")
        recode.write_bytes(b"previous result")
        proc = subprocess.run([*cmd, "--threads", "16"], env=env,
                              capture_output=True, timeout=15)
        assert proc.returncode and b"Injected thread startup failure in plain-planner" in proc.stderr
        assert recode.read_bytes() == b"previous result" and target.read_bytes() == reference[0]
        assert not list(root.glob("*.vcftools-ng.tmp.*"))

    # The read window is independent of shard boundaries. Exercise LF
    # immediately before, at and after a refill, a split CRLF, an empty
    # line, an oversized row and an unterminated last row.
    env.pop("VCFTOOLS_NG_TEST_FAIL_THREAD_START", None)
    mib = 1 << 20
    pieces = []
    for width in (mib // 4, mib // 2, mib):
        for delta in (-1, 0, 1):
            pieces.append(sized(len(pieces), width + delta, b"\r\n"))
            pieces.append(sized(len(pieces), width - delta, b"\n"))
    n = len(pieces)
    pieces.extend([sized(n, 2 * mib + 7, b"\n"), b"\n", row(n + 1),
                   sized(n + 2, mib + 3, b"")])
    path.write_bytes(HEADER + b"".join(pieces))
    expected = b"CHROM\tPOS\tN_ALLELES\tN_CHR\t{ALLELE:COUNT}\n" + b"".join(
        b"chr1\t%d\t2\t4\tA:1\tC:3\n" % (i // 2 + 1) for i in range(n + 3))
    cmd = [exe, "--vcf", path, "--counts", "--out", prefix, "--no-log-file"]
    for threads, width, access in ((1, 16 * mib, "pread"), (8, 2 * mib, "pread"),
                                    (2, 122881, "pread"), (8, 137001, "pread"),
                                    (8, mib, "mmap")):
        env.update(VCFTOOLS_NG_TEST_PLAIN_ACCESS=access,
                   VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES=str(width))
        proc = subprocess.run([*cmd, "--threads", str(threads)], env=env,
                              capture_output=True, timeout=15)
        assert proc.returncode == 0 and target.read_bytes() == expected, proc.stderr
        assert b"Selected backend: fast-counts-plain\n" in proc.stderr

    # A broken suffix can be detected after earlier shards were written.
    with path.open("ab") as stream:
        stream.write(b"\nchr1\t9\t" + b"x" * (2 * mib) + b"\n")
    env["VCFTOOLS_NG_TEST_PLAIN_ACCESS"] = "pread"
    target.write_bytes(b"previous result")
    proc = subprocess.run([*cmd, "--threads", "2"], env=env,
                          capture_output=True, timeout=15)
    assert proc.returncode and b"fewer than eight fixed columns" in proc.stderr, proc.stderr
    assert target.read_bytes() == b"previous result"
    assert not list(root.glob("*.vcftools-ng.tmp.*"))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(sys.argv[1]).resolve(), Path(tmp))
        check_compression_gate(Path(sys.argv[1]).resolve(), Path(tmp))
        check_compressed_shards(Path(sys.argv[1]).resolve(), Path(tmp))
        check_budgets(Path(sys.argv[1]).resolve(), Path(tmp))
        check_plain_cuts(Path(sys.argv[1]).resolve(), Path(tmp))
    print("BGZF range ownership, rollback and equivalent reader budgets passed")
