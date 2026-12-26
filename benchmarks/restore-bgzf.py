#!/usr/bin/env python3
"""Re-encode a BGZF stream with the historical zlib profile, preserving block boundaries."""
import argparse
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import struct
import zlib


def blocks(f):
    while h := f.read(18):
        if len(h) != 18 or h[:16] != bytes.fromhex("1f8b08040000000000ff060042430200"):
            raise ValueError("Unexpected HTSlib BGZF header")
        size = int.from_bytes(h[16:], "little") - 17
        payload = f.read(size)
        if len(payload) != size or size < 10:
            raise ValueError("Truncated BGZF block")
        yield h + payload


def compress(batch):
    out = bytearray()
    for block in batch:
        raw = zlib.decompress(block, 31)  # Also validates CRC32 and ISIZE.
        enc = zlib.compressobj(6, zlib.DEFLATED, -15, 8, zlib.Z_DEFAULT_STRATEGY)
        data = enc.compress(raw) + enc.flush()
        out.extend(block[:16] + struct.pack("<H", 25 + len(data)) + data + block[-8:])
    return out


def batches(f):
    batch = []
    for block in blocks(f):
        batch.append(block)
        if len(batch) == 64:
            yield batch
            batch = []
    if batch:
        yield batch


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("src", type=Path)
    parser.add_argument("dst", type=Path)
    parser.add_argument("-j", type=int, default=12)
    args = parser.parse_args()
    if args.j <= 0:
        parser.error("worker count must be positive")
    with args.src.open("rb") as f, args.dst.open("xb") as out:
        if args.j == 1:
            for batch in batches(f):
                out.write(compress(batch))
            return
        with ProcessPoolExecutor(max_workers=args.j) as pool:
            jobs = deque()
            for batch in batches(f):
                jobs.append(pool.submit(compress, batch))
                if len(jobs) >= args.j * 2:
                    out.write(jobs.popleft().result())
            for job in jobs:
                out.write(job.result())


if __name__ == "__main__":
    main()
