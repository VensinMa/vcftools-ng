#!/usr/bin/env python3
"""Restore only independently locked historical test files from a partial Git object archive."""
import argparse
from collections import defaultdict
import hashlib
import os
from pathlib import Path
import re
import tempfile
import zlib


def unpack(stream, out, loose):
    # The unfinished Git pack lacks a trailer. Only consume individual complete
    # zlib members. The separate tracked per-file SHA-256 is authoritative.
    dec = zlib.decompressobj()
    digest = hashlib.sha256()
    first = True
    length = None
    while buf := stream.read(256 * 1024):
        data = dec.decompress(buf)
        if first and loose:
            header, _, data = data.partition(b'\0')
            if not header.startswith(b'blob '):
                return None
            length = int(header[5:])
        first = False
        out.write(data)
        digest.update(data)
        if dec.eof:
            if dec.unused_data:
                stream.seek(-len(dec.unused_data), 1)
            if length is not None and length != out.tell():
                return None
            return digest.hexdigest()
    return None


def restore(args):
    sums = defaultdict(list)
    for line in (args.repo / 'tests/golden/SHA256SUMS').read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        if Path(name).parent != Path('tests/golden'):
            raise ValueError(name)
        if not (args.repo / name).exists():
            sums[digest].append(name)
    args.out.mkdir()
    (args.out / 'tests/golden').mkdir(parents=True)
    recovered = []

    def materialize(f, origin, size=None):
        with tempfile.NamedTemporaryFile(dir=args.out) as temp:
            digest = unpack(f, temp, size is None)
            if digest is None or (size is not None and size != temp.tell()):
                return False
            temp.flush()
            for name in sums.pop(digest, ()):
                os.link(temp.name, args.out / name)
                recovered.append((name, digest, temp.tell(), origin))
            return True

    for p in sorted(args.objects.glob('??/*')):
        oid = p.parent.name + p.name
        if not re.fullmatch('[0-9a-f]{40}', oid) or not p.is_file():
            continue
        with p.open('rb') as f:
            materialize(f, 'loose-' + oid)
    for p in sorted((args.objects/'pack').glob('tmp_pack_*')):
        with p.open('rb') as f:
            if f.read(8) != b'PACK\0\0\0\2':
                continue
            count = int.from_bytes(f.read(4), 'big')
            for index in range(count):
                first = f.read(1)
                if not first or ((first[0] >> 4) & 7) != 3:
                    print('Unrecognized or incomplete member', index)
                    break
                n = first[0]
                size, shift = n & 15, 4
                while n & 128:
                    n = f.read(1)[0]
                    size |= (n & 127) << shift
                    shift += 7
                if not materialize(f, f'temporary-pack-member-{index}', size):
                    print('Incomplete member', index)
                    break
    with (args.out / 'recovered.tsv').open('x') as report:
        print('file', 'sha256', 'bytes', 'source', sep='\t', file=report)
        for row in sorted(recovered):
            print(*row, sep='\t', file=report)
    print('Matched',len(recovered),'files')


if __name__ == '__main__':
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('repo', 'objects', 'out'):
        p.add_argument(name, type=Path)
    restore(p.parse_args())
