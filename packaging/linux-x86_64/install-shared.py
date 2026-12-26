#!/usr/bin/python3
"""Switch a pre-existing Linux vcftools-ng shim to a verified portable package."""

import argparse
import fcntl
import hashlib
import io
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import tarfile
import tempfile


def check(ok, message):
    if not ok:
        raise SystemExit("Refusing to switch vcftools-ng. " + message)


def digest(content):
    return hashlib.sha256(content).hexdigest()


def safe(path, directory=False):
    meta = path.lstat()
    check((stat.S_ISDIR if directory else stat.S_ISREG)(meta.st_mode) and
          meta.st_uid == os.geteuid() and meta.st_mode & 0o022 == 0,
          f"Unexpected type, owner or write access on {path}")


def atomic(path, data):
    handle, tmp = tempfile.mkstemp(prefix=".switch-", dir=path.parent)
    try:
        with os.fdopen(handle, "wb") as f:
            f.write(data)
            f.flush()
            os.fchmod(f.fileno(), 0o755)
            os.fsync(f.fileno())
        os.replace(tmp, path)
        sync_dir(path.parent)
    finally:
        Path(tmp).unlink(missing_ok=True)


def sync_dir(folder):
    fd = os.open(folder, os.O_DIRECTORY | os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def install_payload(args, target, name):
    # Decode only the same in-memory bytes whose SHA was approved.
    raw = args.archive.read_bytes()
    check(digest(raw) == args.sha256, "Archive hash mismatch")
    with tempfile.TemporaryDirectory(dir=target.parent) as scratch:
        payload = Path(scratch) / name
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as archive:
            for member in archive:
                path = PurePosixPath(member.name)
                check(path.parts and path.parts[0] == name and ".." not in path.parts
                      and (member.isfile() or member.isdir()), "Unsafe package member")
                dst = Path(scratch) / path
                if member.isdir():
                    dst.mkdir(mode=0o755, parents=True, exist_ok=True)
                    continue
                dst.parent.mkdir(parents=True, exist_ok=True)
                with archive.extractfile(member) as src, dst.open("xb") as output:
                    shutil.copyfileobj(src, output)
                    output.flush()
                    os.fchmod(output.fileno(), 0o755 if member.mode & 0o111 else 0o644)
                    os.fsync(output.fileno())
        for item in ("bin/vcftools-ng", "libexec/vcftools-ng.bin", "libexec/bcftools.bin"):
            check((payload / item).is_file() and os.access(payload / item, os.X_OK),
                  f"Missing executable {item}")
        if os.path.lexists(target):
            safe(target, True)
            for path in payload.rglob("*"):
                current = target / path.relative_to(payload)
                safe(current, path.is_dir())
                if path.is_file():
                    check(current.read_bytes() == path.read_bytes() and
                          stat.S_IMODE(current.stat().st_mode) == stat.S_IMODE(path.stat().st_mode),
                          f"Installed file differs at {current}")
            check({p.relative_to(payload) for p in payload.rglob("*")} ==
                  {p.relative_to(target) for p in target.rglob("*")}, "Unexpected installed files")
        else:
            for folder, _, _ in os.walk(payload, topdown=False):
                sync_dir(folder)
            payload.rename(target)
            sync_dir(target.parent)


def run(args):
    check(re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", args.version), "Invalid version")
    for value in (args.sha256, args.previous):
        check(re.fullmatch(r"[0-9a-f]{64}", value), "Expected a full SHA-256 digest")
    root = args.root.resolve(strict=True)
    check(root != Path("/") or os.geteuid() == 0, "System installation requires a local administrator")
    check(root == Path("/") or os.geteuid() != 0, "Use an unprivileged account for staging")
    for relative in (".", "opt", "usr", "usr/local", "usr/local/bin"):
        safe(root / relative, True)
    shim = root / "usr/local/bin/vcftools-ng"
    safe(shim)
    directory = root / "opt/vcftools-ng"
    directory.mkdir(mode=0o755, exist_ok=True)
    safe(directory, True)
    release = args.version + "-" + args.sha256[:16]
    target = directory / release
    backup = directory / ("prior-" + args.previous)
    new = f'#!/bin/sh\nexec /opt/vcftools-ng/{release}/bin/vcftools-ng "$@"\n'.encode("ascii")
    lock = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        safe(shim)
        old = shim.read_bytes()
        check(digest(old) == args.previous or old == new, "Current launcher has changed")
        if args.action == "install":
            check(args.archive, "Supply the portable archive")
            install_payload(args, target, f"vcftools-ng-v{args.version}-linux-x86_64")
            if not os.path.lexists(backup):
                check(digest(old) == args.previous, "Original launcher backup is missing")
                atomic(backup, old)
            safe(backup)
            check(digest(backup.read_bytes()) == args.previous, "Backup hash mismatch")
            desired = new
        else:
            safe(backup)
            desired = backup.read_bytes()
            check(digest(desired) == args.previous, "Backup hash mismatch")
        safe(shim)
        check(old == shim.read_bytes(), "Concurrent change to launcher")
        if desired != old:
            atomic(shim, desired)
        check(shim.read_bytes() == desired, "Launcher verification failed")
        print(args.action, "PASS", shim, digest(desired))
        print("Backup", backup)
    finally:
        os.close(lock)


if __name__ == "__main__":
    os.umask(0o022)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("install", "rollback"))
    parser.add_argument("--version", required=True)
    parser.add_argument("--sha256", required=True, help="Pinned SHA-256 of the tested portable tarball")
    parser.add_argument("--previous", required=True, help="Pinned SHA-256 of the pre-existing launcher")
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--root", type=Path, default=Path("/"), help="Unprivileged staging tree for testing")
    run(parser.parse_args())
