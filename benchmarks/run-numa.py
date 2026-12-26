#!/usr/bin/env python3
"""Cross-node placement checks on the two-socket EPYC and the locked 2.3M BGZF input."""
import argparse
import csv
from datetime import datetime, timezone
import os
from pathlib import Path
import runpy
import shlex
from statistics import median
import subprocess
import time

HERE = Path(__file__).resolve().parent
selection = runpy.run_path(str(HERE / 'run-selection.py'))
server, sha = selection['server'], selection['digest']
ALL = set(range(192))
NODES = [set(range(48)) | set(range(96, 144)), set(range(48, 96)) | set(range(144, 192))]
# Explicit affinities compare a single socket using SMT to two physical sockets.
# At 128/192, compare the automatic physical pool to wider SMT masks.
JOBS = [(64, 'auto'), (64, 'balanced'), (64, 'node0-smt'),
        (96, 'auto'), (96, 'node0-smt'),
        (128, 'auto'), (128, 'compact'), (128, 'balanced'),
        (192, 'auto'), (192, 'compact')]


def expected(n, mode):
    if mode == 'node0-smt':
        return set(sorted(NODES[0])[:n])
    if mode == 'balanced':
        return set(sorted(NODES[0])[:n//2]) | set(sorted(NODES[1])[:n//2])
    return set(range(min(n, 96) if mode == 'auto' else n))


def measure(cmd, prefix, policy, cpus):
    env = {**os.environ, **selection['timing']['LIMITS'], 'VCFTOOLS_NG_CPU_PLACEMENT': policy}
    with prefix.with_suffix('.stderr').open('xb') as err:
        start = time.perf_counter()
        with subprocess.Popen(cmd, env=env, stderr=err, stdout=subprocess.DEVNULL) as proc:
            # A single snapshot during the scan. Do not poll all threads continuously.
            time.sleep(0.75)
            masks = []
            for task in Path(f'/proc/{proc.pid}/task').iterdir():
                try:
                    masks.append(os.sched_getaffinity(int(task.name)))
                except ProcessLookupError:
                    continue
            _, status, usage = os.wait4(proc.pid, 0)
            wall = time.perf_counter() - start
            proc.returncode = os.waitstatus_to_exitcode(status)
            if proc.returncode or len(masks) < 2 or any(mask != cpus for mask in masks):
                raise RuntimeError(f'Unexpected status or affinity for {prefix.name}')
    return wall, usage, len(masks)


def run(args):
    server['check_environment']()
    root, out = args.fixtures.resolve(), args.output.resolve()
    if out.is_relative_to(HERE.parent):
        raise ValueError('Use a private output outside the source tree')
    out.mkdir(mode=0o700)
    logs = out / 'private'
    logs.mkdir()
    machine = server['machine'](out)
    if (os.sched_getaffinity(0) != ALL or machine['nodes'] !=
            {'node0': '0-47,96-143', 'node1': '48-95,144-191'}):
        raise ValueError('This placement matrix requires the original EPYC CPU numbering')
    source = root / 'tests/fixtures/osmanthus412.23chr_100k.vcf.gz'
    opts, refs = selection['workload'](root, 'samples')
    exe = args.candidate.resolve()
    locks = args.large / 'sha256.tsv'
    rows = server['read_tsv'](locks)
    assets = {r['name']: r['sha256'] for r in rows if r['kind'] in ('input', 'golden')}
    files = [source, Path(str(source) + '.tbi'), *(p for p in opts if isinstance(p, Path)), *refs.values()]
    binary = sha(exe)
    if (any(sha(p) != assets[str(p.relative_to(root))] for p in files)
            or os.path.lexists(str(source) + '.csi')
            or not any(r['name'] == 'candidate' and r['sha256'] == binary for r in rows)):
        raise ValueError('Input, reference or executable changed since the paired comparison')
    server['write_json'](out / 'manifest.json', dict(
        machine=machine, utc=datetime.now(timezone.utc).isoformat(), rounds=args.rounds,
        candidate=binary, paired_lock=sha(locks), runner=sha(Path(__file__)),
        sample_after_s=0.75, masks={f'{n}-{mode}': sorted(expected(n, mode)) for n, mode in JOBS},
        timing='serial wait4 wall seconds, one affinity sample per task, cmp outside timer'))
    times = {key: [] for key in JOBS}
    with (out / 'raw.tsv').open('x', buffering=1) as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow('threads layout round wall_s user_s sys_s node0_cpus node1_cpus physical_cores '
                         'tasks input_threads compute_threads shards kept total files cmp'.split())
        for r in range(args.rounds):
            for n, mode in JOBS[r:] + JOBS[:r]:
                prefix = logs / f't{n}-{mode}-r{r+1}'
                cpus = expected(n, mode)
                policy = 'compact' if mode == 'node0-smt' else mode
                cmd = [exe, '--gzvcf', source, '--threads', str(n), *opts, '--out', prefix]
                if mode == 'node0-smt':
                    cmd = ['taskset', '-c', ','.join(map(str, sorted(cpus))), *cmd]
                prefix.with_suffix('.cmd').write_text(
                    f'VCFTOOLS_NG_CPU_PLACEMENT={policy} ' + shlex.join(map(str, cmd)) + '\n')
                wall, usage, tasks = measure(cmd, prefix, policy, cpus)
                log = prefix.with_suffix('.log').read_text()
                info = dict(s.split(': ', 1) for s in log.splitlines() if ': ' in s)
                if (info['CPU placement'] != policy or int(info['Effective threads']) != n
                        or info['Selected backend'] != 'indexed-regions' or info['Selected samples'] != '17'
                        or info['Total sites'] != '2300000' or info['Kept sites'] != '63776'):
                    raise RuntimeError(f'Unexpected run counters for {prefix.name}')
                for ext, ref in refs.items():
                    path = prefix.with_suffix('.' + ext)
                    subprocess.run(['cmp', '--', ref, path], check=True)
                    path.unlink()
                writer.writerow([n, mode, r+1, f'{wall:.6f}', f'{usage.ru_utime:.6f}',
                                 f'{usage.ru_stime:.6f}', *(len(cpus & node) for node in NODES),
                                 len({c % 96 for c in cpus}), tasks, info['Input threads'],
                                 info['Compute threads'], info['Planned input shards'],
                                 info['Kept sites'], info['Total sites'], len(refs), 'PASS'])
                times[n, mode].append(wall)
                print(prefix.name, f'{wall:.3f}s PASS', flush=True)
    if sha(exe) != binary:
        raise RuntimeError('Executable changed during sweep')
    server['save'](out / 'summary.tsv', [
        dict(threads=n, layout=mode, rounds=len(t), median_s=f'{median(t):.6f}',
             min_s=f'{min(t):.6f}', max_s=f'{max(t):.6f}',
             sites_per_s=f'{2300000/median(t):.2f}')
        for (n, mode), t in times.items()])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('candidate', 'fixtures', 'large', 'output'):
        parser.add_argument('--' + key, type=Path, required=True)
    parser.add_argument('--rounds', type=int, default=3)
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error('Use positive rounds')
    os.umask(0o077)
    run(args)
