#!/usr/bin/env python3
"""Compare omitted --threads with equal explicit budgets using one candidate."""
import argparse
from collections import defaultdict
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import runpy
import tempfile

HERE = Path(__file__).resolve().parent
RUNNER = HERE / 'run-dispatch.py'
d = runpy.run_path(str(RUNNER))
read, require, sha, save, mask = (d[k] for k in ('read', 'require', 'sha', 'save', 'mask'))
SOURCES = ('bcf', 'bgzf', 'large-bcf', 'large-bgzf')
ROUNDS = {'small': 15, 'large': 7}


def schedule():
    # Each comparison uses adjacent batches. Rotate cases between rounds
    # and reverse their automatic / explicit order on alternate rounds.
    for size, count in ROUNDS.items():
        pairs = [(src, n) for src in SOURCES if src.startswith('large-') == (size == 'large')
                 for n in ((2, 4) if size == 'large' else (2, 4, 8))]
        for r in range(count):
            start = r % len(pairs)
            for i in list(range(len(pairs)))[start:] + list(range(len(pairs)))[:start]:
                src, n = pairs[i]
                for mode in ('auto', 'manual')[::1 if (r+i) % 2 == 0 else -1]:
                    budget = 0 if mode == 'auto' else 96//n
                    yield src, n, mode, budget, r + 1


def metadata(binary):
    expected, inputs = d['locks'](set(SOURCES), None)
    return dict(binaries={'candidate': binary}, rounds=ROUNDS, expected=expected, inputs=inputs,
                driver=sha(Path(__file__)), runner=sha(RUNNER), options=list(d['OPTIONS']))


def tables(rows):
    batches = list(d['batches'](rows))
    summary = list(d['summaries'](batches))
    widths = defaultdict(list)
    for row in rows:
        widths[row['case'], row['variant'], int(row['round'])].append(int(row['effective']))
    counts = defaultdict(int)
    for b in batches:
        n = b['processes']
        used = widths[b['case'], b['variant'], b['round']]
        if b['startup_physical'] == 96 and b['repeated_physical'] == 0 and used == [96//n]*n:
            counts[b['case'], b['variant']] += 1
    times = {(b['case'], b['variant'], b['round']): b['batch_ms'] for b in batches}
    for row in summary:
        other = 'manual' if row['variant'] == 'auto' else 'auto'
        row['faster_in_pairs'] = sum(
            times[row['case'], row['variant'], r] < times[row['case'], other, r]
            for r in range(1, int(row['rounds'])+1))
        row['equal_batches'] = counts[row['case'], row['variant']]
    return {'batches': batches, 'summary': summary}


def verify(out, binary):
    meta = json.loads((out / 'manifest.json').read_text())
    require(all(meta[k] == v for k, v in metadata(binary).items()), 'Changed defaults comparison')
    rows = read(out / 'raw.tsv')
    pos = 0
    for source, n, mode, budget, r in schedule():
        masks = []
        backend = 'indexed-regions' if source.endswith('bcf') else 'fast-site-stats-indexed-bgzf'
        for job in range(1, n+1):
            row = rows[pos]
            pos += 1
            cpus = mask(row['mask'])
            masks.append(cpus)
            require((row['case'], row['source'], int(row['round']), row['variant'], int(row['job'])) ==
                    (f'{source}-{n}', source, r, mode, job)
                    and int(row['effective']) == len(cpus) > 0 and cpus <= d['CPUS']
                    and row['threads'] == str(budget or 'auto') and (not budget or len(cpus) == budget)
                    and 1 <= int(row['group']) <= n and int(row['explicit']) == (int(row['group']) if budget else 0)
                    and row['peers'] == ('-' if budget else row['group'])
                    and row['backend'] == backend and row['compute'] == 'fused'
                    and 0 < int(row['readers']) <= len(cpus) and int(row['shards']) > 0
                    and int(row['rows']) == d['COUNTS'][source] and int(row['start_ns']) >= 0
                    and int(row['wall_ns']) > 0 and float(row['cpu_ms']) > 0
                    and row['check'] == 'PASS' and int(row['comparisons']) == len(d['OPTIONS']),
                    'Budget or output mismatch in ' + str(pos))
        if budget:
            require(len({cpu % 96 for cpu in set.union(*masks)}) == 96, 'Manual assignments overlap')
    require(pos == len(rows) == 1008, 'Wrong job count')
    expected = tables(rows)
    for name, table in expected.items():
        require(read(out / (name+'.tsv')) == [{k: str(v) for k, v in row.items()} for row in table],
                'Changed '+name)
    require(len(expected['batches']) == 236 and sum(r['comparisons'] for r in expected['summary']) == 5040,
            'Wrong output totals')
    print('PASS 236 default/manual batches, 1008 commands, 5040 output checks')


def run(args):
    d['base']['check_environment']()
    require(os.sched_getaffinity(0) == d['CPUS'] and not any(os.environ.get(k) for k in
            ('SLURM_CPUS_PER_TASK', 'PBS_NP', 'NSLOTS', 'LSB_DJOB_NUMPROC', 'VCFTOOLS_NG_CPU_PLACEMENT')),
            'Use the full EPYC allocation')
    out, exe = args.output.resolve(), args.candidate.resolve()
    require(not out.exists() and not out.is_relative_to(HERE.parent), 'Use a new private output path')
    binary = sha(exe)
    meta = metadata(binary)
    files = d['paths'](args, meta['inputs'])
    stamps = {k: d['large']['stamp'](p) for k, p in files.items()}
    require({k: sha(p) for k, p in files.items()} == meta['inputs'], 'Changed input or index')
    out.mkdir(mode=0o700)
    d['base']['write_json'](out / 'manifest.json', dict(utc=datetime.now(timezone.utc).isoformat(),
        timing='Launch through last wait4. No added delay or external placement.', **meta))
    rows = []
    with tempfile.TemporaryDirectory(dir=out) as td:
        for source, n, mode, budget, r in schedule():
            spec = dict(inputs=[source]*n, requests=[budget]*n, spacing_ms=0)
            commands = d['measure'](exe, spec, files, meta['expected'], Path(td), 'candidate')
            jobs = [dict(case=f'{source}-{n}', variant=mode, round=r, **row) for row in commands]
            rows.extend(jobs)
            print(source, n, mode, r, next(d['batches'](jobs))['batch_ms'], flush=True)
    require(binary == sha(exe) and stamps == {k: d['large']['stamp'](p) for k, p in files.items()},
            'Binary or fixture changed')
    save(out / 'raw.tsv', rows)
    for name, table in tables(rows).items():
        save(out / (name+'.tsv'), table)
    verify(out, binary)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('candidate', 'subset', 'recovered', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    run(parser.parse_args())
