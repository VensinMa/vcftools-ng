#!/usr/bin/env python3
"""Reproduce the synthetic indexed-read and process replacement checks on the EPYC host."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import random
import runpy
import signal
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
RUNNER = runpy.run_path(str(HERE / 'run-dispatch.py'))
require, read, save, sha, compact, mask = (RUNNER[k] for k in ('require', 'read', 'save', 'sha', 'compact', 'mask'))
WAIT = HERE.parent / 'tests/auto_cpu.py'
wait_for_keep = runpy.run_path(str(WAIT))['wait_for_keep']
SAMPLES = (2, 9, 37, 129)
CONTIGS = ('z19', 'zero', 'ctg')
FORMATS = (('b', 'a.bcf', '--csi'), ('z', 't.vcf.gz', '--tbi'), ('z', 'c.vcf.gz', '--csi'))
STATS = list(RUNNER['OPTIONS'])
CASES = {
    'all': STATS,
    'freq2': ['--freq2', '--missing-site', '--counts'],
    'contig': STATS + ['--chr', 'z19'],
    'reverse': STATS + ['--chr', 'ctg', '--chr', 'z19', '--chr', 'ctg'],
    'quality': STATS + ['--chr', 'z19', '--minQ', '25', '--remove-filtered-all'],
    'biallelic': STATS + ['--chr', 'z19', '--min-alleles', '2', '--max-alleles', '2'],
    'positions': STATS + ['--positions', 'pos.tsv'],
    'exclude': STATS + ['--exclude-positions', 'pos.tsv'],
    'subset': STATS + ['--keep', 'samples'],
    'remove': STATS + ['--remove', 'samples'],
    'mask': STATS + ['--minDP', '2', '--maxDP', '45', '--minGQ', '15', '--remove-filtered-geno-all'],
    'rare': STATS + ['--max-missing', '0.6', '--mac', '1', '--min-meanDP', '1'],
    'span': STATS + ['--chr', 'z19', '--from-bp', '8192', '--to-bp', '32769'],
    'thin': STATS + ['--thin', '17'],
    'unknown': STATS + ['--chr', 'absent'],
}
BURSTS = [[12]*8, [6]*16, [3]*32, [1]*96, [24, 18, 12, 12, 10, 6, 6, 4, 2, 1, 1]]


def generate(folder, n, seed):
    rng = random.Random(seed)
    names = [f't{i}' for i in range(n)]
    (folder / 'samples').write_text(''.join(x + '\n' for x in names[::2][::-1]))
    with (folder / 'data.vcf').open('w') as dst, (folder / 'pos.tsv').open('w') as pos:
        print('##fileformat=VCFv4.2', file=dst)
        for chrom in CONTIGS:
            print(f'##contig=<ID={chrom},length=9000000>', file=dst)
        print('##FILTER=<ID=q10,Description="q10">', file=dst)
        for tag, kind in [('GT', 'String'), ('DP', 'Integer'), ('GQ', 'Integer'), ('FT', 'String')]:
            print(f'##FORMAT=<ID={tag},Number=1,Type={kind},Description="field">', file=dst)
        print('#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *names, sep='\t', file=dst)
        for src in ('z19', 'ctg'):
            # Repeated bin boundaries, a large gap and a terminal position at length + 1.
            positions = [1, 2, 8191, 8192, 8193, 16383, 16384, 16385, 32767, 32768, 32769, 9000001]*3
            positions.extend(rng.randrange(1, 70000) for _ in range(3041))
            positions.extend(rng.randrange(8600000, 8610000) for _ in range(2390))
            for i, p in enumerate(sorted(positions)):
                if i % 37 == 0:
                    print(src, p, sep='\t', file=pos)
                alt = 'G,T' if i % 29 == 0 else '.' if i % 113 == 0 else 'G'
                fmt = 'GT:DP:GQ:FT' if i % 7 == 0 else 'GT' if i % 13 == 0 else 'GT:DP'
                choices = ['0/0', '0|0', './.', '.|.', '0/.', '0|.', './0', '.|0']
                if alt != '.':
                    choices.extend(['0|1', '1|0', '1/1', '0/1', '1|1', '1/.', '1|.', './1', '.|1'])
                if i % 11 == 0:
                    choices.extend(['0', '.'])
                if ',' in alt:
                    choices.extend(['0/2', '2/1', '2|2', '2|.'])
                fields = []
                for _ in names:
                    value = rng.choice(choices)
                    if fmt != 'GT':
                        value += ':' + rng.choice(['.', '0', '1', '25', '100', '21', '43', '255', '65536', '1000000'])
                    if 'GQ' in fmt:
                        value += ':' + rng.choice(['.', '8', '32']) + ':' + rng.choice(['PASS', '.', 'q10'])
                    fields.append(value)
                print(src, p, f'r{i}', 'A', alt, rng.choice(['.', '10', '24.999', '25', '50']),
                      rng.choice(['PASS', '.', 'q10']), '.', fmt, *fields, sep='\t', file=dst)
    for mode, name, index in FORMATS:
        subprocess.run(['bcftools', 'view', '--no-version', '-O'+mode, '-o', name, 'data.vcf'],
                       cwd=folder, check=True, timeout=60)
        subprocess.run(['bcftools', 'index', index, name], cwd=folder, check=True, timeout=60)


def file_digest(data):
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


def scan(folder, binary, source, options, threads):
    tag = 'scan'
    cmd = [binary, '--bcf' if source.endswith('.bcf') else '--gzvcf', source, *options, '--out', tag]
    if threads == 1:
        cmd.extend(['--threads', '1', '--input-backend', 'stream'])
        # This control still permits a fused sequential BGZF reader at -t 1.
        # Listing every contig forces its general HTSlib stream for otherwise
        # unrestricted text queries, including the contig without any records.
        if not source.endswith('.bcf') and '--chr' not in options:
            for chrom in CONTIGS:
                cmd.extend(['--chr', chrom])
    elif threads:
        cmd.extend(['--threads', str(threads)])
    result = subprocess.run(cmd, cwd=folder, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, timeout=45)
    require(result.returncode == 0, result.stderr.decode(errors='replace')[-600:])
    info = dict(line.split(': ', 1) for line in (folder / (tag+'.log')).read_text().splitlines() if ': ' in line)
    paths = list(folder.glob(tag+'.*'))
    data = {p.name[len(tag):]: p.read_bytes() for p in paths if p.suffix != '.log'}
    for p in paths:
        p.unlink()
    require(data and info['Exit status'] == 'success' and int(info['Effective threads']) == (threads or 96),
            'Incomplete scan or changed CPU budget')
    if threads == 1:
        require(info['Selected backend'] == 'stream', 'Missing independent stream path')
    return (info['Kept sites'], info['Selected samples'], data), info['Selected backend']


def budgets(sample_index, case_index):
    index = (sample_index + case_index) % 4
    return (4, 8, 64, 0)[index], (64, 0, 4, 8)[index]


def compare(folder, binaries):
    for i, n in enumerate(SAMPLES):
        work = folder / str(n)
        work.mkdir()
        generate(work, n, 47042+i)
        for _, source, index in FORMATS:
            source_hash = sha(work / source)
            index_hash = sha(work / (source+'.'+index[2:]))
            for j, (label, options) in enumerate(CASES.items()):
                oracle, reference_backend = scan(work, binaries['v1'], source, options, 1)
                for threads in budgets(i, j):
                    actual, backend = scan(work, binaries['candidate'], source, options, threads)
                    require(oracle == actual, f'Output differs for {n} {source} {label} {threads}')
                    kept, selected, data = actual
                    hashes = {k: hashlib.sha256(v).hexdigest() for k, v in data.items()}
                    yield dict(samples=n, source=source, case=label, threads=threads or 'auto', backend=backend,
                               oracle=reference_backend, kept=kept, selected=selected, comparisons=len(data), check='PASS',
                               input_sha=source_hash, index_sha=index_hash, outputs_sha=file_digest(hashes))
            print(n, source, 'matched', flush=True)


def verify_partition(encoded, requests):
    members = [mask(s) for s in encoded.split(';')]
    logical = set.union(*members)
    require(list(map(len, members)) == requests and logical <= RUNNER['CPUS']
            and len(logical) == 96 and {cpu % 96 for cpu in logical} == set(range(96)),
            'A CPU was reused or an explicit budget changed')


def burst(folder, binaries, requests):
    tiny = folder / 'tiny.vcf'
    tiny.write_text('##fileformat=VCFv4.2\n##contig=<ID=a,length=30>\n'
                    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
                    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n'
                    'a\t1\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\t0/0\n')
    (folder / 'one.keep').write_text('S1\n')
    common = ['--vcf', tiny, '--counts']
    subprocess.run([binaries['integrated'], *common, '--keep', 'one.keep', '-t', '1', '--out', 'ref'],
                   cwd=folder, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True, timeout=20)
    expected = (folder / 'ref.frq.count').read_bytes()
    require(expected, 'Empty reference counts')
    live, children = {}, []

    def start(i):
        # No output name or sample pipe is shared, even during replacement.
        prefix = folder / f'p{len(children)}'
        fifo = prefix.with_suffix('.keep')
        os.mkfifo(fifo)
        log = prefix.with_suffix('.stderr')
        with log.open('wb') as err:
            proc = subprocess.Popen([binaries['candidate'], *common, '--keep', fifo, '-t', str(requests[i]),
                                     '--out', prefix], stdout=subprocess.DEVNULL, stderr=err)
        item = dict(proc=proc, prefix=prefix, fifo=fifo, log=log)
        live[i] = item
        children.append(item)

    def observe():
        masks = []
        for i in range(len(requests)):
            item = live[i]
            proc = item['proc']
            if 'writer' not in item:
                item['writer'] = wait_for_keep(proc, item['fifo'], item['log'])
            cpus = os.sched_getaffinity(proc.pid)
            text = item['log'].read_text()
            require('CPU coordination unavailable' not in text and item.setdefault('cpus', cpus) == cpus,
                    'Coordination lost or surviving explicit process moved')
            masks.append(compact(cpus))
        encoded = ';'.join(masks)
        verify_partition(encoded, requests)
        return encoded

    replace = range(0, len(requests), 2)
    try:
        for i in range(len(requests)):
            start(i)
        initial = observe()
        for i in replace:
            item = live.pop(i)
            proc = item['proc']
            proc.kill()
            require(proc.wait(timeout=5) == -signal.SIGKILL, 'Pipe reader did not die')
            item['writer'].close()
        for i in replace:
            start(i)
        recovered = observe()
        for item in live.values():
            with item['writer'] as writer:
                writer.write(b'S1\n')
        for item in live.values():
            require(item['proc'].wait(timeout=20) == 0 and
                    item['prefix'].with_suffix('.frq.count').read_bytes() == expected,
                    'A process returned a different result after peer replacement')
        return dict(processes=len(requests), replaced=len(replace), initial=initial, recovered=recovered,
                    comparisons=len(live), check='PASS', output_sha=hashlib.sha256(expected).hexdigest())
    finally:
        for item in children:
            proc = item['proc']
            if proc.poll() is None:
                proc.kill()
                proc.wait()
            if 'writer' in item:
                item['writer'].close()


def verify(out, binaries):
    meta = json.loads((out / 'manifest.json').read_text())
    require(meta == settings(binaries), 'Stress inputs, helper, builds or driver changed')
    rows, bursts = read(out / 'differential.tsv'), read(out / 'burst.tsv')
    pos = files = 0
    for i, n in enumerate(SAMPLES):
        for _, source, _ in FORMATS:
            key = None
            for j, label in enumerate(CASES):
                ref = None
                for threads in budgets(i, j):
                    row = rows[pos]
                    pos += 1
                    require((int(row['samples']), row['source'], row['case'], row['threads']) ==
                            (n, source, label, str(threads or 'auto')) and row['check'] == 'PASS'
                            and row['oracle'] == 'stream'
                            and row['backend'] in ('indexed-regions', 'fast-site-stats-indexed-bgzf')
                            and int(row['comparisons']) == (3 if label == 'freq2' else 5)
                            and 0 < int(row['selected']) <= n and 0 <= int(row['kept']) <= 10934,
                            'Incomplete synthetic grid')
                    for k in ('input_sha', 'index_sha', 'outputs_sha'):
                        require(len(row[k]) == 64 and len(bytes.fromhex(row[k])) == 32, 'Invalid SHA-256')
                    current = row['input_sha'], row['index_sha']
                    result = row['kept'], row['selected'], row['outputs_sha']
                    require((not key or current == key) and (not ref or ref == result),
                            'Inputs or output bytes changed between budgets')
                    key, ref = current, result
                    files += int(row['comparisons'])
    require(pos == len(rows) == 360 and files == 1752, 'Missing comparisons')
    require(len(bursts) == len(BURSTS) and len({row['output_sha'] for row in bursts}) == 1,
            'Missing burst or changed counts')
    for requests, row in zip(BURSTS, bursts):
        require(len(requests) == int(row['processes']) == int(row['comparisons'])
                and int(row['replaced']) == (len(requests) + 1)//2 and row['check'] == 'PASS',
                'Missing process replacements')
        for field in ('initial', 'recovered'):
            verify_partition(row[field], requests)
        require(row['initial'].split(';')[1::2] == row['recovered'].split(';')[1::2],
                'A surviving explicit job was moved')
    print(f'PASS {pos} synthetic commands, {files} byte comparisons, '
          f'{sum(int(r["replaced"]) for r in bursts)} replacements, '
          f'{sum(int(r["comparisons"]) for r in bursts)} simultaneous-job outputs')


def settings(binaries):
    return dict(binaries=binaries, driver=sha(Path(__file__)), helper=sha(WAIT),
                runner=sha(HERE / 'run-dispatch.py'), cases=CASES, seeds=list(range(47042, 47046)),
                budgets=BURSTS)


def run(args):
    RUNNER['base']['check_environment']()
    require(os.sched_getaffinity(0) == RUNNER['CPUS'] and not any(os.environ.get(k) for k in
            ('SLURM_CPUS_PER_TASK', 'PBS_NP', 'NSLOTS', 'LSB_DJOB_NUMPROC', 'VCFTOOLS_NG_CPU_PLACEMENT')),
            'Use the full EPYC allocation')
    out = args.output.resolve()
    require(not out.exists() and not out.is_relative_to(HERE.parent), 'Use a fresh, private directory')
    binaries = {k: getattr(args, k).resolve() for k in ('v1', 'integrated', 'candidate')}
    hashes = {k: sha(p) for k, p in binaries.items()}
    require(len(set(hashes.values())) == 3, 'Supply three distinct builds')
    out.mkdir(mode=0o700)
    with tempfile.TemporaryDirectory(dir=out) as td:
        save(out / 'differential.tsv', list(compare(Path(td), binaries)))
    bursts = []
    for group in BURSTS:
        with tempfile.TemporaryDirectory(dir=out) as td:
            bursts.append(burst(Path(td), binaries, group))
            print(len(group), 'jobs recovered', flush=True)
    save(out / 'burst.tsv', bursts)
    require(hashes == {k: sha(p) for k, p in binaries.items()}, 'Program changed during stress tests')
    RUNNER['base']['write_json'](out / 'manifest.json', settings(hashes))
    verify(out, hashes)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('v1', 'integrated', 'candidate', 'output'):
        parser.add_argument('--'+arg, type=Path, required=True)
    run(parser.parse_args())
