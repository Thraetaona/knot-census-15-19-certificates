"""Verify stored algebra.  Pass --exe for ordered PD replay."""
import argparse
import csv
import io
import json
import subprocess
from collections import Counter
from hashlib import sha256, file_digest
from pathlib import Path
from zipfile import ZipFile
from proof import (Closure, certify, diagram, full, read_record,
                   summary)


def manifest():
    seen = set()
    for line in Path('SHA256SUMS').read_text().splitlines():
        h, name = line.split('  ')
        p = Path(name)
        assert not p.is_absolute() and '..' not in p.parts
        assert p not in seen
        seen.add(p)
        with p.open('rb') as f:
            assert file_digest(f, 'sha256').hexdigest() == h, name
    print('SHA256', len(seen), flush=True)


def rebuild(exe, pd, audit, raw):
    cmd = [str(exe.resolve()), '--square']
    if audit:
        cmd += ['--audit']
    msg = [len(pd)]+[v-1 for row in pd for v in row]
    data = (' '.join(map(str, msg))+'\n').encode()
    got = subprocess.check_output(cmd, input=data)
    header, body = got.split(b'\n', 1)
    assert header.rsplit(b' ', 1)[0]+b' 0\n'+body == raw


def source(path):
    with ZipFile(path) as z:
        root = 'plausibly_slice_V1/data/'
        b = z.read(root+'plausibly_unknown.csv')
        c = z.read(root+'plausibly_slice_16.csv')
    hashes = Path('inputs.sha').read_text().splitlines()
    assert sha256(b).hexdigest() == hashes[0]
    assert sha256(c).hexdigest() == hashes[5]

    def index(data):
        return {a['name']: a for a in csv.DictReader(
            io.StringIO(data.decode()))}
    return index(b), index(c)


def check(tag, n, exe, db):
    root = Path(tag)
    records = json.loads((root/'knots.json').read_bytes())
    assert len(records) == n
    if tag == 'seven':
        assert records == json.load(open('seven.json'))
    blocked = ribbons = 0
    stats = Counter()
    with (root/'proofs.bin').open('rb') as f, (
            root/'atlas.tsv').open() as t:
        rows = csv.reader(t, delimiter='\t')
        next(rows)
        for i, (key, v) in enumerate(records.items()):
            count = len(v['pd'])
            line = [key, count, tag]
            if 'band' in v:
                ribbons += 1
                if db:
                    row = db[1][key]
                    assert row['ribbon'] == '1'
                    assert row['ribbon_to'] == v['band']
            elif db and key not in ['Conway', 'unknot']:
                row = db[0][key]
                assert json.loads(row['PD_codes']) == v['pd']
                if tag != 'ctrl':
                    assert row['alex'] == v['alex']
                    assert row['slice'] == '0' and row['det'] == '1'
            bad = False
            for s in range(2):
                r, raw = read_record(f)
                assert r['tag'] == key+'_'+str(s)
                pd, neg, base = diagram(v['pd'], r['order'], s)
                assert base == r['base']
                if exe:
                    rebuild(exe, pd, tag == 'ctrl', raw)
                c = Closure(raw)
                assert c.n == count and c.neg == neg
                assert c.f is not None
                assert all(a % 2 == 0 for u in c.e for a in u.values())
                c.validate()
                calc = full(c)
                assert summary(calc) == r['result']
                certify(c, calc, r['cert'])
                delta = calc['delta']
                if 'expect' in v and v['expect'][s] is not None:
                    assert delta == v['expect'][s]
                bad |= delta != 1
                stats[count, calc['r'], delta] += 1
                for h in ['r', 'gcd_e', 'delta', 'target', 'rank_sq_w']:
                    line.append(calc[h])
            assert next(rows) == list(map(str, line+[int(bad)]))
            blocked += bad
            if (i+1) % 250 == 0:
                print('verified', i+1, flush=True)
        assert next(rows, None) is None and f.read(1) == b''
    if tag == 'ctrl':
        assert ribbons >= 10 and blocked == 2
    print(tag, n, 'knots', 2*n, 'hands', blocked, 'blocked',
          dict(stats), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    cli = argparse.ArgumentParser()
    cli.add_argument('--archive', type=Path)
    cli.add_argument('--exe', type=Path)
    opt = cli.parse_args()
    manifest()
    db = source(opt.archive) if opt.archive else None
    jobs = json.load(open('jobs.json'))
    for tag, n in jobs.items():
        check(tag, n, opt.exe, db)
    if 'seven' in jobs:
        from topology import verify
        verify()
