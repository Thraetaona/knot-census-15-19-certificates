"""Replay order-720 witnesses with standard Python and Node."""
from pathlib import Path
from hashlib import file_digest, sha256
from collections import Counter
from contextlib import ExitStack
import os
import re
import sys
import json
import subprocess as sp

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
from base import Side, first, twins, six, records
from lifts import lift, controls, I
from measure import B, tests
from transfer import sylows, heisenberg, word


def diagrams():
    for line in Path('SHA256SUMS').read_text().splitlines():
        h, f = line.split('  ', 1)
        with open(f, 'rb') as g:
            assert file_digest(g, 'sha256').hexdigest() == h
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', 'climb/check.py'], check=True)
    for f in ('original.in', 'controls.in', 'delta.in'):
        assert Path(f).read_bytes() == (B/'eight'/f).read_bytes()
    kit = B/'eight/six/seven/affine/base/kit'
    data = json.load(open(kit/'unknown_census_11383.json'))
    pd = {r[0]: r[-1] for r in data['rows']}
    assert len(pd) == len(data['rows']) == 11382
    orig = {}
    for name in ('controls', 'supp'):
        orig.update(json.load(open(kit/(name+'.json'))))
    seeds = json.load(open(B/'calpd.json'))
    for tag, source, count in [('controls', seeds, 27),
                               ('original', orig, 3049),
                               ('three', pd, 3),
                               ('delta', pd, 5184)]:
        seen = set()
        for s in open(tag+'.in'):
            k, n, *t = s.split()
            assert k not in seen
            seen.add(k)
            assert word(source[k])[1] == list(map(int, t))
            assert len(t) == int(n)
        assert len(seen) == count
    return pd


def digest(h, rec):
    h.update((json.dumps(rec)+'\n').encode())


def control(j, probe):
    log = Path('olift1_2.log').read_text()
    h = sha256()
    size = [0, 3683, 7249, 3309][j]
    primes = [7]+([17, 23, 29, 241] if j == 3 else [])
    with ExitStack() as stack:
        sets = [stack.enter_context(open(f'sixstep.{j}.{p}.1'))
                for p in primes]
        n = 0
        for k, a, v in controls(j):
            n += 1
            _, r = lift(j, v, a)
            assert r == (I, 0)
            digest(h, [k, v, r])
            for stream in sets:
                name, g, vals = json.loads(next(stream))
                assert (name, tuple(g)) == (k, v)
                assert len(vals) == (4 if j == 2 else 2)
                for q, f in vals:
                    assert q in (['pass'], ['skip']) and not f
        assert all(not s.read() for s in sets)
    assert n == size and h.hexdigest() in log
    short = Path('omeasure1_6.log').read_text()
    triad = Path('triadcal2_1.log').read_text()
    a, b = sha256(), sha256()
    stats = Counter()
    for k, path, t, v in tests(j):
        digest(a, [k, v, 0])
        if len(set(v)) == 1:
            # Constant maps extend via the infinite cyclic group.
            val = (0, 0)
        else:
            val = probe.read(path, t, v, True)
        assert val in ((0, 0), (-1, -1))
        stats[val] += 1
        digest(b, [k, v, val])
    assert sum(stats.values()) == size
    assert stats[-1, -1] == [0, 32, 28, 0][j]
    assert short.count(a.hexdigest()) == 3
    assert b.hexdigest() in triad
    cal = 'twcal'+['', '1_1', '3_3', '2_9'][j]+'.log'
    for f, prefix, count in [('operm1_2.log', f'o{j}.m9.241', 1),
                              (cal, f'ztwins{j}.', 5)]:
        rows = [s for s in Path(f).read_text().splitlines()
                if s.startswith('CONTROL '+prefix)]
        assert len(rows) == count
        for row in rows:
            assert 'prime' not in row
            values = re.findall(r"'(?:pass|skip)': (\d+)", row)
            assert sum(map(int, values)) == size
    print('CONTROL', j, n, stats, flush=True)


def main():
    pd = diagrams()
    import order
    order.check()
    bank = []
    for j in range(1, 4):
        s = Side(j)
        assert len(list(s.ledger('controls'))) == 27
        pool = first(s)
        H = sylows(s, pd, pool)
        T, probe = heisenberg(j, pd, H)
        control(j, probe)
        del probe
        before = twins(j, H) & T
        final = six(j, before)
        bank.extend([j, k, list(v)] for k, v in sorted(final))
        print('LEFT', j, len(final), flush=True)
    assert bank == json.load(open('left.json'))
    assert len(bank) == 22 and len({k for j, k, v in bank}) == 6
    pass
    print('PASS Python + Node, 22 maps on six diagrams')


if __name__ == '__main__':
    main()
