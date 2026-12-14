"""Offline check of the S5 quotient obstruction and audit data."""
import hashlib
import json
import os
from collections import Counter
from math import factorial
from pathlib import Path
import subprocess
import sys

from arcs import line
from arith import check4, check_more, normal
from central import I, lift, norm, scale, M
from planes import space
from prepare import corpus
from symmetric import read
from tetra import tetra
from tetscan import decode
import witness as w

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
D = Path('out')


def data(name):
    with open(D/name) as f:
        yield from map(json.loads, f)


def small_orders():
    # Eliminate solvable orders and impossible Sylow counts.
    candidates = {}
    for n in range(2, 168):
        primes = [p for p in range(2, n+1) if n % p == 0
                  and all(p % v for v in range(2, p))]
        if n % 4 == 2 or len(primes) < 3:
            continue
        possible = {
            p: [k for k in range(1+p, n+1, p)
                if n % k == 0 and factorial(k) % (2*n) == 0]
            for p in primes}
        if all(possible.values()):
            candidates[n] = possible
    assert set(candidates) == {60, 105, 120, 132}
    assert candidates[60][5] == candidates[120][5] == [6]
    assert candidates[105][5] == [21] and candidates[105][7] == [15]
    assert 21*4+15*6 > 105
    assert candidates[132][3] == [22]
    assert candidates[132][11] == [12] and 12*10+22*2 > 132


def sources():
    for row in Path('SHA256SUMS').read_text().splitlines():
        h, f = row.split('  ')
        assert hashlib.sha256(Path(f).read_bytes()).hexdigest() == h
    c = Path('kit/unknown_census_11383.json')
    assert hashlib.sha256(c.read_bytes()).hexdigest() == (
        '9708af428795b3a2b0ecfaffd523c7283c355a695e560a93e8ccdbd938373b89')
    small_orders()
    main = corpus('delta')
    assert len(main) == 5184
    v = data('delta.alex')
    for (k, pd), (name, e, r) in zip(main.items(), v, strict=True):
        n = len(pd)
        assert k == name and len(r) == n and e in range(n)
        assert r[0] in (-1, 1)
        assert r == [r[0]*t**e for t in range(1, n+1)]
    print('PASS census PDs and monomial receipts', len(main))
    return main


def maps(tag, pd):
    inp = open(D/(tag+'.in'))
    rows = read(D/(tag+'.rep'), tag)
    dual = open(D/(tag+'.dual'))
    for s, (k, arcs, vs), z in zip(inp, rows, dual, strict=True):
        assert s.strip() == line(k, pd.pop(k))
        a, *b = z.strip().split('|')
        name, n = a.split()
        assert name == k and len(vs) == int(n)
        assert sorted(tuple(map(int, r.split())) for r in b) == (
            sorted(v[-1] for v in vs))
        yield k, arcs, vs
    assert not pd


def calibration():
    count = Counter()
    n = 0
    for k, a, v in maps('controls', corpus('controls')):
        n += 1
        count.update(r[0] for r in v)
    assert n == 27 and sum(count.values()) == 1290
    assert count[60]+count[120] == 881
    assert len(corpus('supp'))+n-1 == 3049
    for f in ['sym_control', 'reftest', 'spin', 'second', 'oref2',
              'lastcheck', 'alexall', 'refscan', 'recount']:
        t = (D/(f+'.log')).read_text().splitlines()
        assert t[-1] == 'RUN_DONE'
    assert 'validated 881' in (D/'spin.log').read_text()
    print('PASS calibration counts and execution receipts', count)


def core(pd):
    pending = {}
    count = Counter()
    no = 0
    check = data('delta.minors')
    z = maps('delta', pd)
    for (k, a, v), (u, rows) in zip(z, data('delta.s5.jsonl'),
                                    strict=True):
        assert k == u
        no += int(not v)
        for (order, lam, g), (word, r) in zip(v, rows, strict=True):
            assert tuple(word) == g and order == r[1] in (60, 120)
            h = lift(a, g)
            assert norm(h) == M[lam]
            t = r[0]
            count[t] += 1
            if lam:
                assert t == 'longitude' and r[2] == lam
            elif h != I:
                assert h == scale(I, -1)
                assert t == 'central' and tuple(r[2]) == h
            else:
                x, y, tag, q = next(check)
                assert (x, tuple(y), tag) == (k, g, t)
                assert normal(r[2], 257) == normal(q, 257)
                assert len(r[2]) == 4*(len(a)-1)+1
                if t == 'prime':
                    check4(g, r[2], r[3])
                else:
                    assert t in ('live', 'zero')
                    assert (t == 'zero') == (not any(r[2]))
                    pending[k, g] = order
    assert next(check, None) is None
    assert count == dict(longitude=11106, central=2823,
                         prime=3209, live=762, zero=7)
    assert no == 292 and len(pending) == 769
    assert len({k for k, g in pending}) == 685
    print('PASS first stage', count)
    return pending


def refine(pending, last=False):
    count = Counter()
    if last:
        source, verify = 'delta.spin', 'delta.lastchecks'
    else:
        source, verify = 'delta.refine.jsonl', 'delta.morechecks'
    checks = data(verify)
    live = {}
    for k, g, seq in data(source):
        h = k, tuple(g)
        order = pending.pop(h)
        if last:
            p, stage = seq[-1]
        else:
            stage = seq
            p = 5 if stage[-1][0][0] == 's' else 257
        tag, z = stage[-1]
        if z[0] == 'exclude':
            a, b, key, p2 = next(checks)
            assert (a, b, key) == (k, g, tag)
            assert normal(z[1], p) == normal(p2, p)
            check_more(g, tag, z, p)
            count[p, tag] += 1
        else:
            assert z[0] in ('pass', 'skip')
            live[h] = order
    assert not pending and next(checks, None) is None
    assert len(live) == (15 if last else 33)
    assert len({k for k, g in live}) == (7 if last else 24)
    print('PASS further exclusions', count)
    return live


def other():
    w.P = 257
    census = json.loads(Path('kit/unknown_census_11383.json')
                        .read_text())['rows']
    import string
    abc = string.digits+string.ascii_letters
    f = Path('kit/census_5590.jsonl')
    ids = {r['name'] for r in map(json.loads, open(f))}
    db = {r[0]: [[abc.index(c) for c in v] for v in r[-1]]
          for r in census if r[0] in ids and not r[4]}
    assert len(db) == 406
    total = Counter()
    x = data('rest.tetra.0.jsonl')
    y = data('rest.tetra.0.basis')
    for s, (k, d, m, rows), (l, r, basis) in zip(
            open(D/'rest.in'), x, y, strict=True):
        assert k == l and r == d and line(k, db.pop(k)) == s.strip()
        e, lifts = tetra(decode(s)[1])
        assert d == e and len(rows) == len(lifts) == (4**d-1)//3
        for (u, ok, poly, flag), (v, good, _) in zip(rows, lifts):
            assert u == v and ok == good
            if ok:
                assert w.obstruction(poly, 3) == flag
                total['prime'] += bool(flag)
            else:
                total['longitude'] += 1
        assert space(rows, (d+1)//2) == basis and basis is not None
        assert m == sum(ok and not f for u, ok, a, f in rows)
        total['lines'] += len(rows)
    assert not db
    assert total == dict(lines=591, prime=92, longitude=190)
    print('PASS companion rank test', total)


if __name__ == '__main__':
    table = sources()
    calibration()
    kept = refine(refine(core(table)), True)
    names = sorted({k for k, g in kept})
    fi = Counter((k, o) for (k, g), o in kept.items())
    assert [(fi[k, 60], fi[k, 120]) for k in names] == [
        (2, 0), (2, 0), (0, 1), (2, 0), (1, 3), (1, 2), (1, 0)]
    assert names == Path('survivors.txt').read_text().splitlines()
    pass
    other()
    print('No noncyclic quotient below order 168 for', 5184-len(names))
