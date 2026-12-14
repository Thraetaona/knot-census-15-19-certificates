"""Offline checks of all finite-group ledgers.  No Fox matrices."""
import json
import os
import subprocess as sp
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
sys.path.append('affine/base')
from group import M, G, I, det, lift, norm
from parser import read, double
import arithmetic as ar
import subspace as sub
import small

base = Path('affine/base/out')
w = ar.w
primes = [7, 13, 29, 103, 257, 521, 1019]
modules = [(13, 2), (13, 3), (13, 6), (103, 2),
           (103, 3), (103, 6), (521, 2)]


def loads(path):
    with open(path) as f:
        yield from map(json.loads, f)


def dual(tag):
    path = tag+'.in'
    assert Path(path).read_bytes() == (base/path).read_bytes()
    f = read(tag+'.rep', tag)
    with open(tag+'.dual') as h:
        for (k, a, items), line in zip(f, h, strict=True):
            z, *g = line.strip().split(' | ')
            name, n = z.split()
            assert k == name and int(n) == len(g) == len(items)
            u = [tuple(map(int, v.split())) for v in g]
            assert sorted(u) == sorted(v for _, _, v in items)
            yield k, a, items


def verifyrow(g, r, again):
    p, d, prime, v = r
    assert p in primes
    w.P = p
    if p == 7:
        assert d in range(2, 8)
        avoid = ar.char(g[0], d-1)
        gamma = pow(det(M[g[0]]), 1-d, 7)
    else:
        assert d == 7
        a = sub.weighted(G[g[0]], [1]*8, p)
        avoid = w.exact(a, [1, p-1])
        gamma = 1
    sub.factor(v, prime, p, avoid, again, gamma)


def stage():
    again = {(k, tuple(g), p, d): v for k, g, p, d, v
             in loads('independent.rows')}
    assert len(again) == 4628
    extra = {(k, tuple(g)): v for k, g, v in loads('delta.more')}
    assert len(extra) == 381
    count = Counter()
    keep = {}
    for inp, data in zip(dual('delta'), loads('delta.sieve'),
                         strict=True):
        k, a, items = inp
        j, rows = data
        assert k == j
        count['knots'] += 1
        for orig, row in zip(items, rows, strict=True):
            order, lam, g = orig
            assert order in [168, 336]
            v, r = row
            assert g == tuple(v)
            color, l = lift(a, g)
            assert norm(l) == M[lam]
            count[r[0]] += 1
            if l != I:
                lab = 'longitude' if lam else 'central'
                assert r == [lab, list(l)]
                continue
            assert r[0] in ('binary', 'space', 'live')
            if r[0] == 'live':
                assert all(z[2][0] in ('pass', 'skip') for z in r[1:])
                tests = extra.pop((k, g))
                if tests[-1][2][0] != 'prime':
                    assert all(z[2][0] in ('pass', 'skip')
                               for z in tests)
                    keep[k, g] = a
                    continue
                last = tests[-1]
            else:
                last = r[-1]
                assert last[:2] == ([7, 2] if r[0] == 'binary'
                                    else [521, 7])
            p, d = last[:2]
            verifyrow(g, last, again.pop((k, g, p, d)))
    assert not extra and not again and len(keep) == 20
    assert count == dict(knots=5184, longitude=24127, central=3848,
                         binary=2242, space=2025, live=381)
    print('PASS projective', count, flush=True)
    return keep


def character(p, e):
    assert (p, e) in modules
    a = min(i for i in range(2, p) if pow(i, e, p) == 1 and
            all(pow(i, j, p) != 1 for j in range(1, e)))
    z = {pow(3, r, 7): pow(a, r, p) for r in range(6)}
    assert len(z) == 6
    return z


def induced(keep):
    again = {(k, tuple(g), p, e): v for k, g, p, e, v
             in loads('secondind.rows')}
    assert len(again) == 43
    bad = set()
    for p, e in modules:
        fn = f'delta.ind.{p}.{e}'
        seen = set()
        for k, v, row in loads(fn):
            g = tuple(v)
            assert (k, g) not in seen
            seen.add((k, g))
            assert row[:2] == [p, e]
            x, prime, poly = row[2:]
            a, b, c, d = m = M[g[0]]
            chi = character(p, e)
            assert x == chi[det(m)]
            if prime[0] != 'prime':
                assert prime[0] in ('pass', 'skip')
                continue
            a1 = []
            for t, u in [(i, 1) for i in range(7)]+[(1, 0)]:
                r = (c*t+d*u) % 7 or (a*t+b*u) % 7
                a1.append(chi[r])
            avoid = sub.weighted(G[g[0]], a1, p)
            second = again.pop((k, g, p, e))
            sub.factor(poly, prime, p, avoid, second, pow(x, -1, p))
            bad.add((k, g))
        assert seen == set(keep)
    assert len(bad) == 14 and not again
    return {k: v for k, v in keep.items() if k not in bad}


def phase(keep):
    idx, basis = {}, {}
    for i, k, v, mod, p, sig, h, z in loads('tangent.rows'):
        if mod == 's' and (p, sig) in ((2, 1), (3, -1)):
            g = tuple(v)
            assert h == 0 and (k, g) in keep
            idx[i] = k, g
            assert (k, g, p) not in basis
            basis[k, g, p] = keep[k, g], z
    keys = [idx[i] for i in range(6)]
    assert len(basis) == 12 and set(keys) == set(keep)
    x = sub.test(keys, 2, basis)
    y = sub.test(keys, 3, basis)
    assert sub.flat(set(x[keys[5]]), 2)
    assert len(y[keys[5]]) == 2
    assert len({k for k, g in keys[:4]}) == 1
    assert keys[0][0] == '18nh_00014926'
    assert keys[4][0] == '18nh_01181370'
    assert keys[5][0] == '19nh_000057240'
    return {keys[i] for i in [2, 3, 5]}
def controls():
    physical = []
    for entry, row in zip(dual('controls'), loads('controls.sieve'),
                          strict=True):
        k, a, items = entry
        assert row[0] == k
        for old, trial in zip(items, row[1], strict=True):
            g = old[2]
            assert g == tuple(trial[0]) and trial[1][0] == 'live'
            assert all(r[2][0] in ('skip', 'pass')
                       for r in trial[1][1:])
            b, y = double(a, g)
            assert lift(b, y)[1] == I
            physical.append((k, g))
    assert len(physical) == len(set(physical)) == 6815
    for name in ['controls.more']+[
            f'controls.ind.{p}.{e}' for p, e in modules]:
        for key, (k, g, t) in zip(physical, loads(name), strict=True):
            assert key == (k, tuple(g))
            if name.endswith('more'):
                assert len(t) == 10
                assert all(v[2][0] in ('skip', 'pass') for v in t)
            else:
                assert t[3][0] in ('skip', 'pass')
    for p in [2, 3]:
        count = Counter()
        name = f'phase.controls.{p}'
        for key, item in zip(physical, loads(name), strict=True):
            k, g, nonzero, v, ts = item
            assert key == (k, tuple(g))
            assert len(v) == len(g)
            assert all(len(x) == 8 and sum(x) % p == 0 for x in v)
            label = ts[-1][1][0]
            assert label in ('pass', 'skip')
            count[label] += 1
        assert count['skip'] == (6 if p == 2 else 4)
    print('PASS 6815 doubled controls')


def main():
    for line in Path('SHA256SUMS').read_text().splitlines():
        h, name = line.split('  ')
        assert sha256(Path(name).read_bytes()).hexdigest() == h
    sp.run([sys.executable, '-B', 'check.py'], cwd='affine',
           check=True)
    small.candidates()
    small.sylow()
    controls()
    residue = phase(induced(stage()))
    small5 = set((base.parent/'survivors.txt').read_text().split())
    small5.remove('19nh_058143533')
    per = {k for k, g in residue}
    assert len(small5) == 6 and len(small5 | per) == 7
    assert all(det(M[g[0]]) not in (1, 2, 4) for k, g in residue)
    assert set(Path('residual.txt').read_text().split()) == small5 | per
    pass
    print('PASS under 336', 5184-len(small5))
    print('PASS under 360', 5184-len(small5 | per))


if __name__ == '__main__':
    main()
