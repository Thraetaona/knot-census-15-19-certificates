"""Verify ranks, all six-step orbits and separating quadratics."""
import json
import sys
import os
from math import gcd, isqrt
from hashlib import sha256
from pathlib import Path
import subprocess as sp
from collections import Counter
from binding import decode, NAMES, ROOT, ordinary, wirtinger

assert __debug__ and sys.dont_write_bytecode
os.chdir(ROOT)
Q, W = 30977, 5678


def audit():
    for r in Path('SHA256SUMS').read_text().splitlines():
        h, f = r.split('  ', 1)
        assert sha256(Path(f).read_bytes()).hexdigest() == h
    assert sha256(Path('census.jsonl').read_bytes()).hexdigest() == (
        '7f6318d5cff5430d07edb65d890b82b353f4148f97180f28a3060f371275afc2')
    assert all(Q % i for i in range(2, isqrt(Q)+1))
    assert W != 1 and pow(W, 11, Q) == 1
    assert all((x*x-x+1) % 11 for x in range(11))


def read(f):
    rows = [json.loads(s) for s in open(f)]
    data = dict(rows)
    assert len(rows) == 12 and set(data) == set(NAMES)
    return data


def ranks(t, p):
    # p=0 means rational, using primitive integer echelon form.
    n = 2*len(t)
    pivots = {}
    for i, h in enumerate(t):
        x, y = i, (i+1) % len(t)
        j = abs(h)-1
        if h < 0:
            x, y = y, x
        a, b = [0]*n, [0]*n
        for r, s in [(y, 1), (j, -1)]:
            a[2*r] += s
            b[2*r+1] += s
        for r, s in [(x, -1), (j, 1)]:
            a[2*r+1] += s
            b[2*r] -= s
            b[2*r+1] += s
        for u in [a[2:], b[2:]]:
            while any(u):
                if p:
                    u = [x % p for x in u]
                    if not any(u):
                        break
                else:
                    d = gcd(*u)
                    u = [x//d for x in u]
                k = next(i for i, x in enumerate(u) if x)
                if k not in pivots:
                    pivots[k] = u
                    break
                v = pivots[k]
                u = [x*v[k]-y*u[k] for x, y in zip(u, v)]
    return n-2-len(pivots)


def verify_color(t, c):
    assert len(c) == len(t)*3
    assert all(0 <= x < 11 for x in c) and any(c)
    assert c[:3] == [0, 0, 0]
    a, b, z = c[::3], c[1::3], c[2::3]
    assert all((v-u-w) % 11 == 0 for u, v, w in zip(a, b, z))
    for i, h in enumerate(t):
        x, y, j = i, (i+1) % len(t), abs(h)-1
        if h < 0:
            x, y = y, x
        assert (a[y]-a[j]-b[x]+b[j]) % 11 == 0
        assert (b[y]-b[j]-z[x]+z[j]) % 11 == 0
    # Normalize a projective E-point using a reference u,Tu.
    x, y = next((v, w) for v, w in zip(a, b) if v or w)
    h = pow(x*(y-x)-y*y, -1, 11)
    point = tuple(((v*(y-x)-w*y)*h % 11, (w*x-v*y)*h % 11)
                  for v, w in zip(a, b))
    # Since the reference projection is E-linear, for this fixed
    # point it suffices to distinguish the six reference rotations.
    orbit = set()
    for _ in range(6):
        orbit.add((x, y))
        x, y = y, (y-x) % 11
    assert len(orbit) == 6
    return point, min(orbit)


def divisible(f, b):
    # Direct reduction modulo X^2+bX+1.
    x, y = 0, 0
    for a in reversed(f):
        x, y = (a-y) % Q, (x-b*y) % Q
    return x == y == 0


def test(k, t, lines, marks, receipt):
    d = ranks(t, 0)
    assert d in (2, 4) and ranks(t, 11) == d
    assert len(marks) == len(lines) == (11**d-1)//120
    pts = set()
    digest = sha256()
    polys = []
    for line in lines:
        assert len(line) == 20
        orbits = set()
        pt = None
        for c, f in line:
            digest.update((json.dumps([c, f], separators=(',', ':'))+
                           '\n').encode())
            key, orbit = verify_color(t, c)
            if pt is None:
                pt = key
            assert key == pt and orbit not in orbits
            orbits.add(orbit)
            assert len(f) == len(t) and all(0 <= x < Q for x in f)
            g = f[:]
            while g and not g[0]:
                g.pop(0)
            while g and not g[-1]:
                g.pop()
            assert len(g) in (5, 7, 9)
            assert g[0] == 1 and g == g[::-1]
            polys.append(g)
        assert pt not in pts
        pts.add(pt)
    for i, (j, b, _) in enumerate(marks):
        assert 0 <= j < 20 and 0 < b < Q
        assert pow(b*b-4, (Q-1)//2, Q) == Q-1
        only = [r for r, g in enumerate(polys) if divisible(g, b)]
        assert only == [20*i+j]
        g = polys[only[0]]
        derivative = [i*x for i, x in enumerate(g)][1:]
        assert not divisible(derivative, b)
    assert receipt.split() == [
        'PASS', k, str(d), str(11**d-1), digest.hexdigest()]
    print('PASS Python', k, d, len(polys), flush=True)
    return polys


def main():
    audit()
    arcs = read('arcs.jsonl')
    tests = read('packets.jsonl')
    marks = read('markers.jsonl')
    rows = Path('full.log').read_text().splitlines()
    assert len(rows) == 13 and rows[-1] == 'RUN_DONE'
    log = {r.split()[1]: r for r in rows[:-1]}
    polys = {}
    for k, pd in decode():
        t = wirtinger(pd)
        ordinary(t)
        assert arcs[k] == t
        polys[k] = test(k, t, tests[k], marks[k], log.pop(k))
    assert not log and sum(map(len, polys.values())) == 7500
    groups = Counter()
    for k, line in marks.items():
        b = line[0][1]
        if len(line) > 1:
            assert line[0][2]
            groups[k] += 1
        else:
            assert b in (4056, 16111)
            groups[b] += 1
        for name, other in marks.items():
            if k == name:
                continue
            if len(line) == 1 and (len(other) > 1 or b == other[0][1]):
                continue
            assert not any(divisible(f, b) for f in polys[name])
    assert len(groups) == 5 and groups[4056] == 5 and groups[16111] == 4
    print('PASS five groups', groups)
    pass
    if sys.argv[1:] == ['--full']:
        pass
    else:
        pass


if __name__ == '__main__':
    main()
