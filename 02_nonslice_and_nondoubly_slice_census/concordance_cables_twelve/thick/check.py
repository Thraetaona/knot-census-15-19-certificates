"""Reconcile both sets of 66-sheet polynomials, then check markers."""
from pathlib import Path
from hashlib import sha256
from itertools import product
from collections import Counter
import json
import os
import sys
import subprocess as sp

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
Q = 30977


def mul(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d) % 11, (a*d+b*c-b*d) % 11


def times(v, w):
    a, b = v
    c, d = w
    f = mul(a, d)
    g = mul(b, c)
    return mul(a, c), tuple((x+y) % 11 for x, y in zip(f, g))


T = (0, 10), (0, 10)
ONE = (1, 0), (0, 0)
ZERO = (0, 0), (0, 0)


def orbit(v):
    y = v
    for _ in range(66):
        yield y
        y = times(y, T)
        if y == v:
            break
    assert y == v


def moment(v):
    s = []
    for _ in range(4):
        s.append(v[1][0])
        v = times(v, T)
    return tuple(s)


def valid(t, gen):
    assert gen[0] == ZERO
    for i, r in enumerate(t):
        a, b = i, (i+1) % len(t)
        if r < 0:
            a, b = b, a
        h = abs(r)-1
        def flat(x):
            return x[0]+x[1]
        for x, y, s, u in zip(flat(times(T, gen[a])), flat(gen[b]),
                              flat(gen[h]), flat(times(T, gen[h]))):
            assert (x-y+s-u) % 11 == 0


def divisible(f, u):
    a = b = 0
    for v in reversed(f):
        a, b = (v-b) % Q, (a-u*b) % Q
    return a == b == 0


def match(h, samples):
    xs = range(len(samples))
    assert len(h) <= len(samples) and any(samples)
    ys = []
    for x in xs:
        v = 0
        for c in reversed(h):
            v = (x*v+c) % Q
        ys.append(v)
    i = next(i for i in xs if samples[i])
    assert ys[i]
    for _ in range(len(samples)-len(h)+1):
        if ys[i] and all((y*samples[i]-ys[i]*z) % Q == 0
                         for y, z in zip(ys, samples)):
            return
        ys = [x*y % Q for x, y in zip(xs, ys)]
    raise ValueError((h, samples))


def moments(t, pos, rows):
    assert len(rows) == 4
    assert all(len(v) == 4*len(t) for v in rows)
    def turn(z):
        a, b, c, d = z
        return b, c, d, (2*d-3*c+2*b-a) % 11
    block = []
    for v in rows:
        assert all(0 <= r < 11 for r in v)
        a = [v[i:i+4] for i in range(0, len(v), 4)]
        assert not any(a[0])
        for i, r in enumerate(t):
            h = abs(r)-1
            j, k = i, (i+1) % len(t)
            if r < 0:
                j, k = k, j
            rel = zip(a[h], turn(a[j]), a[k], turn(a[h]))
            assert all((x+y-z-u) % 11 == 0 for x, y, z, u in rel)
        block.append(a[pos])
    u = list(map(list, zip(*block)))
    for i in range(4):
        j = next(j for j in range(i, 4) if u[j][i])
        u[i], u[j] = u[j], u[i]
        for j in range(i+1, 4):
            u[j] = [(x*u[i][i]-y*u[j][i]) % 11
                    for x, y in zip(u[j], u[i])]


def verify(t, gen, packet, dual):
    gen = [(tuple(a), tuple(b)) for a, b in gen]
    pos, basis, records = dual
    assert len(t) == len(gen) and gen[pos] == ONE
    valid(t, gen)
    moments(t, pos, basis)
    samples = {tuple(k): v for k, v in records}
    assert len(samples) == len(records) == len(packet) == 240
    seen = set()
    count = Counter()
    for a, b, h, _ in packet:
        z = tuple(a), tuple(b)
        assert z != ZERO
        assert all(0 <= x < 11 for x in a+b)
        o = set(orbit(z))
        assert len(o) == (66 if any(a) else 6)
        assert not (seen & o)
        seen.update(o)
        count[len(o)] += 1
        key = min(map(moment, o))
        v = samples.pop(key)
        assert len(v) == len(t) and all(0 <= x < Q for x in v)
        assert h == h[::-1] and h[0] == 1
        assert all(0 <= x < Q for x in h)
        match(h, v)
    assert len(seen) == 11**4-1 and not samples
    assert count == {66: 220, 6: 20}


def main():
    for s in Path("SHA256SUMS").read_text().splitlines():
        h, name = s.split("  ", 1)
        assert sha256(Path(name).read_bytes()).hexdigest() == h
    if "--top-only" not in sys.argv:
        sp.run([sys.executable, "-B", "rankfive/check.py"], check=True)
    markers = json.load(open("separate.json"))
    base = dict(map(json.loads, open("rankfive/markers.jsonl")))
    assert {k for k in base if len(base[k]) == 1} == set(markers)
    arcs = dict(map(json.loads, open("rankfive/arcs.jsonl")))
    dual = {k: w for k, *w in map(json.loads, open("samples.jsonl"))}
    data = list(map(json.loads, open("run.11.30977")))
    assert len(dual) == len(data) == len(markers) == 9
    for k, gen, packet in data:
        verify(arcs[k], gen, packet, dual.pop(k))
        print("PASS both 66-sheet determinants", k, 240, flush=True)
    assert not dual
    for k, (j, u) in markers.items():
        assert pow(u*u-4, (Q-1)//2, Q) == Q-1
        hits = []
        for name, gen, packet in data:
            for i, (a, b, h, _) in enumerate(packet):
                if divisible(h, u):
                    hits.append((name, i))
                    assert any(a)
                    d = [v*x for v, x in enumerate(h)][1:]
                    assert not divisible(d, u)
        assert hits == [(k, j)]
    print("PASS nine unique simple markers", flush=True)
    pass


if __name__ == "__main__":
    main()
