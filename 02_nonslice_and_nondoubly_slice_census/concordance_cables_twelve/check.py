"""Verify the two determinant transcripts and powered-root markers."""
import os
import sys
import json
import subprocess as sp
from pathlib import Path
from math import isqrt, gcd
from hashlib import sha256

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
Q = 294911
C = (Q*Q-Q+1)//3


def audit():
    for row in Path("SHA256SUMS").read_text().splitlines():
        h, name = row.split("  ", 1)
        assert sha256(Path(name).read_bytes()).hexdigest() == h
    assert all(Q % j for j in range(2, isqrt(Q)+1))
    assert 1 < 9601 < Q and pow(9601, 11, Q) == 1
    assert Q+1 == 2**15*3**2 and gcd(C, 6) == 1
    assert (Q**3+1) == 3*(Q+1)*C
    assert gcd(C, Q+1) == 1


def multiply(a, b, h):
    n = len(h)-1
    r = [0]*(2*n-1)
    for j, x in enumerate(a):
        if x:
            for k, y in enumerate(b):
                r[j+k] += x*y
    for j in range(n-2, -1, -1):
        v = r[n+j] % Q
        for k in range(n):
            r[k+j] -= v*h[k]
    return [x % Q for x in r[:n]]


def norm(h):
    assert h == h[::-1] and h[0] == 1 and len(h) in (5, 7, 9)
    assert all(0 <= x < Q for x in h)
    n = len(h)-1
    # Trace of 1, x, ..., x^(n-1) on the quotient by h.
    trace = [n]
    for k in range(1, n):
        z = sum(h[j]*trace[k-j] for j in range(1, k))
        trace.append((-k*h[k]-z) % Q)
    x = [0, 1]+[0]*(n-2)
    p = x
    for bit in bin(C)[3:]:
        p = multiply(p, p, h)
        if bit == "1":
            p = multiply(p, x, h)
    # Newton identities applied to the C-th powers of the roots.
    a = [1]
    s = [n]
    r = p
    for k in range(1, n+1):
        s.append(sum(t*u for t, u in zip(trace, r)) % Q)
        z = sum(a[j]*s[k-j] for j in range(k))
        a.append(-z*pow(k, -1, Q) % Q)
        r = multiply(p, r, h)
    assert a == a[::-1]
    return a


def moments(a, b):
    i, j = a
    x, y = b
    v = x, (y+j) % 11, (y-x+2*j-2*i) % 11, (-x-3*i) % 11
    ws = []
    for _ in range(66):
        ws.append(v)
        r, s, t, u = v
        v = s, t, u, (-r+2*s-3*t+2*u) % 11
    assert v == ws[0]
    assert len(set(ws)) == (66 if any(a) else 6)
    return min(ws)


def same(h, samples):
    n = len(samples)
    assert len(h) <= n and all(0 <= v < Q for v in samples)
    f = []
    for x in range(n):
        y = 0
        for u in reversed(h):
            y = (x*y+u) % Q
        f.append(y)
    i = next(j for j in range(n) if samples[j])
    for _ in range(n+1-len(h)):
        if f[i] and all((x*f[i]-y*samples[i]) % Q == 0
                        for x, y in zip(samples, f)):
            return
        f = [j*y % Q for j, y in enumerate(f)]
    raise ValueError((h, samples))


def divisible(h, u):
    a = b = 0
    for x in reversed(h):
        a, b = (x-b) % Q, (a+b*u) % Q
    return a == b == 0


def divisor_ledger(k, markers, table, long):
    if long:
        assert len(markers) == 2
    else:
        assert len(table[k]) == 20*len(markers)
    solo = 0
    for j, (i, u) in enumerate(markers):
        assert 0 <= u < Q and 0 <= i < len(table[k])
        assert pow(u*u-4, (Q-1)//2, Q) == Q-1
        if not long:
            assert i//20 == j
        hits = [b for b, h in enumerate(table[k]) if divisible(h, u)]
        assert hits == [i], (k, j, hits)
        deriv = [a*x for a, x in enumerate(table[k][i])][1:]
        assert not divisible(deriv, u)
        if not long and (solo or len(markers) == 1):
            continue
        absent = all(not divisible(h, u) for s, v in table.items()
                     if s != k for h in v)
        if long:
            assert absent
        solo += int(absent)
    if len(markers) > 1:
        assert solo > 0


def main():
    audit()
    if "--top-only" not in sys.argv:
        sp.run([sys.executable, "-B", "thick/check.py"], check=True)
    path = Path("thick/rankfive")
    arcs = dict(map(json.loads, open(path/"arcs.jsonl")))
    long = {k: (g, v) for k, g, v in map(
            json.loads, open("thick/run.11.30977"))}
    simple = dict(map(json.loads, open(path/"packets.jsonl")))
    fields = {6: {}, 66: {}}
    for m, k, pos, results, second in map(json.loads, open(
            "both.jsonl")):
        n = len(arcs[k])
        assert k not in fields[m] and len(results) == len(second)
        if m == 6:
            assert pos == -1 and len(results) == len(simple[k])*20
            tags = list(range(len(results)))
        else:
            gen, orig = long[k]
            assert len(results) == len(orig) == 240
            assert gen[pos] == [[1, 0], [0, 0]]
            tags = [moments(a, b) for a, b, *_ in orig]
            assert len(set(tags)) == len(tags)
        ords = {s: i for i, s in enumerate(sorted(tags))}
        polys = []
        for idx, h in enumerate(results):
            row = second[ords[tags[idx]]]
            assert len(row) == n
            same(h, row)
            polys.append(norm(h))
        fields[m][k] = polys
    assert set(fields[6]) == set(arcs) == set(simple)
    assert set(fields[66]) == set(long)
    tab = json.load(open("markers.json"))
    for m in (6, 66):
        marks = tab[str(m)]
        assert set(marks) == set(fields[m])
        for k, v in marks.items():
            divisor_ledger(k, v, fields[m], m == 66)
            if m == 66:
                rows = long[k][1]
                a, b = rows[v[0][0]][:2]
                c, d = rows[v[1][0]][:2]
                assert a == c and any(a)
                cross = a[0]*(b[1]-d[1])-a[1]*(b[0]-d[0])
                assert cross % 11
        print("PASS powered markers", m, sum(map(len, marks.values())),
              "orbits", sum(map(len, fields[m].values())), flush=True)
    pass


if __name__ == "__main__":
    main()
