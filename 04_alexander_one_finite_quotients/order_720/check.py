"""Run the exact field and tangent checks and the independent audit."""
from pathlib import Path
from hashlib import file_digest
from fractions import Fraction
import subprocess as sp
import os
import sys
import json

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
base = Path('facets/climb/icosa/eleven/boundary').resolve()
sys.path.extend([str(Path('facets').resolve()), str(base)])
from core import word
from plane import side, prod, I
from residue import tangent, compare, quotient
from localfields import place, irreducible
import quadratic
import exact


def read(path):
    with open(path) as f:
        return json.load(f)


def setup():
    for s in Path('SHA256SUMS').read_text().splitlines():
        h, k = s.split('  ', 1)
        with open(k, 'rb') as f:
            assert file_digest(f, 'sha256').hexdigest() == h
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', 'facets/check.py'], check=True)
    kit = base/'eight/six/seven/affine/base/kit'
    data = read(kit/'unknown_census_11383.json')
    pd = {r[0]: r[-1] for r in data['rows']}
    assert len(pd) == len(data['rows']) == 11382
    rows = read('facets/left.json')
    assert len(rows) == 22
    return pd, rows


def same(y, z):
    G = side(2)
    group = [(I, I)]
    seen = set(group)
    for a, b in group:
        for h, k in zip(y, z, strict=True):
            c = prod(G[h], a), prod(G[k], b)
            if c not in seen:
                group.append(c)
                seen.add(c)
            assert len(group) <= 720
    assert len(seen) == 720
    for col in zip(*group):
        assert sorted(col) == G


def semilinear(j, i, k, y, t):
    assert j in (2, 3)
    name = 'fixed.6750.2.0' if j == 2 else f'fixed.1490.3.{i}'
    form = 'sixform.0.json' if j == 2 else f'form.{i}.json'
    row = read(name)
    assert row[:5] == [j, i, k, y, t]
    f, w, r, data = row[5:]
    assert len(data) == len(t) == len(y)
    assert len(f)-1 == (16 if j == 2 else 4 if i < 8 else 3)
    irreducible(f)
    a, J, B, d, U = read(form)
    h, m = place(f, 3, a)
    assert h(d) == 2 and a % 3 == r % 3
    compare(y, w, list(map(m, data)), m(J), m(B), j)
    exact.verify(f, data, t, J, B, d)
    if i < 8:
        h, m = place(f, 5, 1 if j == 2 else 24)
        sel = (0, 1, 2 if j == 2 else 3)
        quotient(list(map(m, data)), U, sel)
    else:
        assert f == [1, -1, -1, 25] and not U
        q = data[0]
        g = [Fraction(0)]*5
        for x in range(36):
            a, b = q[x], q[x % 6*6+x//6]
            for u, r in enumerate(a[:-1]):
                for l, s in enumerate(b[:-1]):
                    g[u+l] += Fraction(r*s, a[-1]*b[-1])
        for _ in range(2):
            c = g.pop()/25
            for n in range(3):
                g[n-3] -= f[n]*c
        assert g == [-2, 2, 0]
        assert 2*Fraction(1, 25)-6 == Fraction(-148, 25)


def main():
    pd, rows = setup()
    rest = []
    cuts = []
    for j in (1, 2, 3):
        maps = [v for v in rows if v[0] == j]
        assert len(maps) == (10 if j == 3 else 6)
        dropped = 0
        for i, (_, k, y) in enumerate(maps):
            t = word(pd[k])[1]
            a, b = tangent(j, y, t)
            assert a == (2 if j == 1 else 1)
            assert b == (0 if i < [0, 4, 2, 10][j] else a)
            if not b:
                if j == 1:
                    q = read(f'clean.164.{i}.{1+i%2}')
                    assert q[:4] == [i, k, y, t]
                    quadratic.check(q)
                elif j == 2 and i == 1:
                    assert k == maps[0][1]
                    same(y, maps[0][2])
                else:
                    semilinear(j, i, k, y, t)
            if b or (j == 3 and i >= 8):
                rest.append(maps[i])
            else:
                dropped += 1
        cuts.append(dropped)
        print('Family', j, 'excluded', dropped, flush=True)
    assert cuts == [4, 2, 8]
    assert rest == read('remaining.json') and len(rest) == 8
    assert {k for j, k, y in rest} == {
        '18nh_01181370', '19nh_000122860',
        '19nh_000642184', '19nh_001064309'}
    pass
    print('PASS. 5180 of 5184 through order 720. Four unresolved.')


if __name__ == '__main__':
    main()
