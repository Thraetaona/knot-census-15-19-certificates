"""Replay two independent affine-extension obstructions."""
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import json
import os
import subprocess
import sys

assert __debug__ and sys.dont_write_bytecode
os.chdir(Path(__file__).resolve().parent)
sys.path.insert(0, 'base')
import witness as w
from arith import power

G = list(permutations(range(5)))


def prod(a, b):
    return tuple(a[i] for i in b)


def invert(a):
    return tuple(a.index(i) for i in range(len(a)))


def powers(a):
    y = tuple(range(len(a)))
    s = []
    while y not in s:
        s.append(y)
        y = prod(y, a)
    return tuple(sorted(s))


H = sorted({powers(a) for a in G if len(powers(a)) == 5})
assert len(H) == 6


def six(a):
    def image(s):
        return tuple(sorted(prod(a, prod(u, invert(a))) for u in s))
    return tuple(H.index(image(s)) for s in H)


def constrain(z, p):
    # Sparse row operations on the crossing equations only.
    piv = {}
    for row in z:
        r = {i: x % p for i, x in enumerate(row) if x % p}
        while r:
            j = max(r)
            u = r[j]
            if j not in piv:
                c = pow(u, -1, p)
                piv[j] = {i: x*c % p for i, x in r.items()}
                break
            for i, v in piv[j].items():
                b = (r.get(i, 0)-v*u) % p
                if b:
                    r[i] = b
                else:
                    r.pop(i, None)
    return len(piv)


def relations(t):
    for i, h in enumerate(t):
        x, y = i, (i+1) % len(t)
        if h < 0:
            x, y = y, x
        yield x, abs(h)-1, y


def family(t, perms, p, sign, vals):
    n, d = len(t), len(perms[0])
    # All coordinates in the permutation module.  Impose sum zero.
    rel = []
    for i in range(n):
        r = [0]*(n*d)
        r[i*d:(i+1)*d] = [1]*d
        rel.append(r)
    for x, j, y in relations(t):
        assert prod(perms[j], perms[x]) == prod(perms[y], perms[j])
        for k in range(d):
            r = [0]*(n*d)
            r[y*d+k] += 1
            r[j*d+k] -= 1
            r[x*d+perms[j].index(k)] -= sign
            r[j*d+perms[y].index(k)] += sign
            rel.append(r)

    def verify(v):
        assert all(len(a) == d for a in v)
        u = [x for a in v for x in a]
        assert len(u) == n*d and all(0 <= x < p for x in u)
        for r in rel:
            assert sum(a*b for a, b in zip(u, r)) % p == 0
        return u

    cob = []
    for j in range(1, d):
        a = [int(i == j)-int(i == 0) for i in range(d)]
        block = [[(a[k]-sign*a[f.index(k)]) % p
                  for k in range(d)] for f in perms]
        cob.append(verify(block))
    b = constrain(cob, p)
    assert b == d-1
    h = n*d-constrain(rel, p)-b
    def longitude(v):
        z = [0]*d
        ids = list(range(d))
        for h in t:
            j = abs(h)-1
            g, y = perms[j], v[j]
            if h < 0:
                y = [-sign*y[g[i]] for i in ids]
                g = invert(g)
            z = [(y[i]+sign*z[g.index(i)]) % p for i in ids]
        # Left multiplication by the inverse of the writhe power.
        w = sum(1 if h > 0 else -1 for h in t)
        g, y = perms[0], v[0]
        if w > 0:
            y = [-sign*y[g[i]] for i in ids]
            g = invert(g)
        for _ in range(abs(w)):
            z = [(y[i]+sign*z[g.index(i)]) % p for i in ids]
        assert not any(z)
    values = [verify(v) for v in vals]
    for v in vals:
        longitude(v)
    assert h == (2 if p == 2 else 1)
    assert len(values) == (p**h-1)//(p-1)
    for i, v in enumerate(values):
        assert constrain(cob+[v], p) == b+1
        for u in values[:i]:
            assert constrain(cob+[u, v], p) == b+2
    print('PASS coefficient field', p, 'H1(X)', h, 'lines', len(vals))


def monomial(g, v, c, p):
    d = len(g)
    root = next(a for a in range(2, p) if pow(a, c, p) == 1)
    layers = 1 if c == 2 else 2
    return [(g.index(k)+(i ^ (layers-1))*d,
             pow(root, (-1)**i*v[k], p))
            for i in range(layers) for k in range(d)]


def times(a, b, p):
    return [(b[i][0], u*b[i][1] % p) for i, u in a]


def field(p, q, matrices):
    assert all(p % i for i in range(2, p))
    assert q[0] == q[-1] == 1 and q == q[::-1]
    w.P = p
    d = len(q)-1
    x = [0, 1]
    for j in range(1, d+1):
        x = power(x, p, q)
        if j == d:
            assert x == [0, 1]
        else:
            y = x+[0]*(max(0, 2-len(x)))
            y[1] = (y[1]-1) % p
            assert w.gcd(w.trim(y), q) == [1]
    mu = matrices[-1]
    unit = [(i, 1) for i in range(len(mu))]
    a = unit
    for j in range(1, 121):
        a = times(a, mu, p)
        if a == unit:
            break
    assert a == unit
    assert w.gcd([p-1]+[0]*(j-1)+[1], q) == [1]


def roots(t, m, p, q, proof):
    shift, v, b = proof
    d, r = len(m[0]), len(q)-1
    n = (len(t)-1)*d
    assert len(b) == len(v) == n and all(len(x) == n for x in b)
    assert 0 <= shift < n and any(v[shift])
    for row in [v]+b:
        for a in row:
            assert len(a) == r and all(0 <= x < p for x in a)

    def form(coefs, z):
        a = [0]*r
        for j, s in coefs:
            if j < n:
                for k, val in enumerate(z[j]):
                    a[k] += s*val
        return a

    def linear(a, b):
        return [((x+(b[k-1] if k else 0)-q[k]*b[-1]) % p)
                for k, x in enumerate(a)]

    zero = [0]*r
    for i, (x, j, y) in enumerate(relations(t)):
        assert times(m[j], m[x], p) == times(m[y], m[j], p)
        if not i:
            continue
        for k in range(d):
            col, u = m[j][k]
            col2, u2 = m[y][k]
            a = [(y*d+k, 1), (j*d+k, -1)]
            h = [(x*d+col, -u), (j*d+col2, u2)]
            dh = form(h, v)
            assert linear(form(a, v), dh) == zero
            a = [(l, s) for l, s in a if l != shift and l < n]
            h = [(l, s) for l, s in h if l != shift and l < n]
            sparse = {l for l, s in a+h}
            for ell in range(n):
                z = {l: b[l][ell] for l in sparse}
                w0 = linear(form(a, z), form(h, z))
                w1 = w.div(w.mul(dh, b[shift][ell]), q)[1]
                for l, value in enumerate(w1):
                    w0[l] = (w0[l]+value) % p
                assert w0 == [int(ell == (i-1)*d+k)]+[0]*(r-1)
    print('PASS simple root', p, q)


def main():
    for line in Path('SHA256SUMS').read_text().splitlines():
        digest, f = line.split('  ', 1)
        assert sha256(Path(f).read_bytes()).hexdigest() == digest
    subprocess.run([sys.executable, '-B', 'base/check.py'], check=True)
    import cal
    cal.verify(six)
    name, t, g, proofs = json.loads(Path('roots.json').read_bytes())
    assert name == '19nh_058143533' and len(t) == len(g) == 19
    path = Path('base/out')
    line = ' '.join(map(str, [name, len(t), *t]))
    assert line in (path/'delta.in').read_text().splitlines()
    live = [(k, a) for k, a, z in map(json.loads,
            open(path/'delta.spin')) if z[-1][1][-1][1][0] != 'exclude']
    assert [v for k, v in live if k == name] == [g]
    assert len(proofs) == 4
    for tag, c, sign, f in [(0, 2, 1, tuple), (2, 5, -1, six)]:
        perms = [f(G[i]) for i in g]
        rows = [x for x in proofs if x[0] == tag]
        family(t, perms, c, sign, [x[2] for x in rows])
        for key, indices, vals, p, q, proof in rows:
            m = [monomial(a, v, c, p) for a, v in zip(perms, vals)]
            field(p, q, m)
            roots(t, m, p, q, proof)
    pass
    assert len({k for k, a in live if k != name}) == 6
    print('PASS independent exclusions, 5178 / 5184')


if __name__ == '__main__':
    main()
