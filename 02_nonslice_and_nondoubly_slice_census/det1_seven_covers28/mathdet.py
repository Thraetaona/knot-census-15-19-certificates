"""Ordinary Alexander and prime-power character equations."""
from collections import Counter
from cyclo import norm

def arcs(pd):
    n = len(pd)
    after = {r[2]: i for i, r in enumerate(pd)}
    assert len(after) == n
    lab = {}
    for j in range(4*n):
        x = 1 + j % (2*n)
        if x in after:
            a = after[x]
        if j >= 2*n:
            lab[x] = a
    rel = []
    for a, b, c, d in pd:
        assert c == a % (2*n)+1 and lab[b] == lab[d]
        i, j, k = lab[c], lab[b], lab[a]
        if d == b % (2*n)+1:
            i, k = k, i
        else:
            assert b == d % (2*n)+1
        rel.append((i, j, k))
    return rel


def equations(rel, m):
    n = len(rel)
    for i in range(n-1):
        yield {m*i+j: 1 for j in range(m)}
    for i, j, k in rel:
        for s in range(m):
            t = (s+1) % m
            row = {}
            for a, b, c in [(i,s,1),(j,t,1),(j,s,-1),(k,t,-1)]:
                if a != n-1:
                    h = m*a+b
                    row[h] = row.get(h, 0)+c
            yield row



def add(a, b, c=1):
    for key, v in b.items():
        w = a.get(key, 0)+c*v
        if w:
            a[key] = w
        else:
            a.pop(key, None)
    return a


def mul(x, y, p):
    z = Counter()
    for (t, i), a in x.items():
        for (u, j), b in y.items():
            z[t+u, (i+j) % p] += a*b
    return {k: v for k, v in z.items() if v}


def foxmat(rel, m, x):
    n = len(rel)-1
    rows = []
    for i, j, k in rel[:-1]:
        for s in range(m):
            row = {}
            a = (s+1) % m
            for col, t, z, v in (
                    (i*m+s, 0, 0, -1),
                    (j*m+s, 0, 0, 1),
                    (j*m+a, int(a == 0), x[i*m+s], -1),
                    (k*m+a, int(a == 0), x[j*m+s], 1)):
                if col < m*n:
                    add(row.setdefault(col, {}), {(t, z): v})
            rows.append({h: b for h, b in row.items() if b})
    return rows


def det(rows, p, verbose=False):
    cols = list(range(len(rows)))
    factor = {(0, 0): 1}
    while rows:
        sizes = Counter(j for r in rows for j in r)
        cand = ((len(r)*sizes[j], len(r)+sizes[j], i, j)
                for i, r in enumerate(rows) for j, v in r.items()
                if len(v) == 1 and abs(next(iter(v.values()))) == 1)
        best = min(cand, default=None)
        if best is None:
            break
        _, _, i, j = best
        top = rows.pop(i)
        pivot = top.pop(j)
        if (i+cols.index(j)) % 2:
            factor = {k: -v for k, v in factor.items()}
        cols.remove(j)
        factor = mul(factor, pivot, p)
        ((t, z), a), = pivot.items()
        inv = {(-t, (-z) % p): -a}
        for row in rows:
            if j not in row:
                continue
            h = mul(row.pop(j), inv, p)
            for col, v in top.items():
                w = add(row.setdefault(col, {}), mul(h, v, p))
                if not w:
                    del row[col]
    if verbose:
        print('res', len(rows), sum(len(r) for r in rows))
    if not rows:
        return factor
    assert len(rows) <= 17, len(rows)
    weights = {0: factor}
    for r in rows:
        out = {}
        for key, val in weights.items():
            for j, a in r.items():
                bit = 1 << cols.index(j)
                if not key & bit:
                    sign = (-1)**((key//bit).bit_count())
                    add(out.setdefault(key|bit, {}), mul(val,a,p), sign)
        weights = out
    return weights[(1 << len(cols))-1]



def bareiss(a):
    last, sign = 1, 1
    for k in range(len(a)-1):
        j = next(i for i in range(k, len(a)) if a[i][k])
        if j != k:
            sign *= -1
            a[k], a[j] = a[j], a[k]
        for row in a[k+1:]:
            for i in range(k+1, len(a)):
                z = a[k][k]*row[i]-a[k][i]*row[k]
                assert z % last == 0
                row[i] = z//last
        last = a[k][k]
    return sign*a[-1][-1]


def ordinary(pd):
    mat = foxmat(arcs(pd), 1, [0]*len(pd))
    result = det(mat, 2)
    assert all(j == 0 for i, j in result)
    start, end = min(result)[0], max(result)[0]
    f = [result.get((i, 0), 0) for i in range(start, end+1)]
    if f[-1] < 0:
        f = [-x for x in f]
    assert f == f[::-1] and abs(sum(f)) == 1
    assert abs(sum(f[::2])-sum(f[1::2])) == 1 and len(f) > 1
    halves = [[-1, -1, 1], [2, -2, -2, 1],
              [-2, -1, 2], [3, -1, -2, 1]]
    assert any(len(f) == 2*len(g)-1 and
               norm(2, [[x] for x in f], [[x] for x in g])
               for g in halves)
    return f


def order_of(f, m):
    a = [[0]*m for i in range(m)]
    for i, x in enumerate(f):
        for j in range(m):
            a[j][(j+i) % m] += x
    return abs(bareiss(a))
