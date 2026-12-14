"""Exact Laurent elimination in Z[C_q][t,t^-1]."""
from collections import Counter
from covers import arcs, cases, characters, reps
import json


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


def reduced(pd, m, p, x, verbose=False):
    w = det(foxmat(arcs(pd), m, x), p, verbose)
    assert w and min(i for i, j in w) >= 0
    rows = []
    for t in range(len(pd)):
        last = w.get((t, p-1), 0)
        rows.append([w.get((t, j), 0)-last for j in range(p-1)])
    assert max(i for i, j in w) < len(pd)
    while not any(rows[-1]):
        rows.pop()
    start = 0
    while not any(rows[0]):
        start += 1
        rows.pop(0)
    for _ in range(2):
        for j in range(1, len(rows)):
            rows[j] = [x+y for x, y in zip(rows[j], rows[j-1])]
        assert not any(rows.pop())
    return start, rows


def generate():
    for k, entry in json.load(open('seven.json')).items():
        pd = entry['pd']
        for m, p, order in cases(k):
            groups = characters(pd, m, p, order)
            for j, g in enumerate(groups):
                for v, count in reps(g, m, p):
                    t, poly = reduced(pd, m, p, v, True)
                    print(k, m, p, j, t, len(poly)-1, poly[0],
                          flush=True)
                    yield dict(k=k, m=m, p=p, order=order, group=j,
                               x=v, count=count, shift=t, poly=poly)


if __name__ == '__main__':
    json.dump(list(generate()), open('fox.json', 'w'))
