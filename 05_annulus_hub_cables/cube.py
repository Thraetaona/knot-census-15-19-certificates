"""Raw enhanced states for a small independent filtration test."""
from itertools import combinations
from functools import cache
from diagram import prepare


def raw(rows, p):
    n = len(rows)
    assert n <= 11
    bits, colors = prepare(rows)
    neg = sum(bits)
    selected = sum(b << j for j,b in enumerate(bits))

    def states(level):
        return (sum(1 << j for j in s) for s in
                combinations(range(n),level+neg))

    @cache
    def circles(mask):
        parts = [1 << j for j in range(2*n)]
        for i, (r, _) in enumerate(rows):
            b = (mask >> i) & 1
            for j in [0,2]:
                x = r[j]
                y = r[j ^ (1+2*b)]
                u = parts[x] | parts[y]
                for k in range(2*n):
                    if u >> k & 1:
                        parts[k] = u
        return tuple(sorted(set(parts)))

    q = {}
    for state in states(0):
        r = circles(state)
        for i in range(1 << len(r)):
            q[state,i] = n-2*neg+len(r)-2*i.bit_count()

    def insert(row, key, a):
        x = (row.get(key,0)+a) % p
        if x:
            row[key] = x
        else:
            row.pop(key,None)

    def saddle(left, right, x):
        a = [i for i,t in enumerate(left) if t not in right]
        b = [i for i,t in enumerate(right) if t not in left]
        y = sum(((x >> left.index(t)) & 1) << j
                for j,t in enumerate(right) if t in left)
        if len(a) == 2:
            j, = b
            # Multiplication with X^2=X.
            z = any((x >> i) & 1 for i in a)
            yield y | (int(z) << j), 1
        else:
            i, = a
            j,k = b
            if x >> i & 1:
                yield y | (1 << j) | (1 << k), 1
            else:
                yield y | (1 << j), 1
                yield y | (1 << k), 1
                yield y, -1

    basis = {}

    def reduce(r):
        while r:
            key = min(r, key=lambda k:(q[k], k))
            if key not in basis:
                return key
            c = -r[key]
            for j, a in basis[key].items():
                insert(r,j,c*a)
        return None

    if neg:
        for s in states(-1):
            left = circles(s)
            for x in range(1 << len(left)):
                r = {}
                for i in range(n):
                    if s >> i & 1:
                        continue
                    t = s | (1 << i)
                    u = -1 if (s % (1 << i)).bit_count()%2 else 1
                    for y,a in saddle(left, circles(t), x):
                        insert(r,(t,y),a*u)
                key = reduce(r)
                if key is not None:
                    u = pow(r[key],-1,p)
                    basis[key] = {j:a*u%p for j,a in r.items()}
    cur = {0:1}
    for j,part in enumerate(circles(selected)):
        c, = {x for i,x in enumerate(colors) if part >> i & 1}
        nxt = {k | (1 << j):v*(1 if c else -1) % p
               for k,v in cur.items()}
        if not c:
            nxt.update(cur)
        cur = nxt
    orient = {(selected,x):k for x,k in cur.items()}
    key = reduce(orient)
    assert key is not None
    return q[key]+1
