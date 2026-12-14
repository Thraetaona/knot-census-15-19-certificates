"""Small-order arithmetic and the action on the ten Sylow groups."""
from itertools import combinations, permutations, product
from math import factorial
from extension import G

V = list(product(range(3), repeat=2))
e = tuple(range(10))


def counts():
    res = {}
    for n in range(360, 504):
        ps = [p for p in range(2, n+1) if n % p == 0 and
              all(p % j for j in range(2, p))]
        if n % 4 == 2 or len(ps) <= 2:
            continue
        z = {}
        for p in ps:
            a = n
            while a % p == 0:
                a //= p
            z[p] = [r for r in range(1+p, a+1, p)
                    if not a % r and not factorial(r) % (2*n)]
        if all(z.values()):
            res[n] = z
    assert set(res) == {360, 380, 396, 420, 480, 495}
    for n, p, r in [(360, 3, [10, 40]), (380, 19, [20]),
                    (396, 11, [12]), (420, 7, [15]),
                    (480, 5, [16, 96]), (495, 11, [45])]:
        assert res[n][p] == r
    assert res[480][3] == [10, 16, 40, 160]
    return res


def mul(a, b):
    return tuple(a[x] for x in b)


def inv(a):
    return tuple(a.index(i) for i in e)


def even(a):
    return sum(x > y for j, x in enumerate(a)
               for y in a[j+1:]) % 2 == 0


def generate(gens):
    h = {e}
    todo = [e]
    while todo:
        y = todo.pop()
        for x in gens:
            z = mul(x, y)
            if z in h:
                continue
            h.add(z)
            if len(h) > 360:
                return None
            todo.append(z)
    return frozenset(h)


def op(f):
    return tuple(V.index(f(x, y)) for x, y in V)+(9,)


a = op(lambda x, y: ((x+1) % 3, y))
b = op(lambda x, y: (x, (y+1) % 3))
c = op(lambda x, y: (-y % 3, x))


def objects():
    assert len(generate([a, b, c])) == 36
    d = inv(c)
    possible = set()
    for v in permutations(range(1, 9)):
        w = (9,)+v+(0,)
        if mul(w, c) not in (mul(c, w), mul(d, w)):
            continue
        if not even(w):
            continue
        h = generate([a, b, c, w])
        if h:
            assert len(h) == 360
            possible.add(h)
    return possible


def alt():
    u = frozenset(range(6))
    triples = [frozenset([0, *x]) for x in combinations(range(1, 6), 2)]

    def which(q):
        return triples.index(q if 0 in q else u-q)
    return frozenset(tuple(which(frozenset(g[i] for i in p))
                           for p in triples) for g in G)


def power(x, i):
    z = e
    for j in range(i):
        z = mul(x, z)
    return z


def canonical(h):
    assert len(h) == 360
    for u in h:
        if u[9] != 9 or u == e or power(u, 3) != e:
            continue
        for w in h:
            if w[9] != 9 or w[0] or power(w, 4) != e:
                continue
            v = mul(w, mul(u, inv(w)))
            if v in [u, inv(u)] or mul(u, v) != mul(v, u):
                continue
            t = tuple(mul(power(u, i), power(v, j))[0]
                      for i, j in V)+(9,)
            if len(set(t)) != 10:
                continue
            y = inv(t)
            z = frozenset(mul(y, mul(x, t)) for x in h)
            if all(g in z for g in [a, b, c]):
                yield z


def proof():
    counts()
    s = objects()
    assert s and s == set(canonical(alt()))
    print('PASS simple order 360 via ten points', len(s))


if __name__ == '__main__':
    proof()
