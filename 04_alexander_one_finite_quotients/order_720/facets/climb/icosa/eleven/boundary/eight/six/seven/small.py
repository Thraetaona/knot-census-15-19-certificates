"""Small-order reduction to A5, S5 and the projective line."""
from itertools import permutations
from math import factorial
from group import G, M, det


def candidates():
    result = {}
    for n in range(2, 360):
        ps = [j for j in range(2, n+1) if n % j == 0 and
              all(j % i for i in range(2, j))]
        if n % 4 == 2 or len(ps) < 3:
            continue
        counts = {}
        for p in ps:
            a = n
            while not a % p:
                a //= p
            counts[p] = [r for r in range(1+p, a+1, p)
                         if not a % r and not factorial(r) % (2*n)]
        if all(counts.values()):
            result[n] = counts
    assert set(result) == {60, 105, 120, 132, 168, 180, 240,
                           252, 264, 280, 315, 336}
    # Normalizers centralizing a Sylow subgroup of prime order.
    for n, p, r in [(180, 5, 36), (240, 5, 16), (252, 7, 36),
                    (280, 5, 56), (315, 5, 21)]:
        from math import gcd
        assert r in result[n][p]
        assert n % (p*p) and gcd(n//(p*r), p-1) == 1
        if n == 180:
            assert result[n][p] == [6, r]
        else:
            assert result[n][p] == [r]
    assert result[264][11] == [12] and 55 % 22
    assert result[336][7] == [8] and 21 % 42
    assert result[168][7] == [8]


def compose(x, y):
    return tuple(x[i] for i in y)


def close(gens):
    seen = {G[0]}
    queue = [G[0]]
    while queue:
        p = queue.pop()
        for g in gens:
            t = compose(g, p)
            if t not in seen:
                seen.add(t)
                if len(seen) > 168:
                    return None
                queue.append(t)
    return frozenset(seen)


def sylow():
    a = tuple((i+1) % 7 for i in range(7))+(7,)
    b = tuple((2*i) % 7 for i in range(7))+(7,)
    h = frozenset(g for g, m in zip(G, M) if det(m) in (1, 2, 4))
    assert len(G) == 336 and len(h) == 168
    assert len(close([a, b])) == 21
    possible = set()
    for p in permutations(range(1, 7)):
        w = (7,)+p+(0,)
        if sum(x > y for i, x in enumerate(w)
               for y in w[i+1:]) % 2:
            continue
        if compose(w, b) not in (compose(b, w),
                                 compose(compose(b, b), w)):
            continue
        group = close([a, b, w])
        if group:
            assert len(group) == 168
            possible.add(group)
    assert len(possible) == 3
    normal = {}
    for u in possible:
        conj = [compose(compose(x, a),
                        tuple(x.index(t) for t in range(8)))
                for x in u]
        normal[u] = close(conj)
        assert normal[u] <= u
    assert {x for x in possible if normal[x] == x} == {h}
    assert sorted(map(len, normal.values())) == [56, 56, 168]


if __name__ == '__main__':
    candidates()
    sylow()
    print('PASS small orders and the action of order 168')
