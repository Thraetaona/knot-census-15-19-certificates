"""Two small permutation checks used in ORDERS.md."""
from itertools import permutations, product
from plane import prod, inverse, add, mul, act, I, group


def closure(gens):
    q = [I]
    H = {I}
    for x in q:
        for g in gens:
            y = prod(x, g)
            if y not in H:
                H.add(y)
                q.append(y)
                if len(H) > 720:
                    return H
    return H


def even(a):
    return sum(x > y for j, x in enumerate(a)
               for y in a[j+1:]) % 2 == 0


def lin(a, b):
    return tuple(add(mul(i % 3, a), mul(i//3, b))
                 for i in range(9))+(9,)


def conjoin(t, u):
    return prod(prod(t, u), inverse(t))


def check():
    gl = {lin(a, b) for a, b in product(range(1, 9), repeat=2)
          if a != b and a != mul(2, b)}
    assert len(gl) == 48
    u = act((0, 1, 1, 0), 0)
    simple = {g for g, (s, _) in group().items() if not s}
    assert len(simple) == 360 and u in simple
    assert sum(conjoin(g, u) in simple for g in gl) == 16
    # The translations fix 9 and act regularly elsewhere.
    a, b = [act((1, i, 0, 1), 0) for i in (1, 3)]
    assert len(closure([a, b])) == 9
    good = {x for x in gl if even(x)}
    assert len(good) == 24
    S = {g for g in good if prod(prod(g, g), prod(g, g)) == I}
    assert len(S) == 8 and closure(S) == S
    assert {g[1] for g in S} == set(range(1, 9))
    N = closure([a, b, *S])
    assert len(N) == 72
    count = 0
    for r in permutations(range(2, 9)):
        e = (9, 1, *r, 0)
        if not even(e):
            continue
        if any(conjoin(e, g) not in S for g in S):
            continue
        G = closure([a, b, *S, e])
        if len(G) > 720:
            continue
        assert len(G) == 720
        F = {conjoin(g, a) for g in G}
        V = closure(F)
        assert len(V) == 360
        count += 1
    assert count == 3
    print('ORDER', len(gl), len(good), len(S), count)


if __name__ == '__main__':
    check()
