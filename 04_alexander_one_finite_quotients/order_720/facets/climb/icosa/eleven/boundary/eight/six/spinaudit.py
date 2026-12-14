"""Check the supplied degree-four projective representations."""
from functools import lru_cache
from itertools import permutations
from pathlib import Path
from extension import G, M, pos
import json

U = range(4)
I = tuple(int(i == j) for i in U for j in U)
B = (0, 0, 0, 1, 0, 0, -1, 0, 0, 1, 0, 0, -1, 0, 0, 0)


def prod(x, y, p):
    return tuple(sum(x[4*i+k]*y[4*k+j] for k in U) % p
                 for i in U for j in U)


def opp(a, p):
    return tuple(-x % p for x in a)


def tr(a):
    return tuple(a[j*4+i] for i in U for j in U)


@lru_cache(maxsize=None)
def check(p):
    R = [tuple(x) for x in json.loads(
        Path('spin%d.json' % p).read_text())]
    assert len(R) == 360 and R[0] == I
    assert len(set(R+[opp(t, p) for t in R])) == 720
    assert prod(B, B, p) == opp(I, p)
    form = tuple(x % p for x in B)
    for v in R:
        assert len(v) == 16 and all(0 <= x < p for x in v)
        assert prod(tr(v), prod(B, v, p), p) == form
    generators = []
    for j in range(4):
        z = list(range(6))
        z[j:j+3] = j+1, j+2, j
        generators.append(pos[tuple(z)])
    todo = [0]
    seen = {0}
    for g in todo:
        for h in generators:
            k = M[g][h]
            z = prod(R[g], R[h], p)
            assert z == R[k] or z == opp(R[k], p)
            if k not in seen:
                seen.add(k)
                todo.append(k)
    assert len(seen) == len(G)
    return R


@lru_cache(maxsize=None)
def avoid(p, g):
    # Expand det(I-tR_g) by permutations, coefficients low first.
    t = check(p)[g]
    total = [0]*5
    for q in permutations(U):
        s = sum(x > y for k, x in enumerate(q) for y in q[k+1:])
        f = [(-1)**s]
        for i, j in enumerate(q):
            h = [0]*(len(f)+1)
            for k, u in enumerate(f):
                h[k] += (i == j)*u
                h[k+1] -= t[4*i+j]*u
            f = h
        total = [(a+b) % p for a, b in zip(total, f)]
    assert total[0] == total[4] == 1
    return total
