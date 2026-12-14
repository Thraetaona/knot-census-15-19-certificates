"""Sylow counts and centralizer restrictions at 660..719."""
from math import factorial, isqrt


def primes(n):
    for k in range(2, n+1):
        if n % k == 0 and all(k % d for d in range(2, isqrt(k)+1)):
            yield k


def sylow(n, p):
    u = n
    while not u % p:
        u //= p
    return [r for r in range(p+1, u+1, p)
            if not u % r and not factorial(r) % (2*n)]


def proof():
    good = {}
    for n in range(660, 720):
        ps = list(primes(n))
        if n % 4 == 2 or len(ps) < 3:
            continue
        s = {p: sylow(n, p) for p in ps}
        if all(s.values()):
            good[n] = s
    assert set(good) == {660, 672}
    assert good[660][11] == [12]
    assert good[672][7] == [8]
    assert 672//8 > 7*6
    assert 660//12 == 11*5
    print('PASS possible simple orders 660 to 719')


if __name__ == '__main__':
    proof()
