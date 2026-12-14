"""PARI only proposes factors.  Verifiers multiply them."""
from cypari import pari
from itertools import combinations
from math import lcm, gcd
from fractions import Fraction
import json
from norm import check_norm


def factors(p, poly):
    code = ' + '.join('Polrev('+str(c)+',y)*x^'+str(i)
                      for i, c in enumerate(poly))
    f = pari('nffactor(polcyclo('+str(p)+',y),'+code+')')
    print(p, [int(a.poldegree()) for a in f[0]], flush=True)
    values = []
    for h, count in zip(f[0], f[1]):
        values += [h]*int(count)
    for n in range(1, len(values)+1):
        for choice in combinations(values, n):
            a = pari(1)
            for b in choice:
                a = a*b
            s = int(a.poldegree())
            if s*2+1 != len(poly):
                continue
            data = [[Fraction(str(
                a.polcoef(i).lift().polcoef(j)))
                for j in range(p-1)] for i in range(s+1)]
            d = lcm(*(x.denominator for r in data for x in r))
            g = [[int(x*d) for x in r] for r in data]
            if check_norm(poly, g):
                return g
    return None


pari.allocatemem(64 << 20, 512 << 20, silent=True)
records = json.load(open('fox.json'))
for r in records:
    p, f = r['p'], r['poly']
    if len(f) == 3 and f[0] == f[-1]:
        a = f[1][0]//(2*f[0][0])
        g = [[a]+[0]*(p-2), [1]+[0]*(p-2)]
        assert check_norm(f, g)
    else:
        g = factors(p, f)
    r['factor'] = g
    print(r['k'], r['group'], bool(g), flush=True)
json.dump(records, open('norms.json', 'w'))
