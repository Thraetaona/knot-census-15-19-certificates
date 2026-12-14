"""Match every calibration entry to a saved orbit and arc system."""
from collections import Counter
from pathlib import Path
import json
from central import G
from symmetric import read


def verify(six):
    path = Path('base/out')
    # read() resolves the arc data relative to its module's D.
    import symmetric
    symmetric.D = path
    rows = {(k, g): a for k, a, vs in
            read(path/'controls.rep', 'controls')
            for deg, lam, g in vs if deg in (60, 120)}
    assert len(rows) == 881
    counts = Counter()
    action = list(map(six, G))
    for k, g, tests in map(json.loads, open('ribbon.mono')):
        a = rows.pop((k, tuple(g)))
        assert [t[0] for t in tests] == ['s', 'p']
        for key, dim, v, status in tests:
            if key == 's':
                d, p, sig, mat, primes = 5, 2, 1, G, [257, 7]
            else:
                d, p, sig, mat, primes = 6, 5, -1, action, [31]
            assert len(v) == len(a) and dim >= 0
            counts[key, bool(dim)] += 1
            for (h, s), i in zip(a, range(len(a))):
                assert len(v[i]) == d and sum(v[i]) % p == 0
                x, y = i, (i+1) % len(a)
                if s < 0:
                    x, y = y, x
                for t in range(d):
                    j = mat[g[h]].index(t)
                    r = mat[g[y]].index(t)
                    z = v[y][t]-v[h][t]+sig*(v[h][r]-v[x][j])
                    assert z % p == 0
            for q, result in zip(primes, status, strict=True):
                assert result in ('pass', 'skip')
                counts[q, result] += 1
    assert not rows
    assert counts['s', True] == 834 and counts['p', True] == 846
    for p, hit in [(257, 881), (7, 165), (31, 855)]:
        assert counts[p, 'pass'] == hit
        assert counts[p, 'skip'] == 881-hit
    print('PASS 881 ribbon-double controls and 1762 cocycles')
