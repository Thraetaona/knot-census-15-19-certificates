"""Recover a compatible projective subspace of the required rank."""
from itertools import combinations
import json
from pathlib import Path
import sys
from tetra import X


def space(rows, rank):
    if not rank:
        return []
    assert 1 <= rank <= 2

    def norm(v):
        b = next(x for x in v if x)
        row = X[[0, 1, 3, 2][b]]
        return tuple(row[j] for j in v)

    live = {}
    for s, ok, _, fail in rows:
        if ok and not fail:
            live[norm(tuple(map(int, s)))] = s
    if not live:
        return None
    if rank == 1:
        return [next(iter(live.values()))]
    for a, b in combinations(live, 2):
        def add(t):
            v = tuple(i ^ X[t][j] for i, j in zip(a, b))
            return norm(v)
        if all(add(t) in live for t in (1, 2, 3)):
            return [live[a], live[b]]
    return None


if __name__ == '__main__':
    for file in sys.argv[1:]:
        count = fail = 0
        dest = Path(file).with_suffix('.basis')
        with open(dest, 'w') as out:
            for line in open(file):
                k, d, m, rows = json.loads(line)
                assert len(rows) == (4**d-1)//3
                ans = space(rows, (d+1)//2)
                if ans is None:
                    print('NO SPACE', k, d, m)
                    fail += 1
                print(json.dumps([k, d, ans]), file=out)
                count += 1
        print(file, count, fail)
