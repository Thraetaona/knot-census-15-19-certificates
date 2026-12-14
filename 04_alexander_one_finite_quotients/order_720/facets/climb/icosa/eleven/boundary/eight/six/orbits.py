"""Map each surviving representation through target symmetries."""
import json
from collections import Counter, defaultdict
from extension import M


def transport(src, dst):
    # Simultaneously grow both images.  An equivariant bijection
    # respecting generators extends to every positive word.
    assert len(src) == len(dst)
    seen = {0: 0}
    used = {0}
    todo = [0]
    pairs = list(set(zip(src, dst)))
    while todo:
        x = todo.pop()
        y = seen[x]
        for s, t in pairs:
            u, v = M[x][s], M[y][t]
            if u in seen:
                if seen[u] != v:
                    return None
            elif v in used:
                return None
            else:
                used.add(v)
                seen[u] = v
                todo.append(u)
    assert len(seen) == len(used) == 360
    return tuple(seen[i] for i in range(360))


def classify(all_maps, live):
    final = []
    for k in sorted(live):
        for g in sorted(live[k]):
            orbit = [h for h in all_maps[k] if transport(g, h)]
            assert len(set(orbit)) == 4 and g in orbit
            if all(x in live[k] for x in orbit):
                final.append((k, g))
    return final


def check():
    live = defaultdict(set)
    total = defaultdict(set)
    for k, g, row in map(json.loads, open('delta.ten')):
        if row[-1][1][0] != 'prime':
            live[k].add(tuple(g))
    for k, terms in map(json.loads, open('delta.sieve')):
        if k in live:
            for g, u, z in terms:
                total[k].add(tuple(g))
    v = classify(total, live)
    print('LIVE', Counter(k for k, g in v))


if __name__ == '__main__':
    check()
