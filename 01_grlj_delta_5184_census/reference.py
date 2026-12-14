"""Use the four output columns shared with Grlj's verification."""
from pathlib import Path
from csv import DictReader
from collections import Counter


def compare():
    expected = list(DictReader(Path('grlj.csv').open()))
    atlas = {r['name']: r for r in DictReader(
        Path('reference/atlas.tsv').open(), delimiter='\t')}
    assert len(atlas) == 139
    assert len(expected) == 276
    hits = set()
    tally = Counter()
    for v in expected:
        key, side = v['knot'], v['side']
        assert (key, side) not in hits
        hits.add((key, side))
        a = atlas[key]
        assert a['crossings'] == v['crossings']
        cols = [('r', 'sano_r'), ('gcd_e', 'gcd_e'),
                ('delta', 'delta'), ('rank_sq_w', 'rank_Sq2_V')]
        for x, y in cols:
            assert a[x+'_'+side] == v[y], (key, side, x, y)
        tally[v['delta']] += 1
    assert tally == {'0': 2, '1': 228, '2': 46}
    print('Matched 276 reference hands', dict(tally))
