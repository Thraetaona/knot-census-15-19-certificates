"""Independently select the exact private-proxy census names."""
from collections import Counter
from pathlib import Path
from hashlib import sha256
import csv
import json


def verify():
    body = Path('crosswalk.tsv').read_bytes()
    hashes = Path('inputs.sha').read_text().splitlines()
    assert sha256(body).hexdigest()==hashes[2]
    cross = list(csv.DictReader(body.decode().splitlines(),
                                delimiter='\t'))
    assert len(cross)==len({r['knot'] for r in cross})==11383
    proxy = {r['knot']:r for r in cross if r['proxy']=='1'}
    assert len(proxy)==5590
    selected = {k for k,r in proxy.items() if r['alex']=='1'}
    db = json.load(open('all/knots.json'))
    assert len(selected)==5184 and selected==db.keys()
    counts = Counter()
    for k,v in db.items():
        r = proxy[k]
        assert v['alex']==r['det']==r['top_slice']=='1'
        assert v['to']==r['ribbon_to']
        counts[len(v['pd'])] += 1
    assert counts=={13:1,14:2,15:8,16:44,17:198,18:924,19:4007}
    assert list(db)==sorted(db,key=lambda k:(len(db[k]['pd']),k))
    tab = {r['name']:r for r in csv.DictReader(
        open('all/atlas.tsv'),delimiter='\t')}
    seen = set()
    for r in csv.DictReader(open('grlj.csv')):
        key,side = r['knot'],r['side']
        if key not in tab:
            continue
        seen.add((key,side))
        for a,b in [('r','sano_r'),('delta','delta'),
                    ('gcd_e','gcd_e'),('rank_sq_w','rank_Sq2_V')]:
            assert r[b]==tab[key][a+'_'+side]
    assert seen=={(k,s) for k,v in db.items() if len(v['pd'])<16
                  for s in ('K','mirror')}
    print('Matched proxy, crossing counts and',len(seen),
          'published overlapping hands')
