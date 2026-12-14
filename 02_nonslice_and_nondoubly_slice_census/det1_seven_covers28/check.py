"""Python verifier.  This program uses the standard library only."""
from pathlib import Path
from hashlib import file_digest
import json
import csv
from classify import classify
from mathdet import arcs
import matrix
import cyclo


def manifest():
    seen=set()
    for line in Path('SHA256SUMS').read_text().splitlines():
        h,name=line.split('  ')
        assert name not in seen
        assert '..' not in Path(name).parts and not Path(name).is_absolute()
        seen.add(name)
        with open(name,'rb') as f:
            assert file_digest(f,'sha256').hexdigest()==h
    print('SHA256',len(seen),flush=True)


def replay(dev=False):
    db=json.load(open('seven.json'))
    records=json.load(open('certs.json'))
    lines,counts=classify(db,records)
    print(counts,flush=True)
    if dev:
        with open('atlas.tsv','w',newline='') as f:
            t=csv.writer(f,delimiter='\t',lineterminator='\n')
            t.writerows(lines)
        Path('summary.json').write_text(json.dumps(counts))
    with open('atlas.tsv') as f:
        assert list(csv.reader(f,delimiter='\t'))==lines
    assert json.load(open('summary.json'))==counts
    for j,r in enumerate(records):
        print(j,r['k'],r['m'],r['p'],flush=True)
        cyclo.verify(r)
        matrix.verify(arcs(db[r['k']]['pd']),r)
    print('Verified all orbits and norm decisions',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Use Python with assertions enabled')
    manifest()
    replay()
