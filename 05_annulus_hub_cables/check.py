"""Regenerate the diagrams and check both filtration bounds."""
from pathlib import Path
import gzip
import hashlib
import json
from diagram import cable, oriented, audit, serialize, width
from cert import load, verify
from cube import raw

D = Path(__file__).resolve().parent


def hashes():
    seen = set()
    for row in (D/'SHA256SUMS').read_text().splitlines():
        val, key = row.split('  ',1)
        f = (D/key).resolve()
        assert D in f.parents and key not in seen
        with f.open('rb') as src:
            assert hashlib.file_digest(src,'sha256').hexdigest()==val
        seen.add(key)
    return seen


def check_input(base, job, key):
    pd = base[job['base']]
    a = job['anchor']
    rows = cable(pd,a) if a else oriented(pd)
    sizes, signs = audit(rows)
    assert sizes == job['sizes'] and signs[0,1] == 0
    assert len(sizes) == (2 if a else 1)
    order = job['order']
    assert len(rows) == job['crossings']
    assert sorted(order) == list(range(len(rows)))
    assert max(width(rows,order)) == job['width']
    src = D/'input'/(key+'.in')
    assert serialize(rows,order) == src.read_bytes()
    return rows


def field(key, p, seen):
    name = 'data/'+key+'.'+str(p)
    for ext in ['.cert','.out.gz']:
        assert name+ext in seen
    r = json.loads((D/(name+'.cert')).read_bytes())
    assert r['p']==p and type(r['s']) is int
    with gzip.open(D/(name+'.out.gz')) as src:
        data = load(src,p)
    verify(data,r)
    return r['s']


def main():
    import sys
    quick = '--quick' in sys.argv[1:]
    assert __debug__
    seen = hashes()
    obj = json.loads((D/'cases.json').read_bytes())
    checks = direct = 0
    result = {}
    for key,job in obj['jobs'].items():
        if quick and job['extra'] != 120 and key != '16n144314_1_12_0':
            continue
        assert 'input/'+key+'.in' in seen
        rows = check_input(obj['base'],job,key)
        values = []
        for p in (2,3):
            s = field(key,p,seen)
            checks += 1
            if len(rows)<=11:
                assert raw(rows,p) == s
                direct += 1
            if job['extra']==120:
                expected = 2 if job['base']=='trefoil' else 0
                assert s == expected-bool(job['anchor'])
            else:
                result[job['base'],p] = s
            values.append(s)
        print(key,*values,flush=True)
    if quick:
        assert checks == 20 and direct == 10 and set(result.values()) == {-1}
    else:
        assert checks == 26 and direct == 10 and len(result) == 8
        assert set(result.values()) == {-1}
    print('PASS',checks,'fields,',direct,'raw cube calibrations')


if __name__ == '__main__':
    main()
