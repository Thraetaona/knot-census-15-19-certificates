from pathlib import Path
import json
import sys
from arcs import line


def corpus(tag):
    if tag == 'supp':
        return json.load(open('kit/supp.json'))
    if tag == 'controls':
        d = json.load(open('kit/controls.json'))
        d['trefoil'] = [[1, 5, 2, 4], [3, 1, 4, 6], [5, 3, 6, 2]]
        return d
    assert tag == 'delta'
    c = json.load(open('kit/unknown_census_11383.json'))
    a = {x[0] for x in c['rows'] if x[4]}
    f = Path('kit/census_5590.jsonl')
    z = {json.loads(s)['name'] for s in f.read_text().splitlines()}
    names = (a & z)
    assert len(names) == 5184
    abc = '0123456789abcdefghijklmnopqrstuvwxyz'
    abc += 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
    return {r[0]: [[abc.index(c) for c in w] for w in r[-1]]
            for r in c['rows'] if r[0] in names}


if __name__ == '__main__':
    data = corpus(sys.argv[1])
    for k, pd in data.items():
        print(line(k, pd))
