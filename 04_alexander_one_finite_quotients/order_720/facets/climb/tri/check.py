"""Replay the triple-cover extension obstruction."""
from hashlib import file_digest
from pathlib import Path
import json
import os
import subprocess as sp
import sys

from meas import calibrate, Probe, results, B, HERE

assert __debug__ and sys.dont_write_bytecode
os.chdir(HERE)
assert B == HERE.parent/'icosa/eleven/boundary'


def audit():
    for s in Path('SHA256SUMS').read_text().splitlines():
        key, path = s.split('  ', 1)
        with open(path, 'rb') as f:
            assert file_digest(f, 'sha256').hexdigest() == key


def main():
    audit()
    if '--top-only' not in sys.argv:
        sp.run([sys.executable, '-B', '../icosa/check.py'],
               check=True)
    start = json.load(open(B/'start.json'))
    old = list(map(json.loads, open(B/'values.jsonl')))
    survivors = [j for j, tag, k, w in old
                 if tag == 'a6' and not any(w.values())]
    assert survivors == list(range(21, 29))
    assert all(start[j][:2] == ['a6', '19nh_000122860']
               for j in survivors)
    obj = Probe()
    full = '--all' in sys.argv
    summary = calibrate(obj, full)
    log = Path('calibration.log').read_text().splitlines()
    assert 'PASS '+summary in log and 'RUN_DONE' in log
    other = Path('second.log').read_text().splitlines()
    assert 'PASS Node all '+summary in other and 'RUN_DONE' in other
    got = list(results(obj))
    assert got == list(zip(survivors, [2, 0, 1, 0, 2, 0, 1, 0]))
    assert ['VALUE %d %d' % r for r in got] == [
        s for s in log if s.startswith('VALUE ')]
    print('PASS Python', got, flush=True)
    cmd = ['node', '--single-threaded', '--max-old-space-size=335',
           'check.js']
    if full:
        cmd.append('--all')
    sp.run(cmd, check=True)


if __name__ == '__main__':
    main()
