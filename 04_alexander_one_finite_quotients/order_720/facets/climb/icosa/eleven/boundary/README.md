# A zero-surgery test for extending finite representations

For 5,181 of the 5,184 specified unit-Alexander census
diagrams, every finite quotient of a homotopy-ribbon disk
exterior group of order strictly below 660 must be cyclic.
The three exceptions to the bound in this calculation are

    19nh_000122860
    19nh_000642184
    19nh_001064309

Below order 120 only the first remains exceptional.
A homotopy-ribbon disk here has surjective boundary knot
group map.  The result applies to smooth ribbon disks and
to locally flat disks under the stated surjectivity condition.
It places no restriction on a cyclic disk group.  It does
not show a knot is nonslice or nonribbon.

The [proof](PROOF.md) uses the fundamental class of zero
surgery, transferred group 3-cocycles and two compulsory
central lifts.  Twenty of the 33 earlier surviving classes
are excluded.  Four additional diagrams meet the bound,
beyond the 5,177 established in [eight](eight/README.md).

    18nh_00014926
    18nh_00036377
    19nh_000040559
    19nh_000057240

The embedded inputs, small quotient proofs and previous
tests are intact.  There is no claim of priority.

## Offline audit

On Python 3.11 or later with Node.js 18 or later, run

    python -B check.py

Keep assertions on.  This includes SHA256SUMS, the nested
replay, binding to the 33 earlier survivors, both central
factor sets, every small cocycle equation and all target
evaluations.  The option --top-only skips the older replay.
Python propagates region colors in traversal order, adds a
writhe correction and transfers using smallest representatives.
Node assigns them on a graph with a different initial value,
builds the corrected peripheral word by balanced merges and
uses largest representatives.  It also lifts meridians in
the opposite direction.  The two evaluations agree exactly.

## Data

Each start.json row gives a group label, a census name and
the meridian images in the earlier numbering.  The labels
s5, g7 and a6 use respectively the sorted permutations of
five points, sorted projective permutations of eight points
over F7 and sorted even permutations of six points.  For s5
an all-even assignment admits the additional a test below.
Numbering starts at zero.  The first two codes below use
subgroups of order five, the third a cyclic group of order
eight.  The last two use subgroups of order sixteen.

| Code | Target | Nonzero rows | Double controls |
| --- | --- | ---: | ---: |
| a | A5 | 7 | 940 |
| q | A6 | 4 | 42,584 |
| p | PGL(2,7) | 3 | 6,815 |
| s | double cover of S5 | 2 | 1,290 |
| v | double cover of A6 | 4 | 42,584 |

Each code also used 3,049 cyclic controls.  The total of
109,458 counts evaluations, with overlaps between tests.
There were no skips and no nonzero results on controls.
A cyclic representation extends by abelianization.  A
nonconstant map on a knot need not extend over a disk for
that knot.  Instead use the standard product disk of the
knot and its reversed mirror, with both halves colored by
projection to the original knotted arc.  The construction
is given in the nested proof.  The a control is used only
when all the meridians lie in A5.  All recorded nonconstant
classes, including proper images, were used when applicable.

Values in values.jsonl are residues for the indicated code,
indexed by start.json position.  The small subgroup list H
and cocycle table, last index varying fastest, are in
cocycles.json.  The strings of sign bits in extensions.json
are rows of the two central multiplication laws.  Each
lifted element has number twice its base index plus its bit.
The control replay checks all control stream hashes and
reruns fixed samples.  The heavy historical enumerations
are covered by the scope statements in the nested archives.

## Regeneration

For a full new-layer computation use a fresh Linux scratch
directory with the top-level .py files, calpd.json,
start.json and the embedded eight tree.  Do not copy the
three generated JSON files named below.  No special Python
packages are needed.

    python3 -B extension_tables.py
    python3 -B make.py
    python3 -B calibrate.py

The outputs are extensions.json, cocycles.json and
values.jsonl.  The first two are finite witnesses.
The last command reruns every control then the target
screen.  The archived numerical run and build logs record
the output hashes and control digests.  The hashes inside
run.log are computed on compact ASCII JSON records with
one LF each, in input order, containing the code, name,
meridian labels and residue.  Timings are incidental.
