# A strict order bound of 504 for 5,177 proposed disk groups

For 5,177 of the 5,184 unit-Alexander entries, every finite
quotient of a homotopy-ribbon disk group of order strictly less
than 504 must be cyclic.  See seven/residual.txt for the seven
exceptions.  The new calculation also excludes a quotient A6 for
all but two entries, 19nh_000122860 and 19nh_000040559.

This constrains the exterior group of a proposed disk.  It does
not obstruct a disk with cyclic group, certify extension of a
surviving representation, or decide smooth sliceness.  In the
locally flat category every unit-Alexander knot has a disk with
cyclic group.  See seven/affine/base/PROOF.md for the source
and PROOF.md here for the bound.

## Offline verification

Use Python 3.11+ with assertions enabled and Node.js 18+ on PATH.

    python -B check.py

This includes the entire earlier proof in seven/.  The switch
--top-only omits nested runs after manifest verification if the
earlier package has already been audited.

## A6 orbits up to inner conjugation

| Stage | Removed | Left |
| --- | ---: | ---: |
| Nonconstant maps | 0 | 136760 |
| Image is proper in A6 | 37216 | 99544 |
| Preferred longitude | 75228 | 24316 |
| Central longitude modulo six | 19300 | 5016 |
| Degree-five norm at 521 | 4212 | 804 |
| Degree-four central lifts | 768 | 36 |
| Degree-nine norms | 14 | 22 |
| Target automorphisms | 6 | 16 |

The 16 survivors form four classes up to all automorphisms.
Twelve are on 19nh_000122860 and four on 19nh_000040559.  See
delta.ten and orbits.py.  Proper images do not establish an
A6 quotient.  The lower-order cases are covered separately.
Every arithmetic exclusion uses an explicit odd valuation of a
self-reciprocal irreducible.  Every used minor was computed twice.
The offline check compares the recorded polynomial coefficients
up to Laurent units and independently checks all 4,994 witnesses
in Python and Node.  It also checks the two enumeration ledgers,
the lifts and automorphisms.  It does not repeat the expensive
enumerations or Fox matrix reductions.

## Controls and skips

The 27 input halves are the same control set as in seven/.
Pulling nonconstant representations back along a standard
ribbon double gives 42,584 known extending classes.  There
were no false exclusions.  The first module at 521 and the
nine-dimensional one at 521 each had four skips.  Spin at 241
had none.  These full rows are in controls.sieve, controls.ten
and controls.spin.  The later allcal logs record 11 further
single-field passes over the same 42,584 inputs, including
coefficients that never supplied a final exclusion.  The logs
include counts and stream hashes, without full supplementary
polynomials.  Skips in dimension nine were four per field at
241, 601, 1201, 1801, 103 and 29, then 1,416 at 13 and 41,648
at 7.  Spin had none at 601, 1201 and 1801.  Skips never reject.

These are controls with specified extending representations.
The separate project calibration on 3,049 distinct ribbon
diagrams is described in tetra.zip.  We do not assume all
representations on ribbon knots extend and we do not treat these
27 halves as the entire collection of project controls.

## Reconstructing the compute stage on Linux

Use a fresh compute directory with the top-level .py, .cpp and
.in files, Python with python-flint and a C++20 compiler.  All
commands below run individual stages without parallel workers.
Use an empty output directory.  Fresh runs can differ in node
counts and in log text.  The two halves of the first enumeration
are in opposite orders.  delta.rep is a reconstruction of the
second enumeration, checked against both parts of the first.

    set -eu
    for a in g6 r6 word
    do
        g++ -std=c++20 -O3 "$a.cpp" -o "$a"
    done
    for p in 7 13 29 103 241 521 601 1201 1801
    do
        g++ -std=c++20 -O3 -DFIELD="$p" minor.cpp -o "m$p"
    done
    ./g6 <controls.in >controls.rep
    ./r6 <controls.in >controls.dual
    head -n 1184 delta.in | ./g6 >front.rep
    ./word <back.in >back.rep
    ./r6 <delta.in >deltaB.dual
    python3 -B assemble.py deltaB.dual >delta.rep
    python3 -B screen.py controls delta
    python3 -B second.py
    python3 -B spin.py controls delta
    python3 -B spinsecond.py
    python3 -B ten.py
    python3 -B orbits.py
    python3 -B -c 'import calibration as c
    for j in range(11): c.full(j)'

The last command prints the supplementary field summaries.
The archived machine-specific log names are unnecessary to
reproduce the mathematics.  The offline command above uses the
archived logs and requires no FLINT installation.
