# Small quotient restrictions for unit-Alexander knots

For 5,177 of the 5,184 unit-Alexander entries, every quotient
of a homotopy-ribbon disk group of order below 360 must be cyclic.
For 5,178 the same holds below 336.  The seven exceptions for
the first statement are in residual.txt.  A cyclic disk group
is possible in the locally flat category for every knot on this
list.  No smooth nonsliceness or nonribbonness follows.

Use Python 3.11+ and Node.js with assertions on.

    python -B check.py

This is an offline verification of exact inputs, two enumeration
transcripts, signed equations, closures, central lifts, norm
witnesses and small cohomology spaces.  The large Fox matrices
were calculated by two separate implementations remotely.  Here
we check their output polynomials up to units and verify each
witness.  The raw source and both receipts are included.

## Projective line over F7

| Stage | Classes excluded | Classes left |
| --- | ---: | ---: |
| Two complete enumerations, PGL conjugacy | 0 | 32623 |
| Preferred longitude | 24127 | 8496 |
| Lifted longitude | 3848 | 4648 |
| Natural lift over F7 | 2242 | 2406 |
| Standard seven-dimensional representation | 2025 | 381 |
| Further symmetric powers and standard tests | 361 | 20 |
| Induced eight-dimensional tests | 14 | 6 |
| Obligatory affine subspaces | 3 | 3 |

The last three are two on 18nh_00014926 and one on 19nh_000057240.
All have nonsquare determinant on a meridian and image order 336.
One of those knots had earlier A5 exceptions.  All prior stages
up to the bound of 168 are reproduced in affine/.  See PROOF.md.

The 27 half diagrams in controls.in give 6,815 nonconstant
projective orbits.  We pull back every coloring to the standard
ribbon disk of the double, as explained in affine/base.  Each
module family was calibrated on these extensions and had zero
exclusions.  Some pivots were unavailable, in particular six and
four at the two final affine checks.  No skipped case counts as
an exclusion.  The calibration does not require every test field
to have been used on every control.  The 3,049 prior project PDs
are documented separately in the tetrahedral archive.

## Remote recomputation

The following is for a fresh Linux compute directory with Python,
python-flint and a C++17 compiler.  Copy the top-level .py, .cpp
and .in files there.  No network or GPU is needed.  The programs
use exclusive creation for new results.  Checks on the archive
itself need only Python and Node.

    set -eu
    for a in g7 r7
    do
        g++ -std=c++17 -O3 "$a.cpp" -o "$a"
    done
    for p in 7 13 29 103 257 521 1019
    do
        g++ -std=c++17 -O3 -DFIELD="$p" minor.cpp -o "m$p"
    done
    for t in controls delta
    do
        ./g7 <"$t.in" >"$t.rep"
        ./r7 <"$t.in" >"$t.dual"
    done
    python3 -B test.py controls delta
    python3 -B extra.py control controls delta
    python3 -B recompute.py
    for i in 0 1 2 3 4 5 6
    do
        python3 -B induce.py "$i"
    done
    python3 -B again.py
    python3 -B tangent.py
    python3 -B phase.py
    python3 -B secondphase.py

The last two scripts check the binary and cubic affine systems.
tangent.py imports fano.py for supplementary modules.  The Fano
and simultaneous phase records are exploratory and make no part
of the exclusions.  The transcript timestamps and control pilot
order can differ in a fresh sequential execution.
