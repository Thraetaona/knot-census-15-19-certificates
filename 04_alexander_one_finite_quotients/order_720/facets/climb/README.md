# Completing A6 and PSL(2,11) on the W4 unit-Alexander inputs

For the 5,184 specified knots, neither A6 nor PSL(2,11) is a
quotient of the exterior group of any homotopy-ribbon disk.
This means a smooth or locally flat disk whose boundary knot
exterior surjects on fundamental groups onto the disk exterior.

For 5,182 diagrams, all finite quotients of such a disk group
of order strictly below 720 must be cyclic.  The two cases
still outside this bound here are 19nh_000642184 and
19nh_001064309.  The bound below 120 holds on both.  Two S5
classes on each remain unresolved in this calculation.

The new case reaching 720 is 19nh_000122860.  Four remaining
A6 maps and four remaining PSL(2,11) maps are excluded using
two exact characteristic-zero lifts.  A disk admitting one
of the specified maps would also admit a quotient already
excluded for that same boundary knot.

    Given image     Lift at     Reduce at     Forced image
    A6                3             7          PSL(2,7)
    PSL(2,11)        11             2          A5

The [proof](PROOF.md) explains why all kernel words survive
the change of characteristic.  A residual representation by
itself would not give this implication.  These conclusions
allow cyclic disk groups.  They do not prove nonsliceness,
nonribbonness or existence of any disk.  No priority claim
is made.

## Verification

Use Python 3.11+ with assertions enabled and Node.js 18+.

    python -B check.py

This verifies the manifest, runs the earlier finite-group
calculation through [icosa](icosa/README.md), runs the
[triple-cover check](tri/README.md) and checks the eight new
exclusions in Python and Node.  Both earlier layers use
the same copy of the boundary data.  The paths in the tri
replay have been adjusted accordingly.  The --top-only
option checks the new exact lifts without redoing those
nested calculations.  No network, compiler or computer
algebra package is needed.

Both new checks recover the crossing word directly from the
frozen census input, bind each representation to its earlier
entry, verify the exact formulas and both reductions, compute
all tangent and Jacobian ranks, and count the forced images.
Python computes with a four-element algebra basis.  Node uses
explicit two-by-two matrices over a quadratic algebra and a
different calculation of the infinitesimal relations.

## Record format

Each line of integral.jsonl or projective.jsonl is a JSON
array.  Its entries are the index in the source ledger,
census name, ordered meridian images, signed overpass word,
index of B, coefficients of the determinant polynomial in
ascending order, product trace v and coordinate table.  The
source ledgers are respectively

    icosa/eleven/boundary/start.json
    icosa/eleven/bars.jsonl

A triple [a,b,c] denotes (a+bD)/c for that file's determinant
D.  Coordinates are in order I,A,B,AB.  All indices start
at zero, except that overpasses in the signed crossing word
are one-based to retain their signs.  The tables are finite
witnesses.  No approximate solution or algebraic recognition
step is needed in the proof.
