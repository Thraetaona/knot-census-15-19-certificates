# All three order-720 groups on the unit-Alexander census

For **5,178 of the 5,184** specified diagrams, every quotient of
order at most 720 of the group of a homotopy-ribbon disk exterior
must be cyclic.  For this statement a homotopy-ribbon disk is a
smooth or locally flat disk whose knot exterior surjects on
fundamental groups onto the disk exterior.  See [PROOF.md](PROOF.md)
and [ORDERS.md](ORDERS.md) for the hypotheses and deduction.

The earlier strict bound below 720 still holds for 5,182.
The two smaller S5 cases remain open here.  No assertion of
nonsliceness or existence of a disk follows from this computation.

## What the two enumerations found

The columns are PGL(2,9), S6 and M10 respectively.  Maps count
inner conjugacy classes on the fixed input.  Only meridian
images outside the index-two subgroup need be enumerated.

    Stage                         1             2             3
    CUDA assignments    39600948600   95516888400  222752705400
    Nonconstant               22290         29570         25682
    Proper image                  0         17206             0
    Longitude nonzero         16598          7764          8526
    Central sign failure       2576          2088          8384
    Left after lifting         3116          2512          8772
    Left after degree nine      550           340          1174
    Left after Sylow tests      148            36           394
    Left after signed lift
      and all F9 tests           16            15            46
    Left after six-point
      and spin tests              6             6            10

The six residual diagrams are specified by the 22 vectors in
left.json, each written as [group number, knot, meridian indices].

    18nh_00014926     0  0  4
    18nh_00036377     4  0  4
    18nh_01181370     2  0  0
    19nh_000122860    0  2  2
    19nh_000642184    0  2  0
    19nh_001064309    0  2  0

## Controls and witnesses

The positive exclusion transcripts contain 12,336 pairs of
degree-nine minors, 913 pairs on tensor systems and 93 pairs on
six-point and spin systems.  Repeated detections are included.
The signed lift or its transfer excludes 26, 14 and 258 maps
from the respective Sylow survivor pools, overlapping the
tensor tests.

There are 3,049 cyclic controls per group and 634, 4,200 and
260 nonconstant doubled controls respectively.  Doubles fold
back across a reflected copy of a seed with its same colors.
They are specified maps, with the usual extension by folding.
These are repeated tests of control maps.  Do not interpret
the row counts as numbers of distinct ribbon knots.

Across 154,898 control Fox tests there were zero exclusions.
126 zero minors contribute no test.  All three Sylow control
sweeps per group had zero exclusions.  In the signed triple
control, 32 and 28 seed colorings did not lift on their seed
in the first two groups.  Those 60 were left unscored for that
test.  All 14,181 remaining lifted controls passed.  The signed
lift theorem uses the target Alexander hypothesis, which is
not required of the control seeds.

## Offline replay

From the extracted folder run

    python -B check.py

Use Python 3.11 or later and Node on PATH.  No third-party
Python modules, network, GPU or compilation are required.
The command verifies SHA256SUMS, replays the nested prior proof
in climb, then checks the new layer in both Python and Node.
Use --top-only to omit the nested replay when developing.
The nested census file and all previously sealed tests used
by the argument are included in this archive.

The direct replays check diagram words, seed closure, total
assignment counts and orbit multiplicities, CPU and GPU class
lists, every crossing and generated group order, both longitude
tests, the exclusion cocycles and transferred evaluations,
the signed triple computation, all paired positive determinant
polynomials up to Laurent units, factor witnesses, control
receipts and the exact final ledger.  The control logs for
degree nine and tensor systems contain counts and digests,
while sixstep.*.1 includes per-map test results.  The compact
replays check the logged counts and the supplied data.  They
do not re-enumerate billions of assignments or recompute the
large Fox determinants.  Completeness of the computation relies
on the two full enumerators and dual determinant calculations.

## Full regeneration of the new layer

The heavy Linux programs were run on an allocated NVIDIA A40,
with CUDA 12.8, g++ with C++20 support, Python 3.12 and
python-flint 0.9.0.  Keep assertions enabled.  The recorded
runs were made in stages.  The following optional script collects
their commands in a new temporary directory.  It requires a
single assigned A40 selected via CUDA_VISIBLE_DEVICES.
Use it on an appropriately resourced compute host.

    bash regenerate.sh

This is provided as a recipe for the staged runs.  An additional
single, end-to-end invocation of this recipe was not part of
the offline replay.  The script compares regenerated transcripts
with the supplied files.  Differences in library version, sort
order or factor selection can require mathematical comparison
instead of byte identity.  File paths in production sources
have been made relative to this archive where necessary.

