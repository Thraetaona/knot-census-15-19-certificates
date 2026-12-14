# The final A5 orbit

On all 5,184 of the specified unit-Alexander diagrams, a smooth
or locally flat homotopy-ribbon disk exterior group has no A5
quotient.  Every finite quotient of order strictly below 120
must therefore be cyclic.  The inclusion of the boundary knot
exterior must induce a surjection on fundamental groups.

The following are the strict cyclic-quotient bounds proved here.

    5,181 diagrams covered in eleven/README.md       below 720
    19nh_000122860                                   below 360
    19nh_000642184 and 19nh_001064309                below 120

This leaves eight A6 classes on the first named diagram and
two S5 classes on each of the other two for the bound below
720.  A surviving class need not extend.  The conclusions
do not rule out cyclic disk groups, prove nonsliceness or
disprove ribbonness.  No priority claim is made.

The [proof](PROOF.md) uses an explicit copy of the binary
icosahedral group in SL(2,F19).  The last A5 coloring has a
simple norm prime t^2+1 in a cubic symmetric power.  This
argument is independent of any numerical lifting heuristic.

## Audit

Use Python 3.11 or later and Node.js 18 or later.

    python -B check.py

This verifies SHA256SUMS and includes the entire [previous
audit](eleven/README.md).  For the new layer alone use

    python -B check.py --top-only

The Python and Node audits recompute the decisive valuation
directly from the diagram's signed word and the image list.
They use different omissions, bases, coefficient rings and
multiplicity tests.  The new calculation also checks the
primary determinant receipt host.json.  The embedded audits
retain their individual scope statements.

The compute host tested 3,049 cyclic maps and 940 maps on
ribbon doubles, including 745 with projective image A5,
135 of order 12, 49 of order six and 11 of order ten.
All 3,989 passed with zero skips.  The doubled inputs use all
even-valued rows in the embedded base controls.rep.  Each
doubled map extends by projection to the original knotted arc
as explained in eleven/boundary/eight/PROOF.md.  The offline
checks verify the control inputs, signed relations, longitudes
and verdict records.  They do not repeat the control determinants.
These counts are maps and are separate from earlier screens.

To regenerate the primary control receipts in a fresh Linux
directory copy the top-level source files, images.json and
the eleven directory.  Use a C++20 compiler and python-flint
(0.9.0 used), with assertions enabled.

    g++ -O3 -std=c++20 -DFIELD=19 eleven/full.cpp -o m19
    python3 -B compute.py

The program writes controls.jsonl and host.json exclusively.
The captured host log is icosa2_4.log.  Inputs and code for
the proof are self-contained.
