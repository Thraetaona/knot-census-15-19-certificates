# Four exceptions through order 720

On 5,180 of the 5,184 fixed unit-Alexander diagrams, every
finite quotient of order at most 720 of the fundamental group
of a homotopy-ribbon disk exterior is cyclic.  The disk exterior
is required to receive a surjection from the exterior of the
knot.  This result applies to smooth and locally flat disks in
the four-ball under that hypothesis.

The strict bound below 720 remains 5,182.  The two diagrams with
residual maps to S5 are 19nh_000642184 and 19nh_001064309.
There is no assertion of nonsliceness or existence of a disk.
In particular, a disk with cyclic group is compatible with the
result on every diagram.

The [order-720 audit](facets/README.md) left 22 maps on six
diagrams.  Fourteen are excluded here.  These are counts of
inner conjugacy classes, so kernels can repeat.

    Diagram             PGL(2,9)   S6      M10
    18nh_00014926          0        0       4 -> 0
    18nh_00036377          4 -> 0   0       4 -> 0
    18nh_01181370          2        0       0
    19nh_000122860         0        2 -> 0  2
    19nh_000642184         0        2       0
    19nh_001064309         0        2       0

The last two M10 maps on 19nh_000122860 force an infinite
linear image over a cubic field if they extend.  The proof of
that implication also explains why those maps remain open.
The eight residual vectors are in [remaining.json](remaining.json).

## Replay

Extract this archive to a short path, preserving subdirectories.
Use standard Python 3.11 or later and Node on PATH.  Run

    python -B check.py

This runs the earlier nested checks and the new Python and
Node checks.  The shorter command below runs just the new
checks and verifies the hashes of the included files.

    python -B check.py --top-only

The full replay includes the earlier calibration and enumeration
receipts, with the scope described in each nested README.
No GPU, algebra package or network connection is needed for
either replay.  In particular, the matrices here are checked
exactly.  Discovery by numerical lifting and lattice reduction
is unnecessary to verify the proof.

See [PROOF.md](PROOF.md) for the argument and data layout.
The exploration directory records the search calculations
and selected logs for provenance.  They depend on the earlier
research environment, including python-flint and sibling source
files, and are outside the portable verification path.  No
failed search in those files is used as an exclusion.  The
earlier control totals apply to the earlier tests only.
