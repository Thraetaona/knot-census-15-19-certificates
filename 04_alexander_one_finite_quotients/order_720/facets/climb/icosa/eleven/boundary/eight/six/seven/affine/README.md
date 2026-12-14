# Affine extensions remove a seventh possible small quotient

For 5,178 of the 5,184 Alexander-trivial census entries in this
package, the group of a homotopy-ribbon disk exterior would have
only cyclic finite quotients of order strictly below 168.

The additional case is **19nh_058143533**.  The previous tests
left one A5 orbit on that diagram.  Two different affine extension
tests each exclude that orbit.  The six residual names are

    18nh_00014926
    18nh_00036377
    19nh_000040559
    19nh_000122860
    19nh_000642184
    19nh_001064309

The base directory is the preceding S5 study.  Its tables, scope,
previous counts, literature references and original replays are
included intact.  Fourteen orbits on the six names remain from
that stage after this update.  This is no claim of extension for
any of them.  A disk with cyclic exterior group evades every
nonabelian test here.  In particular the result does not obstruct
smooth sliceness or ribbonness of any Alexander-trivial knot.

## Offline proof replay

With Python 3.11+ and Node.js 18+, run `python -B check.py`.
Leave assertions on.  No numerical packages are needed.  After
the base study replays, the new Python and JavaScript programs
check the two modules, signed Wirtinger equations, projective
lines, longitudes, and all four simple determinant roots.  They
apply sparse equations to supplied witnesses.  They need no
determinant search.  PROOF.md explains the certificates.

The control ledger uses all 881 A5 and S5 orbits on the supplied
control knots, pulled back along the standard ribbon disks of their
doubles as in base/README.md.  For each coefficient module the run
used one nonprincipal cocycle when one existed, otherwise a
principal one.  No control was excluded.

| Arithmetic | Pass | Unresolved evaluation |
| --- | ---: | ---: |
| Signed 5 by 5, F257 | 881 | 0 |
| Signed 5 by 5, F7 | 165 | 716 |
| Paired 12 by 12, F31 | 855 | 26 |

The published replay checks the 1,762 input cocycles, their
binding to the orbits and the recorded outcomes.  It does not
redo the large control computations.  The complete second control
run was made after the search.  A six-class calibration for each
module preceded the search.  The full earlier project-certificate
calibration is described in base/README.md.

## Search receipts

affine.first lists zero-surgery cocycles.  Each row gives the
orbit index, knot, module name, characteristic, sign or scalar,
fixed-space dimension and a basis modulo principal cocycles.
affine.second records a test index, orbit index, dimension, whether
a subspace survived and the per-line witnesses.  The only two
negative rows are 0 and 2 for orbit 14.  Other entries are search
records and imply no extension.  roots.json contains the stand-alone
witnesses for the negative rows.  These use a different omitted
crossing and meridian from the numerical search.

For an optional reconstruction use Python with python-flint 0.9.0,
a fresh Linux scratch directory and the extracted tree in src.
This is a remote computation, distinct from the offline checks.

    set -eu
    mkdir out
    cp src/base/out/delta.in src/base/out/delta.rep out/
    cp src/base/out/delta.spin src/base/out/controls.in out/
    cp src/base/out/controls.rep out/
    export PYTHONPATH="$PWD/src/base"
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python3 -B src/deform.py
    python3 -B src/mono.py
    python3 -B src/inverse.py
    python3 -B src/caltest.py

The first successful prime witness may depend on factor order.
The checks certify the particular witnesses archived here.
