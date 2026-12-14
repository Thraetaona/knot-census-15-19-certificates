# Small finite quotients of proposed disk groups

Use Python 3.11 or later with Node.js.  From the extracted directory
run one command with assertions enabled.

    python -B check.py

The check is offline and read-only.  It runs the independent Node
permutation and central-lift checker too.  For the remote numerical
reconstruction see below.  Only records and source are distributed.

## Result

For 5,177 of the 5,184 Alexander-trivial entries of the open census,
a homotopy-ribbon disk group would have **no noncyclic finite quotient
of order below 168**.  PROOF.md gives the argument, including the
small-order group reduction and why the extension assumption matters.
LOCAL.md supplies the local homological parity proof.  No verified
smooth nonsliceness obstruction follows from these conditional
quotient restrictions.  No disk or nonabelian extension is claimed.

The exceptions below are the entire output of the last screen.
Counts measure classes up to simultaneous S5 conjugacy.  A row with
both counts zero is already covered by the main result.

| Census name | A5 remaining | S5 remaining |
| --- | ---: | ---: |
| 18nh_00014926 | 2 | 0 |
| 18nh_00036377 | 2 | 0 |
| 19nh_000040559 | 0 | 1 |
| 19nh_000122860 | 2 | 0 |
| 19nh_000642184 | 1 | 3 |
| 19nh_001064309 | 1 | 2 |
| 19nh_058143533 | 1 | 0 |

The exact diagram keys are listed in survivors.txt.  The color
vectors and the attempted tests, including skips, are in
out/delta.spin for the rows with no exclusion.  Zero polynomials
and skipped pencils count as unresolved.

## Counts

| Test in order | Classes removed | Classes remaining |
| --- | ---: | ---: |
| Nonconstant permutation maps enumerated | 0 | 17907 |
| Preferred longitude | 11106 | 6801 |
| Central lift | 2823 | 3978 |
| Standard 4-dimensional norm at 257 | 3209 | 769 |
| 5-dimensional norm at 257 | 603 | 166 |
| Exterior square at 257 | 88 | 78 |
| Four symmetric powers at 5 | 45 | 33 |
| Further permutation modules at 241 and 1801 | 18 | 15 |

Of the 5,184 inputs, 292 have no nonconstant S5 colors.  There are
685 diagram names left at the 769-class stage and 24 at the
33-class stage.  At the first norm stage 7 of the 769 classes had
zero minor.  Further tests use different representations.  Tests
stop as soon as one valid exclusion has been found for a class.

The 406 other assigned entries were also screened with the separate
binary tetrahedral test from LOCAL.md.  All had a subspace meeting
the dimension requirement.  Among 591 projective lines there were
190 longitude failures and 92 norm failures.  No obstruction was
obtained there.  The one separately assigned census knot is absent
from both searches.  The full source tables are included intact.

## What is checked

* kit/ contains the original census and W4 roster.  The program
  rebuilds the exact PDs and every signed Wirtinger equation.
  alexall.py used integer determinants at n different values for
  an ordinary Alexander minor of degree at most n-1.  The receipts
  in out/delta.alex are each the evaluations of a signed monomial.
* perm.cpp and recount.cpp use different complete enumeration
  algorithms.  Their orbit tables agree exactly.  check.js
  independently verifies the canonical representatives, image
  orders and relations, longitude and double cover.  central.py
  reconstructs the GL(2,5) lifts.
* At the first norm stage pencil.cpp did elimination over F257 and
  a Hessenberg determinant reconstruction.  second.py used another
  integral basis and deleted a different crossing and meridian.
  FLINT independently evaluated at degree bound plus one points
  and checked an extra point.  All 3,978 polynomials agree up to
  Laurent units, including the seven zeros.
* At the next stages refine.py and last.py used FLINT characteristic
  polynomials at an invertible point.  otherref.py and lastcheck.py
  independently recovered all 754 exclusion minors by interpolation
  with alternate bases and minors, or by the C++ elimination with
  symmetric tensors over F5.  Each polynomial agrees up to units.
  In particular, every exclusion after the first norm stage has a
  second numerical calculation.  Passes at these later stages need
  no arithmetic assumption for the negative quotient conclusion.
* The offline checker validates hashes, both orbit lists and
  peripheral tests, the evaluation receipts, all pairs of exclusion
  polynomials, every finite-field prime witness, and the final
  partition.  It uses neither a large matrix nor an appeal to a
  label such as "failed".  It does not redo the remote searches or
  recompute the large Fox matrices from scratch.
* The geometric calibration ledger is shared with tetra.zip
  (SHA-256 below).  That package replays 3,058 certificates for
  3,049 diagrams, including the supplied two-maxima controls,
  in two independent verifiers.  The ordinary norm passed on all
  3,049 and failed on the trefoil.  An arbitrary coloring on a
  ribbon knot can itself fail to extend.  For a guaranteed
  nonabelian control, use K connected-summed with its reversed
  mirror.  The standard ribbon disk is the product of a knotted
  arc with an interval.  Its exterior retracts to the tangle
  exterior.  Pulling back a coloring of the arc gives the doubled
  word used in symmetric.py.  None of the 1,290 doubled classes
  was excluded.  All 881 of orders 60 or 120 were checked by the
  additional tests, with no exclusion and with skips retained
  explicitly.  Only eight sample doubles were also used for the
  large tensor-product controls.  Tensor products supplied no
  exclusion.  See the raw logs in out/ for per-test pass and skip
  counts.  Assertions and independent controls are distinct from
  a proof that all software is error-free.

    aaffeb9c1d58c9cddc8ff788c2e6057ef4cb622fd56be2846403a7b8dd8fb434

## Full numerical reconstruction

Use a separate scratch copy of the source files and kit/, with
an empty out/ directory.  The remote calculations used C++17,
Python and python-flint 0.9.0 on one CPU per process.  The files
with .log suffix are execution receipts and include timing and
terminal completion markers.  To regenerate the mathematical
tables, run the following in a POSIX shell.

    set -eu
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    for x in perm recount pencil pencil5
    do
        g++ -std=c++17 -O3 "$x.cpp" -o "$x"
    done
    for t in controls supp delta
    do
        python3 -B prepare.py "$t" >"out/$t.in"
    done
    for t in controls delta
    do
        ./perm <"out/$t.in" >"out/$t.rep"
        ./recount <"out/$t.in" >"out/$t.dual"
    done
    python3 -B symmetric.py controls
    python3 -B refine.py check
    python3 -B last.py test
    python3 -B alexall.py
    python3 -B symmetric.py delta
    python3 -B second.py
    python3 -B refine.py scan
    python3 -B otherref.py
    python3 -B last.py scan
    python3 -B lastcheck.py

For the 406 complementary records use the supplied rest.in in the
scratch out/ directory.  check.py already binds it directly to the
census and W4.  Run the following for the separate rank test.

    python3 -B tetscan.py rest 0 1
    python3 -B planes.py out/rest.tetra.0.jsonl

The PD source SHA-256 is checked in check.py.  The ordered orbit
list is deterministic.  The ordering of factors returned by other
FLINT versions may change which valid witness is recorded.
