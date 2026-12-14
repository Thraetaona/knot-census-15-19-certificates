# A conditional finite quotient bound below 660

For each of 5,184 unit-Alexander W4 diagrams we excluded every
epimorphism to PSL(2,8) from the group of a homotopy-ribbon disk
exterior.  Combining the earlier checks in six/ with ORDERS.md
gives the following consequence for 5,177 of these diagrams.

    If the knot bounds a smooth or locally flat disk with
    surjective boundary knot group map, all finite quotients
    of the disk exterior group of order below 660 are cyclic.

The seven exceptions to the combined claim are recorded in
six/seven/residual.txt.  This result neither requires nor
supplies such a disk or any noncyclic quotient.  It does not
obstruct an individual knot from being slice or ribbon.
The census is a frozen input, without a priority claim.  The
reserved diagram OS_18nh_601 is outside the target list.

## Evidence and controls

    Class tested                              Count
    All nonconstant inner classes              39483
    Excluded by zero-framing longitude         33930
    Remaining on 1464 knots                     5553
    Excluded by the dimension-eight test        4890
    Excluded additionally by dimension nine      593
    Excluded via field automorphism               70
    Left                                            0

The GPU iterated 30,539,814,822 assignments after fixing one
meridian by conjugacy, with propagation seed counts of three,
four and five on 1,039, 3,981 and 164 diagrams.  A separate
CPU routine found exactly the same classes.  Both polynomial
implementations agree on all 5,483 individual norm exclusions.

For each of the two representations calibration used 3,049
guaranteed extending cyclic maps on the control diagrams plus
13,306 nonconstant extending maps on standard ribbon doubles
from 27 input diagrams.  There were zero exclusions and zero
skips on these controls.  The three skips on targets in
dimension eight were carried into dimension nine.  We never
assume every map on a ribbon knot extends across its disk.

## Audit

Use Python 3.11+ with Node.js, leaving assertions on.

    python -B check.py

This reads SHA256SUMS, audits the nested result and calls the
independent check.js.  The optional --top-only skips nested
audits.  The local audit reconciles both lists, checks the
relations, canonical forms, longitudes, control records, both
coefficient transcripts, irreducibility, exact odd valuations,
avoidance of meridian factors and the orbit argument.  It does
not recompute the billions of trials or rebuild the matrix
pencils.  Passing controls retain tags without coefficients.

## Recomputing the new layer on Linux

Use a new directory containing just the top-level source
files, headers and the three .in files.  Install python-flint
(0.9.0 used), CUDA 12.8 and a C++20 compiler.  Use a single
visible A40 for the supplied guarded CUDA program.  Run with
all assertion checks enabled.  No device or cloud allocation
is managed by these programs.

    g++ -O3 -std=c++20 width.cpp -o width
    g++ -O3 -std=c++20 -march=native word.cpp -o word
    g++ -O3 -std=c++20 -DFIELD=337 minor.cpp -o m337
    nvcc -O3 -std=c++17 -arch=sm_86 gpu.cu -o gpu
    for a in controls delta
    do
      ./width < "$a.in" > "$a.plan"
      ./gpu < "$a.in" > "$a.gpu"
      ./word < "$a.in" > "$a.rep"
      python3 -B compare.py "$a"
      if test "$a" = controls
      then
        python3 -B pscreen.py 337 8 cal
        python3 -B pscreen.py 337 9 cal
      fi
    done
    python3 -B pscreen.py 337 8 delta
    python3 -B pscreen.py 337 9 delta delta.m8.337
    python3 -B second.py

Python writes the coefficient transcripts with exclusive
creation.  All permutations, relation indices and seeds use
zero-based labels internally.  Signed overpass numbers in the
.in files have absolute value one plus the overpass index.
See PROOF.md and the nested notes for the mathematical scope.
