# Finite quotients through order 719

For 5,181 of the 5,184 unit-Alexander diagrams in this census,
any homotopy-ribbon disk exterior group has only cyclic finite
quotients of order strictly below 720.  The three
diagrams outside this bound here are

    19nh_000122860
    19nh_000642184
    19nh_001064309

For the latter two the previous bound below 120 still applies.
The new PSL(2,11) test excludes that group as a quotient on all
but the first diagram, where four maps remain unresolved.

A disk may be smooth or locally flat.  Its knot exterior must
surject onto the disk exterior on fundamental groups.  Smooth
ribbon disks satisfy this condition.  The result allows cyclic
disk groups and makes no assertion of nonsliceness, failure of
ribbonness, existence of a disk, or priority.

Read [the proof](PROOF.md), [the group orders](ORDERS.md),
[the specialization argument](RIGID.md) and the intact
[previous level](boundary/README.md).

## Exact counts

The CUDA and independent CPU ledgers agree on 103,430
nonconstant classes up to inner conjugacy.  The GPU evaluated
184,717,349,766 seed assignments on the 5,184 diagrams.
There are 37,216 proper images of order 60.  The 66,214
surjections split as follows.

    Nontrivial longitude in PSL(2,11)           54,840
    Nontrivial lifted longitude in SL(2,11)      5,112
    Odd self-reciprocal valuations               6,238
    Nonzero transferred cocycle                     12
    Forced specialization from 11 to 5               8
    Unresolved                                       4

For each stage below, a missing determinant is retained for
later tests.  The last column includes skips.

    dimension   field    excluded    skip    remaining
        2          11       3088        2       3174
        3          11       2290       10        884
        4          11        538        2        346
        5          11        236        4        110
        6          11         52        0         58
        7          11         24        0         34
        8          11          8        0         26
       11         241          2        0         24
       12         241          0        0         24

Each of the nine stages was run on all 29,683 known extending
controls.  These comprise 3,049 cyclic maps and 26,634 doubles
of nonconstant maps on 27 source diagrams (1,980,764,869 GPU
seed assignments).  The extension argument is in the controls
section of boundary/eight/PROOF.md.  All stages passed, with
zero skips.  The separate transfer replay on the compute host
gave zero on all 29,683 controls.  The sample size counts
maps, not distinct knots or independent observations.  No
assumption is made that arbitrary maps on a ribbon knot extend.

## Offline audit

Use Python 3.11 or later, Node.js 18 or later and assertions on.

    python -B check.py

This verifies SHA256SUMS, runs the embedded replay and calls
the independent Node checks.  The option --top-only skips the
embedded replay.  The new checks bind the inputs, reconcile
the ledgers, check the solution tuples, generated subgroup
orders, seed closures, orbit counts, peripheral words, signs,
invariant forms and control records.  They check every claimed
odd-prime witness against both determinant transcripts, all 24
target cocycle evaluations and all eight exact specializations.
The transfer control stream is checked by digest and fixed
sample.  The full host receipt is ebars_4.log.

The local audit compares the two exhaustive searches and two
independent excluded-minor transcripts.  It does not repeat
the large seed searches or rebuild the pencils.  Passing
control records contain labels and verdicts.  The file
integral.jsonl is an exact finite witness supplied to
the audit.  Approximation software is unnecessary.

## New-layer regeneration on Linux

In fresh scratch copy the top-level .cpp, .cu, .hpp, .py,
.js, .in files, integral.jsonl, and the boundary tree.
Use a C++20 compiler, CUDA 12.8 with one visible A40, and
python-flint (0.9.0 used).  Keep assertions enabled.  Build
and run as follows with the working directory set to scratch.

    set -e
    g++ -O3 -std=c++20 width.cpp -o width
    g++ -O3 -std=c++20 -march=native ordered.cpp -o ordered
    g++ -O3 -std=c++20 -march=native word.cpp -o word
    g++ -O3 -std=c++20 -DFIELD=11 full.cpp -o m11all
    g++ -O3 -std=c++20 -DFIELD=241 full.cpp -o m241all
    nvcc -O3 -std=c++17 -arch=sm_86 gpu.cu -o gpu
    for a in controls delta
    do
      ./width < "$a.in" > "$a.plan"
      ./gpu < "$a.in" > "$a.gpu"
      ./ordered < "$a.in" > "$a.ord"
    done
    ./word < controls.in > controls.rep
    for d in 2 3 4 5 6 7 8
    do
      python3 -B checked.py 11 "$d" cal
    done
    for d in 11 12
    do
      python3 -B induce.py 241 "$d" cal
    done
    prev=
    for d in 2 3 4 5 6 7 8
    do
      python3 -B checked.py 11 "$d" delta $prev
      prev=delta.m$d.11
    done
    python3 -B induce.py 241 11 delta delta.m8.11
    python3 -B induce.py 241 12 delta delta.m11.241
    python3 -B second.py 2 3 4 5 6 7 8
    python3 -B second_ind.py 11 12
    python3 -B bars.py > ebars_4.log
    node --single-threaded check.js

Scripts create transcripts exclusively.  The .ord files are
the CPU references for both input sets.  The older .rep
enumerator is also used for control generation.  Preliminary
profiling programs and timing logs have no role in the proof.
Binary executable files are unnecessary for the offline audit.
