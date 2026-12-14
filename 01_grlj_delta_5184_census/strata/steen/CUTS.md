# Computing the second square with a moving cut

This note supplements [the secondary matrix calculation](ALGEBRA.md).
The executable carries the even second square on the *same* basis as
the filtered calculation in [sweep](../sweep/DERIVATION.md).
There is a simple reason to use the same pivots.  The equations
test whether a sum of several images contains a distinguished
class.  The ranks of the images do not determine this.

## A locality argument

Work on the completely resolved diagram in the ordinary circle
basis and think of all the unprocessed crossings as the suffix.
Use the leading terms of the filtered pivot operations.  Every
chosen pivot has equal matching and grading shifts at both ends.
Thus it gives a scalar unit block (modulo four) for every suffix.
Perform all copies of one pivot at the same time, including all
choices of external labels.  Write S,T for the positions at its
source and target and U for the unit block.  With R the retained
positions, the inclusion i has only the extra block

    i[S,R] = -U^(-1) d[T,R].

The projection p has only the extra block

    p[R,T] = -d[R,S] U^(-1).

Matrix indices here are row, column.  Both maps are zero on the
other unretained block.  The inversion here is by a scalar.  Terms
between different copies inside S or inside T need not vanish.
The formulas are still chain maps.  Indeed the image of i consists
of vectors with T coordinate zero and with the T coordinate of
their differential zero.  This is a subcomplex, and projection
to R identifies it with the Schur complement.  The kernel of p
is the direct sum of S and d(S), also a subcomplex.

A suffix differential is a saddle on the completion of a fixed
prefix object.  Its sign includes the parity of that object's
weight.  It changes no prefix object and the formulas for i,p
do not mix different suffix states.  These statements persist
after a pivot, since the off-diagonal corrections to d have the
same suffix state at their ends.  In particular such saddles
are still the original maps in the ordinary basis.

Each term in formula (3) of ALGEBRA.md is supported on ordinary
paths which only increase the suffix smoothing bits.  More
precisely, the F terms connect suffix states at distance at most
two.  The q terms use pairs of length-two paths with the same
endpoints, with changes from i,p at fixed suffix.  Therefore
the calculation of any entry is local to the interval between
the suffix states of its endpoints.  Fixing all other suffix
bits and performing the same copies of the pivots there gives
the same entry.

If the endpoint suffix states differ at two crossings, the entry
is unchanged by the pivot.  For the F part, both paths change
only suffix bits, so they keep their prefix object.  The S
correction in i can end only in S, which p kills.  Nor can it
reach T.  In q(d,d)(i_j) the two starts would have to use the
same prefix object.  Distinct terms of i_j in S can have that
property, but then both paths end in S.  A pair using a retained
object and S cannot do so.  The term p q(i,e) vanishes because
only S rows of i can contribute.  In p q(d,i)(e_j) any changed
path through S again ends in S.  Without a changed path the
contribution vanishes since the identity part of i preserves
the order of the retained indices.  Here e denotes the new
differential in (3), independent of Sano's notation.

These observations prove by induction that we need only

* d and F for each resolved suffix matching, and
* mixed F entries with one specified suffix bit changing.

The two-suffix-bit entries can always be supplied on demand by
the raw face rule.  We do not store any two-crossing contexts.

## Finite representation of the suffix

For a fixed bit string of the suffix, resolving its crossings
leaves a matching on the cut edges and some detached circles.
Detached circles are passive tensor factors with no effect on
the computation.  In a context with one active crossing j,
resolve all other suffix crossings.  Keep the four ordered ports
of j as four additional terminals.  Store the matching on these
terminals and on the cut, together with the parity of frozen
1-bits before j in the suffix.  This parity determines both the
additional edge sign at j and the extra contribution to every
mixed face framing.  The geometric location of the remaining
arcs in the suffix is immaterial to the fixed right-turn rule.
A circle containing an active port is kept even if it misses the
cut.  The matching and parity are enough by the interval argument.
The implementation enumerates reachable keys from the right and
keeps one full representative smoothing for each.

For attaching crossing k, assemble the following data on its
two smoothings, or on the four smoothings if j remains active.

1. Copy d,F from each frozen parent, once for every possible
   labeling of newly exposed passive circles.
2. Copy the old mixed F terms for k and, if present, j from the
   corresponding one-crossing parents, holding the other bit
   fixed.
3. Supply the two local saddles on each old object.  If both
   k and j are active, add the raw F on their two-step paths,
   with the prefix weight in the sign and framing.
4. Apply the pivot blocks and (3).  Store the required entries
   in the new contexts.  After the final crossing there is just
   one context and no extra label.

## Basis order

The secondary matrix depends on the chosen ordering of the
intermediates.  Sorting only by their freshly assigned integer
IDs would be incorrect.  Use the whole resolution bit string
as primary order (later crossings more significant) and then
the 1,X labels read in port order beginning with crossing zero.
The earliest port where they differ decides.  For a fixed
resolution, it is enough to retain the earliest port in every
circle.  For a circle meeting the unprocessed part, retaining
the earliest port on each of its prefix arcs gives the same
ordering.  A change confined to entirely passive circles cannot
distinguish intermediate points on paths sharing both endpoints.

In a mixed face, two intermediates with different values of j
are ordered by that bit before any label is considered.  Two
intermediates with the same value share the other endpoint by a
prefix edge.  Thus their passive labels agree.  The order needed
on these paths is exactly the order in the parent context.  The
same reasoning applies to intermediate positions in (3) because
i and p preserve passive labels.  The stored order of the mixed
arrows themselves is arbitrary.  Only the basis order in which
their parity is computed matters.

## Checks and boundaries

At closure compare the retained differential in quantum degree
one at heights zero and one with the independent leading integral
differential modulo four.  Integral unit cancellation can leave
odd coefficients.  Evaluate (1) of ALGEBRA.md on each required
binary cycle even if the complex has residual differentials.

With --audit the program runs the general mixed-face calculation
in every one-crossing context as well as the specialized one.
It checks the d and F consistency identities modulo four and
two on the retained window, and compares all surviving mixed
entries.  The direct graph calculation in ../full.py expands
the complete cube in the required gradings as a separate test.

Only the even square is computed here.  The binary also has a
separate option for an odd differential.  It is outside the
paired invariant in this package.
