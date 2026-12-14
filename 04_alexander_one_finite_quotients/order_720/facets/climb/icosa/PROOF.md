# A simple root for a lifted A5 representation

## Reduction

Use the definitions and hypotheses of eleven/PROOF.md.  Write
X for the knot exterior, M for zero surgery and W for the
proposed disk exterior.  The earlier proofs, in particular
eleven/boundary/PROOF.md, leave only row six (zero-based)
of eleven/boundary/start.json for the possibility of any A5
quotient on all 5,184 diagrams.  Its name is 19nh_000122860.
The earlier enumeration uses S5 conjugacy.  The extension
property is unchanged by applying any automorphism of A5, so
one representative suffices.

## Finite group and lifting

Let F = F19.  The 19 matrices in images.json have determinant
one over F and are in traversal order.  The matrix list and the
row of permutation indices together generate the graph of an
embedding A5 -> PSL(2,F).  In Python this is checked by closing
the subgroup on permutations, assigning projective matrices to
each of the 60 elements and testing the full multiplication
table.  In Node it is checked by closing the action on the
twenty projective points, simultaneously tracking permutations
of five letters, and verifying both projection sizes.  All
permutations of five letters are indexed lexicographically
from zero.  The matrices satisfy all Wirtinger relations and
kill the preferred longitude.

The inverse image of this A5 in SL(2,F) has order 120, and
the kernel over A5 is the central {I,-I}.  If the map extended
over W, it would lift because H^2(pi_1(W);F2) injects into
H^2(W;F2) = 0.  Any two lifts on X differ by a homomorphism to
{I,-I}, thus by at most the parity of the exponent.  This
character itself extends to W because a meridian generates
H_1(W;Z).  The particular signed matrices tested here would
therefore extend.

## Cubic representation and the norm condition

Use R = Sym^3 of the determinant-one representation.  In the
basis X^(3-j) Y^j, column j of the action of [a b / c d]
consists of the coefficients of

    (aX+cY)^(3-j) (bX+dY)^j.

It preserves a nondegenerate alternating form having
antidiagonal 1,-1/3,1/3,-1 and zero elsewhere.  This follows
by symmetric projection of the tensor cube of the determinant
pairing, and is checked on all 120 matrices.  The Node check
uses homogeneous cubic functions on column vectors with
pullback by the inverse, evaluated at (0,1) through (3,1).
Interpolation identifies this basis and the representation
is equivalent by self-duality of the natural two-dimensional
module.

For the local parity lemma see
eleven/boundary/eight/six/seven/affine/base/LOCAL.md.  Use the
localization of F[t,t^(-1)] at q = t^2+1.  This prime is
self-reciprocal and irreducible since -1 is a nonsquare in F.
The meridian determinant det(I-t R(mu)) is a unit here, as
both checks verify.  Hence a nonzero square Fox minor would
have even valuation at q if the signed map extended over W.

At a crossing write h x = y h, exchanging x,y at a negative
overpass.  The row applied to column vectors u is

    (I-t R(y)) u_h + t R(h) u_x - u_y.

The checks use opposite signs for the whole row, which does
not affect valuation.  Omit one redundant relation and one
meridian column.  The size is 4 times 18, namely 72.

## Two direct checks of multiplicity one

Python omits the first relation and last column.  Write the
resulting matrix as A+tB.  In F[i] with i^2 = -1, its value
at i has rank 71.  For the computed left and right nullvectors
l and r, l B r = 13 + 18 i is nonzero.  The adjugate at a
corank-one point is a nonzero scalar times r l.  The determinant
derivative is therefore nonzero by differentiating the
determinant entrywise.  This proves the minor is nonzero and
has valuation exactly one at q.

Node omits the last relation and first column and computes
directly over F[t]/(q^2), using the companion action of t on
four coefficients.  The matrix over F has rank 286 out of 288.
In Smith form over the local ring, a diagonal term of valuation
e contributes 2 min(e,2) to this nullity, including e infinite
for a zero term.  Indeed multiplication by a unit is invertible
and multiplication by q has kernel the two-dimensional ideal
(q) in the quotient.  A nullity of two forces exactly one
term of valuation one and no other nonunit.  In particular the
minor is nonzero and has the same forbidden odd valuation.

This contradiction excludes the last A5 orbit.

## Orders

The perfect commutator argument and small simple order proofs
are included under eleven.  A noncyclic image of order below
120 would have to map onto A5, since the commutator has a
characteristic simple quotient and there is no room for its
outer action at these orders.  This is now excluded everywhere.

On 19nh_000122860 all remaining classes for the S5 and
PSL(2,7) automorphism images were already excluded.  Thus
the same argument reaches strictly below 360 there.  The
other two exceptions in the previous bound below 720 still
have S5 candidates in the stated computation.
