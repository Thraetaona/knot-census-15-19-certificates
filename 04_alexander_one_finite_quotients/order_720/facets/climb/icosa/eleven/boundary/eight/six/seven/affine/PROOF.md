# A forced affine extension over either of two fields

## Setting

Write X for a knot exterior, M for zero surgery and W for the
exterior of a proposed homotopy-ribbon disk.  Use the conventions
and the local norm lemma of base/LOCAL.md.  Let a homomorphism
from the knot group to A5 be given and assume that it extends
over W.  In particular it kills the preferred longitude.  The
assumption is conditional throughout.  We never infer that some
nonabelian coloring of the knot has to extend.

For the last orbit of 19nh_058143533 take either of these modules E.

* Over F2 take the sum-zero subspace of the permutation module on
  the five letters, with the given action.
* Over F5 take the sum-zero subspace on the six cyclic subgroups
  of order five, permuted by conjugation.  Multiply the action
  by (-1)^phi for meridional exponent phi.

Both actions extend by assumption since phi does.  The dot product
is invariant and nondegenerate on each subspace, since its number
of letters is nonzero in the coefficient field.  The two actions
therefore have the needed self-duality.

## A nonprincipal cocycle has to extend

For either system the following inequality holds.

    2 dim H^1(W;E) >= dim H^1(M;E) + dim H^0(W;E).

Indeed pi_1(M) maps onto pi_1(W) by the assumption, through the
inclusion of X.  Surjectivity gives H_1(W,M;E)=0, as explained in
base/LOCAL.md.  Duality gives b_3(W)=0 and b_4(W)=0, with b_i
denoting dimensions for E.  Euler characteristic zero gives
b_2(W)=b_1(W)-b_0(W).  Exactness at H_1(M) and H_1(W) gives
b_1(M) <= b_2(W)+b_1(W).  Now use self-duality.  Restriction on
H^1 is injective into both M and X by surjectivity of the
corresponding maps on fundamental groups.

A cocycle is a function satisfying z(xy)=z(x)+x z(y).  Assign
z_i to the successive meridians.  Write a crossing as h x = y h,
exchanging x,y at a negative crossing.  The linear constraints are

    z_y - h z_x + (y-I) z_h = 0.

Principal cocycles have z_i = b - x_i b.  The checkers compute the
dimension of all solutions modulo principal solutions.  They check
the proposed representatives on the full Wirtinger presentation,
including the preferred longitude being zero, and verify that
the representatives are nonprincipal and mutually nonproportional
modulo principal solutions.  Thus the following table is complete
for X and for M.  The principal ranks also show b_0=0.

| Characteristic | Principal rank | dim H^1 | Lines |
| --- | ---: | ---: | ---: |
| 2 | 4 | 2 | 3 |
| 5 | 5 | 1 | 1 |

At least one listed line has to extend in each case.  Scaling a
cocycle or adding a principal one preserves extension, since the
underlying module extends.  Thus the chosen representative of
any extending line extends as well.

## From the affine group to the norm test

The cocycle together with the linear action is a homomorphism to
a semidirect product.  In characteristic two write a translation
v as the diagonal matrix with entries (-1)^v_i and act on its
right by the permutation matrix.  This realizes the semidirect
product law and preserves the dot product in odd characteristic.

For the second action choose a primitive fifth root a in F31.
Use two blocks of six coordinates.  Represent translation v by
the diagonal with entries a^v_i in the first block and a^(-v_i)
in the second.  Act on the right by the permutation in both
blocks and swap the blocks for odd phi.  Conjugating a translation
then gives exactly the signed permutation action on v.  The
pairing of corresponding coordinates in opposite blocks, in
both directions, is an invariant nondegenerate bilinear form.
Thus an extending cocycle gives an extending unitary matrix
system for the involution t -> 1/t in either construction.

Apply the local norm lemma to the corresponding twisted Fox minor.
The simple factors below are written in increasing powers of t.
The number in the first column is the characteristic of the
translation module.  The second is the field for the minor.

| Module | Field | Irreducible polynomial |
| --- | --- | --- |
| 2 | 257 | 1,41,73,41,1 |
| 2 | 7 | 1,3,0,3,1 |
| 2 | 7 | 1,3,2,5,5,5,2,3,1 |
| 5 | 31 | 1,10,16,10,1 |

Each is self-reciprocal and prime to t^m-1, where m is the order
of the chosen matrix meridian.  This suffices to avoid every
meridional eigenvalue.  Python checks irreducibility by modular
Frobenius powers and gcd.  JavaScript uses that the degree r
is four or eight, and checks t^(p^(r/2)+1)=1 in the quotient.
A root of degree properly dividing r would then equal its inverse
and be 1 or -1.  Both are excluded.  The power equation forces
all degrees to divide r, so irreducibility follows.

## Proof of the simple roots

Order the n meridians by consecutive underpasses, indexed from
zero.  Omit crossing 0 and column n-1.  For each crossing as above,
take the block row with value

    u_y - t rho(h) u_x + (t rho(y)-I) u_h.

Use zero for the omitted block.  This gives a pencil A(t) of size
90 or 216.  The original search used the opposite end omissions.
At a root T in the field defined by the displayed polynomial,
roots.json gives an index j, vector v and matrix B satisfying

    A(T) v = 0,   v_j != 0,   C B = I,

where C is A(T) with column j replaced by A'(T)v.  Both replays
check all these identities.  To see the conclusion, replace
column j of A(t) by A(t)v over the root field.  Its determinant
is v_j det A(t).  At T the new column vanishes, so in the first
derivative of that determinant only the term differentiating this
column survives.  Its value is det C, nonzero.  Thus the original
determinant has a simple zero and the listed irreducible factor
has valuation one.

The self-dual local argument requires even valuation for an
extending system.  All three lines in the first module are
excluded.  The single line in the second module is independently
excluded.  Either contradiction rules out extension of this A5
orbit.  Combining with the previous exact cases and the order
reduction in base/PROOF.md gives the stated 5,178 results.
