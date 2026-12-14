# The added quotient and the finite bound

Let K be one of the specified diagrams and X its exterior.
Let D be a smooth or locally flat properly embedded disk in
the four-ball with boundary K, W its exterior.  Assume that
pi_1(X) surjects onto pi_1(W).  The included six/seven and
six proofs (including six/seven/affine/base/LOCAL.md) supply
the lower-order cases, input justification and local norm
lemma.  Here are the new steps.

## Reduction to order 504

The integral Alexander module vanishes for these diagrams,
so the knot commutator is perfect.  The quotient hypothesis
implies that in any noncyclic finite image B of the disk
group, its commutator H is nontrivial and perfect.  Choose
a maximal proper normal subgroup of H.  Its simple quotient
is nonabelian.  If two such kernels are distinct, the image
of H in the product surjects onto both factors.  The image
of either kernel in the other factor is nontrivial normal,
hence everything.  The product then has order at least 3600.
For orders below 660 this is impossible.  Thus the kernel
is characteristic in H and normal in B.

The orders considered in six/ and ORDERS.md leave only A5,
PSL(2,7), A6 and PSL(2,8).  For the first two, conjugation
on the characteristic simple quotient gives exactly the
actions treated in six/seven/ and its nested proofs.  For
A6 or PSL(2,8) the order of B is divisible by 360 or 504
respectively.  Below 660 this forces B itself to equal H
and be isomorphic to the indicated simple group.  The A6
calculation is in six/.  We exclude the second possibility
for all 5,184, with no claim that the previously exceptional
seven satisfy the other exclusions.

## Enumeration

Write G = SL(2,F8) acting faithfully on the projective line,
where F8 is F2[b]/(b^3+b+1).  This is also PSL(2,F8).
Order the group elements by their permutations of the nine
points using polynomial bit vectors followed by infinity.
All meridian images in a homomorphism are conjugate.  They
cannot be constant for a surjection to G.

At a positive signed overpass h with consecutive meridians
x and y the equation is h x = y h.  At a negative overpass
interchange x and y.  Knowing h and either adjacent value
determines the other.  The GPU algorithm generates a set of
meridians whose repeated closures give all arcs.  For each
nonidentity class C we may fix the first seed to the least
element of C by simultaneous conjugation, then enumerate
every remaining seed independently over C.  There are four
classes of size 56, one of size 63 and three of size 72.
Each assignment either violates a relation or has exactly
one extension.  The implementation checks all equations,
reconstructs matches on the host, removes constants and
reduces each tuple to the least simultaneous conjugate.

The CPU program independently generates translations, a
primitive dilation and inversion.  It fixes the first arc
in each class and removes values incompatible with the
relation tables on the three arcs at each crossing.  Such
a removal cannot discard a solution.  It branches on an
undetermined arc retaining representatives under the subgroup
fixing prior choices.  The branch is invariant under that
subgroup because every constraint commutes with conjugation.
It checks all final tuples.  The two exhaustive computations
give identical lists, including the longitude and image order.
The argument only needs coverage, irrespective of image order.

The longitude word is the ordered product of signed overpasses,
multiplying each next overpass on the left, with a right
meridian power subtracting the writhe.  The parallel disk
gives trivial image for the zero-framing longitude in W.
Of 39,483 classes this excludes 33,930.

## Norm tests on the remainder

Use F337.  For a self-dual representation of G the local norm
lemma of LOCAL.md applies to its composition with any extending
map.  At a self-reciprocal irreducible prime other than t and
away from the meridian determinant, the nonzero square Fox
minor must have even valuation.  The map to the disk group
is essential here.  No such condition is imposed on an
arbitrary representation of a slice knot.

First take the sum-zero submodule of the permutation action
on nine points.  The dot product restricts nonsingularly
because 337 does not divide nine.  Next choose point vectors
v_i = (i,1) for affine points, v_inf = (1,0), and define
lambda_i(g) by g v_i = lambda_i(g) v_(gi).  Let chi send b
to the least integer above one of order seven modulo 337,
and put chi(0) = 0.  The action

    g e_i = chi(lambda_i(g)) e_(gi)

is multiplicative by the composition law for lambda.  The
matrix with entries chi(det(v_i,v_j)) is symmetric since
the determinants are taken in characteristic two.  Applying
g to both vectors preserves the determinant, so the displayed
action preserves the matrix.  Both its nonsingularity and all
504 preservation identities are checked.  The independent
implementation recovers exponents from pairwise determinants.
If the pair sums a_i+a_j are known modulo seven, then twice
a_i is (a_i+a_j)+(a_i+a_k)-(a_j+a_k) for distinct i,j,k.
It uses the contragredient representation, isomorphic by the
invariant form.  In dimension eight it changes the omitted
basis vector in the sum-zero module.

The first determinant program discards the last relation and
first column block.  It uses a nonsingular specialization
followed by Hessenberg reduction.  A missing pivot produces
a skip.  The second program discards the first relation and
last column block, uses opposite row sign and computes a
FLINT characteristic polynomial with direct evaluation checks.
A nonvanishing specialization is picked using the candidate
polynomial, but the matrix entries and polynomial are rebuilt.
All 5,483 excluded minors agree up to Laurent units.  The
Python and Node audits independently verify the witnesses
using polynomial arithmetic.  Avoided factors come from
weighted cycles and from traces of powers respectively.

Finally the field squaring map on the projective points
acts by conjugation on G, applying the field automorphism
to every matrix entry.  If a tuple extends to W then every
tuple obtained by this automorphism and inner conjugation
also extends.  The 5,553 classes with trivial longitude
are partitioned into 1,851 triples.  Direct norm failures
occur in three positions for 1,787 triples, two for 58
and one for six.  All triples are therefore excluded.

## Controls

A cyclic map with all meridians equal extends via the
exponent homomorphism, since a disk exterior has the
homology of a circle generated by a meridian.  Separately
cut a knot open into a knotted arc in a ball.  The product
with an interval is the usual disk for the connected sum
with its reversed mirror.  Its exterior is the product of
the arc exterior with that interval up to corners.  The
two copies of the arc give equal meridian labels under
projection with opposite traversal and mirrored crossing
signs, precisely the construction in parser.double.  These
doubled representations extend even when their restrictions
do not extend over a disk for the original knot.
