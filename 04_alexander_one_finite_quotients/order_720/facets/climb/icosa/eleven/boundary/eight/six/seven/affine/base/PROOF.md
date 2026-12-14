# Finite quotients of homotopy-ribbon disk groups

## Claim and scope

Let K be a knot and D a smooth or locally flat disk in B^4 with
boundary K.  Let X be the knot exterior, W the disk exterior, and
M the zero surgery.  Assume that pi_1(X) -> pi_1(W) is onto.  This
is the homotopy-ribbon condition.  Smooth ribbon disks satisfy it.

**Computed result.**  For each of the 5,184 Alexander-trivial
census entries tested here, except the seven names in survivors.txt,
every finite quotient of pi_1(W) with order below 168 is cyclic.
For 19nh_000040559 every quotient below 120 is cyclic.  No
noncyclic quotient has been proved to extend on any of the seven.

This condition alone cannot detect all smooth slice obstructions.
In fact the topological case illustrates exactly the logical limit.
For Alexander polynomial one, a locally flat disk with infinite
cyclic exterior group exists by [Conway and Powell, Theorem 1.1][CP]
and the work they reference.  The meridian maps to a generator.
A surjection onto this group admits no nonabelian representation
of the quotient.  In particular, finding a nonabelian map on the
knot group in no way forces extension.  The conclusion restricts
the group of a putative disk.  There is no conclusion of smooth
nonsliceness, and surviving a test does not construct a disk.

## Reduction to two permutation groups

The Alexander module of a knot is presented over the integral
Laurent ring by a square Seifert matrix pencil.  Its determinant is
the Alexander polynomial up to a unit.  When that polynomial is a
unit the pencil is invertible by its adjugate.  The Alexander module
is the abelianization of the commutator subgroup of pi_1(X), by
taking the infinite cyclic cover.  Thus this commutator subgroup
is perfect.  Every quotient G of pi_1(W) is also a quotient of
pi_1(X).  Its commutator subgroup H is perfect and its abelianization
is cyclic.  If G is noncyclic, H is nontrivial.  For finite G, take
a maximal proper normal subgroup of H.  The quotient is simple,
nontrivial and perfect, hence nonabelian.

Here is an elementary check of the small-order fact we use.  A
nonabelian simple group of order n below 168 has at least three
distinct prime divisors by [Burnside's theorem][B].  If n is 2
modulo 4, an involution acts by an odd number of transpositions in
the regular action, giving a forbidden sign character.  For each
prime p dividing n, let k be the number of Sylow p-subgroups.
Then k divides n, k is greater than 1 and k is 1 modulo p.  The
conjugation action is faithful by simplicity and has trivial sign,
so 2n divides k factorial.  The short integer loop small_orders()
in check.py leaves only 60, 105, 120 and 132.

* At 105, the 21 subgroups of order 5 and 15 of order 7 would
  already give 174 distinct nonidentity elements.
* At 132 the 12 subgroups of order 11 and 22 of order 3 would
  give 164 such elements.
* At 120 and 60 the six Sylow 5-subgroups give an embedding into
  A6.  An index-three subgroup is impossible, since its coset
  action would embed the simple group A6 into S3.  For index six,
  the coset action embeds A6 in S6 with image A6 by the sign and
  the orders.  The point stabilizer in this action is A5.

Consequently, for order below 168 the simple quotient of H must
be A5.  Its kernel in H is unique.  Two distinct kernels would
give a surjection onto A5 times A5, since the first kernel has
nontrivial normal image under the second map.  This would require
order at least 3,600.  The unique kernel is characteristic in H,
so is normal in G.  By conjugation G acts on this A5 quotient,
and the image contains all inner automorphisms.  The automorphism
group is S5.  Indeed the five Sylow 2-subgroups are the five
Klein groups of double transpositions fixing a letter.  The
action of the inner group on them is faithful.  An automorphism
in the kernel of the action commutes with the inner group by
faithfulness, hence fixes every element since A5 is centerless.
Conjugation by S5 realizes all permutations of these five groups.
Thus G surjects onto A5 or S5.  The same reasoning below 120
requires A5.  All claims have a strict upper cutoff on the order.

The stored Wirtinger colorings are counted up to simultaneous S5
conjugacy.  A5 classes can thereby be joined by an outer
automorphism.  Extension, and failure of extension, are invariant
under conjugating the whole representation by any permutation.
Since A5 embeds as the even permutations, these are enough.

## Completeness of the orbit lists

Number the underpasses along the oriented diagram, starting from
the incoming port at the first listed crossing.  Arc i ends at
underpass i.  A signed overpass h imposes

    x_(i+1) = x_h^s x_i x_h^(-s).

All arc colors lie in a single conjugacy class.  For each nontrivial
class fix the first color to its smallest permutation.  Conjugation
by its centralizer accounts for the remaining ambiguity.  Every
constant assignment is cyclic, and all cyclic assignments are
constant by the crossing equations.

In perm.cpp a partial solution holds sets of possible values.
Each update intersects with implications of already forced inputs
or outputs of the equation.  The branch step tries the values at
one unforced position, up to the stabilizer of previously chosen
values.  Each orbit has a representative there.  Completion
rechecks every crossing and selects the least centralizer translate.
In recount.cpp a separate search uses an ordered collection of
generating arcs and repeatedly propagates both ways.  If an
overpass is known only through its two underpasses, the branch
list is restricted to conjugators carrying one to the other.
All remaining values are tried, with no stabilizer pruning during
recursion.  The two full orbit sets agree diagram by diagram.
The Node replay checks the actual image orders by multiplication
closure and checks least representatives.

## Peripheral tests

The preferred longitude dies in pi_1(W) because a parallel copy
of D has this boundary.  With the conventions above the word is
the product of signed overpasses in reverse traversal order,
followed by the initial meridian to minus their exponent sum.
It is the blackboard push-off corrected to zero framing.  The
opposite orientation convention inverts or conjugates this test.

Represent S5 as PGL(2,5) acting on the five Sylow 2-subgroups of
PSL(2,5).  The program central.py constructs this action and
checks that its 120 matrices act by all 120 permutations.
The kernel of GL(2,5) -> PGL(2,5) is central of order four.
Any extending map lifts since H^2(pi_1(W);C4) injects into
H^2(W;C4)=0, as W has integral homology of a circle.  The injection
follows by building a classifying space with cells of dimension
at least three.  An exponent character fixes the scalar on the
first meridian.  Propagating by conjugation then fixes the other
lifts.  The lifted longitude is independent of the scalar choice.
For trivial projective longitude it is scalar of determinant one,
so it is I or -I.  Only I is possible for an extension.

An independent test uses the four Clifford generators over F241
in check.js.  Their squares are I and distinct generators
anticommute.  The four unit simple roots have pairwise dot products
-1/2 for neighbors and zero for non-neighbors.  Multiplication by
these vectors represents lifts of the four adjacent transpositions.
The program explicitly constructs 240 distinct matrices, the 120
chosen lifts and their negatives, and checks closure and the
projection to each permutation product for all 57,600 pairs.
This is a central extension with kernel of order two.  The same
cohomology argument applies.  The lifted peripheral decisions agree
with the GL(2,5) decisions on all the data.

## The norm tests

LOCAL.md proves the local parity argument in detail.  Let rho be
a representation of an extending finite image over F_p preserving
a nondegenerate bilinear form up to multiplier r^phi, where phi
is the meridional exponent.  Give F_p[t,t^-1] the involution

    bar(t) = r^(-1) t^(-1).

Then t^phi rho is unitary for that form and involution.  At each
invariant irreducible prime q away from det(I-t rho(mu)), localize
at q.  The proof in LOCAL.md applies verbatim with this involution.
In particular if the indicated square Fox minor is nonzero its
q valuation must be even.  A zero minor or an unavailable invertible
sample point is never an exclusion.

The four-dimensional standard representation is the sum-zero
subspace of the permutation module on five letters.  The analogous
five-dimensional representation uses the six points of the
projective line over F5.  Equivalently those points are the six
Sylow 5-subgroups of S5.  The six-dimensional representation is
the exterior square of the first.  All three carry nondegenerate
invariant forms over the primes used here, by restriction of the
dot product and its exterior square.  These primes divide neither
5 nor 6.  Each excluded factor here is checked away from t^m-1,
where m is the order of the initial permutation.

In characteristic five use symmetric powers n=1 through 4 of the
lifted two-dimensional matrices.  The standard alternating form
has multiplier det.  Its n-fold tensor product has multiplier
det^n.  The averaging idempotent for symmetric tensors exists
because n! is invertible.  It is self-adjoint for the tensor
product form, so the restriction is nondegenerate.  For the
meridian take r=det(rho_2(mu))^n.  The corresponding determinant
to avoid is computed directly in arith.py.  In the scan the
binary forms use monomials.  In the second calculation the basis
is the sums of binary tensors of a given weight.  These are
isomorphic in these four degrees.

As supplementary tests last.py also tries the spin module just
described, its two half-spin constituents on the even subgroup,
and tensor products with the standard modules.  It verifies the
alternating form and, when used, its nondegenerate restrictions.
None of these spin norm tests is needed for the exclusions here.

The calculation needs only one odd invariant prime for each
nonzero minor used to rule out a representation.  The first
stage instead sometimes records a product g of such primes.
The replay checks g divides the minor, is coprime to its derivative
and the avoided polynomial, and t^(p^j+1)=1 modulo g.  Each root
is carried to its inverse by Frobenius to power j.  At later
stages the verifier checks actual irreducibility by finite-field
powering, odd multiplicity, nonzero constant coefficient, avoidance
and that q is fixed up to a unit by the displayed involution.

[CP]: https://arxiv.org/pdf/1902.05321#page=1
[B]: https://math.mit.edu/~etingof/representationtheorybook.pdf#page=106
