# Quotients of order less than 504

Let K have unit Alexander polynomial, X be its exterior and
W be the exterior of a smooth or locally flat disk in the ball.
We assume pi_1(X) surjects onto pi_1(W).  All orders refer to
finite quotients of the latter group.

The input checks, original small-order proof and local norm
argument in seven/, seven/affine/ and seven/affine/base/ are
part of this proof.  We give the additional steps here.

## 1. Group reduction

A noncyclic quotient G has a nontrivial perfect commutator H.
Indeed the integral Alexander module is zero and the original
knot group has cyclic abelianization.  A maximal normal quotient
of H is nonabelian simple.  Its kernel is unique at the orders
in question.  Distinct kernels give a quotient onto a product
of two such simple groups, of order at least 60 squared.  The
kernel is thus characteristic in H.  For a quotient A5 or
PSL(2,7) the conjugation actions already treated in seven/ apply
unchanged.  At orders below 504 the only additional possibility
is A6, of order 360, as proved next.  Divisibility then forces
G = H isomorphic to A6.

### Small orders

Use Burnside's two-prime theorem as in seven/affine/base and
the regular sign character to remove orders with fewer than
three prime factors counted without repetition, or congruent to
2 modulo 4.  A nonabelian simple group acts faithfully by even
permutations on the conjugates of each Sylow subgroup.  Thus
for a Sylow count r, twice the group order divides r factorial.
With the Sylow divisibility and congruence conditions, the
integer check in orders.py leaves just

    360, 380, 396, 420, 480, 495

in the new range.  The earlier proof covers all smaller orders.

We use the following transfer argument.  An abelian Sylow
p-subgroup P centralized by its normalizer precludes simplicity.
If x and y in P are conjugate, the conjugate of P that contains
y and P itself are Sylow subgroups in the centralizer of y.
Conjugating between them there adjusts the conjugator to one
in the normalizer.  Thus x=y.  Choose coset representatives t_i
for the cosets P t_i and write t_i g = a_i(g) t_(i.g).
Multiplying the a_i(g) in P gives a homomorphism.  On u in P
each cycle of length m contributes a conjugate of u^m in P,
hence u^m.  This restricts to raising to the index of P, an
automorphism of P, giving a nontrivial abelian quotient.

* At 380 the 20 Sylow 19-groups are self-normalizing.  At 495
  the 45 Sylow 11-groups are too.  Apply transfer.
* At 396 the 12 Sylow 11-groups have normalizers of order 33.
  In A12 the normalizer of an 11-cycle subgroup has order 55
  by the affine calculation in seven/PROOF.md.
* At 420 the 15 Sylow 7-groups have normalizers of order 28.
  Conjugation on the group of order seven forces a centralizer
  of order divisible by 14.  A Sylow subgroup fixes just itself
  on its conjugates.  If it normalized another, their product
  would be a p-group.  Its generator therefore has two cycles
  of length seven and one fixed point.  The centralizer in A15
  has odd order 49 since exchanging the cycles is odd.
* At 480 a Sylow 5-group has 96 or 16 conjugates.  The first
  case gives transfer.  In the second its normalizer has order
  30, and its centralizer has order divisible by 15.  On the
  16 letters a generator has three 5-cycles and one fixed point.
  Its centralizer in A16 is odd, with kernel C5 cubed on the
  three orbits and even cyclic permutations of those orbits.
  The centralizer in our group is therefore cyclic of order 15.
  Its subgroup of order three cycles the three orbits, giving
  a regular action of the centralizer on the other 15 points.
  Assign each Sylow 5-group this unique centralizing subgroup
  of order three.  This assignment is equivariant and onto
  the Sylow 3-groups.  Their count divides 16 and the allowed
  counts are 10,16,40,160.  Thus the map is bijective and the
  two normalizers agree.  Transfer forces a nontrivial action
  of this normalizer on both factors of the cyclic group of
  order 15.  An element outside the centralizer therefore
  inverts both factors.  It fixes the remaining point and
  acts by a translation times inversion on the regular orbit.
  Seven transpositions give the forbidden odd sign.

### Order 360

There are 40 or 10 Sylow 3-groups.  In the first case a Sylow
subgroup P has order nine and equals its normalizer, so apply
transfer.  In the second P fixes just itself among the ten.
If its other orbits all have size three, a cyclic P would give
a common nontrivial kernel.  For an elementary abelian P and a
subgroup K of order three, its fixed points are precisely the
Sylow subgroups containing K.  They are the Sylow 3-subgroups
of the centralizer of K, since groups of order nine are abelian.
The fixed count 1+3r thus divides 360.  It cannot be seven, or
ten by faithfulness.  Each of the three other orbits would have
a different kernel of order three in P, each fixing exactly
four points.  Counting incidences of these kernels with Sylow
groups would give 10 times 3 divided by 4 kernels, impossible.

Hence P is regular on the other nine points and the action is
doubly transitive.  The point stabilizer B of order 36 contains
P normally.  A two-point stabilizer D has order four and embeds
in Aut(P) by its action on the regular orbit fixing an origin.
This rules out cyclic P.  On the vector plane over F3 the only
nonidentity even involution acting linearly is minus identity,
since a reflection interchanges three pairs.  Thus D is cyclic
of order four.  In a basis consisting of a nonzero vector and
its image, a generator acts by (x,y) -> (-y,x).  This determines
B as a permutation group.

There is an element exchanging the origin and the fixed point
at infinity.  It normalizes D, and generates the full group
together with B by transitivity and the stabilizer order.  The
checker enumerates every even permutation exchanging these two
points and normalizing D.  Closing with B and retaining groups
of order 360 gives exactly one group in the chosen coordinates.
The last check identifies it with the action of A6 on the ten
partitions of six letters into two triples.  It exhibits equality
of the complete sets of permutations after a labeling change.
No general classification of finite simple groups is needed.

## 2. Necessary tests for an A6 quotient

The conjugation equations use the convention of seven/PROOF.md.
We use the even permutations of six letters in lexicographic
order, indexed from zero.  All meridians are conjugate.  In
g6.cpp and word.cpp the initial arc is fixed to the least
element of each of the six nonidentity conjugacy classes.
The tables propagate allowed colors at each underpass and its
overpass by the group equation.  All branch choices up to the
stabilizer of already assigned colors are tried.  Singleton
conditions preserve every solution and the lists strictly shrink
on branching.  Canonicalizing under the centralizer of the
initial color removes the remaining labeling choice.

In r6.cpp the group is generated independently by 3-cycles,
the order for trying generators is different, and each remaining
candidate value is tried without intermediate orbit pruning.
A known input and output restrict the conjugator by the list
of all solutions.  A known conjugator propagates forward or
backward.  Canonicalization takes place at leaves.  The two
nonconstant lists agree.  The checks rederive image orders,
canonicality, equations and preferred longitudes.  A quotient
onto A6 requires image order 360 by the surjectivity hypothesis.
The preferred longitude bounds a parallel of the disk in W.

### Central extensions

Every central extension with finite abelian kernel Z can be
lifted along a representation of the disk group.  Its obstruction
lies in H^2(pi_1(W);Z), which injects into H^2(W;Z) by attaching
cells of dimension at least three.  The latter group vanishes
by the homology of W.  Changing the lift by an exponent character
specifies its value over a single meridian.  On the boundary the
remaining values are then forced by propagation.  Indeed a
central factor on an overpass cancels out of conjugation.
The lifted longitude must also be trivial.

Here are explicit central extensions needing no identification
of a universal cover of A6.  On a dihedral subgroup of order
eight write elements as r^i s^j with i modulo four and j modulo
two.  Lift to the generalized quaternion group of order 16
where the lifted rotation R has order eight, S^2 = R^4 and S
inverts R.  The central exponent modulo two on multiplying
(i,j) by (u,v) is

    floor((i+(-1)^j u)/4) + j v.

On the subgroup generated by two disjoint 3-cycles use coordinates
modulo three.  Lift to the order-27 Heisenberg group by adding
the central exponent i v.  In both cases the section is
normalized.  Let b denote the resulting local 2-cocycle.

For right cosets of the subgroup take t_i g = a_i(g) t_(i.g)
and put

    F(g,h) = sum_i b(a_i(g), a_(i.g)(h)).

The local cocycle identity and reindexing by i -> i.g give
F(g,h)+F(gh,k) = F(g,hk)+F(h,k).  Combining the two residues
as 3 F2 + 4 F3 modulo six gives the required group law on
A6 times C6.  The Python and Node choices of representatives
use opposite orders.  Node checks the entire normalized cocycle
law and solves the lifting equations backward.  Both give
identical central longitudes whenever the base longitude is
trivial.

### Fox minors

The local argument in seven/affine/base/LOCAL.md, section
"The local norm argument", applies to every representation
below.  At a self-reciprocal irreducible with nonzero constant
term away from det(I-t rho(mu)), a nonzero deleted Fox minor
must have even valuation for any extending representation
preserving a nonsingular bilinear form.  Symmetric and alternating
forms both work.  This uses surjectivity for degree-one homology
with the twisted coefficients and Poincare-Lefschetz duality.
We invoke no global factorization for a zero minor.

* On the six letters use the sum-zero module of dimension five
  over F521.  On the ten partitions into triples use its analog
  of dimension nine.  The usual dot product is nonsingular on
  each sum-zero space since the characteristic does not divide
  the size of the permutation set.
* The four-dimensional tables give representatives R_g over
  the indicated prime fields, preserving one alternating form.
  spinaudit.py checks its nonsingularity and every matrix against
  it.  It verifies that the signed matrices are all distinct and
  that R_g R_s = +/- R_(gs) for every g and the four generating
  adjacent 3-cycles s.  They generate A6 by direct closure.
  It follows by iteration that the signed matrices are a group
  with central kernel {I,-I} over A6.  Thus the lift with first
  meridian R_g is compulsory as above.  The Clifford construction
  in spin.py supplies the tables but the proof uses only these
  checked finite identities.

In minor.cpp the last relation and first column block are
omitted.  A nonsingular specialization gives the full polynomial
by similarity reduction to Hessenberg form.  If all tested
specializations fail, record a skip.  A second calculation
discards the first relation and last column block instead.
It uses FLINT characteristic polynomials with a different pivot
rule, a changed basis or the contragredient matrices and reverse
lift propagation.  For every exclusion the two answers agree up
to a Laurent unit.  The opposite sign of an entire row only
changes a unit.

Both local checks verify the odd valuations, reciprocal condition
and irreducibility by finite-field powers and polynomial gcds.
The avoided meridian polynomial is computed from permutation
cycles or a direct determinant in Python.  Node uses power traces
and Newton identities at the fields that yield exclusions.
The local checks do not rebuild the large determinant pencils.
The two original determinant calculations are included as sources
and coefficient transcripts.

### Automorphisms and conclusion

If rho extends, so does alpha composed with rho for every
automorphism alpha of A6.  For epimorphisms with tuples x and
y, propagate identity to identity, mapping each positive word in
x to the same word in y.  Every element is a positive word by
finiteness and surjectivity.  A consistent bijection commuting
with multiplication by corresponding generators is exactly the
required automorphism.  A mismatch rules it out.  Work up to
inner conjugation using the already complete lists.

Of 22 remaining tuples, six are related to an excluded tuple.
The 16 left on two names lie within the seven previous exceptions.
This proves the strict bound below 504 for the other 5,177
entries.  No extension and no disk existence follows from a
surviving tuple.  Conversely, the argument supplies no reason
why a disk group must admit a noncyclic finite quotient.
