# A compulsory second projective image

## Setup and remaining maps

Let X be the exterior of one of the 5,184 knots in the frozen
unit-Alexander input.  Suppose it bounds a smooth or locally
flat disk in the 4-ball with exterior W, and suppose that
pi_1(X) -> pi_1(W) is onto.  Write M for the boundary of W,
which is zero surgery.  The preferred longitude bounds a
parallel disk.  Thus the induced map pi_1(M) -> pi_1(W) is
onto as well.  W has the integral homology of the meridional
circle.  The exterior and duality facts are as in the nested
proofs, in particular the [local argument][local].

Any quotient A6 of pi_1(W) would restrict to an epimorphism
from the knot group.  The [six-letter computation][six]
left sixteen inner conjugacy classes.  The [transfer
argument][boundary] removed eight.  The [central triple
cover][triple] removes four more.  The remaining classes
are entries 22, 24, 26 and 28 of the zero-based list
icosa/eleven/boundary/start.json.  All are on 19nh_000122860.

We prove that each remaining map would force a quotient
PSL(2,7) of the same disk group.  This contradicts the
[projective-line computation at seven][seven].  In that
computation, among maps to PGL(2,7), even the last three
before the subsequent transfer tests have nonsquare
meridional determinant and belong to other diagrams.

## A rigid projective map at three

Use k = F3[i] with i^2 = -1.  Identify A6 with PSL(2,k)
by the action on the ten partitions into two triples.
The Python audit explicitly identifies this action with
the projective permutations of determinant-one matrices.
It finds all 360 permutations exactly once.  The Node audit
instead generates the isomorphism from the following three
permutations of 0 through 5 and their respective matrices.

    (0 1 2)        [1 1]     (3 4 5)        [1 i]
                   [0 1]                    [0 1]

    (0 1 3)        [1 0]
                   [1 1]

Every product reached twice has the same projective matrix.
The projections of the generated graph onto both groups are
bijective.  Normalize each meridian matrix to trace one.
All these traces are nonzero before normalization.  The
normalized matrix is independent of its scalar representative.

Let V = gl_2(k)/k I with the projective conjugation action.
Since 2 is a unit this is the trace-zero summand.  The trace
pairing tr(XY) is invariant and nonsingular.  Write A and B
for the normalized images of the first two meridians.  In all
four cases I,A,B,AB form a basis of the full matrix algebra
over k.  Hence any matrix commuting with both A and B is
scalar, and H^0(M;V) = H^0(W;V) = 0.

Vary meridian g_j to (I+e X_j)g_j, with X_j trace free and
e^2 = 0.  Such variations have fixed determinant.  A product
uv has first variation X_u + Ad(u)X_v on its left.  This
identifies infinitesimal solutions of all the relations with
crossed homomorphisms of pi_1(M) to V.  Indeed this rule
first defines a crossed homomorphism on the free group and
the linearized relations make it vanish on the normal
closure of the relators.  Conversely any crossed
homomorphism restricts to such a solution.

The relations are the crossing equations and the corrected
longitude.  A projectively scalar infinitesimal defect with
fixed determinant has zero derivative because 2 is a unit.
Thus one may check the actual matrix derivatives.  Python
uses dual numbers, clearing denominators with adjugates.
Node computes the crossed homomorphism directly.  In both
calculations the rank over k is 54 on 57 variables in every
case.  The three infinitesimal conjugations are independent
by the invariant-space calculation.  Consequently

    H^1(M;V) = 0.

## Lifting over the disk and uniqueness on the boundary

Suppose a remaining map extends as a projective map over W.
The surjection from the boundary gives an injection on H^1
by restriction of crossed homomorphisms.  Thus H^1(W;V)=0.
The relative sequence gives H^1(W,M;V)=H^0(W,M;V)=0.  The
invariant pairing and duality give H^3(W;V)=H^4(W;V)=0.
Euler characteristic is dim(V) times chi(W), hence zero,
so H^2(W;V)=0.  Attaching cells of dimension at least three
to a CW model to obtain a classifying space shows that
H^2(pi_1(W);V) injects into H^2(W;V) and is also zero.

Write O for the unramified quadratic integer ring Z_3[i],
where Z_3 denotes the 3-adic integers.  For each r >= 1 the
reduction

    PGL(2,O/3^(r+1)) -> PGL(2,O/3^r)

is onto by lifting entries of invertible matrices.  Here we
use invertible matrices modulo unit scalars.  Its kernel
is additive V via the class of I+3^r X, with conjugation
induced by the residual representation.  Any homomorphism
at level r on W lifts to the next level, since the defects
of arbitrary set-theoretic lifts form a 2-cocycle by
associativity and a change of lifts adds a coboundary.
The vanishing just proved removes this obstruction.

On M two lifts with the same residual representation are
conjugate at every level.  After conjugating one by a lift
of the previous conjugator, the pointwise ratios define
a crossed homomorphism into V.  Since H^1(M;V) vanishes it
is principal and a congruence conjugation removes it.

In particular any integral projective representation over O
with this residual map kills the kernel of pi_1(M) -> pi_1(W).
Each kernel word is scalar at every level and the intersection
of the powers of 3 in O is zero.  No lifting of an arbitrary
disk representation in characteristic zero is presupposed.

## The exact model over a quadratic field

Use the ring

    D = 6 + 4 sqrt(2),      D^2 - 12 D + 4 = 0,
    z = (D-4)/7,            7 z^2 - 4 z - 4 = 0,
    R = Z[1/2,z],           v = (15 D - 2)/8.

D is a unit with inverse (12-D)/4.  The polynomial of D
is irreducible over the rationals since sqrt(2) is irrational.
The polynomial of z is primitive and irreducible, so it
presents R over Z[1/2] by Gauss's lemma.  Every coefficient
(a+bD)/c in integral.jsonl has both (a+4b)/c and 7b/c dyadic.
It therefore lies in R, even when c is divisible by 7.

For each row, prescribe trace one and determinant D for A,B,
and tr(AB)=v.  Use the following identities in I,A,B,AB.

    A^2 = A-D I,           B^2 = B-D I,
    BA = (v-1) I + A + B - AB.

The equations follow by Cayley-Hamilton and polarization.
Each row supplies four coordinates per meridian.  The checks
verify every crossing, determinant, trace and longitude
exactly.  With h the overpass and x,y the consecutive
meridians, the relation is h x = y h for a positive crossing
and the same with x,y exchanged at a negative one.  The
longitude multiplies signed overpasses on the left in order
and corrects the writhe on the right.  When each inverse is
replaced by its adjugate, the expected product for n crossings
and writhe w is D^((n+|w|)/2) I.

Python works in this algebra.  Node evaluates actual matrices
over the quadratic algebra with r^2 = r-D, namely

    A = [r    0  ]          B = [r  v-1+2D]
        [1   1-r ]              [0   1-r  ].

Their traces, determinants and product trace are as required.

To see that the coordinate model is faithful at three,
reduce D to the determinant of the first normalized meridian,
which in each case is i or -i.  This is a simple root of
the polynomial of D modulo 3.  The root lifts uniquely to
O by correcting one digit at a time.  Irreducibility gives
an embedding of R in O.  Reduction of the prescribed pair
trace and all the other meridian formulas gives the required
normalized tuple over k, as checked individually.

The five constraints on the two matrices A,B, namely two
traces, two determinants and one product trace, have Jacobian
of rank five in eight entries at each residual pair.  Hence
we can lift the actual pair over O one digit at a time.  The
five next-digit defects are removed by a surjective linear
system.  Independence of I,A,B,AB modulo 3 implies their
independence over O.  This makes the multiplication table
faithful and gives an integral representation with the
required residual projective map.

A kernel word must now have its A,B,AB coordinates zero
over O, hence zero over R.  Its scalar is a unit because
the word is invertible with determinant a power of D.
Consequently any specialization of the formulas in which
the two matrices obey the same five constraints also kills
that word projectively.  Surjectivity from M is essential
for obtaining a map on the entire disk group in this step.

## Specialization at seven

The equation for z permits z = -1 in F7.  This sends D to
4 and v to 2.  Equivalently D lifts to 46 modulo 49 at this
branch, so for any recorded denominator containing a single
factor 7 one can substitute 46, cancel 7, and then reduce.
These are the two independent reduction methods in the audit.
For example one can take

    A = [1 3]              B = [1 4]
        [1 0]                  [6 0].

The two matrices have trace one, determinant four and product
trace two.  Every meridian has square determinant.  The
projective image lies in PSL(2,7).  Closing under products
of the generators gives 168 classes in every case, the full
group.  This contradicts [the earlier exclusions][seven].
No candidate among the four can therefore extend over a
homotopy-ribbon disk exterior.

## A second application at eleven

There are four further maps on 19nh_000122860 to consider.
These are rows 12 through 15 of icosa/eleven/bars.jsonl, the
last four PSL(2,11) candidates of the [order-660 test][eleven].
All earlier eliminations for that group are included here.

Apply the same proof now with k = F11, O = Z_11, and with
PGL(2,O) as lifting group.  A is meridian zero and B is
meridian six, counting from zero.  Again the normalized
images have trace one.  The new data, in projective.jsonl,
use

    D = (-5 + sqrt(5))/2,        D^2 + 5 D + 5 = 0,
    v = (-95-19D)/5,             R = Z[1/643645,D].

The quadratic is irreducible since 5 is nonsquare over Q.
Every denominator divides 643645, which is prime to 2 and
11.  The determinant D is a unit with inverse -(D+5)/5.
Its two reductions 5 and 1 at eleven are simple roots.
Both the exact-coordinate and exact-matrix verifications
use the same identities and determinant correction as before,
with this D and v.  The rank of I,A,B,AB is four, the rank of
the constraint Jacobian is five and the tangent rank on M
is 54 for each of the four maps.  Python uses the signed
determinant-one representatives for the tangent calculation.
This has the same result as trace normalization since scalar
multiplication does not affect the conjugation action.
Thus the congruence and faithfulness arguments above show
that every word in the disk kernel is scalar over this R
if any of the respective maps extends.

Reduce at two by D -> w in F4, where w^2+w+1=0.  This sends
v to w+1.  One choice is

    A = [1 w]              B = [1 1]
        [1 0]                  [w 0].

The matrices have trace one, determinant w and product trace
w+1.  Both checks generate 60 projective elements, one by
normalizing nonzero entries, the other by permutations of
the five projective points.  This realizes all of PGL(2,4).
The action on those five points is faithful, since a
projective transformation fixing infinity, zero and one
is the identity.  An index-two subgroup of S5 is A5,
because all transpositions are conjugate and generate S5.
Consequently extension would force an A5 quotient of this
disk group.  The [A5 calculation][five] excludes this.

## Consequences

All 5,184 unit-Alexander inputs now exclude A6.  For
19nh_000122860 the previous [A5 calculation][five] and
[transfer computation][boundary] excluded the smaller
A5, S5, PSL(2,7) and PGL(2,7) cases.  The [order proof
through 659][eight] applies since PSL(2,8) was already
excluded everywhere.  More explicitly, the commutator
of a noncyclic quotient is nontrivial and perfect.  Below
660 its simple quotient is unique as a quotient kernel,
since two distinct such kernels would give an image of order
at least 60 squared.  It is therefore characteristic in the
commutator.  The possible simple groups are A5, PSL(2,7),
A6 and PSL(2,8) by the nested order arguments.  The first
two give the excluded conjugation images.  For the last
two, the quotient order forces the whole quotient to equal
that simple group.

This proves the strict bound of 660 on this diagram.  Below
720 the only additional possible simple commutator quotient
is PSL(2,11) by the [remaining order argument][orders].
Here again the order forces the whole group to equal that
simple group.  We have just excluded it everywhere.  The
5,181 diagrams already handled below 720 are joined by
19nh_000122860.  Two diagrams retain unresolved S5 maps.

[orders]: icosa/eleven/ORDERS.md

[local]: icosa/eleven/boundary/eight/six/seven/affine/base/LOCAL.md
[six]: icosa/eleven/boundary/eight/six/README.md
[seven]: icosa/eleven/boundary/eight/six/seven/README.md
[boundary]: icosa/eleven/boundary/PROOF.md
[triple]: tri/PROOF.md
[five]: icosa/PROOF.md
[eight]: icosa/eleven/boundary/eight/PROOF.md
[eleven]: icosa/eleven/PROOF.md
