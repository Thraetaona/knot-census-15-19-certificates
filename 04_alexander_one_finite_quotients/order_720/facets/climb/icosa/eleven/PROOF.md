# Extending projective maps through a disk exterior

Let X be the exterior of a census knot in S^3, M its zero surgery,
and W the exterior of a smooth or locally flat proper disk in B^4
with that boundary knot.  Assume pi_1(X) -> pi_1(W) is surjective.
The preferred longitude bounds a parallel copy of the disk, so
the induced map pi_1(M) -> pi_1(W) is also surjective.  We use
H_*(W;Z) = H_*(S^1;Z) with the meridian as generator in degree
one.  See the nested proofs for the standard exterior facts.

## Claim

For 5,183 of the 5,184 diagrams specified in the embedded census,
there is no epimorphism from pi_1(W) to PSL(2,11).  The only
exception to this conclusion here is 19nh_000122860.

For the 5,181 diagrams already covered by the order bound in
boundary/README.md, every finite quotient of pi_1(W) of order
strictly below 720 must be cyclic.

Indeed the knot commutator is perfect because the integral
Alexander module is zero.  The Alexander matrix has a unit square
presentation determinant.  If a finite quotient B is noncyclic,
its commutator is nontrivial and perfect and has a nonabelian
simple quotient S.  By the direct product argument in
boundary/eight/PROOF.md, the maximal proper normal subgroup
defining S is unique below 3600 and is therefore normal in B.
By the nested order arguments and ORDERS.md the options for S
are A5, PSL(2,7), A6, PSL(2,8) and PSL(2,11).  For the first
two the conjugation image of B on S contains Inn(S) and lies
in Aut(S).  These images are covered by the previous proofs
including the added exclusions in boundary/PROOF.md.  For the
last three, B itself must equal S up to isomorphism by order.
Only the last possibility is new.

## Enumerating the representations

Index PSL(2,11) by the lexicographic order of permutations of
0,...,10,infinity in its projective line action.  Each has two
SL(2,11) representatives, sorted by row entries.  All meridians
are conjugate.  At a positive overpass h the consecutive
meridians x,y satisfy h x = y h.  For a negative one interchange
x and y.  With h known either adjacent value determines the
other.  The sign convention and bound input diagrams agree with
the previous packages.

The CUDA program lists matrices of determinant one modulo sign.
It chooses generating meridians by closure under the above rule.
For each nonidentity class it fixes the first seed to the least
element of the class and enumerates every value of each other
seed in it.  The class sizes are 55, 60, 60, 110, 110, 132, 132.
Each tuple determines at most one solution.  The program checks
all remaining relations, replays hits on the host, records
constant solutions as a count check, and canonicalizes other
solutions under simultaneous inner conjugacy.

Independently, ordered.cpp generates the group by translation and
negative inversion.  It maintains allowed subsets for every arc,
deleting unsupported values using the crossing equations.  Each
deletion preserves every full solution.  It branches on a small
remaining domain, retaining representatives under the subgroup
fixing previous choices.  This symmetry is valid since conjugation
commutes with the equations.  It checks complete tuples.  The
two calculations agree on all classes, image orders and
longitudes.  The local audit also checks closure of the seeds
and total assignment and hit counts by orbit-stabilizer.
Nonconstant classes with image order 60 cannot be surjections
onto the group of order 660.

For any extending map to the projective group, the central
obstruction to lifting lies in H^2(pi_1(W);F2).  This injects
into H^2(W;F2) = 0 by making a classifying space by attaching
cells of dimension at least three to a CW model.  Choose the
sign of the initial lift by the mod-two exponent homomorphism.
The other signs are then forced by the successive conjugations.
Thus both the original map and this chosen lift must kill the
preferred longitude.  We multiply the signed overpasses in
traversal order on the left and correct the writhe by a right
meridian power.  Both lifted computations agree.

## Nine self-dual representations

Apply the local valuation lemma of
boundary/eight/six/seven/affine/base/LOCAL.md to these lifts.
Under the stated surjectivity hypothesis a nonzero square Fox
minor must have even valuation at every self-reciprocal
irreducible prime coprime to t and det(I-t R(mu)), where mu is
the meridian.  The coefficient system uses the exponent
homomorphism and a representation R with a nondegenerate
invariant bilinear form.  The duality argument only needs an
isomorphism with the dual.  Alternating forms are allowed.

Over F11 take Sym^r of the natural module, r = 1 through 7.
In the monomial basis X^(r-i) Y^i the invariant form has entries
(-1)^i / binom(r,i) on the antidiagonal and zero elsewhere.
The symmetric projection in the tensor power of the determinant
pairing gives this form, since r! is a unit.  The second program
uses evaluation coordinates on homogeneous polynomials on the
dual action, equivalent by the invariant form.

Over F241 take first the sum-zero submodule of the permutation
module on the twelve projective points.  The dot product is
nondegenerate there since 12 is invertible.  The second
calculation uses the quotient by constants.  Next take
v_i = (i,1) at affine points and (1,0) at infinity.  Define

    g v_i = a_i(g) v_(gi),
    R(g) e_i = chi(a_i(g)) e_(gi).

Here chi sends 2 in F11* to the least positive residue of order
ten in F241* and sends zero to zero.  Multiplicativity follows
by composition.  The pairing with entries chi(det(v_i,v_j))
is invariant since g preserves determinants.  Its nonsingularity
is checked directly.  The second program reconstructs inverse
weights by the signed permutation on nonzero vectors and uses
the contragredient module.  Both programs agree on every
excluded minor up to a scalar and power of t.

In full.cpp the last crossing relation and first arc column are
omitted.  For a matrix pencil the code tries a nonsingular
specialization, then a characteristic polynomial.  It can
instead remove powers of t from dependent rows after invertible
row operations.  A zero result supplies no exclusion.  The
independent FLINT program omits the first relation and last arc
column, changes row signs and uses either a nonsingular
specialization or column nullspaces.  The witness polynomial
may guide the chosen evaluation point.  It supplies no matrix
entries.  For a chosen point u and C = A + u B the formula is

    det(A+tB) = det(C) det(I + (t-u) B C^(-1)).

The two omitted meridians are conjugate.  The two knot exterior
minors therefore differ by Laurent units for these tests.
Each prime witness is checked for irreducibility, reciprocity,
multiplicity and coprimality.  The replay derives the meridian
determinants by weight pairs and permutation cycles in Python,
and traces of powers with Newton identities in Node.

## Transfer and specialization

On the last 24 tuples, use the normalized C5 cocycle

    f(a,b,c) = a floor((b+c)/5) mod 5,

with representatives from 0 through 4 in the cyclic subgroup
with projective indices 0,1,3,4,2 in exponent order.  The
subgroup is of index 132.  The fundamental cycle and transfer
proof are given in boundary/PROOF.md.  A map extending over W
takes [M] to zero in group homology because M is the oriented
boundary of W.  The transferred evaluation must vanish.  The
two choices of coset representatives and cycle implementations
agree and exclude twelve tuples.

Of the twelve tuples left, eight are excluded by the exact
lifting and reduction argument in RIGID.md.  The last four
belong to 19nh_000122860.  No extension is inferred from any
map passing these tests.
