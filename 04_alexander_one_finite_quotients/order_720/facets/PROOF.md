# The three order-720 tests

## Scope

Let K be one of the 5,184 census diagrams in delta.in, with
unit Alexander polynomial.  Let X be its exterior, M its zero
surgery and W the exterior of a smooth or locally flat disk
bounded by K in the four-ball.  Assume pi_1(X) -> pi_1(W)
is onto.  In particular this hypothesis holds for ribbon
disks.  A parallel disk kills the preferred longitude, the
boundary of W is M, and W has the integral homology of a
meridional circle.  See [the embedded local proof][local].

Except on the six diagrams in left.json, **every quotient
of pi_1(W) of order at most 720 is cyclic**.  No disk is
assumed to realize any surviving map.  This is a restriction
on disk groups.  It gives no obstruction to a disk group
equal to Z, and proves no new nonsliceness statement.

By [the order argument](ORDERS.md) and [the earlier result][base]
it suffices to treat three epimorphism targets containing
PSL(2,9) with index two.  The earlier S5 exceptions are among
the six diagrams.  All computations use labelled diagrams and
the frozen population in the nested archive.

## 1. Enumerating the maps

Write k = F3[i] with i^2 = -1.  Encode a+bi by a+3b with
0 <= a,b < 3.  Use the ten points k and infinity in that
order.  The group acts by projective matrices A, optionally
preceded by the field automorphism s of cubing.  The bits
for nonsquare determinant and field automorphism have weights
one and two.  Let G_j contain the elements with code 0 or j.
The names for j = 1, 2, 3 are PGL(2,9), S6 and M10.  For
nomenclature see [the discussion of the extensions][names].
Only the concrete permutation groups are needed here.

A surjection onto G_j must send a meridian to its outer
coset, since all meridians are conjugate and generate.  Work
up to simultaneous inner conjugation in G_j.  Index elements
by lexicographic order starting at zero.  At a crossing
with overpass h the signed relation is h x = y h where x,y
are the successive meridians for a positive crossing and in
reverse order for a negative one.  The traversal convention
and surgery word are in [the bar proof][bar].

The CUDA enumeration starts with all invertible matrices and
deduplicates the resulting permutations.  For each outer
conjugacy class it fixes one seed meridian to its minimum,
then tries every tuple on the remaining seeds in the class.
The plan closes by forward or reverse conjugation and checks
the unused relations.  Every tuple gives at most one map.
The host decodes each successful tuple again and verifies
the constant count.  For each class of nonconstant maps
the multiplicity with the seed fixed is the order of its
centralizer in G_j for the seed value divided by the order
of the simultaneous stabilizer of the whole tuple.  Both
replays check the total number of hits this predicts.

The CPU enumeration generates permutations from translations,
negative inversion and an outer generator.  It branches on
arc domains.  Each deletion excludes a color unsupported
by a relation, and choosing a representative under the
remaining stabilizer preserves at least one representative of
every solution orbit.  At a leaf it checks every relation and
canonicalizes independently.  The complete lists agree after
sorting within diagrams, including generated group order and
longitude.  Proper subgroup images cannot furnish the proposed
surjection.  In every other case the longitude must die.

## 2. The marked central lift

Let n denote the signed meridional exponent on W.  Write s
for identity at j = 1 and cubing otherwise.  Put a = 1 if
j = 2 and a = 1+i otherwise.  There is a unique function d
on Z with d(1) = a and d(r+t) = d(r) s^r(d(t)), by taking
powers of (a,s) in the semidirect product.  Pull the proposed
map back to the matrix group by adjoining the exponent and
requiring

    R(g) = (A_g,s^n),    det A_g = d(n).

Composition on the matrices is A_g s^n(A_h).  Each exponent
has exactly two permitted matrix lifts since d(n) has the
required square class.  The kernel over the marked group
is the central pair of signs.  The pullback obstruction lies
in H^2(pi_1(W);F2), which injects into H^2(W;F2) = 0 by
attaching cells of dimension at least three to obtain a
classifying space.  The marked lift therefore exists.  Its
first meridian may be fixed by the sign of the exponent.

Given this first sign, conjugation along the underpasses
forces all other lifts.  The overpass sign cancels during
conjugation.  In the actual longitude product all the overpass
signs must be retained.  Multiply signed overpasses on the left
and correct by the inverse writhe power of the first meridian.
The lifted longitude has to be identity.  One replay propagates
forwards, the other backwards.

## 3. Group homology and a signed lift at three

Every map extending to W sends [M] to zero in H_3 of the
group, by the boundary exact sequence and a classifying map.
We use the explicit normalized bar cycle and right-coset
transfer of [the bar proof][bar].  For each recorded positive
Sylow test, the witness is a 3-cocycle with values modulo
the subgroup order N, where N is 16, 9 or 5.  It is stored on
triples with last entry a generator.  Complete the rest using

    f(a,b,cd) = f(b,c,d) - f(ab,c,d) + f(a,bc,d) + f(a,b,c).

Both checkers test normalization and the cocycle equation on
all quadruples before evaluating the transfer.  They choose
different coset representatives and assemble the closing
longitude chain differently.  A single nonzero certificate
suffices.  We do not require a proof that the stored bank
detects every nonzero class.

There is another compulsory lift.  In G_j use the subgroup
P of translations of k, identified with F3^2.  Let epsilon
be 1 throughout G_3, and the quotient sign in the other two
groups.  For right coset representatives r of P write

    r g = b(r,g) (r.g),     b(r,g) in P.

Here r.g denotes the representative of the new coset.
Define

    F(g,h) = sum_r epsilon(r) det(b(r,g), b(r.g,h)) in F3.

The equality b(r,gh) = b(r,g) + b(r.g,h), bilinearity and
epsilon(r.g) = epsilon(r) epsilon(g) give the signed cocycle
identity

    F(g,h) + F(gh,u) = epsilon(g) F(h,u) + F(g,hu).

The group E of order 2160 therefore has multiplication

    (g,x)(h,y) = (gh, x + epsilon(g)y + F(g,h)).

For constant epsilon the lift exists by H^2(W;F3) = 0 as in
Section 2.  Otherwise use the sign local system on W over F3.
H^1(M;sign) vanishes because the Alexander module vanishes
and the meridian acts by -1.  More explicitly the infinite
cyclic cover of X has vanishing H_1 and its H_0 contributes
no Tor at t = -1.  The boundary torus and filling solid torus
are acyclic for this character.  Duality over F3 gives the
same H^1 conclusion.  The surjection on fundamental groups
gives H^1(W;sign) = 0 and H_1(W,M;sign) = 0 as in [local].
By duality H^3 vanishes and so do degrees zero and four.
Euler characteristic zero then gives H^2(W;sign) = 0, which
again kills the group obstruction.

One can fix the kernel coordinate of a chosen meridian.
For trivial action use the exponent, for sign use conjugation
by a kernel element since 2 is invertible.  The replays solve
the crossing equations for these coordinates as a linear
system over F3 and check uniqueness with the chosen coordinate
fixed.  They test the lifted longitude and, if it is identity,
a transfer from the order-27 subgroup above P.

The lifts X,Y of translations by 1,i have order three and
their commutator Z generates the kernel.  The subgroup is
written Y^b X^a Z^c with central coordinate product rule
c+c'+a b'.  The two implementations check this whole table
and the normalized cocycle

    f((a,b,c),(u,v,w),(l,t,s)) = (cu + auv - a^2 v)t

on all quadruples over F3.  One uses F3 directly and one
embeds it by multiplication by nine into Z/27.  The transferred
evaluation must vanish.  With different choices of section
and fixed meridian, each implementation gives the same recorded
nonzero witnesses and survivor set.

## 4. Local Fox tests with a multiplier

Let a representation over a field F extending over W preserve
a nonsingular bilinear form up to multiplier c^n, where n is
the exponent.  Apply [the local length lemma][local] with
involution on F[t,t^-1] given by t -> c^-1/t and fixing F.
Indeed t^n R(g) then preserves the corresponding sesquilinear
form.  At each invariant irreducible prime away from the
meridian determinant det(I-t R(mu)), the same proof applies
word for word.  For clarity, H_1(W,M) vanishes by surjectivity,
H_0 vanishes because the meridian block is invertible, and a
nonzero square minor gives torsion H_1(M) locally.  Duality
and Euler characteristic give H_2(W) = 0 locally.  The length
of H_1(M) is twice the length of H_1(W).  Thus an odd valuation
is impossible.  Zero determinants provide no conclusion.

The recorded divisor q has nonzero constant and is monic.
The checks verify for h = floor(deg(q)/2) the identity

    t^(|F|^h+1) = c^-1 mod q.

This implies q is squarefree since the right hand constant
is nonzero and the exponent is prime to the characteristic.
It also proves each irreducible divisor is fixed individually
by the involution since the inverse-scaled root is a Frobenius
conjugate.  Both programs check q is coprime to the meridian
determinant or a multiple, q divides the minor to the stated
odd power and the remaining quotient is coprime to q.

The Fox row at h x = y h is

    z_y - t R(h) z_x + (t R(y)-I) z_h.

The first calculation drops the last relation and the first
meridian block and computes a matrix pencil determinant.
It uses a nonsingular specialization and a characteristic
polynomial, or removes powers of t by row operations.  Over
prime fields the second calculation uses FLINT, drops the
first relation and last meridian block, and uses column
nullspaces in the singular case.  The signed choice of a row
and the choice of an omitted meridian affect these tests only
by Laurent units.  The dual systems must agree up to that unit.

For the k-valued systems below the second calculation instead
uses scalar evaluation in the cubic extension of k with
v^3 = v+1.  This is a field since v^3-v has trace zero and
1 has trace two.  Invertibility of all 728 nonzero elements
is checked.  The plan sets one seed block to zero and treats
the other seeds as variables.  Forward propagation solves
for z_y with unit pivot.  Backward propagation solves for
z_x with pivot -t R(h).  It omits the final redundant test,
computes the smaller determinant and restores t^d for each
backward step of block size d.  The missing pivot scalars
are units independent of t.  Thus the result is a polynomial
of degree at most d times one less than the crossing count,
up to a constant.  For degree bound D, Newton interpolation
uses D+1 distinct nonzero arguments, with one extra check.
All recovered coefficients lie in k.

### Permutation systems

On ten points use the sum-zero permutation representation
over F241, with its invariant nonsingular dot product.  The
dual computation works on the quotient by the constant vector.
They are isomorphic as ten is a unit.  The same construction
on six points is used below in characteristics prime to six.

### Five systems over k

For an ordinary matrix A write

    T(A) = Sym^l(A) tensor Sym^r(A^(3))

where the superscript (3) cubes every entry.  The pairs (l,r)
are (1,0), (1,1), (2,0), (2,1), (2,2).  The symmetric powers
of degree at most two have nonsingular forms with multiplier
det(A)^l from the product of the alternating form, projected
to symmetric tensors.  This works since two is invertible.
Thus T has multiplier det(A)^(l+3r).

Use T directly for j = 1.  For semilinear groups and l = r
implement the field action by swapping the tensor factors.
This preserves the form.  In both cases c = a^(l+3r).
The multiplier on any word is determined by that on meridians.

Otherwise take the direct sum T(A) and T(A^(3)), with field
action interchanging the summands before applying A.
The two block multipliers at a meridian are b = a^(l+3r)
and h = a^(r+3l).  Choose c in k with c^2 = b h, possible
since b h = a^(4l+4r).  Weight the two forms by 1 and b/c.
The off-diagonal meridian then scales the combined form by c.
This verifies the multiplier condition also in this case.

### Six-point and spin systems

The action of S6 on unordered partitions into two triples
identifies it with G_2 by explicit enumeration.  Also use the
twist by conjugation with an element of G_1 outside PSL(2,9).
The field characteristics used here are 7, 17, 23, 29 or 241.

For adjacent transpositions use four-by-four matrices U_i
satisfying U_i^2 = 3I and

    U_i U_j + U_j U_i = -3I  for adjacent distinct indices,
                          0  for nonadjacent distinct indices.

They are similitudes of a common nonsingular alternating
form with multiplier three.  The defining relations of S6
hold projectively.  For the braid relation both triple
products equal -3(U_i+U_j) by direct expansion.  cliff.py
constructs these matrices from a diagonalized Gram matrix.
second.py uses tensor products of two-by-two matrices and
orthogonalization in the opposite order.  Both check the
relations and the form.

On a permutation with exponent n of matching parity, choose
a word of adjacent transpositions of length l and take its
matrix product times 3^((n-l)/2).  Two such choices differ
by a sign, using the relations above.  This defines another
marked central double cover.  The Section 2 argument supplies
a lift over W with either prescribed initial sign.  Thus for
G_2 both the ordinary and twisted spin systems are compulsory,
with c = 3, along with the two deleted permutation systems.

For j = 1,3 restrict the lift of Section 2 to the index-two
subgroup of even exponent n = 2k.  There the field action is
trivial.  Set beta = a for j = 1 and beta = a^2 for j = 3.
Since d(2) = beta^2, replacing A by beta^(-k) A gives an
SL(2,9) representation.  Its projection is in A6.  Use either
the six-point deleted action of A6 or the linear spin action
of SL(2,9).  To construct the latter, lift each consecutive
3-cycle to the unique preimage of order three in SL(2,9)
and likewise to a spin matrix of order three.  sixstep.py
checks all generator edges, visits exactly 720 elements,
checks their projections and the invariant alternating form.
These checks give the desired homomorphism, including the
central sign.  Indeed the product U_1 U_3 / 3 above the
disjoint pair (12)(34) squares to -I by anticommutation.
This element of A6 has order two, so squaring a preimage
in SL(2,9) gives a central element.  The homomorphism must
therefore send the nontrivial central sign to -I.

Induce this representation to the full group to obtain
respectively dimension ten or eight, with c = 1.  One can
use the whole marked lift group for this induction and then
restrict to W.  It is exactly the two-block rule in sixstep.py.
The dual implementation changes the coset representative
and solves all sign equations at once.  It may try all sign
solutions and records the one yielding the same normalized
minor.  Only the extending primary representation is used
for the logical exclusion.

If the projective meridian has order m, permutation systems
are killed by the polynomial X^m-1.  In a spin system its
m-th power on each block is a sign times c^(m/2).  Here m
is even since the meridian is outer.  Thus the meridian
denominator has no prime factors outside 1-c^m t^(2m).
For induced spin with j = 3 and m = 8 the square projects
to order four in A6.  A lift of an element of projective
order four in SL(2,9) has fourth power -I, since otherwise
its square would be a noncentral involution, impossible
in SL(2,9) by diagonalizing it.  The central sign acts as
-I in the spin system.  Thus t^8+1 suffices in that case.

## 5. Conclusion

An extending epimorphism survives each applicable test.
The lists in left.json index the 22 maps meeting the tests
used here, all supported on the six indicated diagrams.
The count and order deductions are detailed in [README.md](README.md)
and [ORDERS.md](ORDERS.md).  Neither a nonzero value on an arbitrary
knot representation nor the absence of all such maps proves
that the knot is nonslice.

[base]: climb/PROOF.md
[bar]: climb/icosa/eleven/boundary/PROOF.md
[local]:
  climb/icosa/eleven/boundary/eight/six/seven/affine/base/LOCAL.md
[names]:
  https://www.kurims.kyoto-u.ac.jp/EMIS/journals/SIGMA/2011/009/sigma11-009.pdf#page=11
