# Rigid lifts for linear and semilinear projective quotients

## 1. Boundary and coefficients

Let X denote a knot exterior, W the exterior of a smooth or
locally flat properly embedded disk in the four-ball bounding
that knot, and M the zero surgery.  Assume pi_1(X) maps onto
pi_1(W).  As in the [earlier argument][lift], M is the boundary
of W and pi_1(M) maps onto pi_1(W).  In particular the preferred
longitude dies, and W has the homology of the meridional circle.

Write k = F3[i], i^2 = -1, and O = Z_3[i] for the unramified
quadratic 3-adic integer ring.  The involution sigma sends i to
-i.  The three groups of [the nested audit][audit] act on the
projective line over k.  Their indices in the data are

    1   PGL(2,9)    nonsquare determinant, linear
    2   S6          square determinant, semilinear
    3   M10         nonsquare determinant, semilinear.

The last two columns describe the meridians.  The representation
space for the deformation calculation is

    V = gl_2(k)/k I = sl_2(k)   as a six-dimensional F3-space.

Here 2 is invertible.  If a meridian acts by h sigma^e on column
vectors, it acts on V by X -> h sigma^e(X) h^-1.  The real part
of tr(XY) is an invariant nonsingular F3-bilinear pairing.  Indeed
the trace form is nonsingular over k and any nonzero value can
be scaled to have real part one.  The real part of a+b i is a.

The ordered list in [left.json](facets/left.json) is fixed by
the previous proof.  Within each family we use zero-based indices.
Both checkers recover the signed crossing word from the original
PD.  Positive letter h at step u denotes the relation

    h x_u = x_(u+1) h.

For a negative letter interchange u and u+1.  The longitude
is the reverse signed overpass word corrected for the writhe
at the first meridian.  We use the same choices as in the
earlier audit.

## 2. The tangent calculation

The initial value z_g of a crossed homomorphism at a meridian is
a vector in V.  Propagate it by

    z_(g h) = z_g + g z_h,      z_(g^-1) = -g^-1 z_g.

The crossing equations give all constraints for X.  Adjoining
the equation of the preferred longitude gives all constraints
for M.  This follows by first applying the rule on the free
group and then checking that it kills the relators and all
their conjugates.  Principal crossed homomorphisms have
dimension six in all 22 cases.  This also checks H^0(M;V)=0.
Subtract those six dimensions to obtain

    Family   indices       dim H^1(X;V)    dim H^1(M;V)
       1       0..3             2                0
       1       4..5             2                2
       2       0..1             1                0
       2       2..5             1                1
       3       0..9             1                0

Python computes crossed homomorphisms directly.  Node lifts
entries arbitrarily modulo 9 and perturbs each meridian on
the left by I+3X.  The variation of the relation defect divided
by three sees exactly the crossed homomorphism, because products
of two perturbations are zero modulo 9.  Subtracting the base
defect removes the error of the arbitrary lift.  In projective
coordinates the residual defect is scalar.  Normalize by its
bottom right entry and take the diagonal difference and the two
off-diagonal entries.  These three k-coordinates give the
quotient by scalars.  This explains why a failure of the base
lifts themselves to obey a relation modulo 9 causes no problem.

## 3. Why a rigid lift must factor

Fix a row with H^1(M;V)=0 and assume the residual quotient
factors through pi_1(W).  Restriction of crossed homomorphisms
gives H^1(W;V)=0 by surjectivity.  The invariant space is zero.
The relative sequence gives zero in degrees zero and one for
(W,M).  Self-duality and Poincare-Lefschetz duality kill degrees
three and four on W.  The Euler characteristic with these
coefficients is six times chi(W), hence zero.  Consequently

    H^2(W;V) = H^2(pi_1(W);V) = 0.

For the second equality, attaching cells in dimensions at least
three to get a classifying space gives an injection into the
first group.  One may use a CW model throughout.

Use PGL(2,O/3^r) with the involution adjoined.  Its multiplication
is (h,e)(g,f) = (h sigma^e(g), e+f).  The reduction from level
r+1 to r is surjective by lifting matrices, and its kernel is
additive V via the class of I+3^r X.  The conjugation action is
the one in Section 1.  At each step an arbitrary lifting of
the images on W gives a defect 2-cocycle by associativity.
The displayed vanishing makes the defect a coboundary, so
correcting the lifts gives a homomorphism.  The discrete
involution component stays fixed throughout.

Two lifts on M agreeing at level r have pointwise ratios in V,
forming a crossed homomorphism.  Vanishing of H^1(M;V) makes
it principal, so conjugation makes the lifts agree at level
r+1.  First lifting a previous conjugator proves conjugacy
inductively at every level.  Thus any integral projective
semilinear lift on M kills the disk kernel at every level.
The intersection of all powers of three is zero, so it kills
that kernel over O.  This is the semilinear version of the
[compulsory-lift argument][lift].

We apply this to explicit lifts whose coefficients belong to
number fields.  If an exact matrix identity holds at one
embedding of a field it holds over the field.  At another place
where the matrices and their inverses are integral it therefore
holds after reduction as well.  This observation will be used
only after verifying that the characteristic-zero matrices do
arise from the rigid projective action.

## 4. The linear family

The four files clean.164.i.k contain

    [index, diagram, meridians, word, k, polynomial, z, rows].

The polynomial is D^2+8D-4.  An entry [u,v,b] means
(u+vD)/b.  Every denominator is a unit at 3, 5 and 11.
Normalize each residual meridian to trace one, write X for the
first and Y for the one numbered k, and let D denote the common
determinant.  The checkers verify the following facts over k
(the field in Section 1).

* D solves this polynomial with nonzero derivative, and the
  prescribed z reduces to tr(XY).
* I,X,Y,XY form a basis.  The prescribed rows in that basis
  give exactly the normalized residual meridians.
* The five constraints tr(X), tr(Y), det(X), det(Y), tr(XY)
  on the eight entries have Jacobian of rank five.

Lift the root D to O one digit at a time.  At every subsequent
precision correct the eight entries of the pair to repair all
five constraints.  The surjective Jacobian solves that linear
system at every step.  The basis stays a basis by reduction.

The polynomial has discriminant 80, so it is irreducible over
the rationals.  Over this field the identities

    X^2 = X-D I,     Y^2 = Y-D I,
    YX = (z-1) I + X + Y - XY

follow by polarizing Cayley-Hamilton.  Python uses these
identities to check all products.  Independently Node works
in the free quadratic extension algebra r^2-r+D=0, with

    X = [ 0  -D ]       Y = [ r  z-1+r ]
        [ 1   1 ]           [ 0   1-r  ].

Both pairs have the same five invariants.  Both calculations
check all crossing equations, trace and determinant for every
row, and the corrected longitude, with the inverse implemented
by the adjugate and the common determinant.  The abstract
basis check applies to the lifted pair over O.

If a disk-kernel word dies projectively, its last three basis
coefficients vanish over O and therefore over the quadratic
field.  The coefficients use only D, D^-1 and denominators
invertible at the two reductions below.  Since the polynomial
is monic the reductions are well defined.  Use D=1 over F5
and D=4 over F11.  Substitution of pairs with the same five
invariants gives noncommuting projective images of orders 60
and 660, respectively.  One check enumerates normalized
matrices, the other enumerates projective permutations.  The
first reduction is ramified, which is harmless since only a
ring map is needed at this step.  Either order contradicts
the [strict bound][lift] for 18nh_00036377.

## 5. Exact semilinear models

The files fixed.1490.3.i and fixed.6750.2.0 contain

    [family, index, diagram, meridians, word, f, words,
     root_mod_3, matrices].

The companion files form.i.json and sixform.0.json contain

    [root_approximation, J, B, d, U].

The degree of f is 4 for M10 indices 0 through 7, 3 for the
other two M10 maps, and 16 for the S6 model.  Coefficients
are listed constant first.  A scalar is a row of coefficients
of degree below deg(f) followed by a positive integer divisor.
The 6 by 6 matrices are flattened in row order.  Both programs
prove irreducibility by reduction modulo 7.  Python tests
gcds with x^(7^j)-x and the final Frobenius power.  Node
tests invertibility of Frobenius and fixed-space dimension
one.  For the latter, invertibility excludes nilpotents, and
each finite-field factor contributes one fixed dimension.

For the approximation b at p write e=v_p(f(b)), r=v_p(f'(b)).
The tests require e>2r.  Newton iteration changes b by a
multiple of p^(e-r), keeps the derivative valuation r and
raises the error valuation at least to 2(e-r).  Thus there
is a root congruent to b modulo p^(e-r).  For every scalar
used at that place the valuation of its divisor is less than
e-r.  Divisibility of the numerator and its required residue
can therefore be tested directly at b.

Write A_j for the matrices.  Both programs verify exactly

    J^2 = d I,       B^t = B,        J^t B = B J,
    A_j J = -J A_j,                 A_j^t B A_j = B,

as well as all crossing relations and the full longitude.
Python uses the integral coordinate leading(f) times x, and
tests an explicit inverse polynomial by multiplication.
Node uses a shifted variable for degrees four and sixteen
and computes inverses by the characteristic recurrence.
All inverse identities are checked.  No floating-point
approximation is used for these equations.

At the certified 3-adic place the matrices are integral and
the form B is nonsingular modulo three.  For residual
meridian representatives h_j set

    F_j(Z) = h_j sigma(Z) h_j^-1,
    H = h_0 sigma(h_0),     v = 2 H - tr(H) I.

Use the list of words applied to v through the F_j as six
basis elements.  Scaling h_0 changes v only by a nonzero
F3 scalar.  Both programs check independence of this basis,
that the reductions of A_j are exactly F_j, that d reduces
to -1, and that J and B reduce, up to separate signs, to
multiplication by i and to the real trace pairing.

## 6. Recognition as a projective lift

This step matters because rigidity in the projective group
does not assert rigidity in a full six-dimensional linear group.

Scale J by a 3-adic unit so J^2=-I and J reduces to the chosen
multiplication by i.  The equation for the scalar is solvable
by digit lifting since d reduces to -1 and 2 is a unit.
The lattice becomes a free O-module of rank three.  Indeed,
lift three vectors of a k-basis.  These and their J multiples
are a basis over Z_3 by their reductions.

Make B agree modulo three with the chosen real pairing by
adjusting its sign.  The O-valued form

    C(X,Y) = B(X,Y) - i B(JX,Y)

is symmetric and O-bilinear, by J^t B = B J and J^2=-I.
It reduces to tr(XY), hence is nonsingular.  Each A_j is
sigma-semilinear and sends C to its conjugate.  Lift the
residual identification isometrically with the trace form
on sl_2(O).  In detail, a discrepancy 3^r E between two
Gram matrices modulo 3^(r+1) is corrected by a basis change
I+3^r T using T = -G^-1 E/2 modulo three, where G is the
common residual Gram matrix and E is the current matrix minus
the target after dividing the error by 3^r.  The compatible
changes converge over O.

Compose each transported A_j on the right with entrywise
sigma.  This produces a linear orthogonal transformation of
the trace form.  Its determinant is +1 since it reduces to
an adjoint transformation, and +1 and -1 differ modulo three.
The adjoint action has determinant one by its action on the
full matrix algebra and its splitting off the scalar line.

Each of these orthogonal transformations is conjugation by
an invertible two by two matrix over O.  Start with any lift
of its residual conjugating matrix.  A discrepancy I+3^r T
at the next digit has T skew-adjoint for the trace pairing
modulo three.  The map Z -> [Z,-] from sl_2(k) to that
skew-adjoint space is injective, since the centralizer of
all trace-zero matrices consists of scalars.  Both spaces
have dimension three over k, so the discrepancy can be
repaired by conjugation with I+3^r Z.  Iteration proves
the claim.  The semilinear projective action on sl_2(O)
is faithful since the scalar action of O detects sigma
and the linear kernel consists exactly of unit scalars.
Consequently the verified relations give an integral
semilinear projective representation lifting the original
one.  Section 3 applies.

## 7. Consequences

For the eight quartic maps take p=5 and b=24.  For the
degree-sixteen map take p=5 and b=1.  The precision checks
of Section 5 apply to every meridian matrix.  The given
three by six matrix U has rank three and satisfies

    U A_j = Y_j U  modulo five

for invertible three by three matrices Y_j.  Thus the
quotient action also kills every disk-kernel word under
the extension hypothesis.  Python enumerates products of
these matrices, while Node enumerates permutations of the
125 column vectors.  Each group has order 60 with
noncommuting generators.  This contradicts the strict
bound on each of the three diagrams in question.

There are two S6 maps here on 19nh_000122860.  The subgroup
generated by the pairs of corresponding meridians has order
720 and projects bijectively onto both groups.  Its graph
therefore identifies their kernels.  This transfers the
degree-sixteen exclusion to the second map.

For the two cubic maps, f=25x^3-x^2-x+1.  The trace of the
square of the first meridian is 2x-2.  Its field trace is
2/25-6=-148/25, which is not an integer.  If this meridian
had finite order, that trace would be a sum of roots of
unity and hence an algebraic integer, whose field trace
would be integral.  Thus these exact lifts have infinite
image and are forced if the residual maps extend.  There
is no contradiction from this fact alone.

After removing the 14 excluded maps there are 8 maps on
4 diagrams.  The two previously unresolved S5 diagrams
belong to those four.  Applying the [order reduction][orders]
proves the bound for 5,180 diagrams through order 720.
This is a conditional statement on disk-group quotients.

[lift]: facets/climb/PROOF.md
[audit]: facets/PROOF.md
[orders]: facets/ORDERS.md
