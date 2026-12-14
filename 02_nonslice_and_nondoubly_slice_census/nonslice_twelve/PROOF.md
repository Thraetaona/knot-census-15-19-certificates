# A rational Alexander quotient and a six-sheet test

## Statement

The twelve supplied diagrams listed in README.md do not bound
locally flat proper disks in the 4-ball.  In particular none is
smoothly slice.  This proof applies without assuming that the knot
group maps onto the disk group.

The point of the six-sheet test is that the relevant ordinary
Alexander polynomial vanishes at primitive sixth roots.  The
first homology of the six-fold branched cover need not be finite.
We get the required characters from the infinite cyclic cover.
We allow both their orders and the number of sheets to increase
on the disk exterior.  Sections 5 and 6 justify why the finite
certificates survive these increases.

## 1. Topology and a length calculation

Suppose a disk exists.  Let X be the knot exterior, W the disk
exterior, M its boundary, mu a meridian, and e the exponent
taking mu to 1.  The disk has a product tubular neighborhood.
Mayer-Vietoris with this neighborhood gives W the integral
homology of the meridional circle.  Its normal push-off has
linking number zero because it bounds a parallel disk.  Hence
M is zero surgery, and e extends over W.  We use finite free
chain models.  For locally flat disks the topological facts
used here are recorded in Friedl, Nagel, Orson and Powell,
[Theorem 3.16][cw], [Theorem 5.5 and Proposition 5.10][tube],
and [Theorems A.15 and A.16][pd].

Use a discrete valuation ring R with fraction field F and an
involution preserving its valuation.  Consider a finite free
local system on W isomorphic to its conjugate dual.  Suppose
H_0(M) and H_0(W) vanish, H_1(M) is torsion, and W is acyclic
over F.  All these groups use the indicated coefficients.
Then

    length H_1(M) = 2 length im(H_1(M) -> H_1(W)).           (1)

Indeed H_2(M)=0 by duality and universal coefficients, since
Ext of H_0 and Hom into R of H_1 both vanish.  Thus

    0 -> H_2(W) -> H_2(W,M) -> H_1(M)
      -> H_1(W) -> H_1(W,M) -> 0

is exact.  Poincare-Lefschetz duality and universal coefficients
identify the lengths of H_2(W,M) and H_1(W,M) with those of
H_1(W) and H_2(W), respectively.  The Hom terms vanish by
acyclicity over F.  Ext into R preserves length for finitely
generated torsion modules, as is seen on cyclic modules.  This
proves (1).  No vanishing of H_1(W,M) is assumed.

Whenever rho(mu)-I is invertible, the boundary torus and the
filling solid torus are acyclic.  Contract the meridian complex
by this inverse, which commutes with the longitude.  The core
of the added solid torus is meridional.  Thus H_1(X) = H_1(M)
with these coefficients, and the required H_0 groups vanish.

We use a Wirtinger presentation with one redundant relation
omitted, as usual for a connected classical knot diagram.
The two underpass generators x,y are ordered so that h x = y h
with overpass h.  A negative conjugation swaps the two.
The Fox cochain row is

    v_y - v_h + rho(y) v_h - rho(h) v_x = 0.                (2)

It follows directly by differentiating the two words by the
crossed-homomorphism rule.  Delete one meridian block column.
The result B is square.  This deletion takes a complement to
principal cocycles v_g=(I-rho(g))u since the meridional
difference is invertible.  If det B is nonzero, H^2 of the
presentation complex has finite length val(det B).  By the
universal coefficient sequence its Hom term is torsion free,
hence zero.  Its Ext term gives the same length for H_1 with
dual coefficients.  Self-duality up to involution therefore
gives

    length H_1(M) = val(det B).                            (3)

Degree-one homology with local coefficients is determined by
the fundamental group, since classifying spaces can be formed
by adjoining cells of dimension at least three.  This calculation
does not use H_2 of the presentation as H_2 of the exterior.

## 2. The rational image of the boundary

Write P(t)=t^2-t+1.  Both arithmetic checks give the ordinary
scalar Fox minor equal to P(t)^2 up to a Laurent unit.  Thus
the Alexander polynomial is P^2.  Use the infinite cyclic
covers defined by e, with deck transformation t corresponding
to meridional conjugation.  Write A_X and A_W for their first
integral homology.  These are finitely generated modules over
Z[t,t^(-1)].  Equivalently they are the abelianizations of
the kernels of e, with t acting by conjugation by mu.

The complex of (W,mu) over Q(t) is acyclic.  Specializing t=1
gives zero relative rational homology.  The generic ranks of
all boundaries are at least the specialized ranks, so the
generic relative complex is also acyclic.  Since t-1 is
invertible over Q(t), W is acyclic over Q(t).  In particular
A_W tensor Q is a torsion module over the rational Laurent PID
and is finite dimensional over Q.

Localize Q[t,t^(-1)] at P.  The involution t -> 1/t fixes this
prime and the exponent representation is unitary.  Here t-1
is invertible.  Equations (3) and (1) give boundary length two
and image length one.  Thus projecting A_X into the P-primary
part U of A_W tensor Q gives a rational image isomorphic to

    Q[t,t^(-1)] / (P).

In this statement we project along the other primary summands.
Localization at P is exactly this projection on torsion modules.
If the inverse convention for the deck generator is used, the
same statement follows since P is reciprocal.

Let B0 be the image of the integral A_X in U.  It is killed by
P and t^6-1, and is generated over Z by finitely many t-orbits
of finite length.  As a subgroup of a rational vector space
it is free abelian of rank two.  Reduction modulo 11 gives a
one-dimensional space over

    E = F11[t] / (P),       |E|=121,

because -3 is nonsquare modulo 11.  In particular the boundary
must admit a nonzero map to this simple module.  Its nonzero
E-multiples all factor through B0/11B0.

## 3. What the character list enumerates

Use the matrix T(a,b)=(b,b-a) on F11^2, which satisfies P(T)=0.
Identify (a,b) with a-bt in E.  Then T is multiplication by t.
A module map A_X -> E is equivalent to a crossed homomorphism

    c(gh)=c(g)+T^e(g) c(h),        c(mu)=0.

Indeed one evaluates the module map on the class of g mu^(-e(g)).
In reverse the restriction to ker e is additive and equivariant.
The normalization is unique up to principal cocycles because
I-T is invertible.  In the diagram this simply fixes one
meridian to zero and uses (2) with every matrix equal to T.

Every projective E-line of solutions is represented exactly once
in witnesses.jsonl.  Both checks reconstruct the equations and
count all lines.  Nine diagrams have E-dimension one.  Three have
E-dimension two, giving (121^2-1)/120 = 122 lines each.  At least
one entire line must factor through B0/11B0.  In particular its
chosen representative would factor this way.  We will rule out
every such representative.

## 4. Extending across W with a variable number of sheets

Fix the hypothetical representative from Section 3.  Put p=11.
On B0 take the map to Fp obtained by selecting the first
coordinate of its map to E.  Lift this additive map to an
integer linear functional on a basis of B0, then extend
linearly over Q to a functional l on U.  No equivariance
of l is needed.

Let L be the image of the integral A_W projected to U.
The space U is killed by some power P^a.  This polynomial
is monic with constant term one, so both positive and negative
powers of t reduce to bounded degree with integral coefficients.
It follows that L is a finitely generated free abelian group,
stable under t and its inverse, and contains B0.  Denote its
automorphism by R.  Choose k>=1 large enough so p^(k-1) l
takes L into Z localized at p.  Reduction modulo p^k yields

    l_k : L -> Z/p^k.

On B0 this is the prescribed first coordinate times p^(k-1).
Thus we allow the image of B0 in L to have arbitrary index in
its saturation.

The automorphism -R^3 is unipotent since t^3+1 is divisible by
P and P^a annihilates U.  Its order modulo p^k is a p-power.
In characteristic p, a sufficiently large p-power kills the
nilpotent part of a unipotent matrix by the binomial formula.
The subsequent congruence kernels from modulus p^j to p^(j+1)
are elementary abelian p-groups.  Thus for some d=p^s, odd,

    R^(3d) = -I modulo p^k.

Set N=6d.  Let b(g) in L be the projection of the class of
g mu^(-e(g)) from the disk group.  It satisfies the cocycle
law for R.  Let eta be a primitive p^k-th root of unity,
K=Q(eta), and w0=eta^(p^(k-1)).  In K[z,z^(-1)] let S_N(z)
have ones on the superdiagonal, z in the lower left and
all other entries zero.  Define

    D(g)_jj = eta ^ l_k(R^j b(g)),    0 <= j < N,
    rho_N(g) = D(g) S_N(z)^e(g).

Here D is diagonal.  Conjugating by S_N shifts its entries
one place.  Since R^N acts trivially modulo p^k, the cocycle
law proves multiplicativity.  The meridian has matrix S_N,
and det(I-S_N)=1-z.

Take the involution fixing K pointwise and inverting z.
The form matrix J=S_N^(N/2) is invertible.  Directly,

    rho_N(g)^(star transpose) J rho_N(g) = J.

Indeed the conjugate transpose of S_N is its inverse, and the
diagonal entries of D a half-cycle apart are reciprocals.
This self-duality uses only the variable involution.  It does
not use complex conjugation on K.

W is acyclic over K(z) with these coefficients.  Reduce the
relative complex for (W,mu) at a prime over p.  All p-power
roots reduce to one, leaving S_N^e.  After adjoining a
transcendental r with r^N=z and the constant sixth roots,
the matrix S_N triangularizes with diagonal entries r times
sixth roots.  We need no diagonalizability when p divides N.
For each constant sixth root u, the system (ur)^e has zero
relative homology over the rational function field, by the
specialization r=1/u and the rank argument in Section 2.
The triangular filtration then proves acyclicity for the
whole reduced relative complex.  Ranks cannot decrease on
lifting to characteristic zero.  The meridional circle is
acyclic over K(z), which proves the assertion.

## 5. Passing between the boundary sizes

On X the diagonal entries in Section 4 repeat with period six.
For a meridian having color (a,b) the first six exponents of
w0 are

    a, b, b-a, -a, -b, a-b.

These are the first coordinates after successive powers of T.
Write D6(x) for the minor determinant (2) using these six
weights and S_6(x), and D_N(z) for the N-sheet determinant.
The entries of D6 are defined over the cyclotomic integers.
In the following equality the norm is the determinant of
restriction of scalars along x^d=z.

    D_N(z) = Norm_(x^d=z) D6(x).                           (4)

To see this, S_N^6 commutes with all the diagonal matrices
on X.  Let x act by S_N^6.  Over this larger scalar ring the
first six standard basis vectors freely generate the module.
Their x powers permute through the d blocks up to powers of
the unit z.  The action of S_N on these six basis vectors is
S_6(x), since S_N e_0=x e_5 and S_N e_i=e_(i-1) for 1<=i<6.
Both domain and codomain in the square minor change basis in
the same way.  The ordinary determinant under this restriction
is (4), by splitting over the d roots of z or by the definition
of field norm.

In the checks below D6 is nonzero modulo a prime, hence both
determinants are nonzero.  At every irreducible Laurent prime
away from z-1, (3) computes the boundary length for a prime
fixed by inversion.  By (1) that length is even.

For clarity the nonfixed primes satisfy the needed pairing
as well.  Localize at the union of a reciprocal pair, that is,
invert the elements divisible by neither prime.  This PID
admits the involution.  The same presentation argument gives
the cokernel of the minor as the conjugate Ext of H_1 of M.
Duality on the closed 3-manifold M identifies H_1 with its
conjugate Ext, up to choice of left or right conventions.
Indeed H_0 vanishes and H_2 has rank zero by duality.  Thus
the two valuations of H_1 agree and so do those of D_N.
Unique factorization gives

    D_N = a z^j (z-1)^b F(z) F(1/z),                       (5)

where a is nonzero in K, j is an integer, b>=0 and F can be
taken to be an ordinary polynomial over K.  Here b is just
the multiplicity of 1.  This deduction requires no choice of
an integral metabolizer uniform in the primes.

## 6. A finite witness that survives every d

Each record specifies a prime q, either 199 or 331, with
q=1 modulo p, and an element w in Fq of exact order p.  We
reduce so that w0 maps to w.  This is possible over an
extension of Fq of odd degree.  Indeed q^(p^(k-1)) is 1
modulo p^k by the binomial formula.  In this finite field
there is a primitive p^k-th root mapping to w on taking its
p^(k-1)-st power.  Substituting it for eta gives the required
prime of the cyclotomic integers.  The residue degree divides
p^(k-1).

The checks prove that D6(x) reduces, up to nonzero scalar
and a power of x, to a reciprocal polynomial containing an
irreducible self-reciprocal g with multiplicity one, away
from x=1.  The factor g has degree 2, 4 or 6.

First, (5) forces even multiplicity for every self-reciprocal
factor away from 1 after reduction, provided D_N reduces
nontrivially.  Scale F to be primitive over the local ring
at the chosen prime by clearing the least coefficient
valuation.  Its product with its reverse stays nonzero on
reduction in the Laurent ring.  Thus the new scalar a is a
unit whenever D_N has nonzero reduction.  This proves the
assertion over the residue field.

Second, (4) acts on nonzero roots by alpha -> alpha^d, with
multiplicity, also after reduction.  This follows by factoring
into linear factors over an algebraic closure, or by reducing
the determinant of the restriction of scalars.  The leading
scalar remains nonzero, and q does not divide d.  In particular
D_N reduces nontrivially.

For a root alpha of an irreducible self-reciprocal polynomial
over Fq, some q-Frobenius power sends alpha to alpha^(-1).
Thus its order divides q^i+1 for some i.  As q=1 modulo the
odd prime p, that order is prime to p.  The d-th power map
is injective on all such roots and commutes with Frobenius.
Therefore g contributes one self-reciprocal irreducible of
the same degree with multiplicity one, still away from 1.
The non-self-reciprocal factors occur in reciprocal pairs of
equal multiplicity, as also checked directly on D6.  If they
map to a self-reciprocal factor they contribute an even total,
because inverse orbits then map to the same orbit with equal
fiber sizes.  Consequently the indicated multiplicity in D_N
is odd.

Finally an irreducible self-reciprocal polynomial of even
degree 2j over Fq splits over an odd-degree extension into
self-reciprocal factors.  Inversion on its roots is the
j-th Frobenius power.  The subgroup of Frobenius generated
by the extension degree still contains that involution, since
its index is odd.  The factors remain distinct, each with
the same odd multiplicity.  This contradicts the reduction
of (5).

Each possible projective line has such a witness.  Therefore
the rational image forced in Section 2 cannot occur.  This
proves the asserted nonsliceness.

[cw]: https://arxiv.org/pdf/1910.07372#page=24
[tube]: https://arxiv.org/pdf/1910.07372#page=36
[pd]: https://arxiv.org/pdf/1910.07372#page=135
