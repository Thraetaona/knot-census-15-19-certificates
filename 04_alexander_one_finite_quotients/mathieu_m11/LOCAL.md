# Local length lemma

Let X, M and W be as in BOUNDARY.md.  Assume inclusion
from X induces a surjection on fundamental groups.

For any coefficient system
coming from W, a surjection pi_1(M) -> pi_1(W) gives a surjection
on H_1 with those coefficients.  One can attach 2-cells killing
the kernel, then cells of dimensions at least three to form a
classifying space for the quotient.  The relative chain complex
has no generators in degrees zero and one.  The maps of M and W
to their classifying spaces preserve H_1 with local coefficients.
Also H_0(M) -> H_0(W) is an isomorphism by coinvariants.  Thus
H_1(W,M) vanishes.  The same argument gives injectivity on H^1.

## The local norm argument

Let F be a field, let rho be any representation extending over W
and preserving a nondegenerate bilinear form, and let phi be the
meridional exponent.  Twist by t^phi rho.  Use the Laurent ring over
F localized at a self-reciprocal irreducible prime q away from
det(t rho(mu)-I).  Denote this discrete valuation ring by R.
The involution fixes F and sends t to its inverse.  The coefficient
system is self-dual with this involution.  A nondegenerate skew
form works just as well as a symmetric one.  In dimension two the
standard alternating form is preserved by every determinant-one
matrix.

The torus and the solid torus in zero surgery are acyclic here
because t rho(mu)-I is invertible.  All H_0 groups of X, M, W
vanish.  The degree-one module of M agrees with that of X.
For a Wirtinger presentation omit one crossing relation, redundant
for a connected knot diagram.  For a positive conjugation with
overpass h and output v the cocycle equation has row

    z_v - t rho(h) z_in + (t rho(v)-I) z_h = 0.

Reverse the in/out roles at a negative conjugation.  These rows
are the evaluated Fox derivatives for x_v h = h x_in.  Remove
the column block of one meridian.  The invertible meridian block
in the degree-one boundary identifies the other coordinates
with coordinates on its kernel.  The chain map for the dual system
is the adjoint of the displayed cochain matrix.  Self-duality and
q being fixed up to a unit identify the determinant valuations.
Equivalently, universal coefficient duality over a PID exchanges
a square matrix with its transpose and the dual ring action.
Consequently if the remaining square minor D is nonzero, H_1(M)
is torsion with R-length ord_q(D).  This uses only degree one,
which is determined by the presentation.  No higher-dimensional
asphericity of W is required.

The earlier relative vanishing holds over R.  H_1(W) is a torsion
quotient of H_1(M).  Duality gives H^3(W)=0 up to the involution.
Universal coefficients over R give Ext(H_2(W),R)=0 and
Hom(H_3(W),R)=0, so H_2(W) is torsion free and H_3(W) has rank
zero.  The top group vanishes by the boundary.  Euler
characteristic zero forces H_2(W)=0.  The exact sequence becomes

    0 -> H_2(W,M) -> H_1(M) -> H_1(W) -> 0.

The left term is conjugate to Ext(H_1(W),R), by duality and the
vanishing of H_2(W).  It has the same length as the right term.
Therefore ord_q(D) is even.  A zero minor is left unresolved.

