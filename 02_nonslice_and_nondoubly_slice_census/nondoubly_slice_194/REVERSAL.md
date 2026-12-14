# Detecting the meridian sign in a finite solvable quotient

Work with any one row.  Let G be the knot group, e its integer
exponent and d the degree of the checked marker polynomial g.
Let M=m q (q^d - 1).  The following claims use the coefficients
and representation convention of README.md.

There exists a finite characteristic quotient Q of G, solvable
of derived length at most three, through which e modulo M
factors, such that no automorphism of Q negates this exponent.
In particular no epimorphism of G to itself can negate the
integer exponent.  Even the profinite completion has no
continuous surjective endomorphism negating e modulo M.

## 1. A finite statistic

Let A=Fq[z,z^(-1)]/(g^2).  In this ring 1-z is invertible
and z has order dividing q (q^d-1).  Indeed z is nonzero
in the field modulo g, and the kernel on units reducing to
one has exponent dividing q.  The variable inversion z -> 1/z
defines an automorphism of A since g is reciprocal.

Set E=e modulo M.  For either r=b or r=1/b in Fp let V_r be
the crossed homomorphisms

    c(uv) = c(u) + r^E(u) c(v),     c(u) in Fp,

modulo principal ones c(u)=(1-r^E(u))a.  These classes are
the normalized colors in the row checks, by subtracting a
unique principal map to make c(mu)=0.  Each space has
dimension one over Fp.  For a class use the matrices

    R_c(u) = diag_j(w^(r^j c(u))) S_m(z)^E(u)    over A.

This is a representation.  Conjugation by S_m rotates
diagonal entries, and S_m^M=I.  A principal change is
diagonal conjugation, by the entries w^(r^j a).  Multiplying
c by r is conjugation by S_m.  Therefore the integer

    N_r(c) = size of H^1(G, A^m with action R_c)

is well-defined and is constant along each orbit under r.

Here H^1 means crossed homomorphisms to A^m modulo principal
ones.  Since I-S_m is invertible, each such class has a
unique representative zero on mu, for normalized c.  The
relators on these vectors give precisely the checked square
matrix with one meridian block deleted.  Its kernel over A
has size N_r(c).  Compute by diagonalizing the original
Laurent matrix over the PID Fq[z,z^(-1)].  A nonzero diagonal
element of g-valuation v contributes q^(d min(v,2)) to this
size.  A zero diagonal element contributes q^(2d).

The marked b-color has determinant of valuation one, hence
N_b=q^d.  In the 247 opposite orbits over the entire archive
there are 243 determinants prime to the respective g and
four identically zero.  For the former N_(1/b)=1.  For the
latter it is at least q^(2d).  Thus on the row in question,
no nonzero class of V_(1/b) attains the marked value.  Keeping
g squared in A distinguishes the singular case too.

## 2. Why reversing exponent would preserve the statistic

Under replacement of E by -E the color rule with r becomes
the rule with 1/r.  Reverse the order of the m coordinates.
The reversed S_m(z)^(-1) becomes S_m(1/z), and the diagonal
exponent in row j becomes

    r^(m-1-j) c(u) = (1/r)^j c(u)/r.

Now invert z in A.  These changes transport the coefficient
module, as an additive module with group action, to the
ordinary one for r'=1/r and color c/r.  In particular the
size of its H^1 is unchanged.  A principal adjustment to the
color again has no effect.

Any automorphism negating E therefore carries the nonzero
classes for b bijectively to those for 1/b, preserving the
statistic after this rescaling.  This contradicts Section 1.
We next verify this argument on a finite quotient, so there
is no need to assume that any infinite group is Hopfian.

## 3. A characteristic finite quotient

For r=b,1/b put H_r=Fp semidirect C_M, with generator of the
cyclic group acting by multiplication by r.  The matrix
formula R_c defines an action of H_r on A^m, using its two
coordinates in place of c and E.  Let

    F = product over r of (A^m semidirect H_r).

This finite group has derived length at most three since
the additive group of A^m is abelian and H_r is metabelian.
Take Q=G/L with L the intersection of kernels of all maps
G -> F.  There are only finitely many maps since G is
finitely generated.  Thus Q embeds in a finite power of F,
and L is preserved by every endomorphism.

The map E factors through Q by taking the cyclic subgroup
with zero other coordinates.  The same holds for every
pair (c,E) by using H_r.  For a fixed pair a crossed map
into A^m is equivalent to a homomorphism to the semidirect
product lifting that pair.  Therefore all these maps also
factor through Q.  Conversely every corresponding map on
Q pulls back to one on G, and principal maps correspond
exactly.  The sets of colors and the statistics in Section 1
are thus identical on Q.  Section 2 rules out any automorphism
of Q negating E.  A surjective endomorphism of G would induce
an automorphism of Q, giving the claimed conclusion for G.

For the profinite completion take the intersection of kernels
of all continuous maps to F.  Its quotient is the same Q,
by the universal property and density.  This kernel is
preserved by every continuous endomorphism.  The identical
argument works for the completion with respect to all finite
solvable quotients of derived length at most three, since all
maps used here have targets in that class.

An orientation-preserving homeomorphism of the 3-sphere
reversing the oriented knot would reverse linking number
with it.  This negates e and so is impossible.  We do not
infer that the knot fails to be concordant to its reverse.
The obstruction concerns group maps and orientation symmetry.
