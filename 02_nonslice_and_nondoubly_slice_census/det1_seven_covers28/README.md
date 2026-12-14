# Twenty-eight cyclic covers of seven determinant-one knots

Every cover retains a deck-invariant metabolizer for which all
the tested prime-power characters pass the norm condition.
This gives no topological slice or homotopy-ribbon obstruction.
It does not exhibit a disk.

The table covers degrees 3, 4, 5 and 7 on each input.  These
include all 11 covers of the earlier det1_seven packet.  The
input seven.json has the same SHA-256 as the earlier packet.

    6c399a4a0ba719f2722d93e906856a7c06390bfc9f45fe01e8c32a61438129e8

There are 56 invariant metabolizers and 44 pass.  The 60 orbits
represent 7,842 distinct nonzero prime-power-order characters
occurring on some candidate.  Counting once per candidate gives
8,700 incidences.  Of the distinct characters, 4,935 give norms.
The 11 non-norm orbits remove 12 candidates.  In atlas.tsv a
comma separates orbit IDs in one candidate.  A vertical bar
separates candidates.  Orbit IDs are zero-based in certs.json.
The field p in that file denotes character order, including 25.

## Scope and conventions

This is a finite screen, with no claim about other covers.  See
[Dunfield and Gong][d], Theorems 3.3 and 3.12 and Proposition
3.15, and [Herald, Kirk and Livingston][h], Section 9.  The
dyadic rule in Theorem 3.12 is used only at odd cover degree.
For odd character order we test the native coefficient field.
For order two we also settle the full 2-power cyclotomic tower.
We count characters by their image order.  A positive norm
identity persists after extension to a larger cyclic target.

At a crossing use the relation x_i x_j = x_j x_k.  Give the
last arc label zero on all m sheets.  For every arc the label
sum over the sheets vanishes.  The relation on sheet s imposes

    v_i(s) + v_j(s+1) = v_j(s) + v_k(s+1).

These are the character equations for the branched cover.
Indeed, lift the presentation complex and collapse a tree of
m-1 lifts of the last meridian.  Filling kills the remaining
meridional cycle and the conjugate meridian powers.  The lifted
relators give the equations above.  Python obtains the group
order from the ordinary Alexander polynomial.  Node eliminates
the last sheet and computes the absolute determinant of an
integer presentation directly.  Both check the ordinary norm
and determinant one.  For the trivial character the cyclic
pushforward of that norm is a norm, by multiplying the factors
over the m-th roots of the variable.

## Exhausting the candidates

Work in the character group X of the finite first homology H.
The nonsingular deck-invariant linking form identifies X with H
and gives the dual pairing on X.  An invariant metabolizer A in H
corresponds to its annihilator in X.  Distinct primary summands
are orthogonal.  We list their invariant isotropic subgroups
of square-root order and take all products.

* For primary order p^2 the mod-p rank is two.  The recorded
  vectors have two distinct reciprocal eigenvalues neither of
  which squares to one.  These are all invariant lines and
  invariance of the form forces each to be isotropic.
* At degree 3 and primary order p^4, p is 2 or 5.  The mod-p
  rank is two and there is no invariant line.  A nontrivial
  order-three action here has no fixed vector, since the sheet
  sum is zero and 3 is invertible.  The group has type (p^2,p^2).
  Type (p,p^3) would give an invariant line p^2 X.  A cyclic
  subgroup of order p^2 would also give an invariant line.
  The only choice is X[p] = p X.  It is isotropic since p^2
  kills the group.  This accounts for all higher powers too.
* At degree 4 and primary order 5^4 the two recorded primitive
  order-25 eigenvectors reduce to distinct lines mod 5.  Thus
  they give a basis over Z/25.  The difference of eigenvalues
  is a unit, so invariant cyclic subgroups of order 25 are
  exactly the two axes.  Each is isotropic by the eigenvalue
  test.  The third choice is the full 5-torsion subgroup.
* At degree 7 and primary order 2^6 the rank is six.  The two
  closed three-dimensional summands have reciprocal distinct
  minimal polynomials X^3+X+1 and X^3+X^2+1.  Their projectors
  are polynomials in the deck map.  Each summand is irreducible
  and inequivalent to its dual, so its pairing with itself
  vanishes.  These are the only invariant subgroups of order 8.

The checkers verify the characters, their orbit sizes and their
incidences.  Unit multiples are Galois conjugates.  A cyclic
sheet rotation conjugates all meridian matrices at once.  Both
actions preserve norm status.

## Exact determinant and factor checks

Let P have ones on its superdiagonal and t at bottom left.
Use X_i = diag(z^v_i) P for z a primitive q-th root.  Delete
the last meridian and relator blocks.  The Fox blocks in columns
i,j,k are -I, I-X_i and X_j, adding coincident terms.  For a
nonzero character the saved reduced polynomial f satisfies

    det M(t) = t^shift (t-1)^2 f(t).

The deleted meridian and the reduction to zero surgery supply
one factor t-1 each.  Both verifiers check the identity on a
grid of split primes and distinct t values.  Only n-1 rows
involve t for n crossings.  The total absolute coefficient sum
of the determinant is at most 4^(m(n-1)) by expansion.  After
cyclic reduction in z, subtracting one coefficient in each
class mod q/p gives the cyclotomic normal form without raising
this coefficient bound.  The prime product strictly exceeds the
bound plus four times the largest absolute saved coefficient.

Python eliminates the t-independent rows first.  It checks
invariance of the answer under the stated deck eigenvalue and
uses the corresponding conjugacy to reduce the evaluation set.
Node tests every primitive root.  At an invertible specialization
h it forms M(t) = M(h) + (t-h) U V and independently obtains
V M(h)^(-1) U by block elimination.  The determinant lemma
then gives the full t grid.  The modular arithmetic uses primes
below 2^25 with integer intermediates below 2^53.

For a norm the supplied factor times its conjugate reciprocal
is proportional to f by a nonzero scalar.  Python uses packed
signed convolution.  Node uses direct BigInt cyclic products.
For every non-norm f is self-conjugate reciprocal up to a unit
and reduces to an irreducible quartic at the given split prime.
The leading coefficient is a unit locally.  Monic normalization
and the integrally closed local ring lift irreducibility to the
number field.  Python excludes factors of degrees one and two.
Node checks that the fourth Frobenius power fixes t and the
fixed space of Frobenius has dimension one.  Odd multiplicity
of a self-conjugate factor excludes a norm.

For 19nh_000425529 in degree 7 one order-two orbit gives

    27 - 1332 t - 21518 t^2 - 1332 t^3 + 27 t^4.

It remains irreducible at 257.  This prime splits completely
in Q(zeta_32).  In DG (3.14) the relevant d is at most 3 since
the Galois group embeds in S4 and 24 has 2-adic valuation 3.
Proposition 3.15 thus requires at most level 1+3+1 = 5.  This
orbit fails even in the full tower.  The other order-two orbit
passes over Q and one combined candidate survives this cover.

## Offline replay

Extract and run in this directory.  Both programs use only
standard libraries.  Use Python 3.11+ with assertions and Node
20+.  The large-order tests can take several minutes per orbit.

    python -B check.py
    node --single-threaded check.js

[d]: https://arxiv.org/pdf/2512.21825#page=29
[h]: https://arxiv.org/abs/0804.1355
