# Eleven covers of seven determinant-one knots

The rows use the exact DG PD codes.  The test is Theorem 3.3
of [Dunfield and Gong][DG] for odd q and Theorem 3.12 for q a
power of two.  Zero surgery uses the reduced twisted Alexander
polynomial as in [Herald, Kirk and Livingston][HKL], Section 9.
No other covers are claimed in this packet.

| Knot | m | q | Order | Passing / all |
|---|---:|---:|---:|---:|
| 17nh_0000497 | 4 | 5 | 25 | 2 / 2 |
| 17nh_0000497 | 3 | 2 | 16 | 1 / 1 |
| 18nh_00000957 | 4 | 5 | 25 | 2 / 2 |
| 18nh_00000957 | 3 | 2 | 16 | 1 / 1 |
| 18nh_00253487 | 3 | 5 | 625 | 1 / 1 |
| 19nh_000000055 | 3 | 13 | 169 | 2 / 2 |
| 19nh_000006042 | 4 | 5 | 25 | 2 / 2 |
| 19nh_000006042 | 3 | 2 | 16 | 1 / 1 |
| 19nh_000425529 | 3 | 31 | 961 | 1 / 2 |
| 19ns_244 | 4 | 5 | 25 | 2 / 2 |
| 19ns_244 | 3 | 2 | 16 | 1 / 1 |

## Why this is exhaustive at each listed cover

Write X for the Pontryagin dual of H = H1(B_m).  A candidate
annihilator B in X has order sqrt(|H|), is deck invariant and
isotropic for the dual linking form.  Passing back to H gives
A = ann(B).  This is a bijection by nonsingularity and deck
invariance of the linking form.  We prove isotropy from the deck
action and group structure alone.

Write x_i x_j = x_j x_k for the crossing relations.  Normalize
the last meridian to the cyclic shift P, having t in its last
row and first column and 1 on its superdiagonal.  Write

    X_i = diag(z^v_i) P,    z = zeta_q.
    v_i(s) + v_j(s+1) = v_j(s) + v_k(s+1).

The sum over sheets for each v_i is zero.  These are exactly
the character equations.  A lifted edge at sheet s starts at s
and ends at s+1.  The lifts of the last meridian give a tree
after dropping one lift.  The filling kills the remaining loop
and the conjugate meridian powers.  The lifted relations give
the displayed equations.  Conversely such values define a
cocycle on the filled presentation.  Deck action shifts sheets.
Python computes the Alexander polynomial from the scalar minor
and evaluates its resultant with t^m-1 by a circulant determinant.
Node computes the order using the reduced integral presentation.
Both also check determinant one.

All X[q] have dimension two over F_q.  For order q^2 the dual
is elementary.  Each of its two invariant lines is isotropic.
Indeed the deck eigenvalue lambda on either line has order m,
and lambda^2 is different from 1.  Invariance forces the form
on that line to vanish.  For m=4, order 25, the two roots are
2 and 3 modulo 5.  For m=3 the two nontrivial cube roots occur.
The invariant subspace for eigenvalue 1 vanishes since m is
invertible and the sheet sum is zero.

For order q^4 (q=2 or 5, m=3) the action on X[q] has no
invariant line, as checked directly.  The elementary divisors
must be q^2, q^2.  The only other rank-two possibility q, q^3
would make q^2 X an invariant line.  The only invariant subgroup
of order q^2 is X[q] = qX.  Otherwise its q-torsion would be
an invariant line.  It is isotropic since q^2 kills X.  Every
character trivial on the resulting A has order at most q,
even if a larger target is allowed.  In particular no order
four character on the four dyadic examples can vanish on A.
All the order two products already hold over Q, hence also in
every larger 2-power cyclotomic field.  No use of an unverified
coefficient extension or of a finite truncation is needed.

## Exact norm tests

Delete the last relator and last meridian block.  The three
Fox blocks in columns i,j,k are -I, I-X_i, X_j, adding coincident
terms.  Remove (t-1)^2 from the determinant for a nonzero
character, once for the deleted meridian and once for reduction
from the exterior to zero surgery.  Remove an initial power of t.
For the zero character the cyclic pushforward of the ordinary
Alexander order is a norm, by multiplying the ordinary factors
over all m-th roots of t.  The four polynomial types have half
factors, in order of first appearance in the table,

    t^2-t-1, t^3-2t^2-2t+2, 2t^2-t-2, t^3-2t^2-t+3.

Multiply each by its reciprocal up to sign.  The zero character
uses the ordinary order without the nonzero-character reduction.  Deck shifts conjugate the
matrices and multiplication by a nonzero scalar is a cyclotomic
automorphism.  They preserve the norm property, so 18 orbits
cover all 152 nonzero tests with their subgroup memberships.

In norms.json all arrays are in ascending powers of t, and
inside each entry in ascending powers of z, modulo Phi_q.
The field unit is removed by cross multiplication.  The 17
positive representatives have a factor g with polynomial equal
up to a nonzero scalar to g(t) times conjugate(g(t^-1)), after
the evident shift.  This certifies 122 nonzero characters.
PARI was used to propose factors.  Verification needs no PARI.

For group 0 of 19nh_000425529, the remaining representative
is self-conjugate reciprocal up to a scalar.  At the degree-one
prime (1303, z-25), its reduction in ascending order is

    192 + 142 t + 1260 t^2 + 963 t^3 + 774 t^4.

The leading coefficient is a unit there.  Python checks the
gcd with t^(1303^2)-t is 1, excluding factors of degrees 1 and 2.
Node verifies the fourth Frobenius power fixes t and the fixed
space of the first power has dimension 1.  Thus the reduction
is irreducible.  The local ring is a DVR and the polynomial
can be made monic there, so it is irreducible in Q(zeta_31)[t].
Its odd multiplicity rules out a norm.  The other group passes.
No listed cover rules out all its metabolizers.

Python computes in the integer group ring, eliminating signed
monomials then using an exact minor expansion.  Node checks the
unreduced determinant by modular evaluation for every nontrivial
q-th root in each selected prime field, at n distinct t values
for n crossings.  Its t degree is at most n-1 since only one row
per remaining crossing block contains t.  The total absolute
coefficient sum is at most 4^N for N=m(n-1), by row expansion.
After reducing z powers cyclically and subtracting the coefficient
of z^(q-1), each coefficient has this same bound.  The test uses
prime product greater than that bound plus the claimed coefficient
bound after restoring (t-1)^2.  Vanishing of all residue differences
proves the polynomial identity over Z.  Modular products use
primes below 2^25, safely inside exact integer arithmetic in
binary64.  Factor products use BigInt.

[DG]: https://arxiv.org/abs/2512.21825
[HKL]: https://arxiv.org/abs/0804.1355
