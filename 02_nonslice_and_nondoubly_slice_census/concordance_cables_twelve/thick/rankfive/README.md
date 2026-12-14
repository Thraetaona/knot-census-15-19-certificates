# Five independent classes among twelve W4 entries

Choose any one knot from each row.  Each of the 20 choices
gives five linearly independent classes in locally flat
concordance and therefore also in smooth concordance.  This
continues to hold after quotienting by the subgroup generated
by all knots whose Alexander polynomial is coprime to t^2-t+1.
In particular the quotient may kill every knot with trivial
Alexander polynomial.

    A   17nh_0021293     18nh_00077144    18nh_00910882
        18nh_01130289    19nh_011769606
    B   18nh_01127185    19nh_003720111   19nh_004789598
        19nh_012604683
    C   19nh_002162699
    D   19nh_005129476
    E   19nh_007048484

Every one of these twelve knots has infinite order.  We
neither identify different knots within a row nor assert that
all twelve are independent.  There is no priority claim.

[PROOF.md](PROOF.md) gives the concordance argument.
[SHEETS.md](SHEETS.md) proves the extension and parity lemma,
allowing arbitrary 11-power increases in character order and
sheet count.  The topology is a mathematical argument for
review.  The replay verifies the finite arithmetic.

## Offline checks

Use Python 3.11+ and Node.js 18+ with assertions enabled.

    python -B check.py

This uses only the standard libraries.  It checks all 7,500
reduced determinant polynomials and all 375 orbit markers,
including where each factor must be absent.  The larger
independent computation is available on a compute host.

    python3 -B check.py --full

That option also recomputes the original full Fox determinants
using the direct group-word derivatives.  The complete run of
this separate implementation is recorded in full.log.  Each
hash is over the ordered JSON pairs [c,f] with compact separators
and one LF per pair.  The ordinary replay verifies those hashes.

## What is in the tables

unknown_census_11383.json and census.jsonl are the unmodified
project PD source and the supplied 5,591-entry W4 table.  The
former names DOI 10.7910/DVN/YBDTBT in its metadata.  The
diagram checks do not use the listed smooth invariants.  The
data prove statements for the exact supplied diagrams.

All signs and indices in arcs.jsonl are reconstructed from
the PDs.  packets.jsonl contains [name,lines].  A line contains
twenty pairs [c,f], one per nonzero orbit under the order-six
action on a projective line over the field E of size 121.
There are nine spaces of dimension one and three of dimension
two over E.  The orbit counts are 20 and 2,440, respectively.

The list c stores the first three exponents per meridian,
(a,b,b-a) modulo 11.  The last three are their negatives.
The corresponding six weights are powers of 5678 modulo
30977.  Each f is a determinant polynomial, constant term
first, with its first nonzero coefficient scaled to one.
The entry [j,u,flag] in markers.jsonl chooses representative
j, indexed from zero, and the polynomial X^2+uX+1.  The
first flag in each of C,D,E marks a factor separating that
row from all the others.  Remaining flags are unused hints.
The first factors of A and B have u=4056 and u=16111.

Python verifies the ordinary polynomials by exact interpolation.
It uses integer elimination and separate modular elimination to
measure the two module layers in characteristic zero and 11.
A nonzero reference coordinate v and T v are independent over
F11.  The coordinates in this basis identify a projective point.
Rotation of the reference coordinate distinguishes its twenty
orbits.  Python tests the quadratic factors by direct remainder
and formal differentiation.

The fast.js implementation eliminates the five constant rows per
crossing before evaluating the reduced determinant.  The full.js
implementation uses integral edge labels instead of half-edge
traversal, enumerates the F11 planes, and evaluates the complete
Fox matrices from the letters of each relator.  The two methods
delete different meridian blocks.  Their determinants differ at
most by a constant, since all meridional differences have the
same determinant.  For a negative crossing the direct code
clears the inverse by left multiplication by the overpass
matrix, with determinant -x.  In either computation the
resulting degree is at most n-1 for n crossings, since only
one row per six depends on x.  The n samples prove equality.

In the second marker check, for a normalized reciprocal
polynomial h of degree 2d write h(x)=x^d H(x+1/x).  The code
constructs H by the standard recurrence for x^j+x^(-j).  For
an irreducible marker it checks H(-u) and H'(-u).  Because
the roots of the marker are distinct and different from
+/-1, this correctly tests simple divisibility.  Irreducibility
follows independently from the nonsquare discriminant.

## Context

For background see [Friedl and Powell][bf] on Blanchfield
pairings, [Herald, Kirk and Livingston][hkl] on metabelian
twisted polynomials and [Dunfield and Gong][dg] on the census.
The coefficient-fixing involution and the growth in sheet
count required here are justified directly in SHEETS.md.

[bf]: https://arxiv.org/abs/1512.04603
[hkl]: https://arxiv.org/abs/0804.1355
[dg]: https://arxiv.org/abs/2512.21825
