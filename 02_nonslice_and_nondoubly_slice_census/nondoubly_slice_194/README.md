# Forced disk directions and noninvertibility for 194 knots

For each exact census diagram in [index.tsv](index.tsv), two
conclusions follow from the same finite calculation.

1. Every locally flat disk, if one exists, must kill exactly
   the indicated simple summand of the rational Alexander
   module.  Gluing any two such disks gives a sphere with
   nontrivial rational Alexander module.  In particular the
   knot is not topologically doubly slice.
2. A finite solvable quotient detects the sign of the meridian.
   No continuous surjection of the profinite knot group onto
   itself can negate its abelianization.  In particular the
   knot is noninvertible as an oriented knot.

The disk proof is in [DISK.md](DISK.md), and the finite group
proof is in [REVERSAL.md](REVERSAL.md).  They are separate
arguments.  Neither asserts an obstruction to a single disk.
We make no claim about concordance to the reverse or novelty
in the literature.  The math is for independent review.
All finite witnesses are checked in two implementations.

## Scope

The supplied W4 table contains all 194 knots.  The W3 atlas
has 136 matching names, with 60 pointing to K13n3936, 48 to
K14n21673 and 28 to K14n18909.  This is a membership check
only.  The results concern the 194 specified diagrams.  None
of the conclusions is transferred to a different diagram
based on an atlas entry.

Write h for the forced kernel polynomial, h' for its reverse.
All 194 ordinary Alexander polynomials equal h h' up to units.
The degree of h is one in 172 rows, two in eight, three in
thirteen and four in one.  Of the 170 with ordinary polynomial
-2+5t-2t^2, exactly 52 force h=t-2 and 118 force h=2t-1.
Here the orientation convention is part of the result.  Changing
the meridian to its inverse interchanges h and h'.

## Exact conventions

The alphabet in binding.py decodes the original four edge
labels in each PD crossing.  Trace the oriented knot starting
at the first listed underpass in slot zero.  The meridional
generators are arcs between successive underpasses, with
generator zero entering the first underpass.  Write h0 for
the overpassing generator.  If the incoming overpass is the
slot immediately preceding the incoming underpass in the
cyclic list, use

    h0 x = y h0

for incoming x and outgoing y.  In the other case interchange
x and y.  This fixes the Wirtinger generator convention.
The variable t acts by conjugation a -> mu a mu^(-1) by
such a generator in the fundamental group.  All have
exponent one.  No sign of linking number relative to an
external software package is required.

Each record in witnesses.jsonl is

    [name, [h,m,p,b,q,w,c,f,g,opposite]].

Polynomials have coefficients in ascending order.  The root
b of h modulo the prime p has even order m>2.  The prime q
is one modulo p and w in Fq has order p.  The values of c
are stored in blocks, one per meridian.  The first value
a_i is a normalized crossed color, with a_0=0, and the block
lists b^j a_i for 0 <= j < m/2.  The other half consists of
their negatives.  The matrix of this meridian is

    diag_j(w^(b^j a_i)) S_m(z),

where S_m has superdiagonal ones and lower left entry z.
The polynomial f is a Fox minor up to nonzero scalar, padded
to the crossing count.  Its reciprocal irreducible factor g
occurs just once.  The opposite records [u,l,e] give color,
minor and status for every nonzero orbit on the reciprocal
root.  Here e=0 means g does not divide l and e=-1 means
the determinant polynomial is zero.  The latter occurs four
times, and is checked by full interpolation.

## Replay

Extract to an empty directory and run with Python 3.11+
and Node 18+ on PATH, without optimization flags.

    python -B check.py

This verifies SHA256SUMS, the source hashes, W4 membership,
atlas and index, the diagrams and the finite arithmetic.
It also calls the independent implementation, which can be
run separately with

    node --single-threaded check.js

Python traces half-edges, counts faces, evaluates ordinary
minors by exact division, and uses Gauss's lemma with integer
factor enumeration.  Node reconstructs arcs from cyclic edge
labels, uses integer Euclidean row operations and proves
irreducibility of h by finding an irreducible reduction.
Both verify one-dimensional normalized color spaces and
complete coverage of the opposite orbits.

For twisted minors Python eliminates all constant rows first
and evaluates a small pencil.  Node differentiates full group
words using prefix products and deletes another meridian.
For the opposite sign of crossing, multiplication by the
overpass matrix converts the group word row to the swapped
version of the positive row, up to sign.  The determinant
correction is -z since m is even and the weights pair off.
All meridional differences have determinant 1-z, so changing
the deleted meridian affects only a constant.  Only one row
in each m-row block depends on z in the positive row formula.
The degree is at most n-1 for n crossings.  Both replays
check n distinct values, sufficient even for zero minors.

Python certifies g by Frobenius powers and gcds, including
all possible factor degrees up to half.  Node independently
writes g(z)=z^j H(z+1/z) and tests H of degree at most four
for proper linear and, when needed, quadratic factors.  For
a root r of H the norm of r^2-4 is H(2)H(-2), verified to
be a nonsquare.  Thus the quadratic z^2-r z+1 is irreducible
over the extension generated by r.  Division and a derivative
test independently confirm that g is simple in f.

## Sources and context

The PD source is the unmodified unknown_census_11383.json
with embedded provenance DOI 10.7910/DVN/YBDTBT.  The local
screening table and hub atlas are reproduced as census.jsonl
and atlas.json.  No predicted scores are used.

For the general setting see [Dunfield and Gong][dg] on
the census, [Kirk and Livingston][kl] on twisted polynomials
and inversion, and [Livingston and Meier][lm] on double slice
obstructions.  The disk proof supplies the extension argument
for the rational direction, including arbitrary powers of p
and enlargement of the number of sheets.  The group proof
works directly with maps into finite semidirect products.

[dg]: https://arxiv.org/abs/2512.21825
[kl]: https://webhomes.maths.ed.ac.uk/~v1ranick/papers/kirkliv2.pdf
[lm]: https://nyjm.albany.edu/j/2015/21-47.html
