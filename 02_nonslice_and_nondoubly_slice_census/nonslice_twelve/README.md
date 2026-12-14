# Twelve obstructions to locally flat disks

The following knots, as specified by their exact supplied census
PDs, do not bound locally flat proper disks in the 4-ball.  In
particular none is smoothly slice or ribbon.

| Knot | Projective lines |
| --- | ---: |
| 17nh_0021293 | 1 |
| 18nh_00077144 | 1 |
| 18nh_00910882 | 1 |
| 18nh_01127185 | 1 |
| 18nh_01130289 | 1 |
| 19nh_002162699 | 122 |
| 19nh_003720111 | 1 |
| 19nh_004789598 | 1 |
| 19nh_005129476 | 122 |
| 19nh_007048484 | 122 |
| 19nh_011769606 | 1 |
| 19nh_012604683 | 1 |

Nine also occur in the separate two-sheet calculation.  This
is a total of twelve distinct diagrams.  The three additions
are precisely the three rows with 122 lines.  The present archive
stands alone and does not rely on the two-sheet argument.

## Why six sheets

All twelve Alexander polynomials are (t^2-t+1)^2.  A disk forces
a rational image of the boundary Alexander module with one copy
of the simple factor t^2-t+1.  Reduction at 11 then forces a
projective character line over the field of size 121.  We show
that every line fails a reciprocal factor test.

The argument allows the disk character order to be 11^k and
the disk representation to have 6 times 11^s sheets.  Neither
exponent has to be known.  The modular witnesses survive every
such increase.  See [PROOF.md](PROOF.md) for the full argument.
No finite first homology assumption is made for the six-fold
branched cover.

For context see [Herald, Kirk and Livingston][hkl] on metabelian
twisted polynomials and [Dunfield and Gong][dg] on the census
and the norm tests used there.  The involution used in this
archive fixes all cyclotomic coefficients and inverts the
polynomial variable.  The proof establishes the required
duality on the disk exterior directly.  No historical priority
or independent publication review is claimed.

## How to verify

Extract to an empty directory.  With Python 3.11+ and Node.js
18+ on PATH, and assertions enabled, run

    python -B check.py

The replay verifies the manifest, exact input bindings, all
twelve ordinary polynomials and all 375 line witnesses.  It
also executes the second implementation, which can be called
separately with

    node --single-threaded check.js

The scripts need no network, compiler, third-party packages or
GPU.  The topology is a written argument for mathematical review.
The programs independently verify the finite arithmetic.

## Evidence and independent algorithms

unknown_census_11383.json is the unmodified PD source.  Its
metadata identifies data/plausibly_unknown.csv and the source
DOI 10.7910/DVN/YBDTBT.  census.jsonl is the provided W4
5,591-row table, used only for membership.  The result does not
rely on the supplied values of any smooth invariant.

Each line of witnesses.jsonl is [name,records].  Each record
is [q,w,c,f,g].  Here q is the reduction prime, w has order 11,
and c stores three consecutive exponents per meridian.  The
next three are their negatives.  The six-sheet minor f is
normalized by its first nonzero coefficient, with coefficients
listed in ascending order.  The witness g is an irreducible
reciprocal factor of f appearing once, with g(1) nonzero.

| q | degree 2 | degree 4 | degree 6 |
| ---: | ---: | ---: | ---: |
| 199 | 181 | 61 | 50 |
| 331 | 51 | 17 | 15 |

Python traces half-edges and checks the planar rotation system.
It constructs the field of 121 elements directly, computes
the solution dimension and normalizes projective points.  It
eliminates the five constant rows of every six-row Fox block,
then verifies the remaining determinant at n points for an
n-crossing diagram.  It uses Frobenius powers and gcds to
test irreducibility and division to determine multiplicity.

Node uses the natural cyclic numbering of the edge labels,
rebuilds the equations over F11, and identifies each field
line by the reduced basis of its two-dimensional F11 span.
It deletes a different meridian block and differentiates the
letters of the original relators with prefix products.
For each inverse conjugation it corrects the evaluated
determinant by det(rho(h))=-z.  This replaces that block by
the inverse-crossing version of (2).  All full determinants
are evaluated at n nonzero points and checked up to scalar.
The choice of deleted meridian only changes the determinant
by a constant since every meridional difference has the same
determinant.  Only one row per six-row block depends on the
variable after clearing inverses.  The degree is therefore
at most n-1, so both interpolation checks are exact.

Node checks multiplicity by differentiating f.  For
irreducibility, it writes g(x)=x^j h(x+1/x).  The monic
polynomial h has degree at most three, so the absence of
roots suffices in degrees two and three.  For a root r of h,
the norm of r^2-4 to the prime field equals h(2)h(-2).
Checking that this is a nonsquare proves x^2-r x+1 stays
irreducible over the degree-j field.  Thus g is irreducible.

The archive does not infer the status of any diagram outside
the twelve rows.  The larger screening campaign and its control
ledgers are separate from these individual certificates.

[hkl]: https://arxiv.org/abs/0804.1355
[dg]: https://arxiv.org/abs/2512.21825
