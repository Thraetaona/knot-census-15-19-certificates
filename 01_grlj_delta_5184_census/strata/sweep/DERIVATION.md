# Carrying Sano's operation through tangle cancellation

## Reason for the algorithm

A cube with n crossings has 2^n resolutions before even labeling
its circles.  The local task only needs the terms of Bar-Natan's
differential D and Sano's e operation that survive after cancelling
easy pairs.  I carry both operations on the partial diagram.  I
also carry a small family of signed sums of reverse saddles.  These
sums are needed because a pair of reverse saddles may straddle
the part of the diagram that is still missing.

References are [Bar-Natan's fast algorithm][bn], [Sano][sano]
and [Grlj, equation (2.1)][grlj].  Here is a direct derivation.
Here use Z and unit pivots only.  A canceled edge must be an
isomorphism of the *filtered* complex.  Final leading terms of
D and e are used for the ordinary theory.

## Crossing before closure

Take the Bar-Natan algebra X^2 = X, with the signed term -11 in
Delta(1).  Over the coefficient ring extended by i^2 = -1 use
the scaled idempotent basis

    a = i(1-X),  b = X.

The change of basis is invertible even modulo a power of two.
Multiplication satisfies a a = i a, b b = b and a b = b a = 0.
Comultiplication satisfies Delta(a) = i a a and Delta(b) = b b.
For example Delta(1-X) = -(1-X)(1-X), where the last two factors
mean a tensor product.  Hence a saddle is allowed precisely when
all four incident ports have the same color.  It has coefficient
i on color a and 1 on b, independently of which ends join in the
exterior.  This calculation also applies to a reverse saddle.

After processing a prefix in some chosen crossing order, keep
the open arcs as a matching on the cut edges.  Each matrix entry
is a function of a coloring of these edges that is constant along
each arc of both its source and target.  Products are pointwise.
When a circle closes, change that factor back to the ordinary
basis.  On inputs use 1 = -i a + b and X = b.  On outputs use
a = i(1-X), b = X.  For an additional crossing, take each allowed
assignment on its ports and sum with these basis-change factors.
This also works for a curl or two circles closing at once.  All
internal imaginary coefficients must disappear at final closure.

One can justify this representation on the original closed cube.
Resolve all crossings in advance and use the scaled basis on
every circle still meeting the unprocessed part.  For a fixed
suffix smoothing and coloring, its contribution is exactly the
restriction of the prefix matrices to the common cut colors.
Attaching the next crossing only changes the grouping of these
terms and the bases on the circles which close.  The coefficients
above are why no closure of the partial tangle is needed.

## The pair and the pending terms

The cohomological weight w is the number of 1 smoothings.  Let
C_j be the reverse saddle at j including the cube sign.  Read the
two visits to every crossing by traversing the knot.  Let W_ij
be the sum of (-1)^(p+q) over visits p<q to i,j in that order.
The two visits to a crossing have opposite parity.  Distinct
reverse saddles anticommute and C_i^2 = 0.  Consequently

    e = sum_(i<j) (W_ij-W_ji) C_i C_j.

The order here is the chosen processing order.  Each coefficient
is 0 or +/-2.  Equality uses the integral formula before reducing
coefficients.  No division of the cohomology operation by 2 is
asserted.  For a prefix ending before crossing j, store

    P_j = sum_(i in prefix) ((W_ij-W_ji)/2) C_i.

Only one channel is necessary for vectors of weights agreeing up
to a global sign.  Zero vectors require no channel.  On appending
j, tensor the processed terms with the identity on each smoothing.
Add the new saddle to D, the appropriate multiples of its reverse
to every still pending P_l, and 2 P_j C_j to the accumulated e.
In the last term apply C_j first.  Local saddles and reverse
saddles at j both carry the sign (-1)^w of the source prefix.

## Cancellation

Each object carries a matching and a grading offset w plus one
for each closed 1 and minus one for each closed X.  Admit a pivot
d from s to t only with identical matchings, identical offsets
and one constant coefficient, +1 or -1, on every compatible
color.  This gives the same unit block after *every* completion.
In particular the block is a scalar in the ordinary basis, with
equal source and target quantum degrees.  This is a filtered
cancellation after any completion, with no inverse filtration
shift.  For a residual source x and target y use

    j(x) = x - s d^(-1) D[x,t],
    p(t) = -sum_(y retained) y D[s,y] d^(-1),
    p(s) = 0,  p(y) = y on retained y.

Here [x,y] denotes a map from x to y.  Use p D j and transport
the accumulated e and each P_l by p and j separately.  A negative
degree operator F receives two corrections, through its outgoing
row from s and its incoming column to t.  The would-be double
correction vanishes since F[s,t] = 0 by degree.  For D the result
is the usual single Schur correction.  An orientation vector need
only be transported by p over F_2, with i specialized to 1.

The missing crossings act on the suffix, with signs depending on
prefix degree.  The maps p and j preserve that degree and act
fiberwise on cut colors.  For a matching-preserving pivot, the
future differential has no edge between distinct prefix objects.
Its signs on the two ends of the pivot are opposite.  Thus the
closed-complex cancellation maps at this step are the same p and
j tensored with identity.  Future local operators commute with
these degree-zero maps, so a mixed term is indeed transported as
(p P_l j) times the future reverse saddle.  No multiplicativity
of F -> p F j for arbitrary processed operators is used.  Pairs
already in the prefix are transported as a single matrix.

At closure the quantum degree is the offset plus n-3 nminus and
the homological degree is w-nminus.  Take the leading components
of degrees 0 for D and -4 for e to recover ordinary maps after
graded cancellation.  The --bn option retains higher
components for filtered tests.  The scalar filtered pivots ensure
these degrees are lower
bounds throughout at closure.  The algorithm can be checked on
small knots by suppressing pivots and comparing with a completely
enumerated closed cube in the ordinary basis.

[bn]: https://arxiv.org/abs/math/0606318
[sano]: https://arxiv.org/abs/2612.02249
[grlj]: https://arxiv.org/html/2612.13936v2
