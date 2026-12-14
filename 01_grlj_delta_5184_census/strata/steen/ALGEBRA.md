# A secondary matrix for the Khovanov second square

This is a derivation for this routine.  I make no priority claim.
It starts from the cochain formula in [Lipshitz and Sarkar][ls],
Section 2, and the analogous signed construction in [Schuetz][odd].
See also [Lobb, Orson and Schuetz][los] for the approach based on
simplifying framed 1-flow categories.

## Raw cube

Use cohomological order.  Choose a total order on the basis.
Write A for the first differential and B for the next.  On the
original cube their entries are 0, +1 and -1.  At a start x and
an end z two degrees apart, list the paths through intermediates
m, ordered by m.  Each path has sign B[z,m] A[m,x].  Match the
paths by the ladybug rule in ../oracle.py.  Each matched
pair has opposite signs, for either of the specified differentials.

Define F[z,x] in F2 to be the sum of the frame bits plus the
parity of the permutation changing this ordered path list to the
concatenation of matched pairs, each written positive first.  The
order of the pairs does not matter, since they have even length.
Use the appropriate signed frame bit in the odd versions.  This
is the only step involving faces or their framings.

For a mod-four matrix M, use its mod-two action on binary
vectors except for the binomial coefficient in the next formula.
Define the bilinear map H_M, with each output row evaluated
separately using the entries a_i of that row, by

    H_M(u,v) = sum_{i>j} a_i a_j u_i v_j
               + sum_i binom(a_i,2) u_i v_i        mod 2.

In particular binom(-1,2) is 1.  Define

    q(B,A)(v) = sum_{x<y} H_B(A_x,A_y) v_x v_y

where A_x denotes column x.  For a cycle v the output class of

    Q(v) = F v + q(B,A)(v)                              (1)

is the second square.  We will use Q on all cochains during
computation.

### Proof of (1)

Fix z.  For each m order the contributing start points x and
pair consecutive entries in this list.  This is possible since
Av=0 over F2.  Use the arrow from first to second when the two
A signs agree.  This is an allowed boundary matching.  For
example, decreasing resolution followed by increasing label
mask gives exactly the order by changing crossing and then by
start in the standalone checker.

Consider the permutation between two lists of all paths from
v to z.  The first consists of ladybug pairs with the positive
term first.  The second consists of the boundary pairs just
specified, reversing the written order of a pair exactly when
the path sign of its second member is negative.  The parity of
this permutation equals the number of alternating cycles plus
the number of arrows directed along their traversals, modulo 2.

To see this, traverse one component, alternating ladybug and
boundary edges.  In traversal order the two concatenations of
pairs differ by a cyclic shift by one position on an even set.
This gives 1.  Write s=0 for positive and 1 for negative.  For
each traversed ladybug edge add s on entry to orient its pair
positive first.  At the subsequent boundary edge, the sign bit
on entry is 1+s.  If the boundary edge is unoriented its target
order is negative first, costing s, so the two corrections cancel.
If it has an arrow and its two signs are positive, its target
order is along the arrow.  In this case s=1 so the total correction
equals agreement with the arrow.  If both are negative the target
order is against the arrow and s=0, with the same conclusion.

It remains to count the permutation by collecting paths first
by x and then by m.  The within-x contribution with the frame
bits is F v.  Interchanges of different x and different m give
the strict i>j sum in q.  The final reversal of each boundary
pair contributes the sign of B[z,m] plus the sign of the second
A entry.  Among L contributing starts at m there are L/2 pairs.
Since L is even, L/2 equals binom(L,2) modulo two.  The B sign
therefore gives the diagonal binomial term in q.  The remaining
A signs contribute B times a vector whose m entry is the sum
of the negative A signs in the even positions of that ordered
list.  This is a coboundary.  The proof also gives an exact
cochain check by adding this last vector's differential to (1).

## Transport through cancellation and reordering

For brevity write d for the full differential on the sum of
all degrees, and use F for the full degree-two secondary matrix.
All matrices representing integer maps need only be known mod 4.
Suppose i and p are chain maps, with i from the new complex e
to the old complex d and p in the other direction.  Assume

    di = ie,   pd = ep,   pi = 1                       mod 4.

This includes ordinary basis permutations and simultaneous
cancellation of unit pivots in compatible blocks.  Put

    R(x) = q(d,i)(x) + q(i,e)(x).
    Q'(x) = p Q(ix) + p R(ex) + e p R(x).               (2)

If ex=0 mod 2, this represents the class p[Q(ix)], since R(0)=0.
In fact Q' has the form F' x + q(e,e)(x).  Thus the linear part
can be calculated columnwise, without evaluating on cycles.

    F'_j = p ( F i_j + q(d,d)(i_j) + R(e_j) ).          (3)

Here e_j is column j of e and i_j is column j of i.

### Proof of the transport rule

The polarization pol f(u,v) means f(u+v)+f(u)+f(v).  Directly

    pol q(B,A) = H_B(Au,Av) + B H_A(u,v) + H_(BA)(u,v).

For u and v distinct basis vectors in increasing order, all
three terms except the first vanish.  The right side is bilinear
with zero diagonal.  Indeed the rowwise binomial identity gives

    H_M(u,u) = binom(M u,2) + M binom(u,2)               mod 2

using any integral lift.  Substitution for B,A,BA cancels the
three diagonal terms.  Bilinearity and zero diagonal give symmetry
over F2.  This proves the polarization formula on every pair.

Now write H_M(N,N) for the bilinear map on (Nu,Nv).  We have

    pol R = H_d(i,i) + d H_i + H_i(e,e) + i H_e,

since di=ie.  The first term in (2) polarizes to

    p H_d(ie,ie) + e p H_d(i,i).

The second polarizes to

    p H_d(ie,ie) + e p H_i(e,e) + H_e(e,e).

The third polarizes to

    e p H_d(i,i) + e p H_i(e,e) + e H_e.

The sum is exactly pol q(e,e), using e^2=0 mod 4.  Therefore
the difference is linear.  Evaluating on the individual basis
vectors proves (3).  This proof needs no coherent choices of
boundary matching during elimination and no lift of F to a
chain map.  In the minimal complex over F2 the differential
vanishes mod two.  There q(e,e)=0 identically, so F' itself is
the entire operation.

[ls]: https://arxiv.org/pdf/1204.5776
[los]: https://arxiv.org/pdf/1710.01857
[odd]: https://arxiv.org/pdf/2209.00389
