# The zero-surgery class as an extension test

## 1. Necessary vanishing

Let X be a knot exterior in the oriented three-sphere, mu
an oriented meridian and lambda a zero-framing longitude.
Let M be zero surgery.  A smooth or locally flat disk in
the four-ball has exterior W with boundary M.  Its normal
push-off has linking number zero and supplies a disk bounded
by lambda in W.  Excision and Mayer-Vietoris give W the
integral homology of a meridional circle.  These facts and
the convention for ribbon exteriors are also used in the
[embedded local proof][local].

Suppose a homomorphism on the knot group is the restriction
of one on the disk group with values in a specified group G.
It kills lambda, hence defines a homomorphism rho on pi_1(M).
This is the map induced on the boundary since the knot group
generates the surgery group.  Necessarily

    rho_*[M] = 0 in H_3(G; Z).                              (1)

Indeed a map W -> BG inducing the given homomorphism exists
since BG is a classifying space.  Its restriction sends the
boundary fundamental class to zero by the exact sequence of
the pair.  Thus every normalized group 3-cocycle with trivial
coefficients must evaluate to zero on this class.  There is
no surjectivity requirement for this particular implication.

For the final finite-quotient bound we assume that the knot
group maps onto the disk group.  A proposed finite quotient
then yields a surjection onto that very group from the knot
group.  This step is why (1) can restrict lists of possible
disk quotients.  We never require an arbitrary representation
of the knot group to extend.

## 2. A peripheral bar cycle

We give the full chain computation.  For related diagrammatic
methods see [Nosaka on fundamental 3-classes][no].  Work with
normalized inhomogeneous bar chains over Z, with trivial
coefficients.  An entry equal to the identity makes a symbol
zero.  The faces of [a|b|c] in order are

    [b|c], [ab|c], [a|bc], [a|b]

with alternating signs beginning with plus.  These are the
simplicial chains of the nerve model of the classifying space.
Write gxg' for g x g^(-1) in this section.  Put

    B(g,x)   = [g|x] - [gxg'|g],
    C(g,h,x) = [g|h|x] - [g|hxh'|h] + [ghxh'g'|g|h].

Expansion of the four faces gives

    boundary C(g,h,x) =
        B(g,hxh') + B(h,x) - B(gh,x).                      (2)

For commuting g,x, B(g,x) represents the induced torus
class, up to orientation.  Subdivide the fundamental square
along its diagonal.  The two triangles give [g|x] and
[x|g] with opposite signs.

Use the group pi of the knot exterior itself until the
last step.  Any 3-chain whose boundary is B(lambda,mu)
will give the desired class on applying rho.  To see this,
map an oriented relative fundamental chain of X to Bpi.
Use the torus class just described on the boundary, correcting
by a boundary there if needed.  Any alternative primitive
differs by a 3-cycle, which bounds in Bpi because X is
aspherical and H_3(X;Z)=0.  Here we use [knot
asphericity][pa].  Equivalently X is irreducible, since a
sphere bounds a ball on the side missing the knot, and it
has infinite fundamental group by abelianization.  Apply
[Boileau, Corollary 3.4][bo].

For precision about the filling, use the same torus chain
on the two sides with opposite signs.  The classifying
map on the gluing torus is induced by the two peripheral
elements.  Its composition into the attached solid torus
sends lambda to the identity.  Thus the chosen normalized
bar chain of that torus maps to zero already in the bar
complex of the infinite cyclic group of the filling.  The
solid torus contribution is consequently a cycle in this
complex and is a boundary, since H_3(Z;Z)=0.  One can use
the triangulated square above on the common boundary and
the induced maps of nerves, extending over either side
up to homotopy relative to the chosen boundary map by the
classifying-space property.  Adding the two relative chains
is precisely gluing to obtain [M].  This proves the primitive
rule up to a common sign, irrelevant for vanishing.

## 3. Building the primitive in the knot group

Traverse the knot from the incoming underpass at the first
listed crossing.  Write x_i for the meridian just before
underpass i.  Its overpass meridian is h_i and its sign is
s_i, in the convention of the embedded Wirtinger lists.
Write a_i=h_i^(s_i).  Then

    x_(i+1) = a_i x_i a_i^(-1).

The initial x_0 is mu.  Put W_0=1, W_(i+1)=a_i W_i and
w=sum s_i.  After n crossings W_n commutes with mu.  The
parallel blackboard path meets the successive signed
overpasses and has word W_n, since each new conjugator
multiplies on the left.  Its linking number is its writhe w.
Removing w meridians gives lambda=W_n mu^(-w), with reversal
of the torus orientation harmless.  This is the same
peripheral convention used in the nested tests.

At each crossing write h=h_i, and choose x,y so that h x=y h.
They are the incoming and outgoing underpass meridians in that
order at a positive crossing and in reverse at a negative one.
Assign group labels to faces of the projection, multiplying
on the right by the arc meridian when passing from its right
side to its left side.  Such labels exist, starting at any
one face.  The relation h x=y h is exactly consistency on
a small circuit of the dual cellulation, and the projection
sphere is simply connected.  In particular, if r is the
label of the face on the right of both strands, the labels
on the right during a positive traversal are

    under    r h  -> r
    over     r    -> r y .

For a negative crossing reverse both arrows in this display
with x,y chosen as above.  These rules can be read directly
from the four cyclically ordered diagram ports.  They are
the edge constraints used by the independent computations.

Form the sum over crossings

    A = sum_i s_i ([r|h|x] - [r|y|h]).

Its boundary is the sum of s_i B(h,x).  The faces involving
h x and y h cancel within each crossing.  The remaining
terms beyond B have the form

    s_i (-[r h|x] + [r y|h] - [r|h] + [r|y]).

Each strand contributes the symbol for its outgoing right
region and meridian minus that for its incoming pair.  These
cancel along the edges.  For negative crossings add
C(h,h^(-1),x_i) to A.  By (2) the resulting boundary is
the sum of B(a_i,x_i) with positive coefficients.

Subtract sum_i C(a_i,W_i,mu).  By (2) this leaves boundary
B(W_n,mu).  A primitive of B(mu^w,mu) is

    J(w) = -sum_(j=0 to w-1) C(mu,mu^j,mu)      for w >= 0,
            sum_(j=w to -1) C(mu,mu^j,mu)       for w < 0.

Indeed B(mu,mu)=0 and (2) telescopes.  Subtract J(w) and
add C(lambda,mu^w,mu).  The resulting boundary is exactly
B(lambda,mu).  The last C degenerates in the target, so
the Python implementation can omit it.

There is also a second computation.  Append |w| conjugators
mu^(-sign(w)) to the original list.  Their product on the
left corrects W_n to lambda.  A positive correcting leaf
needs no chain, since B(mu,mu)=0.  A negative leaf uses
C(mu,mu^(-1),mu).  Combine adjacent blocks pairwise in a
balanced tree, subtracting C(g,h,x) at a merge with initial
meridian x, left block product h and subsequent product g.
Again (2) yields the desired primitive.  The Node computation
uses this procedure and solves the region constraints by
graph traversal with a different initial label.

[local]: LOCAL.md
[pa]: https://doi.org/10.1073/pnas.43.1.169
[bo]: https://www.numdam.org/item/10.5802/wbln.22.pdf#page=5
[no]: https://arxiv.org/abs/1609.05766

## 4. Small certificates for finite groups

All tables use permutation composition from right to left.
Let H <= G have size n.  The file hom2.bank supplies
a list of the elements of H, beginning with the identity,
and compressed arrays f on H^3 over Z/n.  Both audits
verify subgroup closure and the entire normalized cocycle
equation, including every quadruple a,b,c,d of H.

    f(b,c,d) - f(ab,c,d) + f(a,bc,d)
             - f(a,b,cd) + f(a,b,c) = 0 mod n.

For each coset H u choose a representative u.  After reading
an element g write u g=h v with h in H and v the next
representative.  For [g_1|g_2|g_3] and a starting coset,
read the three entries in order and obtain h_1,h_2,h_3.
Use the sum of f(h_1,h_2,h_3) over all starting cosets.
This is a normalized cocycle on G.  Indeed concatenating
two steps multiplies their H entries, so the interior
faces in its coboundary give those of f.  In the first
face the starting cosets are merely permuted.  The last
face is immediate.  Thus (1) forces its evaluation to be
zero.  This is the usual cohomological transfer.  The two
implementations take opposite orders for coset selection.
