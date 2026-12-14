# Independence of satellites with arbitrary positive winding

## Statement

Let K range over the twelve knots specified by the planar
diagrams in the embedded [rank-twelve package](thick/README.md).
Set P(s)=s^2-s+1 and P_m(t)=P(t^m).  For each pair (K,m)
with m a positive integer choose one pattern of winding m
whose value on the unknot has Alexander polynomial coprime
to every P_r over Q, for r positive.  Use zero framing for
the satellite.  Then all the resulting knots are linearly
independent in the locally flat concordance group, even
modulo knots whose Alexander polynomial is coprime to every
P_r.  The same statement holds in smooth concordance.
This includes all the (m,1)-cables of the twelve knots.
The choice of pattern is fixed for each pair.  Section 9
also allows (m,n)-cables for arbitrary choices of odd n
coprime to m, and gives a second sufficient hypothesis.

We give the proof using the finite arithmetic verified in
this package, [the earlier linking argument][first] and
[the earlier extension lemma][extend].  Local flatness
enters only through the facts about disk exteriors, duality
and finite chain models specified there.  We do not assume
that the knot group maps onto the disk group.

## 1. Selecting a collection of windings

Take a purported finite nonempty reduced relation, together
with one additional knot J allowed by the quotient.  Reduced
means that for a fixed (K,m) all copies have the same sign.
An inverse is represented by the reverse mirror.  Identify
its exterior with that of the original by a map preserving
the oriented meridian and reversing ambient orientation.
This negates the linking pairing and preserves the tests.

Fix one nonempty group of terms whose m have the same
2-adic and 3-adic valuations.  Let L be the least common
multiple of those m.  Write c_m=L/m.  It is coprime to six.
Then P_m divides P_L.  Indeed the m-th power of any root
is a primitive sixth root and remains one after raising to
c_m.  All these polynomials are square free over Q.  No
polynomial from another group has a common root with P_L.
For a root of P_m the 2- and 3-adic valuations of its order
are precisely one more than those of m.

Work with the sum of rational primary parts at all the
irreducible factors of P_L.  The unselected terms and J
will have zero color.  We use A=Z localized at 11.  A slot
will mean one of the m copies of the companion module in
a winding-m term, as detailed next.  Let a count the slots
of cyclic type U and b count those of split type S.  Write
n=a+b.

## 2. Modules and an integral scalar pairing

For a satellite with companion K, write Y for its pattern
exterior in the solid torus.  On the gluing torus the cyclic
exponent is m on the companion meridian, zero on its longitude.
In the chosen rational primary parts the torus is acyclic
since t^m-1 is a unit.  Gluing the unknot exterior instead
of the companion gives the pattern value on the unknot, with
zero primary module by hypothesis.  The solid torus added in
that comparison is acyclic for the same reason.  Thus Y has
zero primary module.  Excision gives exactly the companion
module with s replaced by t^m.

Importantly, its integral image lattice is also the one from
the m copies of the companion.  Before localization, with
integral Laurent coefficients, H_0 of the gluing torus maps
isomorphically to H_0 of the companion exterior.  Both are
the Laurent ring modulo t^m-1.  Thus H_1 of the two pieces
surjects onto H_1 of the satellite.  The Y image vanishes
after rational projection.  The companion part is scalar
extension along s=t^m, free on 1,t,...,t^(m-1) over the
s-Laurent ring.  These facts also follow from the usual
[satellite theorem][lm].  For connected sums the analogous
annulus has winding one.  The map on H_0 is again injective,
and rationally the annulus is acyclic here.

Write H for the selected rational module and H_A for its
boundary image lattice with A coefficients.  By Sections 2
and 4 of [the earlier proof][first], each U slot is
A[s]/(P^2) and each S slot is (A[s]/P)^2.  Each is free of
rank four over A.  In particular H has dimension 4n over Q.

Use the rational Blanchfield pairing and take a scalar
coefficient of its values as follows.  On a rational function
let l be the constant term of its Laurent expansion at zero
minus that at infinity.  This kills Laurent polynomials and
negates under inversion.  On values with denominator P_m^j
it is well-defined modulo Laurent polynomials.  The selected
primary values can be taken with just such denominators on
each summand, by the annihilating polynomial.  Denote the
resulting Q-bilinear pairing by B.  It is invariant under
applying t to both arguments.

Here are three useful properties of B.

* It is an orthogonal sum of the companion scalar pairings
  over all slots, with the prescribed signs.  The rational
  linking form on the extended module is obtained by the
  substitution s=t^m, as in [Livingston and Melvin][lm].
  Equivalently, in the cyclic cover the companion lifts
  to m components.  Bound a polynomial multiple of a cycle
  within its own component and compute the equivariant
  intersection formula there.  Only translates in the same
  component can intersect.  On slots j,k the linking value
  is a factor t^(j-k) times a function of t^m, up to the
  choice of linear slot.  Its scalar coefficient vanishes
  unless j=k and equals the companion coefficient if j=k.
  Connected sums are orthogonal for the same chain reason.
* The pairing is perfect on H_A.  On a companion block
  killed by P^j the matrix of numerators is invertible
  over A[s]/(P^j) by Section 4 of [the earlier proof][first].
  For a polynomial v of degree below 2j one has
  l(v/P^j)=v(0).  The pairing that takes the constant term
  of a product modulo P^j is perfect.  Modulo 11 the
  functional is nonzero on the minimal nonzero ideal
  generated by P^(j-1), since its constant term is one.
  Every nonzero ideal contains this ideal.  Thus its product
  pairing is nonsingular over F11, so its determinant is a
  unit over A.  The variable involution is invertible and
  does not change this conclusion.  This proves perfectness
  before and after reduction.
* Inside a cyclic slot, the submodule P times the slot
  annihilates itself and has half the dimension, over Q and
  after reduction.  It equals both its annihilators.  This
  follows directly from the denominator P^2 and perfectness.

## 3. Disk image and characters

Suppose our sum bounds a locally flat disk.  Let K0 be the
kernel in H of the map to the selected primary part of its
disk Alexander module.  Then K0 is isotropic and has
Q-dimension 2n.  In detail, each irreducible factor of P_L
is cyclotomic of order greater than two, hence preserved
up to units by inversion.  Apply the length formula and
inverse Bockstein argument of [the earlier proof][first],
Section 3, to each such factor.  The primary linking value
of any two kernel elements vanishes in each localization.
Distinct factors are orthogonal.  This gives isotropy also
for B, and half the rational dimension after summing lengths
weighted by the degrees.  No assertion of an irreducible
P_L modulo 11 is made.

Let K_A=K0 intersect H_A, and let V=H_A/11H_A.  K_A is
saturated, so its reduction N in V has dimension 2n over
F11.  It is isotropic, hence equals its annihilator.  The
lattice H_A/K_A is the actual boundary image in the selected
rational disk module.  Its mod-11 scalar dual is

    D = Ann(N) in V*,    dim over F11 equal to 2n.

Use the scalar pairing to transport the form on V to the
dual.  Then D is isotropic and invariant under the operator
T on functionals defined by precomposition with t.  The
dual form is again the signed orthogonal sum of the slot
forms, and T is an isometry.

Write R0 for the sum of P times each cyclic slot and zero
in the split slots.  Use R0 both rationally and after
reduction, specifying the field as needed.  Define

    D0 = D intersect Ann(R0).

The members of D0 are the simple characters.  In a cyclic
slot they vanish on its lower layer.  In a split slot every
functional is simple.  The corresponding subspace of V
under the pairing is the sum of the lower cyclic layers
and the entire split part.  This is precisely the reduction
of W0=ker P_L(t) on H, calculated over Q.  Indeed on each
term P_L/P_m is relatively prime to P_m over Q.  The lattice
intersection with W0 reduces to the slot subspaces indicated
above, since their quotients are A-free.  We do not equate
this reduction with the kernel of the reduced polynomial.

Projection of K0 to H/W0 has dimension at most a.  The form
B(v,P_L(t)w) is well-defined and nonsingular on this quotient
of dimension 2a.  Its radicals are W0 since P_L is reciprocal
and B is t-invariant.  The projected K0 is isotropic by
t-invariance of K0.  On reduction the projection rank of K_A
cannot increase.  It follows that

    dim_F11 D0 >= 2n-a = a+2b.                              (1)

Let E=F11[s]/P.  On D0 the operator T^L gives an E-action.
Indeed on each slot T^m acts by the simple shift S, and
T^L acts by S^c_m, either S or its inverse.  These define the
same E-lines.  D0 is a vector space over E of dimension at
least a/2+b, in a direct sum of a slots of E-dimension one
and b of E-dimension two.  For a fixed winding the choice
between S and its inverse is the same for all slots.

[extend]: thick/rankfive/SHEETS.md
[first]: thick/rankfive/PROOF.md
[lm]: https://webhomes.maths.ed.ac.uk/~v1ranick/papers/livmel.pdf#page=2

## 4. What the disk detects on each slot

Use the integers

    q=294911,  w=9601,  C=(q^2-q+1)/3=28990734337.

Here q is prime, w has order 11 modulo q,
q+1=2^15 times 3^2, and q^3+1=3(q+1)C.  C is coprime to
six.  In this section use h=6 for any member of D0.  Once
b=0 we also use h=66 for any member of D.

On a simple slot a scalar functional is the first coordinate
of an E-linear functional, using the basis (1,-s).  This
parametrization is bijective since a nonzero functional onto
E is surjective and the dimensions agree over F11.  On a
cyclic slot the whole four-dimensional dual is parametrized
by elements of

    F11[s]/(P^2) = E[eps]/(eps^2),    s acting by r(1+eps),

where r in E denotes the residue of s.  Fix the normalized
generator of the color module from [the previous proof][both].
For z=x+eps y, multiply that generator by z and read the
first coordinate of the eps component.  This gives every
scalar functional exactly once.  Multiplication by a nonzero
element has image containing eps E, on which this coordinate
is nonzero.  The simple subspace is exactly x=0.  Under
precomposition by s the full action is

    (x,y) -> (r x, r(y+x)).

Its upper and lower diagonal actions are both multiplication
by r.  For h=6 the first-coordinate exponents on an orbit
are (i,j,j-i,-i,-j,i-j).  For h=66 the four initial exponents
and the recurrence P^2 determine the whole orbit, as in the
earlier computation.  Half an orbit of h steps negates the
exponents in both cases, including a period-six character
repeated eleven times.

### Extension to the disk

Here are the details required when L has extra prime factors.
A character in D is an additive map on the boundary image
lattice H_A/K_A with values in F11.  Lift it on an A-basis
to A and extend linearly over Q to the selected disk module.
The projection of the integral disk Alexander module to this
rational part is a finitely generated torsion-free abelian
group.  Indeed it is finitely generated over the integral
Laurent ring and is killed by some power of the monic P_L
with unit constant term.  Choose k large enough so multiplication
by 11^(k-1) brings the lifted functional on this whole lattice
into A.  Reduce modulo 11^k.  Its boundary restriction is
the original functional multiplied by 11^(k-1).

Write R for the action of t on this disk lattice.  Then
-R^(3L) is unipotent, since P_L divides t^(3L)+1.  As in
Section 2 of [the extension lemma][extend], its order
modulo 11^k is a power of 11.  We may therefore take

    N0 = h L C 11^e

for e sufficiently large, so R^(N0/2)=-I modulo 11^k.
The multiplier C was chosen odd.  This choice also works
for the zero boundary functional with the zero lift.

Apply the construction of that lemma with N0 sheets and
variable Z.  In brief, multiply the shift S_N0(Z) to the
exponent power by the diagonal of phases obtained by applying
the lifted functional to consecutive R-translates of
the class of g times the inverse exponent power of the
meridian.  Use a primitive 11^k-th root of unity.  Its
11^(k-1)-st power can be reduced to w in an odd-degree
extension of Fq, since q is 1 modulo 11.  Half-period
negation gives self-duality with the coefficient-fixing
involution Z -> Z^(-1).  The disk system is acyclic over
the fraction field.  In the proof of acyclicity reduce at
11, triangularize the shift after adjoining a transcendental
N0-th root of Z and all the necessary roots of unity, and
apply the same relative meridian specialization argument.
It applies to any N0, including those divisible by 11.

### Restriction to a satellite

Choose the meridian in Y.  The diagonal part of the boundary
representation on Y is trivial.  For any loop there, removing
the exponent with this meridian gives a cyclic-cover class
of Y, whose rational projection is zero by Section 2.
The companion meridian thus acts by S_N0^m and the companion
longitude acts trivially.  The determinant of I-S_N0^m
is (1-Z)^m.  Away from Z=1 the gluing torus is acyclic,
as is the filling torus for the unknotted companion.  The
homology of Y is therefore the same as for the pattern
value on the unknot, with diagonal part trivial.  The
connected-sum annuli are acyclic by the same argument.

On the companion exterior the sheets split into cycles
given by the indices modulo m.  In the cycle with index j
the shift is S_(N0/m)(Z).  The functional is evaluated on
t^j times the companion class, then on its successive
s=t^m translates.  To see the asserted class, a loop of
companion exponent a can be divided by the a-th power of
the companion meridian.  The correction comparing this
meridian with the m-th power of the satellite meridian is
in Y, hence has zero projection.  This proves precisely
the slot convention of Section 2.  Choose a gluing path to
the particular companion meridian fixed to color zero in
the tables.  A change of base path conjugates the system.
A change of lift of the companion shifts the slot indexing
or precomposes by a power of s, preserving orbit tests.

Let f(X) be the h-sheet Fox determinant of the slot at its
assigned color, before reduction.  Its phases repeat with
period h.  The cycle determinant is its restriction-of-scalars
norm with

    X^(C c_m 11^e)=Z.

This is the basis calculation of Section 3 of [the extension
lemma][extend].  It holds without a separability requirement
after reduction.  A norm sends each nonzero root to the
specified power, counting multiplicities.  This follows
by applying the norm to each linear factor and using
multiplicativity.

The product of the cycle determinants and the contributions
from the pattern values, J and the unselected terms has even
valuation at every reciprocal prime away from Z=1, over
the characteristic-zero cyclotomic field.  Indeed the
localized first homology splits as just shown.  All terms
use the same variable involution, each cycle is self-dual
by the half-period property, and the presentation and length
formulas (1) and (3) of the extension lemma apply.  The
uncolored contributions are ordinary Alexander norms.
Their reductions are nonzero because an Alexander polynomial
takes value +/-1 at 1.  Every nonzero color in use also
has a nonzero reduced determinant by the finite checks.
This justifies the torsion hypotheses in those formulas.

The total determinant thus factors as a Laurent unit times
a product of a polynomial and its reverse, with a possible
power of Z-1.  Indeed self-duality and closed three-manifold
duality give equal valuations at primes exchanged by
inversion, as in the derivation of (5) in the extension
lemma.  Clear the least coefficient valuation in that
polynomial before reducing.  The reduced product is nonzero,
so the remaining scalar is a unit locally.  Each irreducible
reciprocal quadratic over Fq stays irreducible in the
odd-degree residue extension.  Its reduced multiplicity is
therefore even.  Subtract the same parity for the zero lift
with the same N0.  All contributions except the chosen
companion slots cancel.  A zero companion color contributes
only roots at 1 since its ordinary roots have order six.

## 5. A fixed calculation for unbounded windings

For a polynomial f write f^[u] for the monic polynomial
whose multiset of nonzero roots is obtained by raising
the nonzero roots of f to the u-th power.  Ignore Laurent
units.  All the reduced companion polynomials f are
reciprocal of degrees 4, 6 or 8.  The markers tested are
irreducible quadratics X^2-vX+1 of f^[C].

For every positive d coprime to six, the parity of the
multiplicity of the quadratic with root alpha in f^[C]
equals that of the quadratic with root alpha^d in f^[Cd].
Here alpha has norm one in the quadratic field and is
different from 1 and -1.  The power d permutes the norm-one
group, of order q+1, and preserves inversion pairs.  To
verify the parity statement, consider the original factors
of f over Fq.

* A pair of different reciprocal factors contributes even
  total multiplicity to any reciprocal quadratic after any
  power.  The inverse root orbits contribute equally.
* Linear reciprocal factors cannot contribute.  A reciprocal
  factor of degree four or eight mapping to a quadratic
  contributes a multiple of two, by the orbit sizes.
* An irreducible reciprocal factor of degree two or six
  has roots of order dividing q+1 or q^3+1, respectively.
  After taking the C-th power the orders divide 3(q+1).
  Raising to d is an automorphism on this group, commutes
  with Frobenius, and preserves orbit sizes and inversion.

These exhaust the possibilities.  In particular the
quadratic indicators are transported by a permutation,
even when d is divisible by 11 or q.  Apply this with
d=c_m 11^e.  The final power 11^e permutes the indicators
in common across every slot.  It can be removed separately
for each character.  For every character as in Section 4
the sum of its slot indicators, transported by c_m, is
zero in F2 at each quadratic.                             (2)

The orientation of the meridian in each inverse copy uses
the fixed positive diagram after the identification above.
No orientation reversal of the character coordinates within
one pair is needed.

[both]: thick/PROOF.md

## 6. Counting forces pairs of equal winding

First take h=6 and use D0.  The finite checks give, on
every E-line in each individual slot, a quadratic whose
indicator on that slot is exactly the indicator of one
six-element orbit on that line.  Multiplication by the
simple shift S cycles that orbit.  By Section 5 the same
property holds after the winding-dependent permutation.

We spell out the argument using these indicators to avoid
assuming independence of the slots.  Let A_i be projection
from D0 to slot i, and D_i the image of its E-linear dual
inside the dual of D0.  The D_i span that dual.  Each
nonzero l in D_i also belongs to some D_j with j different
from i.  Indeed write l=f A_i, and choose a line in the
image on which f is nonzero.  Take its six-element indicator
and sum (2) over each fiber of l.  The i contribution is
nonconstant as the fiber label varies.  It is one on six
distinct labels and zero elsewhere, since ker A_i has odd
cardinality.  If l is outside D_j it is onto on ker A_j,
so the j contribution is constant.  At least one other
contribution must vary, proving the assertion.

For any order of slots let p_i and s_i be the dimensions
of the intersections of D_i with the spans of earlier and
later slots, respectively, and r_i=dim D_i.  These two
intersections cover D_i.  A vector space cannot be a union
of two proper subspaces, so p_i+s_i >= r_i.  Adding the
dimensions in forward and reverse orders, with d=dim_E D0,
gives

    2(sum r_i-d) = sum(p_i+s_i) >= sum r_i.

Combined with (1) this gives

    a+2b >= sum r_i >= 2d >= a+2b.

Thus all projections are onto.  In every ordering, for each
slot one of the intersections has full dimension and the other
is zero.  If D_i,D_j intersect nontrivially, place them first
and second in either order to get equality D_i=D_j.  No
three can agree, by putting one between the other two.
The covering property yields disjoint equal pairs.  The
spaces from one slot of each pair form a direct sum by
dimension.  Consequently D0 is a direct sum of graphs of
E-linear isomorphisms between slots of equal dimension.
Each pair can be varied independently.  Their indicator
functions must agree under the graph map, by (2) and
vanishing at zero.

Precomposition by t rotates the slots of every summand,
applying S at the return.  It preserves D0 and hence its
unique pairing, defined by equality of dual images.  The
two cycles containing paired slots have equal length.  An
iterate fixing one slot must also fix its unique partner,
and conversely.  Thus the two windings m agree.  The
indicator permutations of Section 5 are identical on both
slots of every pair.

## 7. Eliminating split slots

In each of the three split species the calculations
supply a quadratic occurring at just one orbit and absent
from both other split species.  Thus a split pair must
consist of identical species.  Its graph map preserves
every E-line by the line markers.  A linear isomorphism
of a two-dimensional space preserving every line is scalar,
as follows by considering a basis and its sum.  Preservation
of one marked orbit makes the scalar a power of S.
This conclusion also holds for a cyclic simple pair of
identical species by the one-dimensional argument.  The
possible replacement of S by its inverse in the E-action
is common to both paired slots.

For completeness, a pairing internal to one satellite
would have to pair opposite slots in an even cycle, by
rotation invariance and the matching involution.  For two
such slots indexed j and j+m/2 the half-turn sends their
values (v,w) to (w,Sv).  The graph map would have square S.
No power of S has this property since its order is six.
This excludes such a pairing.  The subsequent form argument
also uses identical slot forms within each satellite.

Both members of a split pair have the same sign since
windings and species agree and the relation was reduced.
The dual scalar pairings on their slots are identical and
nonsingular, and S is an isometry.  Their graph would give
twice this form on a subspace of D, contradicting isotropy
in characteristic 11.  This proves b=0.

## 8. Two length-two markers exclude every cyclic pair

Now V* is a sum of cyclic slots of F11-dimension four.
In each slot the simple subspace is its own annihilator.
Let U be the sum of those simple subspaces, so
D intersect U=D0 has dimension a over F11.  Consider the
upper projection D -> V*/U.  Its image has dimension a
since D has dimension 2a.  The pairing between V*/U and
U is perfect.  By isotropy the image is precisely the
annihilator of D0 under this pairing, since that annihilator
also has dimension a.

It follows that the upper coordinates of D can be chosen
independently on the same pairs, again on graphs of
isomorphisms.  Indeed the annihilator of a graph between
two simple slots in the corresponding dual pair is a graph
by perfectness.  Different slots are orthogonal.  The
upper coordinate in Section 4 is x and the simple coordinate
is y.  In particular we can prescribe any x on one slot,
with upper support confined to its pair.  After lifting
to D we can prescribe y there too by adding the corresponding
member of D0.  Other slots may acquire simple colors.

Take h=66.  For each cyclic species the table gives two
quadratics with the following properties.

1. Each is a simple factor on a single specified orbit of
   this species and absent on every other orbit of all
   cyclic species, including all simple colors.
2. Representatives of these two orbits are (x,y_1) and
   (x,y_2) with the same nonzero x, and

       y_1-y_2 is outside the F11-line spanned by x.

Take any pair and realize its first slot at the first
of the two representatives with upper support confined
to that pair.  Since other slots are simple and transport
is identical within the pair, (2) forces the partner
to be the same species and to lie in the same orbit.
In particular its sign agrees by reduction.

Write the simple graph map as S^k, by Section 7.  With
the identical forms on the pair, its upper annihilator
graph is minus S^k.  Indeed S^k is induced by an isometry
acting on both the simple part and the quotient by that
part, so the two values in the pairing cancel precisely
on that graph.  In the coordinates of Section 4 the
upper value at the partner is therefore -r^k x.

Keep the chosen lift for the first marker and obtain the
one for the second by adding a simple character supported
on the pair.  If the partner coordinates are y'_1,y'_2,
the graph law gives

    y'_1-y'_2 = r^k (y_1-y_2).

But marker equality for each choice requires the partner
to lie in the corresponding 66-element orbit.  Such an
orbit consists of (r^j x,r^j(y_i+jx)).  Comparing upper
coordinates and then lower coordinates gives

    y'_i = -r^k (y_i+b_i x)    for some b_i in F11.

Subtracting contradicts property 2, since two is invertible
in F11.  Thus no cyclic pair is possible either.

Every nonempty selected winding group would have at least
one slot.  This contradiction proves the assertion.  The
proof never needs the windings, their ratios or the degree
of P_L to be units modulo 11.  In particular it does not
infer freeness over a reduced group algebra from rational
freeness, a step that could fail at these windings.

## 9. A broader family of patterns

The same conclusion holds if we replace the hypothesis on
pattern values by the following one.  Fix p=2 or p=3 once
for the family.  For a winding m require that every root
of unity of order d divisible by six occurring in the
Alexander polynomial of the pattern value satisfy

    v_p(d) <= v_p(m).

Here v_p is the usual exponent of p.  The quotient subgroup
in the statement is unchanged.  In each putative relation
choose a group with v_p(m) maximal among the windings that
occur.  Every root of P_L has order with p-adic valuation
one greater than this maximum, so no pattern value in the
relation contributes to the selected primary part.  This
is the only use of the pattern hypothesis in Sections 1
through 8.  In particular, even an unselected satellite
has zero selected module and contributes only its ordinary
norm with trivial diagonal part.

For instance, fix one (m,n) cable for each pair (K,m)
with n nonzero, gcd(m,n)=1, and n prime to the same p
throughout.  This includes arbitrary choices of odd n for
p=2.  The pattern on the unknot is the torus knot T(m,n).
Its Alexander roots have order dividing m |n|.  To see
the needed containment directly, split its exterior along
the annulus on the standard torus into two solid tori.
The two core exponents are, up to signs, m and |n|, and
the annulus core has exponent m |n|.  Localize at any
irreducible polynomial not dividing t^(m |n|)-1.  The
annulus and both solid tori are acyclic since the core
boundary maps are units.  Mayer-Vietoris gives the
asserted containment.  This proves the example, including
negative n and the degenerate unknot cases.

In the first statement one may also take any single
iterated sequence of (r,1) patterns of total winding m
for each (K,m).  Its value on the unknot is the unknot.
None of these conclusions claims simultaneous independence
for different pattern choices on the same pair (K,m).
