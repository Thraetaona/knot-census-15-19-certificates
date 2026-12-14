# Independence of the twelve classes

Let P=t^2-t+1.  For the twelve knots of the table in README.md
no nonempty reduced integral sum bounds a locally flat disk,
even after adding any knot J whose Alexander polynomial is
coprime to P over Q.  A reduced sum has copies of only one
sign for each knot.  Opposite signs use the reverse mirror,
preserving the meridian in the exterior identification and
negating the linking pairing.

The six-sheet proof and its extension lemma in rankfive/ are
included as part of this proof.  We specify which arguments
work for this larger set of relations.  The extra calculation
is needed because the earlier simple-module markers alone
did not separate all of the length-two cyclic summands.

## 1. What the simple characters force

Suppose such a disk exists.  Retain the notation of
[the earlier proof](rankfive/PROOF.md).  Here a is the number
of copies of the nine knots with U-type module R/(P^2), and b
is the number of copies of the other three, with S-type module
(R/P)^2.  All copies count with positive multiplicity after
assigning their signs.  R is the rational Laurent ring localized
at P.  Use F=R/P and E=F11[t]/(P).

Sections 2 through 6 of that proof apply without change.
They describe the modules, the linking pairing, and the
characters of the integral boundary image B0 in I/PI, where I
is the rational image in the P-primary part of the Alexander
module of the disk exterior.  They do not use the restriction
to one knot per row.  In particular, the resulting space C of
simple characters over E has dimension d at least a/2+b, and
all six-sheet marker parities sum to zero for every member.
The contribution of J is removed by comparing with the zero
character.  The construction requires no surjection of knot
group onto disk group.

Section 7 uses only the existence of a six-point orbit
indicator on each projective line in each individual slot.
This holds for every one of the twelve knots.  The same
counting argument forces equality d=a/2+b.  C is a direct sum
of graphs of E-linear isomorphisms between pairs of slots
of equal dimension.  In each pair every marker function must
match under the isomorphism.  In particular the S slots are
paired with S slots.

The proof in Section 8 excludes every S pair.  Indeed their
three species are already distinguished by the first markers,
and within a species the map preserves each projective line
and one marked orbit, hence is scalar of norm one.  The two
isometric forms would have the same sign and add to twice a
nonsingular form on the graph, contradicting isotropy.  Thus
b=0.  This also proves that any remaining U pair of identical
knots is impossible.  For clarity, the U-only isotropic
subspace of dimension a/2 supplied by Section 5 is now all of
C.  In a same-knot U pair the single marked orbit forces the
map to be multiplication by a power of t, of norm one.
All signs in that pair are equal in a reduced sum.

It remains to exclude U pairs of different knots.  We need
integral characters retaining both layers of P^2.

## 2. The possible loss of a layer on reduction

Let B be the image of the integral boundary Alexander module
in I itself.  This is a finitely generated abelian group.  The
boundary projection from J vanishes rationally at P, and P^2
kills all the other summands.  It is monic with constant
term one.  Thus both powers of t and its inverse reduce to
bounded degree on finitely many module generators.  Also B
is torsion free and spans I over Q.  By the length calculation
of Section 3, I has R-length a, hence Q-dimension 2a.

Put Hbar=B/11B and A=F11[t]/(P^2).  Thus Hbar is an A-module
of dimension 2a over F11.  The natural surjection B to B0
induces a surjection

    Hbar/P Hbar  ->  B0/11B0.

Let C' be the E-dual of the source, pulled back to the
individual knot slots.  This is injective since B is the
image lattice.  Then C is contained in C'.  Every simple
character in C' still obeys the six-sheet parity equations.

Here is why.  Lift its chosen scalar coordinate on B modulo
11 to a Z-linear functional on B and extend over Q to the
P-primary part of the disk module.  In Section 2 of
[the extension lemma](rankfive/SHEETS.md), this replaces the
initial lift on B0.  On B the prescribed character still has
period dividing six.  All subsequent extension, acyclicity,
norm and reduction arguments are identical.  In particular
no assertion about saturation of B in the disk module is
needed.

Apply the upper bound of Section 7 to C' in the a slots of
dimension one.  It gives 2 dim C' <= a.  But dim C=a/2,
so C'=C.  The structure theorem over F11[t] now implies

    Hbar is free of rank a/2 over A.

Indeed Hbar is killed by P^2 and has a/2 cyclic summands,
each of dimension at most four over F11.  Equality in total
dimension forces length two for every summand.  This argument
is necessary because a free rational quotient alone would
not establish freeness after reduction.

In particular every simple character in C lifts to an
A-linear map Hbar -> A.  We can change any lift by adding
a simple character with values in the ideal (P), using
the identification below.

## 3. The additional 66-sheet characters

Write E=F11[s]/(s^2-s+1) with basis (1,-s), and use

    A = E[eps]/(eps^2),    t = s(1+eps).

In fact P(t)=s(2s-1)eps is a nonzero multiple of eps.
Evaluation has kernel (P^2) by separability, and dimensions
give the asserted isomorphism.  The ideal eps E is the
simple module E.  For v=x+eps y with x,y in E,

    t^j v = s^j x + eps s^j (y+jx).

In particular t^33=-1 and t^66=1.  The additive character
used below is the first F11 coordinate of y.

For any A-linear map Hbar -> A, take that additive coordinate
on B.  As before lift to an integral linear functional on B
and extend over Q.  The extension lemma applies with the
following explicit changes.

* In Section 2 choose d=11^l with l at least one and large
  enough for R_disk^(3d)=-I modulo 11^k, where R_disk is
  meridional conjugation on the integral disk lattice.
  A previous choice can always be multiplied by 11.  The
  extension acts on N=6d sheets, with the same half-cycle
  self-duality and the same acyclicity argument.  This allows
  the character order and the sheet count to grow on the disk
  side.
* In Section 3 the boundary diagonal entries repeat with
  period 66.  Use x acting as S_N^66.  The norm of the
  66-sheet minor under x^(d/11)=z is the N-sheet minor.
  The restriction-of-scalars basis proof there applies
  with 66 basis vectors.  The determinant of the meridional
  difference on this smaller block is still 1-x.
* In Section 4 use the power d/11, also a power of 11.
  Keep q=30977 and w=5678.  The residue extension degree
  is odd.  On roots of self-reciprocal irreducibles over Fq
  other than 1 and -1, inversion is a Frobenius power.
  Their orders are therefore prime to 11.  Taking this
  power is injective on these roots and preserves degrees.
  Other reciprocal pairs can collide there only with even
  total contribution.  These are exactly the hypotheses of
  the parity argument in that section.  The two linear
  roots 1 and -1 cannot map to our quadratic markers.

Consequently for every lifted character the 66-sheet
multiplicities at our irreducible reciprocal quadratics
must sum to zero modulo two.  As in the six-sheet argument,
use a common deleted meridian to multiply the minors.  J has
trivial color.  Its scalar Alexander polynomial gives a
nonzero reciprocal norm and its contribution is constant,
so it cancels against the zero character.  The zero character
on any listed knot contributes only roots at 1 since all
roots of P have order six.  All the nonzero colors on the
nine U species have nonzero reciprocal minors up to units
in the supplied calculations.

## 4. Separating a pair

On each U slot the reduced source is free of rank one over
A, by Section 4 of the earlier proof.  Its normalized color
maps to A are thus parametrized by one element x+eps y of A.
The records choose a generator taking value one at a specified
arc.  The marked tuple is primitive, meaning x is nonzero.
Multiplying by a power of t cyclically shifts the exponents
and conjugates the representation by a power of S_66, so
does not affect the determinant.

For each species i we verified one quadratic g_i with these
properties across all nine U species.

1. Its multiplicity is exactly one at a specified primitive
   orbit for species i.
2. It is absent from every other orbit of every species,
   including every nonzero simple color x=0.

Now suppose two slots for different knots i and j are paired.
Choose a simple character supported on this pair with value
in slot i equal to the residue of the specified color.  This
is possible because the graph projects onto that whole slot.
Lift it by Section 2.  In slot i adjust its eps coordinate to
the specified value by adding eps times another simple
character on the pair.  All other slots except j still have
zero residue, although their eps coordinates need not vanish.
Every such slot contributes zero to g_i.  Slot j contributes
zero since its species is different.  Slot i contributes one.
This contradicts Section 3.

There can be no nonempty reduced sum.  Since any finite sum
of knots with Alexander polynomials coprime to P again has
that property, the argument proves independence even in the
stated quotient.  A smooth disk is locally flat, so both
concordance conclusions follow.
