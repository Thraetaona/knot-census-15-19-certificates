# The interval from 660 through 719

The arithmetic uses the same preliminary restrictions proved or
cited in boundary/eight/ORDERS.md.  A nonabelian simple group has
at least three prime divisors by Burnside's two-prime theorem.
Its order cannot be two modulo four by the sign of an involution
in the regular action.  If the number of Sylow p-subgroups is r,
it exceeds one, is one modulo p, divides the p-prime part of the
order and gives a faithful action by even permutations.  In
particular twice the order divides r factorial.  Enumerating
these conditions in orders.py leaves 660 and 672.

At order 672 there must be eight Sylow 7-subgroups, of order
seven.  The normalizer of one has order 84.  In this faithful
action its cyclic subgroup acts as a 7-cycle.  Its normalizer
in the full symmetric group has order 42, a contradiction.

At order 660 there must be twelve Sylow 11-subgroups.  A generator
of one acts as an 11-cycle fixing just its own point.  Label that
point infinity and the others by F11, so the generator acts by
translation by one.  Its Sylow normalizer, the point stabilizer,
has order 55.  It is contained in the affine group on the finite
points and is exactly the translations and square multipliers,
by the order and cyclicity of F11*.  This action is doubly
transitive.  The stabilizer T of the ordered pair infinity, zero
has order five and is a Sylow 5-subgroup.  Its common fixed
points are just that pair, so N(T) is exactly the stabilizer of
the unordered pair, of order ten.

Choose an element s interchanging infinity and zero.  Conjugation
by s on T cannot be trivial.  Otherwise T lies in the center of
its normalizer, contrary to the transfer argument in
boundary/eight/ORDERS.md.  Thus it acts by inversion, since its
square lies in T.  Consequently s squared belongs to T and is
fixed by inversion, so it is the identity.  This involution has
no fixed point since a point stabilizer has odd order.  It must
interchange the two orbits of T of odd size five on F11*.

The inversion rule forces s(x) = c/x on the nonzero squares
with c a nonsquare.  On the nonsquares the identical constant
is forced by s squared being the identity.  Multiplying s by a
square dilation gives x -> -1/x, since -1 is a nonsquare in F11.
The translations and negative inversion generate PSL(2,11).
Indeed their matrices give the elementary upper and lower
triangular unipotents, generating SL(2,11) by row operations.
Alternatively inverse.generate enumerates these same generators.
The projective action has order 660 because the 1320 determinant
one matrices have kernel {I,-I}.  This proves the only possible
nonabelian simple group in the interval is PSL(2,11).
