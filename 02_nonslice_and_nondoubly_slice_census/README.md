# Topological Non-Slice, Non-Doubly-Slice, Cable Independence, and det(K)=1 Multi-Cover Census Certificates

This directory provides engine-free twisted Fox-Milnor, Herald-Kirk-Livingston, and cyclic branched-cover certificates together with independent pure-Python and pure-Node.js verifiers across four complementary sub-packages in the 15-19 crossing Dunfield-Gong census (`arXiv:2512.21825`):

1. **`nonslice_twelve/`** — Proves that **12** previously unresolved 17-19 crossing census knots with $\Delta_K(t) = (t^2 - t + 1)^2$ (`17nh_0021293`, `18nh_00077144`, `18nh_00910882`, `18nh_01127185`, `18nh_01130289`, `19nh_002162699`, `19nh_003720111`, `19nh_004789598`, `19nh_005129476`, `19nh_007048484`, `19nh_011769606`, `19nh_012604683`) do not bound locally flat topological slice disks in $B^4$ (`375` projective character-line 6-sheet twisted Fox-Milnor witnesses over $\mathbb{F}_{121}$ reduced at $q \in \{199, 331\}$).
2. **`concordance_cables_twelve/`** — Strengthens the 12-knot obstruction by proving that all **12** knots and **all countably many positive $(m, 1)$-cables** $K_{m,1}$ ($m \ge 1$) are linearly independent in the locally flat topological concordance group $\mathcal{C}_{\mathrm{top}}$ modulo knots whose Alexander polynomial has no root of unity of order divisible by 6 (`7,500` 6-sheet + `2,160` 66-sheet length-2 Alexander-module orbits over $\mathbb{F}_{11}[\varepsilon]/(\varepsilon^2)$, `393` powered-root markers at $q = 294911$).
3. **`nondoubly_slice_194/`** — Certifies a uniquely forced simple rational Alexander-module disk-kernel summand for **194** 15-19 crossing census knots with $\Delta_K(t) = h(t)h(t^{-1})$, proving simultaneously that none of the **194** knots is topologically doubly slice in $S^4$ and that every one of the **194** knots is non-invertible as an oriented knot (`247` opposite-root character orbits).
4. **`det1_seven_delta/` & `det1_seven_covers28/`** — Complete smooth and metabelian multi-cover audit of all **7** remaining census knots with $\det(K) = 1$ and $\Delta_K(t) \neq 1$ (`17nh_0000497`, `18nh_00000957`, `18nh_00253487`, `19nh_000000055`, `19nh_000006042`, `19nh_000425529`, `19ns_244`):
   - `det1_seven_delta/`: Grlj Steenrod-square invariant $\delta(K) = 1$ across all **7** knots (**14** hands) plus 11 initial prime-power cyclic covers.
   - `det1_seven_covers28/`: Exhaustive Herald-Kirk-Livingston / Dunfield-Gong twisted Fox-Milnor norm classification across all **28** cyclic branched covers $m \in \{3, 4, 5, 7\}$ (`60` character orbits, `7,842` characters, `56` deck-invariant metabolizer candidates, `44` passing, `11` non-norm orbits ruling out `12` metabolizer candidates, `0` covers completely obstructed).

## Independent Verification

```bash
python -B check.py
node --single-threaded check.js
```
