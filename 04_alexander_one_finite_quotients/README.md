# Finite-Quotient Cyclicity Audit Across All 5,184 Unit-Alexander Census Knots

Every knot $K$ with trivial Alexander polynomial $\Delta_K(t) = 1$ is topologically $\mathbb{Z}$-homotopy-ribbon (Freedman 1982; Conway-Powell `arXiv:1902.05321`, Theorem 1.1(1)), bounding a locally flat disk $D \subset B^4$ with $\pi_1(B^4 \setminus \nu(D)) \cong \mathbb{Z}$. For smooth or locally flat homotopy-ribbon disks $D \subset B^4$ (where the inclusion of the knot exterior induces a surjection $\pi_1(S^3 \setminus \nu(K)) \twoheadrightarrow \pi_1(W)$ onto $W = B^4 \setminus \nu(D)$), non-abelian finite quotients of $\pi_1(W)$ are constrained by:

1. Vanishing of the zero-framing longitude $\lambda_K$ in $G$ and in central extensions $\widetilde{G} \twoheadrightarrow G$ (since $H_2(W; A) = 0$ for trivial coefficients);
2. Even local valuation of twisted Fox-Milnor determinants at self-reciprocal irreducible primes away from $\det(I - t\rho(\mu_K))$ (by Poincare-Lefschetz duality on $(W, M_K)$, where $M_K = S^3_0(K)$);
3. Vanishing of the pushed-forward fundamental class $\rho_*[M_K] \in H_3(G; \mathbb{Z})$ evaluated against transferred normalized group 3-cocycles; and
4. Compulsory $p$-adic / number-field lifting of infinitesimally rigid ($H^1(M_K; \mathfrak{g}) = 0$) projective representations.

## Summary of Certified Results Across All 5,184 $\Delta_K(t) = 1$ Census Diagrams

| Audit Suite | Group Regime | Certified Cyclic / Excluded | Exceptional Diagrams Remaining |
|---|---|---:|---|
| `order_720/` (base `< 120`, `< 168`) | All groups of order $< 120$ and $< 168$ ($A_5, S_5$) | **5,182 / 5,184** (strict `< 720`) | `19nh_000642184`, `19nh_001064309` (2 conditional $S_5$ classes) |
| `order_720/` (`< 360`, `< 504`, `< 660`, `< 720`) | $\mathrm{PSL}(2,7), \mathrm{PGL}(2,7), A_6, \mathrm{PSL}(2,8), \mathrm{PSL}(2,11)$ | **5,182 / 5,184** (`< 720`) | Same 2 diagrams (`5,183 / 5,184` strictly `< 120` prior to $S_5$ ramified lift) |
| `order_720/` (order $720$: $\mathrm{PGL}(2,9), S_6, M_{10}$) | All finite quotients of order $\le 720$ | **5,180 / 5,184** (`<= 720`) | `18nh_01181370`, `19nh_000122860`, `19nh_000642184`, `19nh_001064309` (`8` classes) |
| `mathieu_m11/` ($|M_{11}| = 7,920$) | Sporadic simple Mathieu group $M_{11}$ (deg 11 & 12) | **5,179 / 5,184** (no $M_{11}$ quotient) | `18nh_01181370`, `19nh_000040559`, `19nh_000122860`, `19nh_000642184`, `19nh_001064309` (`27` classes) |

## Independent Verification

```bash
python -B check.py
node --single-threaded check.js
```
Pass `--quick` to verify all SHA-256 digests, the top-level order-720 semilinear number-field exclusions, and the full $M_{11}$ audit.
