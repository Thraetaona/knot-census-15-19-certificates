# Mathematical Formulation and Certificate Schema

## 1. Cochain Complex, Integral Kernels, and $\mathrm{Sq}^2$ Pairing

Working in the cohomological and quantum bidegree convention of Grlj (`arXiv:2507.04481` / `arXiv:2612.13936v2`, Definition 4.2) and Sano (`arXiv:2612.02249`, Definition 6.5), set
$$U = C^{0,1}, \quad V = C^{0,-1}, \quad R = C^{-3,-3}, \quad T = C^{2,3},$$
with leading operators $d$ of bidegree $(1,0)$, $e$ of bidegree $(-2,-4)$, and basepoint action $x$ of bidegree $(0,-2)$. Both independent verifiers (`check.py` and `check.js`) verify on every transported cochain complex that $d^2 = 0$, $de = ed$, $dx = xd$, and that $x^2$ maps $\ker_{\mathbb{Z}}(d|_U)$ into $d(C^{-1,-3})$ over $\mathbb{Z}$.

1. **Primal Integral $e$-Kernel $W$:** Both verifiers compute the saturated integer kernel in $U \oplus R$ of $(w, b) \mapsto (dw, ew + db)$ and project to $U$, obtaining a generating set $W$ for all integral cocycles in $U$ whose $e$-class vanishes in integral cohomology (retaining all torsion constraints without dividing $e$ by $2$).
2. **Dual Annihilator $\Gamma$:** Both verifiers compute $Z = \ker_{\mathbb{Z}}(d|_T)$ and the saturated integer annihilator $G \subset V^*$ of $d(C^{-1,-1}) + e(Z)$. Because $V / \ker(d|_V) \cong \mathrm{im}(d|_V)$ is torsion-free, restriction identifies $G$ with $\Gamma$.
3. **Independent Exact Integer Elimination:** Python computes saturated kernels via sparse dynamic-pivot Bezout/Hermite column elimination (`stable.py`); Node.js computes primitive row echelons followed by modular Euclidean lattice scaling and exact `BigInt` back-substitution (`lattice.js`).
4. **Lipshitz-Sarkar $\mathrm{Sq}^2$ Constraint:** On each $w \in W$, the quadratic operation $Q(w) = F w + q(d,d)(w) \in C^{2,1} \otimes \mathbb{F}_2$ (derived in `strata/steen/ALGEBRA.md` and `strata/steen/CUTS.md`) is reduced modulo $d(C^{1,1}) \otimes \mathbb{F}_2$. Python evaluates the quadratic correction via a running prefix mask; Node.js evaluates the explicit sum over ordered pairs of odd support indices. Lifting an $\mathbb{F}_2$-kernel basis $L$ of $\mathrm{Sq}^2|_W$ together with $2W$ yields
   $$\delta = \gcd\!\left(\{2\,\gcd_e\} \cup \{\langle g, x(\ell^T W) \rangle : \ell \in L,\; g \in G\}\right).$$
5. **Short Evaluating Witness Verification:** Whenever $\delta \neq 0$, the certificate records sparse vectors $(w, b, g, p)$ checked directly against $dw = 0$, $ew = db$, $Q(w) \equiv dp \pmod{2}$, $g(d(C^{-1,-1})) = 0$, $g(e(Z)) = 0$, and $|\langle g, xw \rangle| = \delta$.

## 2. Canonical Cube-Circle Ordering Audit (`order_audit/`)

Because the quadratic correction $q(d,d)$ depends on the ordering of intermediate basis elements in $C^{1,1}$ only along paths consisting of two consecutive odd differential entries $C^{0,1} \to C^{1,1} \to C^{2,1}$, `order_audit.py` scans all `10,368` closures (`order_audit/order.tsv`):
- `507` hands have odd entries leaving degree `0`;
- `158` hands have odd entries leaving degree `1`;
- `0` hands have odd entries leaving degree `2`;
- Exactly **`11` hands** possess a two-odd-edge path (`order_audit/sensitive.bin`).

On all `11` ordering-sensitive hands, both `canonical.py` (Python bitset circle reconstruction) and `lattice.js` (`cubeRank` disjoint-set circle reconstruction) re-evaluate $\mathrm{Sq}^2$ in canonical full-cube resolution and port-encounter circle order, confirming `0` discrepancies.
