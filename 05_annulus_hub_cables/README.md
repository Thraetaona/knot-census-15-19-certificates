# Zero-Framed Antiparallel (1,1)-Cables of Census Concordance Hubs

This package provides reduced Bar-Natan / Schuetz filtered chain-complex differentials and primal-dual linear-programming certificates proving that the Rasmussen-Schuetz filtration invariant satisfies $s_{\mathbb{F}_2}(L) = s_{\mathbb{F}_3}(L) = -1$ on the zero-framed antiparallel $(1,1)$-cables $L = K_{2,0}^{\uparrow\downarrow}$ of four prime knots from the Dunfield-Gong census cohort:

| Base Knot | Base Crossings | Cable Crossings | Cut Width | $s_{\mathbb{F}_2}$ | $s_{\mathbb{F}_3}$ |
|---|---:|---:|---:|---:|---:|
| `K13n3936` | 13 | 54 | 12 | `-1` | `-1` |
| `K14n18909` | 14 | 60 | 12 | `-1` | `-1` |
| `16n144314` | 16 | 64 | 12 | `-1` | `-1` |
| `17nh_0007253` | 17 | 74 | 12 | `-1` | `-1` |

Because a smooth slice disk for $K$ in $B^4$ induces a smooth annulus concordance from the zero-framed antiparallel $(1,1)$-cable of $K$ to the two-component unlink $U_2$ (which has $s_{\mathbb{F}}(U_2) = -1$; cf. Ren-Willis `arXiv:2402.10452`, Section 6.7, and Schuetz, Definition 2.1), any value $s_{\mathbb{F}}(L) \neq -1$ would obstruct smooth sliceness of $K$. All four tested cables agree with the two-component unlink over both $\mathbb{F}_2$ and $\mathbb{F}_3$.

## Certificate Schema and Calibration Controls

For each diagram and prime field $\mathbb{F}_p$ ($p \in \{2, 3\}$), let $\alpha \in C^0$ denote the canonical orientation cycle and $t = s - 1 = -2$ the target quantum filtration level. Each `.cert` witness stores two sparse vectors $(w, g)$ over $\mathbb{F}_p$ certifying simultaneously:

1. **Primal bound ($s_{\mathbb{F}_p} \ge t + 1$):** $\alpha + d(w)$ has zero support in quantum filtration strictly below $t$, with minimum surviving quantum degree equal to $t$.
2. **Dual bound ($s_{\mathbb{F}_p} \le t + 1$):** $g$ is supported in quantum filtration $\le t$, annihilates every coboundary column ($g^T d = 0$), and evaluates to $g(\alpha) = 1 \in \mathbb{F}_p$.

In addition to the 8 target field evaluations on the 4 census cables, the suite verifies **18** calibration field certificates across 9 benchmark diagrams (`unknot`, `trefoil`, `K6a3`, `K9n5`, their zero-framed antiparallel cables, and single-component `K13n3936`), including **10** direct unreduced enhanced-state Khovanov cube comparisons (`cube.py`) on all diagrams with $\le 11$ crossings (`26` field certificates total).

## Independent Verification

From this directory, run both standalone verifiers (standard library only):

```bash
python -B check.py
node --single-threaded check.js
```
