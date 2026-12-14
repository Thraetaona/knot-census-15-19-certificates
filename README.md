# Machine-Verified Concordance, Ribbon, Finite-Quotient, and Khovanov Certificates (`15–19` Crossing Census)

This repository contains standalone, machine-verifiable mathematical proof certificates and dual-runtime (`Python 3.11+` and `Node.js 20+`, zero external dependencies) verification suites for five low-dimensional topology census campaigns supplementing the Dunfield–Gong `15–19` crossing prime knot slice-status census ([`arXiv:2512.21825`](https://arxiv.org/abs/2512.21825)), Jernej Grlj's integral/Steenrod-square Khovanov concordance obstruction ([`arXiv:2612.13936`](https://arxiv.org/abs/2612.13936)), and Taketo Sano's $y$-ified Khovanov divisibility invariant ([`arXiv:2612.02249`](https://arxiv.org/abs/2612.02249)).

Every mathematical claim in this repository—and in the companion manuscript [`paper/main.pdf`](paper/main.pdf)—is certified by explicit algebraic or combinatorial witnesses checked independently by pure-Python and pure-JavaScript verifiers without native extensions, third-party packages, or network access. All files are `< 85 MB` so the entire repository clones directly via standard `git clone` without Git LFS.

---

## Summary of Certified Results

| Directory | Mathematical Scope | Certified Count / Outcome | Certificate Witness Type |
|---|---|---|---|
| [`01_grlj_delta_5184_census/`](01_grlj_delta_5184_census/) | Grlj Steenrod-square invariant $\delta(K)$ and Sano rank $r$ across all unit-Alexander ($\Delta_K(t)=1$) open-census knots + Grlj benchmark | **5,184** knots (**10,368** hands): all $r = \gcd_e = \delta(K) = 1$ (`0` obstructed); `6,116` hands with $H^{2,1}(K;\mathbb{F}_2) \neq 0$, `5,200` with $\mathrm{rank}_{\mathbb{F}_2}(\mathrm{Sq}^2\|_W) > 0$; **11** ordering-sensitive closures verified in canonical cube order (`0` changes); **276 / 276** Grlj reference hands matched | Transported integral Khovanov cochain complexes + explicit $(w, b, g, p)$ evaluating unit pairs ($dw=0$, $ew=db$, $\mathrm{Sq}^2(\rho w) \equiv dp \pmod 2$, $\|\langle g, xw \rangle\| = 1$) |
| [`02_nonslice_and_nondoubly_slice_census/`](02_nonslice_and_nondoubly_slice_census/) | Topological non-sliceness, infinite-rank positive-cable independence, non-doubly-slice / non-invertible knots, and $\det(K)=1$ multi-cover audit | **12** prime `17–19`cr knots ($\Delta_K=(t^2-t+1)^2$, $\det=9$) topologically non-slice; **$\mathbb{Z}^\infty$ independence** of all **12** knots and all positive $(m,1)$-cables; **194** knots (`136` matching census hub-atlas entries) non-doubly-slice & non-invertible; **7** $\det=1$ knots audited across $\delta(K)=1$ & **28** cyclic covers (**60** character orbits) | Herald–Kirk–Livingston twisted Fox–Milnor local valuation certificates on $6$- and $66$-fold cyclic covers at $p=11$ (`9,660` orbit interpolations, `393` cyclotomic markers) + orientation-asymmetric metabelian invariants |
| [`03_new_ribbon_census_certificates/`](03_new_ribbon_census_certificates/) | Smoothly slice (ribbon) constructions in the `18–19` crossing open census | **12** newly certified `18–19`cr ribbon knots (`3` two-band, `9` three-band) + **5** independent alternate planar realizations (**17** total certificates) | Explicit planar diagrams, simultaneous band-fission surgeries to $(b+1)$-component unlinks, certified Reidemeister/planar-isotopy reduction steps, and Wirtinger group unlink checks |
| [`04_alexander_one_finite_quotients/`](04_alexander_one_finite_quotients/) | Homotopy-ribbon disk-exterior finite-quotient cyclicity ($\pi_1(S^3 \setminus \nu(K)) \twoheadrightarrow \pi_1(W)$) across all **5,184** $\Delta_K(t)=1$ diagrams | **5,183 / 5,184** cyclic `< 120`; **5,182 / 5,184** cyclic `< 720`; **5,180 / 5,184** cyclic $\le 720$ (including $\mathrm{PSL}(2,7)$, $A_6$, $\mathrm{PSL}(2,8)$, $\mathrm{PSL}(2,11)$, $S_6$, $M_{10}$); **5,179 / 5,184** exclude $M_{11}$ ($7,920$) | Longitude/central-extension obstructions, twisted Fox–Milnor self-reciprocal prime valuations, group $3$-cocycle fundamental-class pairings $\rho_*[M_K] \in H_3(G;\mathbb{Z})$, and rigid $p$-adic lift exclusions |
| [`05_annulus_hub_cables/`](05_annulus_hub_cables/) | Rasmussen-type field invariants $s_{\mathbb{F}_2}, s_{\mathbb{F}_3}$ on $0$-framed antiparallel $(1,1)$-cables of slice hub knots | **4** antiparallel $(1,1)$-cable links (`K13n3936` [54cr], `K14n18909` [60cr], `16n144314` [64cr], `17nh_0007253` [74cr]) + **9** calibration links (**26** field certificates): all hubs certified $s_{\mathbb{F}_2} = s_{\mathbb{F}_3} = -1$ | Reduced Bar-Natan / Khovanov chain complexes over $\mathbb{F}_2$ and $\mathbb{F}_3$ with explicit primal filtration cocycles and dual linear annihilators |

---

## Zero-Dependency Verification

### Prerequisites
- **Python:** `3.11+` (standard library only; run without `-O` so assertions remain active)
- **Node.js:** `20+` (built-in `node:fs`, `node:crypto`, `node:zlib`, `node:assert/strict` only)

### Quick Smoke Verification (~1–2 minutes)
Verifies every `SHA-256` digest in [`SHA256SUMS.txt`](SHA256SUMS.txt), all sub-package manifests, full packages `02`, `03`, `05` (quick calibration + hub subset), the order-720 top-level + full $M_{11}$ audit in `04`, and the `16` controls + `276` Grlj reference hands + `11` ordering-sensitive canonical-cube closures + first `100` census hands in `01`:

```bash
python -B verify_all.py --quick
node --single-threaded verify_all.cjs --quick
```

### Complete Exhaustive Replay (100% of Every Certificate)
Recomputes every saturated integer kernel, $\mathrm{Sq}^2$ restriction, twisted Alexander determinant, cyclotomic factor valuation, Reidemeister unlink reduction, finite-quotient representation ledger, and $\mathbb{F}_2/\mathbb{F}_3$ Khovanov cocycle pairing across both independent runtimes:

```bash
python -B verify_all.py
node --single-threaded verify_all.cjs
```

Each subdirectory is also self-contained and can be verified individually by running `python -B check.py` and `node --single-threaded check.js` inside that directory.

---

## Repository Layout

```text
.
├── README.md                                  # Overview, summary table, and verification guide
├── LICENSE                                    # MIT (verification scripts) / CC-BY-4.0 (certificates & manuscript)
├── CITATION.cff                               # Citation File Format metadata
├── .zenodo.json                               # Zenodo DOI archival metadata
├── SHA256SUMS.txt                             # Complete SHA-256 manifest of all repository files
├── verify_all.py                              # Master zero-dependency Python verifier (--quick & full)
├── verify_all.cjs                             # Master zero-dependency Node.js verifier (--quick & full)
├── paper/
│   ├── main.tex                               # Self-contained arXiv LaTeX manuscript
│   └── main.pdf                               # Compiled manuscript PDF
├── 01_grlj_delta_5184_census/                 # Grlj delta(K) = 1 across 5,184 knots (10,368 hands) + 276 reference + order audit
├── 02_nonslice_and_nondoubly_slice_census/    # 12 non-slice knots, cable Z^inf independence, 194 non-doubly-slice, 7 det=1 covers
├── 03_new_ribbon_census_certificates/         # 12 newly certified 18-19cr ribbon knots (+ 5 alternate presentations)
├── 04_alexander_one_finite_quotients/         # Finite-quotient cyclicity through order 720 and M11 on all 5,184 Delta_K=1 knots
└── 05_annulus_hub_cables/                     # s_F2 = s_F3 = -1 witnesses on 0-framed antiparallel (1,1)-cables up to 74 crossings
```

---

## Dual-Runtime Verification Methodology

To guard against implementation bugs in exact integer linear algebra, modular polynomial arithmetic, or planar diagram combinatorics, every verification suite implements two algebraically distinct algorithms in separate runtimes:

1. **Exact Integer Lattice Kernels (`01`, `02/det1_seven_delta`):** Python (`stable.py`) computes saturated $\mathbb{Z}$-kernels via dynamic-pivot sparse Bezout column elimination; Node.js (`lattice.js`) reduces primitive row echelons and performs modular Euclidean parameter scaling followed by exact `BigInt` back-substitution.
2. **Lipshitz–Sarkar $\mathrm{Sq}^2$ Evaluation (`01`):** Python evaluates the quadratic cochain correction via a running coboundary prefix bitmask; Node.js sums directly over ordered pairs of odd support coordinates, and both verify canonical resolution-cube circle ordering on all `11` two-odd-edge closures.
3. **Twisted Fox–Milnor & Cyclotomic Arithmetic (`02`, `04`):** Python and Node.js independently construct Wirtinger / Fox free-calculus matrices, verify group homomorphisms and zero-framing longitudes, interpolate twisted Alexander determinants over prime fields, and check self-reciprocal norm-factor parities.
4. **Planar Band-Fission & Unlink Proofs (`03`):** Both runtimes validate oriented Gauss-code planarity ($V - E + F = 2$), trace simultaneous band attachments, replay certified planar Reidemeister moves to trivial circles, and verify free-group Wirtinger presentations.

---

## Citation

```bibtex
@misc{memarzanjany_census_certificates_2026,
  title        = {Machine-Verified Concordance, Ribbon, Finite-Quotient, and {K}hovanov Certificates for the 15--19 Crossing Knot Census},
  author       = {Memarzanjany, Fereydoun},
  year         = {2026},
  howpublished = {Zenodo / GitHub / arXiv preprint},
  note         = {Department of Electrical Engineering, Colorado School of Mines; dual-verified Python and Node.js certificate archive supplementing Dunfield--Gong (arXiv:2512.21825)}
}
```
