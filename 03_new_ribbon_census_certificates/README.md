# Newly Certified Ribbon Knots in the 15-19 Crossing Census

This package contains standalone, engine-free planar-diagram and band-fission certificates proving ribbonness (and hence smooth and topological sliceness in $B^4$) for **12** previously unresolved knots (`slice = 0, top_slice = 0`) in the Dunfield-Gong 15-19 crossing census (`arXiv:2512.21825`), together with two independent zero-dependency certificate verifiers implemented in Python (`verify_certificate.py`) and Node.js (`independent.js`).

## Summary of Certified Census Ribbon Knots

Every primary certificate begins from a planar diagram confirmed by exact planar rotation-system isomorphism against the census PD in `census_12_pds.json`, applies $b \in \{2, 3\}$ coherent same-component fission bands interspersed with verified planar strand-reroute isotopies, and terminates in a $(b+1)$-component planar unlink diagram. Reversing time caps the unlink components with $b+1$ disjoint embedded disks and attaches $b$ saddle fusions without local maxima, yielding a ribbon disk of Euler characteristic $\chi = (b+1) - b = 1$.

| Census Knot | Crossings | Fission Bands | Recorded Steps | Terminal Unlink | Alternate Prior Presentation |
|---|---:|---:|---:|---:|---|
| `18nh_01814106` | 18 | 3 | 75 | 4-component | 4 bands, 29 steps (`alternate_presentations/`) |
| `18nh_01872227` | 18 | 3 | 153 | 4-component | — |
| `19nh_000267780` | 19 | 2 | 75 | 3-component | — |
| `19nh_000458099` | 19 | 3 | 67 | 4-component | 3 bands, 107 steps (`alternate_presentations/`) |
| `19nh_000595986` | 19 | 3 | 72 | 4-component | — |
| `19nh_000616024` | 19 | 3 | 34 | 4-component | — |
| `19nh_000889975` | 19 | 2 | 61 | 3-component | 3 bands, 18 steps (`alternate_presentations/`) |
| `19nh_002636628` | 19 | 3 | 30 | 4-component | — |
| `19nh_009059031` | 19 | 2 | 32 | 3-component | 3 bands, 19 steps (`alternate_presentations/`) |
| `19nh_009668884` | 19 | 3 | 36 | 4-component | — |
| `19nh_019761670` | 19 | 3 | 55 | 4-component | 4 bands, 23 steps (`alternate_presentations/`) |
| `19nh_029859281` | 19 | 3 | 35 | 4-component | — |

## Independent Verification

From this directory, run both zero-dependency verifiers:

```bash
python -B check.py
node --single-threaded check.js
```
