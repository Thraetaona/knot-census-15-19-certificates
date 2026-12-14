# Integral $\delta(K)$ and Khovanov $\mathrm{Sq}^2$ Census Across All 5,184 Unit-Alexander Knots

This package provides complete, zero-dependency dual-runtime (`Python` + `Node.js`) verification certificates for Grlj's integral/Steenrod-square Khovanov concordance invariant $\delta(K)$ (incorporating Sano's divisibility rank $r$ and `gcd_e` alongside Lipshitz-Sarkar $\mathrm{Sq}^2$) across:

1. **`all/` (`5,184` knots, `10,368` chiralities/hands):** Every unit-Alexander ($\Delta_K(t) = 1$) prime knot in the `13-19` crossing open slice-status census (`5,173` diagrams with `16-19` crossings and `11` diagrams with `13-15` crossings). All `10,368` hands evaluate to $r = \gcd_e = \delta(K) = 1$ (`0` smooth obstructions), each accompanied by an explicit integral evaluating witness $(w, b, g, p)$ satisfying $dw = 0$, $ew = db$, $\mathrm{Sq}^2(\rho w) = dp \pmod 2$, and $|\langle g, xw \rangle| = 1$. On `6,116` hands the binary target $H^{2,1}(K; \mathbb{F}_2)$ is nonzero, and on `5,200` hands the restriction $\mathrm{Sq}^2|_W$ has strictly positive $\mathbb{F}_2$-rank.
2. **`order_audit/` (`10,368` scanned closures, `11` ordering-sensitive closures):** Complete audit of basis-ordering sensitivity in the quadratic $\mathrm{Sq}^2$ closure correction across all `10,368` hands. Exactly `11` hands possess two-odd-edge paths through degree `1`; all `11` are re-verified directly in canonical resolution-cube circle order with `0` changes to any $\mathrm{Sq}^2$ class or $\delta(K) = 1$ certificate.
3. **`reference/` (`139` diagrams, `278` hands matching all `276` published Grlj benchmark hands):** Exact agreement on $(r, \gcd_e, \delta, \mathrm{rank}_{\mathbb{F}_2}\,\mathrm{Sq}^2|_W)$ across all `276` benchmark hands (`2` zeros, `228` ones, `46` twos; `47 / 139` knots obstructed), plus `ctrl/` (`16` calibration controls, `32` hands).

## Crossing Distribution (`all/atlas.tsv`)

| Crossings | Census Diagrams | Hands Verified | Nonzero $H^{2,1}(K;\mathbb{F}_2)$ Target | Positive $\mathrm{rank}_{\mathbb{F}_2}(\mathrm{Sq}^2|_W)$ | Obstructed ($\delta \neq 1$) |
|---:|---:|---:|---:|---:|---:|
| 13 | 1 | 2 | — | — | 0 |
| 14 | 2 | 4 | — | — | 0 |
| 15 | 8 | 16 | — | — | 0 |
| 16 | 44 | 88 | — | — | 0 |
| 17 | 198 | 396 | — | — | 0 |
| 18 | 924 | 1,848 | — | — | 0 |
| 19 | 4,007 | 8,014 | — | — | 0 |
| **Total** | **5,184** | **10,368** | **6,116 hands** | **5,200 hands** | **0** |

## Sharded GitHub-Safe Certificate Layout (`< 85 MB` per file)

To comply with GitHub's `< 100 MB` per-file limit without Git LFS, the `913,416,841`-byte certificate archive `all/proofs.bin` (`SHA-256` recorded in `order_audit/atlas.sha` and `all/shards.json`) is stored as deterministic `< 85 MB` RFC-1952 gzip members `all/proofs.bin.gz.part00` .. `partNN`. Both `check.py` and `check.js` decompress one shard at a time in `< 200 MB` RAM and verify that the reassembled byte stream matches `order_audit/atlas.sha` bit-for-bit.

## Independent Verification

```bash
python -B check.py
node --single-threaded check.js
```
Pass `--quick` for a rapid smoke test verifying `SHA256SUMS`, `ctrl/` (`32` hands), `reference/` (all `276` Grlj benchmark hands), `order_audit/sensitive.bin` (all `11` canonical-order closures), and the first `50` census knots (`100` hands).
