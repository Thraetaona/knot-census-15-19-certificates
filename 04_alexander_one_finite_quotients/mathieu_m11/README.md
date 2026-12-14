# The Mathieu quotient test on 5,184 fixed diagrams

For 5,179 inputs the exterior of any homotopy-ribbon disk in
the four-ball has no quotient isomorphic to M11.  This includes
smooth ribbon disks.  We require the knot exterior to map onto
the disk exterior on fundamental groups.

The other five inputs have 27 surviving maps up to conjugation
in M11.  A surviving map has passed necessary tests.  We have
no extension or disk for it.

| Diagram | Surviving conjugacy classes |
| --- | ---: |
| 18nh_01181370 | 2 |
| 19nh_000040559 | 2 |
| 19nh_000122860 | 7 |
| 19nh_000642184 | 8 |
| 19nh_001064309 | 8 |

This is a result for one group of order 7,920.  No new bound
for arbitrary groups of order up to 7,920 follows.  The result
does not obstruct a cyclic disk group or establish that any
knot fails to be slice or ribbon.

## Reproduce the checks

Extract this archive.  With standard Python 3.11 or later and
Node on PATH run the following in the extracted directory.

    python -B check.py

No network, compiler, GPU or Python packages are needed.  Keep
assertions enabled.  The script verifies SHA256SUMS and runs the
independent Node replay.  It leaves the archive unchanged.

Two separate exhaustive enumerations and two implementations
of each decisive Fox determinant were run on Linux.  The short
replay checks the resulting ledgers, relations, factors, coset
actions, and bar witnesses.  It does not repeat the trillion-
scale enumeration or build the large Fox matrices.  See
[PROOF.md](PROOF.md) for the precise division of work and
[BUILD.md](BUILD.md) for regeneration instructions.

The fixed list uses the staged W4 records and the a1 flag from
the included Dunfield-Gong [census][data] extract.  Neither the
flags nor the historical W4 status are hypotheses for the
extension test.  The counts concern the supplied diagrams.

## Results of the two implementations

| Stage | Count |
| --- | ---: |
| GPU free assignments after orbit reduction | 966,635,874,100 |
| Nonconstant conjugacy classes, both enumerators | 230,929 |
| Surjections to M11 | 52,746 |
| Surjections killing the longitude | 6,430 |
| Still possible after both field-241 tests | 132 |
| Still possible after the bar test | 40 |
| Still possible after fields 3 and 5 | 27 |

The archive carries the 27 exact color vectors in left.json.
A single kernel may have several color vectors.  All four
exceptions of the earlier through-720 audit occur among the
five exceptions here.  Combined with that separate result,
any homomorphism from such a disk group to M11 on the other
5,179 diagrams has cyclic image.  The earlier archive is
overpass.zip, SHA-256

    86fa52cedb4a5501ce9cf2fc558957d512df40d8d93c70f616e7cebed57ad580

The standalone epimorphism exclusion needs no earlier archive.

[data]: https://doi.org/10.7910/DVN/YBDTBT
