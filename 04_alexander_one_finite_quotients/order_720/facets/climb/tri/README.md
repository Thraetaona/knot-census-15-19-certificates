# Four A6 extension obstructions on 19nh_000122860

For the supplied PD, four more specified homomorphisms to A6
cannot extend over any locally flat disk exterior.  The same
conclusion holds for smooth disk exteriors.  The proof uses
a compulsory central lift by C3 and a degree-three cocycle
on a subgroup of order 27.  It requires no surjectivity
assumption on the boundary map.

The maps use the zero-based row numbers of boundary/start.json.
Entries of the tuple are the indices of the ordered meridian
images in the sorted even permutations of six letters.

    Index                       21 22 23 24 25 26 27 28
    Value in F3                  2  0  1  0  2  0  1  0

The eight assignments occur in the previous A6 survivor list.
Indices 22, 24, 26 and 28 remain unresolved.  The presence
of a nonextendable map does not rule out a ribbon disk, a
locally flat disk or a noncyclic finite quotient.  We draw
no conclusion about the existence of any of these objects.

## Verification

Run the offline check with Python 3.11 or later, assertions
enabled, and Node 18 or later available on PATH.

    python -B check.py

The replay includes the nested boundary computation, the new
hashes, both constructions of the central extension, the
cocycle identities, all target evaluations and both control
input hashes with independent fixed subsamples.  The option
--top-only omits the old computation.  Adding --all repeats
all 45,633 new control evaluations in each language.

Python uses the transfer of a determinant on C3 x C3 to
construct a central extension.  Node constructs matrices
over the field of 121 elements.  Each construction suffices
independently.  They use different coordinates, subgroup
generators, coset representatives, lifts and fundamental
chain algorithms.  Neither verifier needs a precomputed
multiplication table or cocycle table.

The two full control runs cover 3,049 cyclic classes and
42,584 nonconstant maps on standard ribbon doubles.  The
doubles use all the A6 classes recorded on the 27 source
diagrams, including proper images.  The control construction
and provenance are in [boundary](../icosa/eleven/boundary/README.md).
Python uses the section lift on the first meridian.  Node
uses a nontrivial central multiple on controls and checks
all three lifts on targets.  The control records agree on
all values, with zero false exclusions.

See [PROOF.md](PROOF.md) for the implications and scope.
