# det1_seven

The smooth test obstructed 0 of 7 names (0.00%).
The atlas covers both hands, 14 calculations.  The 16
additional control names are excluded from those counts.

All seven gave r = delta = 1 on both hands.  The 11 covers
had 17 invariant metabolizers.  One failed and 16 passed.  All
11 covers retain a passing choice.  The 30 individual non-norm
characters are on a single choice for 19nh_000425529.  Thus
these calculations establish no smooth, topological or
homotopy-ribbon exclusion.  See COVERS.md for the full breakdown.
The four dyadic cases already pass in the native field.

| Crossings | Names | Obstructed |
|---:|---:|---:|
| 17 | 1 | 0 |
| 18 | 2 | 0 |
| 19 | 4 | 0 |

The machine-readable results are in seven/atlas.tsv.
The detailed method, evidence layout and limitations are in
METHODS.md.  The knot input SHA-256 is

    6c399a4a0ba719f2722d93e906856a7c06390bfc9f45fe01e8c32a61438129e8

## Offline verification

Extract into a fresh folder.  From the folder containing this
file, use Python 3.11+ with assertions and Node 20+.

    python -B check.py
    node --single-threaded check.js

Each reader checks SHA256SUMS, both hands, all control labels,
the integral kernels and pairings, and every evaluating witness.
Default replay checks the saved complexes.  To include source
binding with an existing copy of the DG V1 archive, also run

    python -B check.py --archive /path/to/plausibly_slice_V1.zip

For a full diagram-to-closure replay, use Rust with Cargo lock
format 4 support.  The crates are vendored.  From this folder
on Linux, run

    cd strata
    cargo test --locked --release --offline --jobs 1
    cargo build --locked --release --offline --jobs 1
    python -B check.py --exe target/release/integral
    cd ..
    python -B check.py --exe strata/target/release/integral
    node --single-threaded check.js --exe strata/target/release/integral

The last two commands regenerate the same Rust closures.  Each
then checks their algebra independently.  A single full replay
is sufficient to compare every byte to the stored complexes.
The supplied Rust implementation is a shared dependency.
The top-level checks do not install packages, open network
connections, or require the external archive.  Additional tools
for producing packets are development sources.  The original
strata examples are retained for their regression tests.
