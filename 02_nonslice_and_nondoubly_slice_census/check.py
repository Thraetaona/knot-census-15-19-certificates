"""Master pure-Python verifier for 02_nonslice_and_nondoubly_slice_census."""
from pathlib import Path
from hashlib import file_digest
import argparse
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def verify_manifest():
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        h, rel = line.split("  ", 1)
        p = (ROOT / rel).resolve()
        assert ROOT in p.parents and rel not in seen
        seen.add(rel)
        with p.open("rb") as f:
            assert file_digest(f, "sha256").hexdigest() == h, rel
    return len(seen)


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    opt = ap.parse_args()

    n_files = verify_manifest()
    suites = [
        ("nonslice_twelve", ["check.py"]),
        ("concordance_cables_twelve", ["check.py"] + (["--top-only"] if opt.quick else [])),
        ("nondoubly_slice_194", ["check.py"]),
        ("det1_seven_delta", ["check.py"]),
    ]
    if not opt.quick:
        suites.append(("det1_seven_covers28", ["check.py"]))

    for folder, args in suites:
        print(f"[Python 02] Running {folder}/{args[0]} ...", flush=True)
        subprocess.run([sys.executable, "-B", *args], cwd=ROOT / folder, check=True)

    print(f"PASS Python 02_nonslice_and_nondoubly_slice_census ({n_files} SHA-256 files verified).")


if __name__ == "__main__":
    main()
