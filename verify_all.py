"""Master zero-dependency Python verifier for all 5 Tier-1 census packages."""
from hashlib import file_digest
from pathlib import Path
import argparse
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent

SUITES = [
    ("01_grlj_delta_5184_census", True),
    ("02_nonslice_and_nondoubly_slice_census", False),
    ("03_new_ribbon_census_certificates", False),
    ("04_alexander_one_finite_quotients", True),
    ("05_annulus_hub_cables", True),
]


def verify_top_manifest() -> int:
    manifest_path = ROOT / "SHA256SUMS.txt"
    assert manifest_path.exists(), "Missing top-level SHA256SUMS.txt"
    seen = set()
    for line in manifest_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        digest, rel = line.split("  ", 1)
        assert rel != "SHA256SUMS.txt" and rel not in seen, f"Duplicate or self entry: {rel}"
        p = (ROOT / rel).resolve()
        assert ROOT in p.parents and p.is_file(), f"Invalid path in manifest: {rel}"
        seen.add(rel)
        with p.open("rb") as f:
            got = file_digest(f, "sha256").hexdigest()
        assert got == digest, f"SHA-256 mismatch for {rel}: {got} != {digest}"
    print(f"[Top-Level SHA-256] Verified {len(seen)} repository files against SHA256SUMS.txt.", flush=True)
    return len(seen)


def main() -> None:
    if not __debug__:
        raise SystemExit("Python assertions must be enabled (do not pass -O).")
    ap = argparse.ArgumentParser(description="Verify all 5 low-dimensional topology census certificate suites.")
    ap.add_argument(
        "--quick",
        action="store_true",
        help="Run rapid integrity + representative certificate checks across all 5 suites.",
    )
    opt = ap.parse_args()

    t0 = time.perf_counter()
    n_files = verify_top_manifest()

    for folder, supports_quick in SUITES:
        cmd = [sys.executable, "-B", "check.py"]
        if opt.quick and supports_quick:
            cmd.append("--quick")
        print(f"\n=== [Python] Verifying {folder} ({' '.join(cmd[2:])}) ===", flush=True)
        ts = time.perf_counter()
        subprocess.run(cmd, cwd=ROOT / folder, check=True)
        print(f"=== [Python] {folder} PASSED ({time.perf_counter() - ts:.2f}s) ===", flush=True)

    mode = "QUICK" if opt.quick else "FULL"
    print(
        f"\nALL 5 TIER-1 CENSUS SUITES PASSED PYTHON VERIFICATION [{mode}] "
        f"({n_files} files hashed, {time.perf_counter() - t0:.2f}s).",
        flush=True,
    )


if __name__ == "__main__":
    main()
