"""Master pure-Python verifier for 04_alexander_one_finite_quotients."""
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
    args_720 = ["check.py", "--top-only"] if opt.quick else ["check.py"]
    print(f"[Python 04] Running order_720/{' '.join(args_720)} ...", flush=True)
    subprocess.run([sys.executable, "-B", *args_720], cwd=ROOT / "order_720", check=True)

    print("[Python 04] Running mathieu_m11/check.py ...", flush=True)
    subprocess.run([sys.executable, "-B", "check.py"], cwd=ROOT / "mathieu_m11", check=True)

    print(f"PASS Python 04_alexander_one_finite_quotients ({n_files} SHA-256 files verified).")


if __name__ == "__main__":
    main()
