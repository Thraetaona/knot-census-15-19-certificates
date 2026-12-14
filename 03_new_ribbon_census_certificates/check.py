"""Standalone pure-Python verifier for all 12 newly certified 18-19 crossing ribbon knots."""
from pathlib import Path
from hashlib import file_digest
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify_certificate as vc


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
    ap.add_argument("--quick", action="store_true", help="Run full verification (fast: < 2s)")
    ap.parse_args()

    n_files = verify_manifest()
    pds = json.loads((ROOT / "census_12_pds.json").read_text(encoding="utf-8"))
    summary = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    assert len(pds) == 12 and summary["certified_knots"] == 12

    primary_checked = 0
    for row in summary["rows"]:
        k = row["knot"]
        pd = pds[k]
        assert len(pd) == row["crossings"]
        cert_path = ROOT / "certificates" / f"{k}.certificate.json"
        cert = json.loads(cert_path.read_text(encoding="utf-8"))
        assert vc.parse_pd(cert["knot"]["pd"]) == vc.parse_pd(pd), k
        res = vc.verify(cert, {k: pd})
        assert res["ok"] and res["bound"] == "dataset" and res["claim"] == "ribbon", (k, res)
        assert res["bands"] == row["bands"] and res["steps"] == row["steps"], (k, res, row)
        primary_checked += 1

    alt_checked = 0
    for alt_path in sorted((ROOT / "alternate_presentations").glob("*.certificate.json")):
        cert = json.loads(alt_path.read_text(encoding="utf-8"))
        k = cert["knot"]["name"]
        pd = pds[k]
        assert vc.parse_pd(cert["knot"]["pd"]) == vc.parse_pd(pd), k
        res = vc.verify(cert, {k: pd})
        assert res["ok"] and res["bound"] == "dataset" and res["claim"] == "ribbon", (k, res)
        alt_checked += 1

    assert primary_checked == 12 and alt_checked == 5
    print(f"PASS Python 03_new_ribbon_census_certificates: {n_files} SHA-256 files, "
          f"{primary_checked} primary + {alt_checked} alternate ribbon certificates verified.")


if __name__ == "__main__":
    main()
