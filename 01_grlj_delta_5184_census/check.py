"""Pure-Python verifier for Grlj's delta invariant across all 5,184 unit-Alexander census knots,
the 276 Grlj reference benchmark hands, 16 control diagrams, and the canonical cube-order audit.
"""
import argparse
import csv
import gzip
import io
import json
import struct
from collections import Counter
from hashlib import sha256, file_digest
from pathlib import Path

from proof import Closure, certify, diagram, full, read_record, summary
from order_audit import scan as scan_order
from canonical import Ordered
import scope
import reference

ROOT = Path(__file__).resolve().parent


def verify_manifest() -> int:
    seen = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        h, name = line.split("  ", 1)
        p = Path(name)
        assert not p.is_absolute() and ".." not in p.parts
        assert name not in seen
        seen.add(name)
        with (ROOT / p).open("rb") as f:
            assert file_digest(f, "sha256").hexdigest() == h, name
    print("SHA256", len(seen), flush=True)
    return len(seen)


def load_order_table() -> dict[str, tuple[int, ...]]:
    table = {}
    for row in (ROOT / "order_audit" / "order.tsv").read_text(encoding="utf-8").splitlines():
        tag, *vals = row.split()
        assert tag not in table
        table[tag] = tuple(map(int, vals))
    assert len(table) == 10368
    assert all(not x[0] and not x[3] for x in table.values())
    assert sum(1 for v in table.values() if v[4]) == 11
    return table


def verify_order_sensitive(order_table: dict[str, tuple[int, ...]]) -> None:
    pd_map = json.loads((ROOT / "order_audit" / "pd.json").read_bytes())
    keep = {k for k, v in order_table.items() if v[4]}
    assert len(keep) == 11
    seen = set()
    with (ROOT / "order_audit" / "sensitive.bin").open("rb") as src:
        while pre := src.read(8):
            n, m = struct.unpack("<II", pre)
            row = json.loads(src.read(n))
            blob = gzip.decompress(src.read(m))
            assert sha256(blob).hexdigest() == row["sha"]
            tag = row["tag"]
            assert tag in keep and tag not in seen
            seen.add(tag)
            assert scan_order(blob) == order_table[tag]
            name, hand = tag.rsplit("_", 1)
            diagram0 = diagram(pd_map[name], row["order"], int(hand))[0]
            c = Ordered(blob, diagram0)
            assert c.sensitive
            c.validate()
            a = full(c)
            assert summary(a) == row["result"]
            assert a["delta"] == a["gcd_e"] == a["r"] == 1
            certify(c, a, row["cert"])
            assert c.changed == 0
    assert seen == keep
    print("PASS order_audit: 11 sensitive closures verified in canonical cube order (0 changed)", flush=True)


def iter_sharded_records(shards_dir: Path):
    meta = json.loads((shards_dir / "shards.json").read_text(encoding="utf-8"))
    raw_hasher = sha256()
    total_bytes = 0
    for part_name in meta["parts"]:
        part_bytes = gzip.decompress((shards_dir / part_name).read_bytes())
        raw_hasher.update(part_bytes)
        total_bytes += len(part_bytes)
        buf = io.BytesIO(part_bytes)
        while pre := buf.read(8):
            jlen, glen = struct.unpack("<II", pre)
            rec = json.loads(buf.read(jlen))
            raw = gzip.decompress(buf.read(glen))
            assert sha256(raw).hexdigest() == rec["sha"]
            yield rec, raw
    assert total_bytes == meta["uncompressed_bytes"]
    assert raw_hasher.hexdigest() == meta["uncompressed_sha256"]
    expected_sha = (ROOT / "order_audit" / "atlas.sha").read_text(encoding="utf-8").strip()
    assert raw_hasher.hexdigest() == expected_sha


def iter_plain_records(bin_path: Path):
    with bin_path.open("rb") as f:
        while True:
            pos = f.tell()
            probe = f.read(1)
            if not probe:
                break
            f.seek(pos)
            yield read_record(f)


def check_dataset(tag: str, expected_knots: int, order_table=None, max_knots=None) -> None:
    d = ROOT / tag
    records = json.loads((d / "knots.json").read_bytes())
    assert len(records) == expected_knots
    blocked = ribbons = 0
    stats = Counter()

    if (d / "shards.json").exists():
        rec_iter = iter_sharded_records(d)
    else:
        rec_iter = iter_plain_records(d / "proofs.bin")

    with (d / "atlas.tsv").open("r", encoding="utf-8") as t:
        rows = csv.reader(t, delimiter="\t")
        next(rows)
        checked_knots = 0
        for i, (key, v) in enumerate(records.items()):
            if max_knots is not None and i >= max_knots:
                break
            count = len(v["pd"])
            line = [key, count, tag]
            if "band" in v:
                ribbons += 1
            bad = False
            for s in range(2):
                r, raw = next(rec_iter)
                assert r["tag"] == f"{key}_{s}"
                if order_table is not None:
                    assert scan_order(raw) == order_table[r["tag"]]
                _, neg, base = diagram(v["pd"], r["order"], s)
                assert base == r["base"]
                c = Closure(raw)
                assert c.n == count and c.neg == neg
                assert c.f is not None
                assert all(a % 2 == 0 for u in c.e for a in u.values())
                c.validate()
                calc = full(c)
                if tag == "reference":
                    inv_got = {k: val for k, val in summary(calc).items() if k != "W"}
                    inv_exp = {k: val for k, val in r["result"].items() if k != "W"}
                    assert inv_got == inv_exp
                else:
                    assert summary(calc) == r["result"]
                certify(c, calc, r["cert"])
                delta = calc["delta"]
                if "expect" in v and v["expect"][s] is not None:
                    assert delta == v["expect"][s]
                bad |= delta != 1
                stats[count, calc["r"], delta] += 1
                for h in ["r", "gcd_e", "delta", "target", "rank_sq_w"]:
                    line.append(calc[h])
            assert next(rows) == list(map(str, line + [int(bad)]))
            blocked += bad
            checked_knots += 1
            if checked_knots % 500 == 0:
                print(f"verified {tag}: {checked_knots}/{expected_knots}", flush=True)
        if max_knots is None:
            assert next(rows, None) is None
            assert next(rec_iter, None) is None
    if tag == "ctrl":
        assert ribbons >= 10 and blocked == 2
    if tag == "all" and max_knots is None:
        assert blocked == 0
    print(tag, checked_knots, "knots", 2 * checked_knots, "hands", blocked, "blocked", dict(stats), flush=True)


def main() -> None:
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="Verify manifests, controls, 276 reference hands, 11 sensitive closures, and first 50 census knots")
    opt = ap.parse_args()

    os_cwd = Path.cwd()
    try:
        import os
        os.chdir(ROOT)
        verify_manifest()
        scope.verify()
        order_table = load_order_table()
        check_dataset("ctrl", 16)
        check_dataset("reference", 139)
        reference.compare()
        verify_order_sensitive(order_table)
        check_dataset("all", 5184, order_table=order_table, max_knots=50 if opt.quick else None)
        mode = "QUICK" if opt.quick else "FULL (5,184 census knots / 10,368 hands + 276 reference hands + order audit)"
        print(f"PASS Python 01_grlj_delta_5184_census [{mode}].", flush=True)
    finally:
        import os
        os.chdir(os_cwd)


if __name__ == "__main__":
    main()
