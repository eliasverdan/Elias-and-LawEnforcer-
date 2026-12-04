"""Merge the side-run saddles (out/ST08_side_N*.json) into out/ST08_saddles.json.

A side record replaces a stored one only if the stored record is missing or has lower precision.
"""
import json

from st_common import OUT

store_path = OUT / "ST08_saddles.json"
store = json.loads(store_path.read_text())
for p in sorted(OUT.glob("ST08_side_N*.json")):
    rec = json.loads(p.read_text())
    key = f"N{rec['N']}"
    old = store.get(key)
    if old is None or old.get("dps", 0) < rec["dps"]:
        store[key] = rec
        print(f"merged {key} from {p.name} (dps {rec['dps']}, residual {rec['residual']})")
    else:
        print(f"kept stored {key} (dps {old['dps']}); side dps {rec['dps']}")
store_path.write_bytes(json.dumps(store, indent=1).encode("utf-8"))
