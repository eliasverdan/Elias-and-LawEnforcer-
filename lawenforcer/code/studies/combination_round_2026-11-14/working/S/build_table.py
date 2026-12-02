# Builds working/S_TABLE.csv from the row data in rows.py (Agent S, 14 Nov 2026).
# Run: python build_table.py   (from any directory; paths are resolved relative to this file)
import csv, os, sys, collections, re

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rows as R

COLS = ["id", "name", "record_source", "arena_content", "supplies", "costs", "conflicts", "scale", "status",
        "supply_tags", "cost_tags"]

def main():
    out = os.path.join(os.path.dirname(HERE), "S_TABLE.csv")
    seen = set()
    with open(out, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, quoting=csv.QUOTE_MINIMAL)
        w.writerow(COLS)
        for r in R.ROWS:
            assert r["id"] not in seen, "duplicate id " + r["id"]
            seen.add(r["id"])
            w.writerow([r.get(c, "") for c in COLS])
    # summary counts for the report
    tags = collections.Counter()
    sup = collections.Counter()
    for r in R.ROWS:
        for t in [x.strip() for x in r.get("cost_tags", "").split(";") if x.strip()]:
            tags[t] += 1
        for t in [x.strip() for x in r.get("supply_tags", "").split(";") if x.strip()]:
            sup[t] += 1
    print("rows:", len(R.ROWS))
    print("most common cost tags:")
    for t, n in tags.most_common(40):
        print("  %3d  %s" % (n, t))
    print("supply tags:")
    for t, n in sup.most_common(60):
        print("  %3d  %s" % (n, t))

if __name__ == "__main__":
    main()
