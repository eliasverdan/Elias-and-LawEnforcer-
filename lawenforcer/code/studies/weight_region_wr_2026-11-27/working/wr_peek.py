"""Test WR: one line per finished point (descriptive), plus the count of points done and locks in flight."""
import json, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
SF = HERE / 'peek_seen.txt'
seen = set(SF.read_text().split()) if SF.exists() else set()
done = sorted(OUT.glob('WR_*.json'))
SF.write_text('\n'.join(f.stem for f in done))
for f in done:
    if f.stem in seen:
        continue
    d = json.loads(f.read_text(encoding='utf-8'))
    st = d.get('standing') or {}; o = (d.get('order') or {}).get('lowest_nonD5') or {}
    print(f"{d['name']} {d.get('label')} Mh {d.get('Mh_dK1')} k {d.get('k')} t84 {(d.get('boundary') or {}).get('t84')} "
          f"margin {st.get('margin')} at {st.get('margin_at')} gap {o.get('gap')} {o.get('name')} sec {d.get('sec')} "
          f"{d.get('timing')}")
print(f"done {len(done)} locks {len(list(OUT.glob('WR_*.lock')))}")
