"""Referee BS: re-tally the stored ORDER rows (counts, coverage, lowest non-D5 end, sextet starts)."""
import json, pathlib, sys
from collections import Counter
import numpy as np
W = pathlib.Path(__file__).resolve().parent.parent
for tag in ('C0', 'BS1a', 'BS1b', 'BS2a'):
    rows = {}
    dup = 0
    for p in sorted((W / 'out').glob(f'{tag}_order_part*.jsonl')):
        for line in p.read_text(encoding='utf-8').splitlines():
            if not line.strip():
                continue
            d = json.loads(line)
            if d['i'] in rows:
                dup += 1
            rows[d['i']] = d
    inp = np.load(W / 'out' / f'{tag}_order_in.npz')
    names = list(inp['names']); N = len(names)
    missing = [i for i in range(N) if i not in rows]
    vD5 = min(d['V_D5'] for d in rows.values())
    d5 = [d for d in rows.values() if d['isD5']]
    non = sorted((d for d in rows.values() if not d['isD5']), key=lambda d: d['value'])
    below = [d for d in rows.values() if not d['isD5'] and d['value'] < vD5 - 1e-9]
    xs = [d for d in rows.values() if d.get('normX', 0) > 1e-5 or d.get('normY', 0) > 1e-5 or d.get('normZ', 0) > 1e-5]
    print(f'== {tag}: starts in input {N}, rows {len(rows)}, duplicates {dup}, missing {len(missing)} '
          f'{missing[:8]}{"..." if len(missing) > 8 else ""}')
    print(f'   D5/mirror ends {len(d5)} (sides {Counter(d["side"] for d in d5)}), non-D5 below V(D5)-1e-9: {len(below)}')
    print(f'   lowest non-D5: ' + '; '.join(f'{d["name"]} {d["value"] - vD5:+.4e}' for d in non[:4]))
    grp = Counter(round(d['value'], 5) for d in non)
    print(f'   non-D5 value clusters: {sorted(grp.items())[:14]}')
    print(f'   ends with a sextet component > 1e-5: {len(xs)}: ' + '; '.join(
        f'{d["name"]} V {d["value"]:+.3e} X {d.get("normX", d.get("normY", 0)):.2e}' for d in xs[:8]))
    print(f'   groups of starts: {Counter(inp["groups"])}')
    if tag == 'BS1a':
        sx = [names[i] for i in range(103, N)]
        print(f'   sextet starts (103..): {sx}')
    if tag == 'BS2a':
        print(f'   run indices: {sorted(rows)[:3]}..{sorted(rows)[-3:]}; names of 103+: {[names[i] for i in range(103, N)][:30]}')
