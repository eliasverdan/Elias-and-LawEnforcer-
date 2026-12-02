"""Referee BS2: re-tally the stage-2 ORDER rows (S2H_H_a, S2H_H_b, S2H_H_a2): coverage by start group, D5 ends,
lowest non-D5 ends, sextet components, and which start indices were not run."""
import json, pathlib
from collections import Counter
import numpy as np
W = pathlib.Path(__file__).resolve().parent.parent
for tag in ('S2H_H_a', 'S2H_H_b', 'S2H_H_a2'):
    rows = {}; dup = 0
    for p in sorted((W / 'out').glob(f'{tag}_order_part*.jsonl')):
        for line in p.read_text(encoding='utf-8').splitlines():
            if line.strip():
                d = json.loads(line)
                dup += d['i'] in rows
                rows[d['i']] = d
    inp = np.load(W / 'out' / f'{tag}_order_in.npz', allow_pickle=True)
    names = list(inp['names']); groups = list(inp['groups']); N = len(names)
    missing = [i for i in range(N) if i not in rows]
    vD5 = min(d['V_D5'] for d in rows.values())
    d5 = [d for d in rows.values() if d['isD5']]
    non = sorted((d for d in rows.values() if not d['isD5']), key=lambda d: d['value'])
    below = [d for d in rows.values() if not d['isD5'] and d['value'] < vD5 - 1e-9]
    lowest = min(d['value'] for d in rows.values())
    near0 = [d for d in rows.values() if d['value'] <= vD5 + 1e-9 and not d['isD5']]
    maxX_out = max((d['normX'] for d in rows.values() if not (d['name'].startswith('X') and d['group'] == 'sextet'
                                                             and d['stab'] in (12, 16))), default=0)
    print(f'== {tag}: input starts {N}, rows {len(rows)}, dup {dup}, missing {len(missing)}: '
          f'{missing[:3]}..{missing[-3:] if missing else ""}')
    print(f'   groups of input: {dict(Counter(groups))}')
    print(f'   groups of MISSING: {dict(Counter(groups[i] for i in missing))}')
    print(f'   V(D5) {vD5:+.3e}; lowest end {lowest:+.3e}; D5/mirror ends {len(d5)} {dict(Counter(d["side"] for d in d5))}; '
          f'non-D5 below V(D5)-1e-9: {len(below)}; non-D5 within 1e-9 of V(D5): {len(near0)}')
    print('   lowest non-D5: ' + '; '.join(f'{d["name"]} {d["value"] - vD5:+.4e}' for d in non[:3]))
    xs = sorted(((d['normX'], d['name'], d['value']) for d in rows.values() if d['normX'] > 1e-5), reverse=True)
    print(f'   ends with |X| > 1e-5: {len(xs)}: ' + '; '.join(f'{n} V {v:+.3e} |X| {x:.2e}' for x, n, v in xs[:6]))
    noX = [d['normX'] for d in rows.values() if d['normX'] <= 1e-5]
    print(f'   max |X| among the other ends {max(noX):.1e}')
    # kicked starts at D5 and mirror
    kick = [d for d in rows.values() if d['group'] in ('kick', 'kicked')]
    if kick:
        print(f'   kicked starts: {len(kick)}, below V(D5)-1e-9: {sum(d["value"] < vD5 - 1e-9 for d in kick)}')
