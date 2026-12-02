# Post-run check (reported, outside the registered run): where the registered margin S_R/two-loop peaks, and the
# solutions on which a single SU(2) condition holds. Reads run 5's A2/A3 checkpoints only; computes nothing new except
# b1 at the corner points. A2 checkpoint solutions are [grid, min L, L_4, L_L, L_R, y2].
import sys, json, pathlib
from fractions import Fraction as Fr
W = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(W))
import spsf_groups as G
grid = [(Fr(i, 6), Fr(j, 6), Fr(6 - i - j, 6)) for i in range(7) for j in range(7 - i)]   # = spsf_run.simplex_grid(6)
pt = lambda gi: '(' + ', '.join(str(x) for x in grid[gi]) + ')'
a2 = [json.loads(l) for l in open(W / 'spsf_a2_checkpoint.jsonl')]
a3 = [json.loads(l) for l in open(W / 'spsf_a3_checkpoint.jsonl')]

print('A2 bases: best min L per rho and its grid point')
for r in a2:
    if r['label'] in G.BASES:
        for rho, d in r['rho'].items():
            s = max(d['sols'], key=lambda s: s[1])
            print(f'  {r["label"]:<4} rho {rho}: {s[1]:.4f} at {pt(s[0])}; max S_R/two-loop {d["ratioR"]:.3f}')

print('A3 bases: best min L and largest S_R/two-loop, with grid points')
for b in G.BASES:
    sols = [dict(s, gi=r['gi']) for r in a3 if r['base'] == b for s in r['sols']]
    m, q = max(sols, key=lambda s: s['minL']), max(sols, key=lambda s: s['ratioR'])
    print(f'  {b:<4}: best min L {m["minL"]:.4f} at {pt(m["gi"])}; max ratio {q["ratioR"]:.4f} at {pt(q["gi"])}'
          f' with L_4 {q["L"]["4"]:.2f}, L_L {q["L"]["L"]:.2f}, L_R {q["L"]["R"]:.2f}')

pos = {'R': [], 'L': []}
both = 0
for r in a2:
    for rho, d in r['rho'].items():
        for gi, mL, L4, LL, LR, y2 in d.get('sols') or []:
            both += LL > 0 and LR > 0
            for f, v in (('R', LR), ('L', LL)):
                if v > 0:
                    pos[f].append((r['label'], tuple(map(tuple, r['spec'][1])), r['spec'][0], int(rho), gi, L4, LL, LR))
print(f'A2 solutions with L_L > 0 and L_R > 0 together: {both}')
for f in ('R', 'L'):
    o = 'L' if f == 'R' else 'R'
    me, ot = (7, 6) if f == 'R' else (6, 7)
    ps = pos[f]
    cases = sorted({p[:4] for p in ps}, key=lambda c: (c[0], c[3]))
    print(f'A2 solutions with L_{f} > 0: {len(ps)} in {len(cases)} (content, rho) cases, at {sorted({pt(p[4]) for p in ps})}')
    for c in cases:
        q = [p for p in ps if p[:4] == c]
        top = max(q, key=lambda p: p[me])
        t = float(G.Content(c[2], dict(c[1])).b1[(f, o)])     # L_f's only two-loop term at that corner
        print(f'  {c[0]:<14} rho {c[3]}: {len(q)} sols; max L_{f} {top[me]:.3f}; b1_{f}{o} {t:.1f};'
              f' S_{f}/two-loop {(top[me] - t) / -t:.3f}; other SU(2) {top[ot]:.1f}; L_4 {top[5]:.1f}')
    print(f'  other SU(2) L in [{min(p[ot] for p in ps):.1f}, {max(p[ot] for p in ps):.1f}];'
          f' L_4 in [{min(p[5] for p in ps):.1f}, {max(p[5] for p in ps):.1f}]')
