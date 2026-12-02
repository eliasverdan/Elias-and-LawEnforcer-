"""rc9_pass2.py -- second pass (3 Nov): REPORT's run-5 numbers recomputed from the checkpoints alone (read-only).

Reads ../working/spsf_a2_checkpoint.jsonl and ../working/spsf_a3_checkpoint.jsonl; imports nothing from working/.
b1 at the corner points comes from the referee's own exact coefficients (rc_lib.exact_b via rc2_lp.Content).
Run:  python -u rc9_pass2.py > rc9_pass2_out.txt
"""
import json
import pathlib
from collections import defaultdict
from fractions import Fraction as Fr

import rc2_lp as R2

W = pathlib.Path(__file__).resolve().parent.parent / 'working'
A2 = [json.loads(l) for l in (W / 'spsf_a2_checkpoint.jsonl').read_text(encoding='utf-8').splitlines()]
A3 = [json.loads(l) for l in (W / 'spsf_a3_checkpoint.jsonl').read_text(encoding='utf-8').splitlines()]
grid = [(Fr(i, 6), Fr(j, 6), Fr(6 - i - j, 6)) for i in range(7) for j in range(7 - i)]
gidx = {g: k for k, g in enumerate(grid)}
mirror = {k: gidx[(g[0], g[2], g[1])] for k, g in enumerate(grid)}
BASES = ('B0', 'BSr', 'BSc')

print(f'A2 records {len(A2)} (unique specs {len({json.dumps(r["spec"]) for r in A2})}); A3 tasks {len(A3)} '
      f'(unique {len({(r["base"], r["gi"]) for r in A3})})')

# ---- A2: undecided, closures, bases, extensions
und = [r for r in A2 if r['undecided']]
print('UNDECIDED:', [(r['label'], {k: v.get('closure') for k, v in r['rho'].items() if v.get('undecided')}) for r in und])
for r in und:
    print(f'   {r["label"]}: best over closed rho {r["best"]:.4f}; per rho '
          f'{ {k: (v.get("max_minL"), v.get("nsol")) for k, v in r["rho"].items()} }')
for r in A2:
    if r['label'] in BASES:
        per = {k: (round(v['max_minL'], 4), v['nsol'], round(v['ratioR'], 3)) for k, v in r['rho'].items()}
        print(f'  base {r["label"]}: (best min L, nsol, ratioR) per rho {per}')
ext = [r for r in A2 if r['label'] not in BASES]
closed_ext = [r for r in ext if not r['undecided']]
print(f'extensions {len(ext)}; closed {len(closed_ext)}; with N_UV solutions {sum(1 for r in ext if r["nuv"])}')
bests = sorted((r['best'], r['label']) for r in closed_ext)
print(f'  closed extensions: best min L from {bests[-1]} down to {bests[0]}')
print(f'  all A2 contents other than B0: max best {max((r["best"], r["label"]) for r in A2 if r["label"] != "B0")}')
print(f'  most negative bests: {bests[:4]}')

# ---- X2-type maxima from the per-rho records
lemP = max((v.get('lemP', 0), r['label'], k) for r in A2 for k, v in r['rho'].items() if v.get('active'))
x2 = max((v.get('x2', 0), r['label'], k) for r in A2 for k, v in r['rho'].items() if v.get('active'))
print(f'A2: max LemmaP residual {lemP}; max X2 violation {x2}')
a3lem = max((s['lemP'], r['base']) for r in A3 for s in r['sols'])
a3x2 = max((s['x2'], r['base']) for r in A3 for s in r['sols'])
print(f'A3: max LemmaP residual {a3lem}; max X2 violation {a3x2}')

# ---- A3 per base
for b in BASES:
    sols = [dict(s, gi=r['gi']) for r in A3 if r['base'] == b for s in r['sols']]
    best = max(sols, key=lambda s: s['minL'])
    rr = max(sols, key=lambda s: s['ratioR'] if s['ratioR'] is not None else -1)
    at3 = [s for s in sols if s['gi'] == 3]
    LL = max(s['L']['L'] for s in sols)
    LR = max(s['L']['R'] for s in sols)
    both = sum(1 for s in sols if s['L']['L'] > 0 and s['L']['R'] > 0)
    print(f'A3 {b}: {len(sols)} sols, {sum(s["nuv"] for s in sols)} N_UV; best min L {best["minL"]:.4f} at grid '
          f'{grid[best["gi"]]}; max ratioR {rr["ratioR"]:.4f} at {grid[rr["gi"]]} (L {rr["L"]}); '
          f'{len(at3)} sols at (0,1/2,1/2), best there {max(s["minL"] for s in at3):.4f}; max L_L {LL:.3f}, '
          f'max L_R {LR:.3f}; both > 0: {both}')

# ---- mirror coverage (as X3, rounding to 6 digits) in A2 and A3
def key(gi, L4, LL, LR, y2):
    return (gi, round(L4, 6), round(LL, 6), round(LR, 6), round(y2, 6))


def mkey(gi, L4, LL, LR, y2):
    return (mirror[gi], round(L4, 6), round(LR, 6), round(LL, 6), round(y2, 6))


def near(s, pool, tol=1e-6):
    gi, L4, LL, LR, y2 = s
    for (g2, a, b, c, d) in pool.get(mirror[gi], []):
        if abs(a - L4) < tol * (1 + abs(L4)) and abs(b - LR) < tol * (1 + abs(LR)) and \
           abs(c - LL) < tol * (1 + abs(LL)) and abs(d - y2) < tol * (1 + abs(y2)):
            return True
    return False


for r in A2:
    if r['label'] not in BASES:
        continue
    for k, v in sorted(r['rho'].items()):
        sols = [tuple(s[:1]) + tuple(s[2:]) for s in v['sols'] if s[0] < 28]   # (gi, L4, LL, LR, y2)
        pool = defaultdict(list)
        for s in sols:
            pool[s[0]].append(s)
        miss = sum(1 for s in sols if not near(s, pool))
        print(f'A2 mirror coverage {r["label"]} rho {k}: {miss} of {len(sols)} solutions without an image (tolerance 1e-6)')
for b in BASES:
    sols = [(r['gi'], s['L']['4'], s['L']['L'], s['L']['R'], s['y2']) for r in A3 if r['base'] == b for s in r['sols']]
    pool = defaultdict(list)
    for s in sols:
        pool[s[0]].append(s)
    miss = sum(1 for s in sols if not near(s, pool))
    sig = {key(*s) for s in sols}
    miss6 = sum(1 for s in sols if mkey(*s) not in sig)
    print(f'A3 mirror coverage {b}: {miss} of {len(sols)} without an image at tolerance 1e-6; '
          f'{miss6} with the 6-digit rounding of X3')

# ---- margin, single-SU(2) solutions, both positive (all A2 solutions incl. alpha = 0)
pos = {'L': [], 'R': []}
both, alpha0 = 0, 0
ratio_gt1 = []
for r in A2:
    c = None
    for k, v in r['rho'].items():
        for (gi, mL, L4, LL, LR, y2) in v.get('sols') or []:
            if gi >= 28:
                alpha0 += 1
                continue
            if LL > 0 and LR > 0:
                both += 1
            for f, val in (('L', LL), ('R', LR)):
                if val > 0:
                    pos[f].append((r['label'], int(k), gi, L4, LL, LR))
        if v.get('ratioR') is not None and v['ratioR'] > 1:
            ratio_gt1.append((r['label'], int(k), round(v['ratioR'], 3)))
print(f'A2 alpha = 0 solutions recorded: {alpha0}; solutions with L_L > 0 and L_R > 0: {both}')
print(f'(content, rho) with registered ratio > 1: {sorted(ratio_gt1)}')
for f in ('R', 'L'):
    o = 'L' if f == 'R' else 'R'
    ps = pos[f]
    cases = sorted({(p[0], p[1]) for p in ps})
    print(f'L_{f} > 0: {len(ps)} solutions in {len(cases)} cases {cases}; grid points {sorted({grid[p[2]] for p in ps})}')
    for (lab, rho) in cases:
        q = [p for p in ps if p[0] == lab and p[1] == rho]
        top = max(q, key=lambda p: p[4] if f == 'L' else p[5])
        base, mult = lab.split(' + ')[0], tuple((m.split('x')[0], int(m.split('x')[1])) for m in lab.split(' + ')[1:])
        t = float(R2.Content(base, mult).b1[(f, o)])
        val = top[4] if f == 'L' else top[5]
        print(f'   {lab:14s} rho {rho}: {len(q)} sols, max L_{f} {val:.3f}, ratio {(val - t) / -t:.3f}, '
              f'other {top[5] if f == "L" else top[4]:.1f}, L_4 {top[3]:.1f}')
allp = pos['L'] + pos['R']
print(f'over all {len(allp)}: other-SU(2) L in [{min(min(p[4], p[5]) for p in allp):.1f}, '
      f'{max(min(p[4], p[5]) for p in allp):.1f}]; L_4 in [{min(p[3] for p in allp):.1f}, {max(p[3] for p in allp):.1f}]')
mx = max([v['ratioR'] for r in A2 for v in r['rho'].values() if v.get('ratioR') is not None] +
         [s['ratioR'] for r in A3 for s in r['sols'] if s['ratioR'] is not None])
print(f'registered margin over all A2 and A3 solutions: {mx:.4f}')
