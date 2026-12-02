"""Referee W5C: (1) frozen-prefix hash of working/W5C_PROTOCOL.txt against the witness; (2) tally of W5C's O4b JSON
(w5/w5c_effect_output.json): crossings per Lambda_b over all 27 cases at lambda_N = 300 and 1, with the M_WR range;
(3) run-1 vs run-2 of w5c_vacpol: the algebraic lines are identical (D1 'labels only')."""
import json, hashlib, pathlib
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]
b = (ROOT / 'working' / 'W5C_PROTOCOL.txt').read_bytes(); mk = b'----- marker: everything above this line is frozen -----'
pre = b[:b.index(mk) + len(mk)]
wit = (ROOT / 'working' / 'W5C_FREEZE_WITNESS.txt').read_text()
h = hashlib.sha256(pre).hexdigest()
print(f'(1) prefix sha256 {h}, {len(pre)} bytes, CRLF {pre.count(bytes([13, 10]))}; in witness: {h in wit}')
rows = json.load(open(ROOT / 'w5' / 'w5c_effect_output.json'))['O4b']['rows']; MR = 4.518e13
for model in ('class N', 'compact (control: W5 C3)'):
    keys = [k for k in rows if k.startswith(model + '|')]
    for L in sorted(rows[keys[0]], key=float):
        for lam in ('l300', 'l1'):
            cr = [k for k in keys if rows[k][L][lam]['cross']]
            mw = [rows[k][L][lam]['MWR'] / MR for k in cr if rows[k][L][lam].get('MWR')]
            miss = [k.split('|', 1)[1] for k in keys if not rows[k][L][lam]['cross']] if 0 < len(cr) < len(keys) else []
            print(f'(2) {model:26s} Lambda_b = {float(L):.4e} {lam}: {len(cr):2d}/{len(keys)} cross'
                  + (f'; M_WR/m_R {min(mw):.3f}-{max(mw):.3f}' if mw else '') + (f'; no crossing: {miss}' if miss else ''))
r1 = (ROOT / 'w5' / 'w5c_vacpol_run1_output.txt').read_text(encoding='utf-8').splitlines()
r2 = (ROOT / 'w5' / 'w5c_vacpol_run2_output.txt').read_text(encoding='utf-8').splitlines()
alg = lambda L: [x for x in L if x.strip().startswith(('Pi_L', 'Pi_T', 'A_s', 'pole/e^2', 'per unit T_real'))]
print('(3) algebraic lines of run 1 and run 2 identical:', alg(r1) == alg(r2), f'({len(alg(r1))} lines)')
# (4) own window edges (ref_effect_check, ref_v2l_edge) against W6's corrected scales 1.357 f and 1.919 f
import math
f = math.sqrt(2) * 8.6312e14 / 0.55552
ec = json.load(open(HERE / 'ref_effect_check_output.json'))['threshold']
v2 = json.load(open(HERE / 'ref_v2l_edge_output.json'))
edges = {f'1-loop c={k}': v['Lambda_star'] for k, v in ec.items() if v['Lambda_star']}
edges.update({f'V-2L c=-2.5|{k}': v['edge'] for k, v in v2.items()})
for k, L in edges.items():
    print(f'(4) {k:32s}: edge {L:.4e} = {L / f:.3f} f; / 1.919 f = {L / (1.919 * f):.3f}; / 1.357 f = {L / (1.357 * f):.3f}')
cn = {k: L for k, L in edges.items() if ('c=-2.5' in k or 'c=-1.9' in k or 'c=-3.1' in k)}
r = [L / (1.919 * f) for L in cn.values()]; h = [L / (1.357 * f) for L in cn.values()]
print(f'(4) class-N edges (c in [-3.1, -1.9], one loop and V-2L): / soft 1.919 f in [{min(r):.3f}, {max(r):.3f}], '
      f'/ hard 1.357 f in [{min(h):.3f}, {max(h):.3f}]')
