"""Referee check 8/10 (GL-T): readings from GL-T's own records (no model evaluation).
(a) at the 38 window solutions: the tree-cubic exchange K^2/(4 B_rad) against Lam_h, the one-loop one (K + dK1)^2/(4 B_rad)
    against Lam_h + dl_1loop/4, and the frozen formula's O(loop^2) pieces (dK1^2/B_rad);
(b) the chain's own M_h(lambda(m_R)) near the window: the window in lambda(m_R);
(c) a0 over the admissible map nodes at each Lambda_b (composition independence) and a0 at the grid top / L_cross
    (the sliver below L_cross where V_4(D5; m_R) > 0 and a0 < 1/2).
Usage: python rg5_records.py"""
import sys, json, math, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
G = pathlib.Path(__file__).resolve().parents[2] / 'glt'
MR = 4.518e13
recs = []
for f in ('SCAN_w0.jsonl', 'SCAN_w1.jsonl', 'REFINE_w1.jsonl'):
    recs += [json.loads(l) for l in open(G / 'out' / f, encoding='utf-8') if l.strip()]
win = [r for r in recs if r.get('kind') == 'solution' and r.get('window')]
seen = set(); W = []
for r in win:
    k = (r['key'], round(r['Lb']), r['sig'], r['tb_grid'])
    if k not in seen:
        seen.add(k); W.append(r)
print(f'(a) window solutions: {len(W)}')
rows = []
for r in W:
    m = r['match']; K, B, Lh, dK1, dl1 = m['K'], m['B_rad'], m['Lam_h'], m['dK1'], m['dl_1loop']
    rows.append((K * K / (4 * B), Lh, (K + dK1) ** 2 / (4 * B), Lh + dl1 / 4, dK1 * dK1 / B, (1 + dK1 / K) ** 2, m['Mh_treecubic']))
A = np.array([[x if x is not None else np.nan for x in row] for row in rows])
print(f'   tree exchange K^2/(4B) {np.nanmin(A[:, 0]):.4f}-{np.nanmax(A[:, 0]):.4f} vs Lam_h {np.nanmin(A[:, 1]):.4f}-{np.nanmax(A[:, 1]):.4f}; '
      f'exceeds Lam_h at {int(np.sum(A[:, 0] > A[:, 1]))} of {len(A)}')
print(f'   one-loop exchange (K+dK1)^2/(4B) {np.nanmin(A[:, 2]):.4f}-{np.nanmax(A[:, 2]):.4f} vs Lam_h + dl_1loop/4 {np.nanmin(A[:, 3]):.4f}-{np.nanmax(A[:, 3]):.4f}')
print(f'   reduction factor (1 + dK1/K)^2 {np.nanmin(A[:, 5]):.3f}-{np.nanmax(A[:, 5]):.3f}; dK1^2/B_rad (O(loop^2) part of dl_cubic) '
      f'{np.nanmin(A[:, 4]):.4f}-{np.nanmax(A[:, 4]):.4f}; tree-cubic M_h {np.nanmin(A[:, 6]):.1f}-{np.nanmax(A[:, 6]):.1f} GeV '
      f'({int(np.sum(np.isnan(A[:, 6])))} with no EW vacuum)')
# (b) M_h(lambda) near the window, from all sc solutions with M_h
pts = sorted((r['match']['lam'], r['match']['Mh']) for r in recs if r.get('kind') == 'solution' and r.get('match') and r['match'].get('Mh') is not None
             and 115 < r['match']['Mh'] < 135)
L = np.array(pts)
co = np.polyfit(L[:, 1], L[:, 0], 2)
lo, hi = np.polyval(co, 122.2), np.polyval(co, 128.2)
print(f'(b) lambda(m_R) at M_h = 122.2 / 125.2 / 128.2 GeV: {lo:.5f} / {np.polyval(co, 125.2):.5f} / {hi:.5f}; window width in lambda {hi - lo:.4f}; '
      f'slope near 125 GeV {1 / np.polyval(np.polyder(co), 125.2):.1f} GeV per unit lambda ({len(L)} points)')
# (c) a0 spread over the admissible map nodes
for case in ('1e-05H', '0.4D', '0.5681D', '0.5681S'):
    mp = np.load(G / 'maps' / f'{case}_mR.npz', allow_pickle=True)
    a0 = mp['a0']; adm = mp['adm']; Lbs = mp['Lbs']; lD = mp['lamD5']
    out = []
    for k, Lb in enumerate(Lbs):
        v = a0[:, :, k][adm[:, :, k]]; l = lD[:, :, k][adm[:, :, k]]
        out.append(f'{Lb / MR:.2f}: a0 {v.min():.4f}-{v.max():.4f} ({(v.max() - v.min()) / v.mean() * 100:.1f} %), lamD5 {l.min():+.4f}-{l.max():+.4f}')
    print(f'(c) {case}: ' + ' | '.join(out[:3]) + ' | ... | ' + out[-1])
refs = [r for r in recs if r.get('kind') == 'reference' and r.get('tag') == 'GLW_L_lo_M1']
for case in ('1e-05H_mR', '0.4D_mR', '0.5681D_mR', '0.5681S_mR'):
    rr = [r for r in refs if r['key'] == case]
    print(f'   {case}: a0 at L_cross (four fits) {min(r["a0"] for r in rr):.4f}-{max(r["a0"] for r in rr):.4f}')
print('done')
