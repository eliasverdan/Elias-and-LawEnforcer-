"""Computation CB: the frozen labels (PROTOCOL_CB.txt s.2) applied to out/cb_<k>.json (treatment (a)) and treatment (b),
and the numbers that score Q2-Q4 (s.3). Bookkeeping only; no expected outcome.
A scale with no two-loop vacuum has no lambda^(2); the spread condition of B-CONTROLLED then cannot hold at that point
(deviation D4 (iv)).
Run 2 (after REFEREE_CB F1, deviation D4 (i)): treatment (b) is read from out/cb_btreat_<k>.json (the full
recomputation), not from cb_beta2's linearised stage 2. The two-scale (mu_m, 2 mu_m) spreads are also printed (F2).
Writes cb_labels_output.txt (run 1 kept as cb_labels_run1_output.txt).
"""
import json
import pathlib
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / 'out'
WIN = (-0.0179, 0.0015); VAC = -0.1219
lines = []


def log(s):
    print(s, flush=True); lines.append(s)


def f4(x):
    return 'none' if x is None else f'{x:+.4f}'


pts = []
for k in (0, 1, 3, 5):
    a = json.loads((OUT / f'cb_{k}.json').read_text(encoding='utf-8'))
    b = json.loads((OUT / f'cb_beta2_{k}.json').read_text(encoding='utf-8'))
    bt = json.loads((OUT / f'cb_btreat_{k}.json').read_text(encoding='utf-8'))
    sc = a['scales']
    assert [r['fac'] for r in sc] == [1.0, 2.0, 4.0]
    tb = bt['rows']
    assert [t['fac'] for t in tb] == [1.0, 2.0, 4.0]
    l1 = [r['one']['lam'] for r in sc]; l2 = [r['two'].get('lam') for r in sc]; lb = [t['lam_b'] for t in tb]
    ok2 = [x for x in l2 if x is not None]; okb = [x for x in lb if x is not None]
    B1 = sc[0]['one']['B_eff']; B2 = sc[0]['two'].get('B_eff')
    shift = None if B2 is None else (B2 - B1) / B1
    lam_m = lb[0]
    verdict = ('NO TWO-LOOP VACUUM' if lam_m is None else
               'WINDOW' if WIN[0] <= lam_m <= WIN[1] else ('VACUUM-ONLY' if lam_m > VAC else 'NO-VACUUM'))
    p = dict(k=k, l1=l1, l2=l2, lb=lb, spread1=max(l1) - min(l1),
             spread2=(max(ok2) - min(ok2)) if len(ok2) == 3 else None,
             spreadb=(max(okb) - min(okb)) if len(okb) == 3 else None,
             spreadb_avail=(max(okb) - min(okb)) if len(okb) > 1 else None, nvac=len(okb),
             B1=B1, B2=B2, shift=shift, lam_m=lam_m, verdict=verdict, fit=b['fit_resid_rel'], tf=b['tachyon_free'],
             Bs=[(r['one']['B_eff'], r['two'].get('B_eff')) for r in sc],
             size=[r.get('size_at_one_loop_vacuum', {}).get('V2_over_V1') for r in sc],
             s_ratio=[r['two'].get('s0_over_s1') for r in sc])
    pts.append(p)
    p['two_scale'] = dict(one=abs(l1[1] - l1[0]), a=None if l2[1] is None else abs(l2[1] - l2[0]),
                          b=None if lb[1] is None else abs(lb[1] - lb[0]))
    log(f'point {k}: lambda one loop {", ".join(f4(x) for x in l1)} (spread {p["spread1"]:.4f});'
        f' two loops (a) {", ".join(f4(x) for x in l2)}; (b) in full {", ".join(f4(x) for x in lb)}'
        f' (spread over all three scales: {p["spreadb"]}); two-scale (mu_m, 2 mu_m) spreads: one loop'
        f' {p["two_scale"]["one"]:.4f}, (a) {p["two_scale"]["a"]:.4f}, (b) {p["two_scale"]["b"]:.4f}')
    log(f'   B_eff at mu_m: one loop {B1:.5f}, two loops {B2}, shift {None if shift is None else round(100 * shift, 1)} %;'
        f' B (one, two) at the three scales {p["Bs"]}; two-loop vacuum / one-loop vacuum {p["s_ratio"]};'
        f' V2/V1 at the one-loop vacuum {[None if x is None else round(x, 3) for x in p["size"]]};'
        f' (b) fit residual {p["fit"]:.1e}, tachyon-free {p["tf"]}; verdict at mu_m under (b): {verdict}')
cond_spread = all(p['spreadb'] is not None and p['spreadb'] <= 0.02 for p in pts)
cond_shift = all(p['shift'] is not None and abs(p['shift']) <= 0.5 for p in pts)
controlled = cond_spread and cond_shift
log(f'B-CONTROLLED: {controlled} (spread under (b) <= 0.02 at every point, a two-loop vacuum at every scale being'
    f' needed for it: {cond_spread}; |B shift at mu_m| <= 50 % at every point: {cond_shift})')
two_fail = [p['k'] for p in pts if p['two_scale']['b'] is not None and p['two_scale']['b'] > 0.02]
log(f'   without the 4 mu_m rule: the (mu_m, 2 mu_m) spread under (b) already exceeds 0.02 at points {two_fail}'
    f' (under (a): {[p["k"] for p in pts if p["two_scale"]["a"] is not None and p["two_scale"]["a"] > 0.02]})')
if controlled:
    nwin = sum(p['verdict'] == 'WINDOW' for p in pts)
    overall = 'B1-HIGGS-WORKS' if nwin >= 2 else ('B1-HIGGS-FAILS' if nwin == 0 else 'MIXED')
    log(f'overall: {overall} (WINDOW at {nwin} of 4)')
else:
    log('overall: no light-Higgs verdict (B-UNCONTROLLED: perturbation theory does not settle B at these points)')
log('scoring numbers:')
log(f' Q2 (V2 raises B_eff at mu_m by +5 % to +40 %): shifts '
    + ', '.join('none' if p['shift'] is None else f'{100 * p["shift"]:+.1f} %' for p in pts))
log(f' Q3 (spread under (b) in 0.02-0.06; B-CONTROLLED 35 %): spreads over three scales {[p["spreadb"] for p in pts]};'
    f' over (mu_m, 2 mu_m) under (b) in full {[round(p["two_scale"]["b"], 4) for p in pts]}')
log(f' Q4 (lambda^(2) at mu_m in [-0.18, -0.08]): {", ".join(f4(p["lam_m"]) for p in pts)}')
(HERE / 'cb_labels_output.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8', newline='\n')
