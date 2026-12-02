"""glnt_k0_control.py -- Test GL-NT machinery control of the K0 search (run BEFORE the freeze; not decisive: everything is
at k = 1 in the record's frame: the record's M_Delta band [m_R/3, 3 m_R], Lambda_beta band [Lambda, Mbar_Pl] and cap
f_max w = 1.877e14 GeV; nothing under X1 + X2 or at a window k).

C5 (positive) glnt_search.k0_search with reduced sizes (Sobol 2^11, NPOL 4, NEX 2, NOVER 4, NFEAS 2, maxiter 300) on
   classes 8 and 11, best-fit card, control seeds: it must find exact fits (the record's strict passes are such fits).
C6 (negative) the same with the cap set to 1e10 GeV: no fit, and the best margin's binding term is f_cap.
C7 (planted) the record's best vt > 0 strict P_F-allowed pass of Test BAU-S S|H2: k0_exact gives fit = True, F >= 0.
Output: glnt_k0_control_run<N>_output.txt.
"""
import sys
import math
import json

sys.dont_write_bytecode = True
import glnt_lib as L                                    # noqa: E402
import glnt_search as GS                                # noqa: E402

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.out_path('glnt_k0_control_run%d_output.txt' % run))
B, S, np, GL = L.B, L.S, L.np, L.GL
print('GL-NT K0 machinery control run %d start %s' % (run, L.utc()))
assert L.is_restored()
SEEDS = dict(C=20261109900000, D=20261109950000)
SIZES = dict(M_LOG2=11, NPOL=4, NEX=2, NOVER=4, NFEAS=2, MAXITER=300)
card = B.Card('T0-P(real)', 'R', history='H2')
classes = [c for c in card.classes if c[0] in (8, 11)]
res = GS.k0_search(card, 99, SEEDS, SIZES, classes=classes, tag='C5 k=1 record frame')
b = res['best']
ok5 = res['n_fits'] >= 1
print('C5: exact %d ; fits %d ; F_exact max %.4f ; best cls %s M_3 %.4e vt %.3e ; %.0f s -> %s'
      % (res['n_exact'], res['n_fits'], res['F_exact_max'], b['cls'], b['M'][2], b['vt'], res['seconds'],
         'PASS' if ok5 else 'FAIL'))
cap0 = B.IN['cap']
B.IN['cap'] = 1e10
try:
    res6 = GS.k0_search(card, 98, SEEDS, dict(SIZES, M_LOG2=10, NPOL=2), classes=classes[:1], tag='C6 cap 1e10')
finally:
    B.IN['cap'] = cap0
b6 = res6['best'] or {}
parts = {kk: b6.get(kk) for kk in ('f_hi', 'f_lo', 'f_cap') if b6.get(kk) is not None and math.isfinite(b6.get(kk))}
binding = min(parts, key=parts.get) if parts else None
ok6 = res6['n_fits'] == 0 and binding == 'f_cap'
print('C6: fits %d ; F max %.4f ; binding %s -> %s' % (res6['n_fits'], res6['F_exact_max'], binding,
                                                       'PASS' if ok6 else 'FAIL'))
sign = GL.load_json('bau_sign_run_run1.json')
st = [GL.numeric(e) for e in sign['jobs']['S|H2']['exact'] if GL.is_strict(e) and e['sgn'] > 0
      and (e.get('pf') or {}).get('pf_consistent')]
e7 = max(st, key=lambda e: e['R_lo'])
cls7 = [c for c in card.classes if c[0] == int(e7['cls'])][0]
r7 = L.k0_exact(card, e7['u'], cls7)
ok7 = bool(r7['fit'] and r7['F'] >= 0)
print('C7: planted point (Test BAU-S S|H2 best vt > 0 P_F-allowed strict pass, M_3 %.4e): k0_exact fit %s F %.4f '
      '(f_hi %.4f f_lo %.4f f_cap %.4f) -> %s' % (e7['M'][2], r7['fit'], r7['F'], r7['f_hi'], r7['f_lo'], r7['f_cap'],
                                                  'PASS' if ok7 else 'FAIL'))
allp = ok5 and ok6 and ok7
print('ALL K0 MACHINERY CONTROLS: %s ; restored %s ; %s' % ('PASS' if allp else 'FAIL', L.is_restored(), L.utc()))
