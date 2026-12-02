"""check_glnr_should.py -- main-session spot check of two GL-NR referee SHOULD-FIX numbers that the corrected report
will quote, with GL-NR's own frame (glnr_lib.set_k) instead of the referee's (rlib.Frame):
- item 3: the referee's H1 window passes below the cap (working/referee_glnr/r4_h1_local_run1.json), re-evaluated by
  their chart coordinates u under set_k (absolute band, primary tail), with the record's evaluator and P_F code;
- item 6: the off-grid moving-band gap point (Test BAU-D D4 M3, M_3 6.212e13 GeV) at k = 1.2375 and 1.3088 with
  glnr_lib.eval_fixed (moving band).
Reads only (writes its output file).  Python 3.11, no _deps, no bytecode."""
import os
import sys
import json
import math
import pathlib

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '2'
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
G = HERE.parent.parent
sys.path.insert(0, str(G / 'glnr'))
import glnr_analyze as A          # noqa: E402

L = A.L
B, S, np = L.B, L.S, L.np
sys.stdout = L.Tee(HERE / 'check_glnr_should_output.txt')
print('check_glnr_should.py  %s' % L.utc())


def strict_vt_pf(e, pf):
    vt = float(np.real(complex(e['vt'])))
    st = bool(e.get('accepted') and e['R_lo'] >= B.R_THR and e['R_core_lo'] >= B.R_THR / 2 and not e['DL2']
              and e['hierarchical'] and e['Delta'] <= B.TUNE)
    return st, vt, bool(st and vt > 0 and pf and pf.get('pf_consistent'))


# ---- item 3 -----------------------------------------------------------------------------------------------------
rows = json.loads((G / 'working' / 'referee_glnr' / 'r4_h1_local_run1.json').read_text(encoding='utf-8'))
sel = [r for r in rows if r['admitted'] and r['ratio'] <= 0.975]
print('\nitem 3: %d referee H1 window passes below 0.975 m3max(k)' % len(sel))
nadm = 0
for r in sel:
    k = r['k']
    try:
        L.set_k(k, 'abs', tail='mov', cap='record')
        card = B.Card('T0-P(real)', 'R', history='H1', free_osc=False)
        cls = [c for c in card.classes if c[0] == 11][0]
        u = np.array(r['u'], float)
        e = B.exact_eval(card, u, cls)
        Gd, V, vtu, p = S.exact_G(card, u, cls)
        pf = S.pf_record(vtu, Gd, V, card.D)
        st, vt, adm = strict_vt_pf(e, pf)
        ratio = max(e['M']) / L.m3max(k)
        marg = pf['window_abs_vt'][1] / abs(vt)
    finally:
        L.restore_k()
    nadm += adm
    print('  %-8s k %.2f | GL-NR frame: M_3/m3max %.4f R_lo %.4f R_core_lo %.4f DL2_max %.2f hier %s strict %s vt>0 %s '
          'P_F %s margin %.3f -> admitted %s | referee: %.4f %.4f %.4f margin %.3f'
          % (r['tag'], k, ratio, e['R_lo'], e['R_core_lo'], e['DL2_max'], e['hierarchical'], st, vt > 0,
             pf['verdict'], marg, adm, r['ratio'], r['R_lo'], r['R_core_lo'], r['margin']))
print('  admitted in GL-NR\'s frame: %d of %d; restored %s' % (nadm, len(sel), L.is_restored()))

# ---- item 6 -----------------------------------------------------------------------------------------------------
evs = A.evaluations()
cand = [ev for ev in evs if ev['band'] == 'mov' and ev['out'] and ev['M3'] and abs(ev['M3'] / 6.212e13 - 1) < 1e-3
        and 'D4 M3' in ev['src'] and ev['hist'] == 'H2']
print('\nitem 6: %d GL-NR moving-band evaluations of the Test BAU-D D4 M3 point near 6.212e13 GeV' % len(cand))
ev0 = cand[0]
print('  point: %s; m_1 %.4f meV, delta %.2f deg, s23 %.4f, cls %d'
      % (ev0['src'], 1e3 * ev0['e1']['ml'], math.degrees(ev0['e1']['delta']), ev0['e1']['s23'], ev0['e1']['cls']))
for k in (1.14, 1.2375, 1.25, 1.3088):
    try:
        L.set_k(k, 'mov', tail='mov', cap='record')
        e = L.eval_fixed(ev0['e1'], k, 'H2', with_pf=True)
    finally:
        L.restore_k()
    pf = e.get('pf') or {}
    adm = A._admitted_fields(e)
    print('  k %.4f: M_3/m3max %.4f R_lo %.4f | P_F %s margin %.4f | admitted %s'
          % (k, max(e['M']) / L.m3max(k), e['R_lo'], pf.get('verdict'), pf['window_abs_vt'][1] / abs(e['vt_used']),
             adm))
print('  restored %s' % L.is_restored())
print('done %s' % L.utc())
