"""glnt_h3_control.py -- Test GL-NT machinery test of the H3 search pipeline (run BEFORE the freeze; not decisive: k = 1
in the record's frame (record M_Delta band, Lambda_beta band and cap), restricted to class 11 (bits 011, type-II-like
branches), with one planted K0-type input (the record's best vt > 0 P_F-allowed strict pass of Test BAU-S S|H2).
It checks that glnt_search.h3_search runs end to end: the proxy ranking, the Sobol + polish search, the exact
confirmation and the exact H3 rows (reduced z grid 3, 10, 30.5; reduced sizes).
Output: glnt_h3_control_run<N>_output.txt.
"""
import sys
import pickle

sys.dont_write_bytecode = True
import glnt_lib as L                                    # noqa: E402
import glnt_search as GS                                # noqa: E402

run = int(sys.argv[1]) if len(sys.argv) > 1 else 1
sys.stdout = L.Tee(L.out_path('glnt_h3_control_run%d_output.txt' % run))
B, S, np, GL = L.B, L.S, L.np, L.GL
print('GL-NT H3 pipeline machinery test run %d start %s' % (run, L.utc()))
assert L.is_restored()
with open(L.GLNR_DIR / 'kappa_tables.pkl', 'rb') as f:
    TABS = pickle.load(f)
card = B.Card('T0-P(real)', 'R', history='H2')
sign = GL.load_json('bau_sign_run_run1.json')
st = [GL.numeric(e) for e in sign['jobs']['S|H2']['exact'] if GL.is_strict(e) and e['sgn'] > 0
      and (e.get('pf') or {}).get('pf_consistent')]
e7 = max(st, key=lambda e: e['R_lo'])
cls7 = [c for c in card.classes if c[0] == int(e7['cls'])][0]
planted = L.k0_exact(card, e7['u'], cls7)
print('planted input: class %d fit %s M %s' % (planted['cls'], planted['fit'], planted['M']))
classes = [c for c in card.classes if c[0] == 11]
res = GS.h3_search(card, 97, [planted], dict(E=20261109990000), TABS,
                   sizes=dict(M_LOG2=9, NPOL=2, NFIT=1, NSEARCH=1, NALL=0, MAXITER=60), classes=classes,
                   tag='H3 pipeline k=1 record frame', z_list=(3.0, 10.0, 30.5))
ok = len(res['candidates']) >= 1 and all(c['h3'].get('prepared') for c in res['candidates']) and \
    all(len(c['h3'].get('rows', [])) > 0 for c in res['candidates'])
nrows = sum(len(c['h3'].get('rows', [])) for c in res['candidates'])
print('candidates %d ; exact rows %d ; search points found %d ; %.0f s -> %s'
      % (len(res['candidates']), nrows, res['n_search_found'], res['seconds'], 'PASS' if ok else 'FAIL'))
print('restored %s ; %s' % (L.is_restored(), L.utc()))
