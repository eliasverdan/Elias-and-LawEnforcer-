"""Item 1 and item 2 at H* (and at P2's H record if 'P2' is given): the record recomputed with the referee's own code
from the recorded b at Lambda_b and (y, s); then the one-loop cubic dK1 and the stiffness with the tuned spectrum.
Usage: python rb1_hstar.py [P1|P2]   -> rb1_hstar_<P>.json, rb1_hstar_<P>_arrays.npz"""
import sys, json, math, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
import rb_lib as R
import rb_eval as EV

P = sys.argv[1] if len(sys.argv) > 1 else 'P1'
HERE = pathlib.Path(__file__).resolve().parent
OUT = R.GLMF / 'gleb' / 'out'
recs = [json.loads(l) for l in open(OUT / f'E2_{P}.jsonl')]
H = [r for r in recs if r['kind'] == 'H'][-1]
rc = H['rec']
st = dict(fm=0.4, pat='D', mend=R.MR, g0=R.G0) if P == 'P1' else dict(fm=1e-5, pat='H', mend=R.MR, g0=R.G0)
sig = rc['sig']
R.log(f'{P} H record: target tb {H["tb_target"]:.6f} Lb {H["Lb"]:.6e} a {rc["a"]:.10f} b {rc["b_nonzero"]} '
      f'y {rc["y"]:.12f} s {rc["s"]:.12f} sig {sig}')
t0 = time.time()
S = R.build_model(); ix = R.Idx(S.C); be = R.Beta(S)
R.log(f'model built ({time.time() - t0:.1f} s)')
out = EV.evaluate(S, ix, be, st, H['Lb'], rc['y'], rc['s'], sig, rc['b_nonzero'], keep=True)
kp = out.pop('_keep')
m = rc['match']
cmp = dict(
    y_fit=(out['y_fit'], rc['yfit'][0]), s_fit=(out['s_fit'], rc['yfit'][1]), RG=(out['RG'], rc['RG']),
    tb=(out['tb'], rc['tb']), Enorm=(out['Enorm'], rc['Enorm']), lam_h=(out['lam_h'], rc['lam_h']),
    M4_eig=(out['M4_eig'], rc['M4_eig']), phi_u=(out['phi_u'], rc['phi_u']),
    Lam_h=(out['Lam_h'], m['Lam_h']), K=(out['K'], m['K']), lD=(out['lD'], m['lD']),
    B=(out['B'], rc['GW']['B']), A=(out['A'], rc['GW']['A']), mu_star=(out['mu_star'], rc['GW']['mu_e']),
    v=(out['v'], rc['GW']['v']), MWR_over_mR=(out['MWR_over_mR'], rc['MWR_over_mR']),
    dl_mf=(out['dl_mf'], m['dl_mf']), dl_1loop=(out['dl_1loop'], m['dl_1loop']), two_field=(out['two_field'], m['two_field']),
    lam=(out['lam_GLHS'], m['lam_mR']), Mh=(out['Mh_GLHS'], m['Mh']),
    cmax_charged=(out['cmax_charged'], rc['b_charged_mR_max']),
    Lam_h_charged_part=(float(kp['c_m'][R.NN:] @ np.asarray(S.M.B.val(kp['r']))[R.NN:]), rc['Lam_h_charged_part']))
print('\nCOMPARISON with the record (own / record / relative difference):')
for k, (a, b) in cmp.items():
    if isinstance(a, list):
        d = max(abs(x - y) / max(abs(y), 1e-300) for x, y in zip(a, b))
        print(f'  {k:20s} {np.round(a, 10).tolist()}  {np.round(b, 10).tolist()}  {d:.2e}')
    else:
        print(f'  {k:20s} {a:+.10e}  {b:+.10e}  {abs(a - b) / max(abs(b), 1e-300):.2e}')
out['compare'] = {k: dict(own=a, record=b) for k, (a, b) in cmp.items()}
out['record_point'] = dict(P=P, Lb=H['Lb'], y=rc['y'], s=rc['s'], sig=sig, b=rc['b_nonzero'], a=rc['a'])
np.savez(HERE / f'rb1_hstar_{P}_arrays.npz', c_m=kp['c_m'], c_e=kp['gw']['c'], r=kp['r'], h=kp['lf']['h'],
         t_e=kp['gw']['t'], v=kp['gw']['v'])
R.jdump(out, HERE / f'rb1_hstar_{P}.json')
R.log(f'done ({time.time() - t0:.1f} s)')
