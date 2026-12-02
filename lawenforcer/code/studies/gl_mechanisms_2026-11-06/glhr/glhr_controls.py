"""GL-HR controls and timing (pre-freeze; no decisive number). K1 expansions; K2 L0(1,1) = GL-H c0; K3 GL-H referee
fixed point (1.5e15, 1, 0.4D) rho 1 s_b 1, model G at y = 0.8269 (tan b ~ 1.5, lam_h 0.0859, h top, lambda(m_R)
-0.152 with GL-H's K); K4 GL-W case-0 point (0.03, 0.5) -> M_h 133.88 (GL-H C3); K5 y-line timing and s-dependence."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import glhr_lib as R_
G = R_.G; L = R_.L; gr = R_.gr
out = {}; t0 = time.time()
R = R_.HR()
H = R.H
out['K1'] = dict(exp_res=R.exp_res, P2=float(np.abs(R.F2 + R.S2 + 2 * R.FS - H.P2).max()),
                 AP=float(np.abs(R.AF + R.AS - H.AP).max()))
out['K2'] = float(np.abs(R.c0_L0(1.0, 1.0, 1.0) - H.c0(1.0, 1.0, 1.0)).max())
out['K2b'] = float(np.abs(R.c0_L0(1.0, 0.3, 0.5) - H.c0(1.0, 0.3, 0.5)).max())
out['K2c'] = float(np.abs(R.c0_L1(1.0, 0.3, 0.3, 0.5, 0.5, 1.0) - H.c0(1.0, 0.3, 0.5)).max())
print('K1', out['K1'], 'K2', out['K2'], out['K2b'], out['K2c'], f'{time.time() - t0:.0f}s', flush=True)

st = G.Setting(0.4, 'D'); Lb = 1.5e15; c0 = R.c0_L0(1.0, 1.0, 1.0)
y = 0.8269
t1 = time.time()
s = 0.00359
for it in range(3):
    r = R.at(st, Lb, c0, y, s, want_gw=False)
    s = R_.s_root(r['MuR'], r['MdR'], y, +1)
rec = R_.chain(R, st, Lb, c0, 'K3', +1, y, s, 'G', do_full=True)
m = rec['match']
out['K3'] = dict(s=s, tanb=rec['tanb'], lam_h=rec['lam_h'], M4_eig=rec['M4_eig'], S1=rec['S1'], Enorm=rec['Enorm'],
                 MWR=rec['GW']['MWR'], ORDER=rec['ORDER'], two_field=m.get('two_field'),
                 two_field_Kplane=m.get('two_field_Kplane'), dl_mf=m.get('dl_mf'), dl_1loop=m.get('dl_1loop'),
                 lam_mR=m.get('lam_mR'), lam_mR_Kplane=m.get('two_field_Kplane', 0) + m.get('dl_mf', 0) + m.get('dl_1loop', 0),
                 referee=dict(s=0.00359, tanb=1.5, lam_h=0.0859, eig=[0.0799, 0.0842, 0.0854, 0.0859], MWR=5.69e13,
                              two_field=-0.154, lam_mR=-0.152), sec=time.time() - t1)
print('K3', json.dumps(L.clean(out['K3'])), flush=True)

# K5: y-line timing and s-dependence of the blocks
t1 = time.time()
line = R_.yline(R, st, Lb, c0)
out['K5'] = dict(yline_sec=time.time() - t1, nadm=line['nadm'])
ra = R.at(st, Lb, c0, 0.8, 0.003, want_gw=False); rb = R.at(st, Lb, c0, 0.8, 0.1, want_gw=False)
out['K5']['block_change_s_0.003_to_0.1'] = float(max(np.abs(ra['MuR'] - rb['MuR']).max(), np.abs(ra['MdR'] - rb['MdR']).max()))
rc = R.at(st, Lb, c0, 0.8, R_.S_REF, want_gw=False)
cm = line['cm'](0.8)
out['K5']['spline_vs_exact_cm'] = float(np.abs(cm - rc['c_m']).max() / np.abs(rc['c_m']).max())
cm2 = line['cm'](0.9); r9 = R.at(st, Lb, c0, 0.9, R_.S_REF, want_gw=False)
out['K5']['spline_vs_exact_cm_offgrid_0.9'] = float(np.abs(cm2 - r9['c_m']).max() / np.abs(r9['c_m']).max())
t2 = time.time()
cur = R_.screen_curve(R, line, +1)
out['K5']['curve_sec'] = time.time() - t2
print('K5', json.dumps(L.clean(out['K5'])), flush=True)

# K4: GL-W case 0 point (no Sigma)
H0 = L.GLH('rlp')
r0 = np.zeros(H0.C.n); r0[H0.C.off['P']] = 1.0
info, su0, sd0, G0 = H0.run(1e16, 1.0, 0.03, 0.5, 0.5681, 'D', gr.YT, 0.0)
(lD, K, Lh), _ = H0.plane(sd0.sol(math.log(gr.MR)), r0)
lm = 4 * (Lh - K * K / (4 * G0['B']))
out['K4'] = dict(lam_match=lm, Mh=L.Mh_of(lm)[0], glw=133.9)
print('K4', out['K4'], flush=True)
out['total_sec'] = time.time() - t0
json.dump(L.clean(out), open(pathlib.Path(__file__).with_name('glhr_controls_output.json'), 'w'), indent=1)
print('done', f'{time.time() - t0:.0f}s')
