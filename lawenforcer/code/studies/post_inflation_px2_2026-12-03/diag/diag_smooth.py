"""PX2 diagnostic (unscored, before run 2): run 2's smooth dW against run 1's piecewise dW, and the lo-patch timing."""
import sys, time, math, pathlib, json
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import px2_run2 as Q
import px2 as O
P = Q.P
Q.init_proc()
A = json.loads((HERE.parent / 'px2_run1_part_T1a.json').read_text()); B = json.loads((HERE.parent / 'px2_run1_part_T1b.json').read_text())
tn, to = Q.T1Tab(A, B), O.T1Tab(A, B)
np = P.np
for R in (-0.1, -0.06, -0.02, 0.0, 0.03, 0.07, 0.15, 0.3):
    a = np.array([1e-3, 0.05, 0.2, 0.5, 0.9])
    print(R, np.round(tn.dW(a, R) / (0.5 * max(abs(R), 1e-9) * a * a), 6), np.round(to.dW(a, R) / (0.5 * max(abs(R), 1e-9) * a * a), 6))
Q.init_proc(); MR = Q._G['MR']
m = Q._G['M']['RI_k1']; X = P.XTab(1.0, m['lam'], m['x'])
pr = P.SL.Profile(m['x'], P.xi_of(m, 'ii'), 'i', lam_x=m['lam'])
b = Q._G['BG']['E0.3468']; bg = P.load_bg('E', 0.3468); He = b['H_end']
Q._G['T1'] = tn
V = Q.UV2(pr, X, t1=tn, mu='abs'); fl = P.flat_barrier(V, pr.mu1)
th = Q.thermal_history(He, 1e11, b['m_phi'], 'TD', 0.03)
P.T_GUARD = 600
t = time.time(); r = P.run_post(V, X, He, -0.97, 1e9, th, fl, osc_bg=bg); print('lo smooth', r, round(time.time() - t, 1), flush=True)
