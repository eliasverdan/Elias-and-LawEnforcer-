"""PX2 post-freeze diagnostic (unscored): why the lo patch (1e9 GeV) of T3C cells hits the wall-time guard with T1 on.
Times V.dV with and without T1 and integrates the lo patch with a long guard. Writes nothing outside diag/."""
import sys, time, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import px2
P = px2.P
px2.init_proc(); np = P.np; MR = px2._G['MR']
m = px2._G['M']['RI_k1']
X = P.XTab(1.0, m['lam'], m['x'])
xi = P.xi_of(m, 'ii'); pr = P.SL.Profile(m['x'], xi, 'i', lam_x=m['lam'])
t1 = px2.get_t1()
b = px2._G['BG']['E0.3468']; bg = P.load_bg('E', 0.3468); He = b['H_end']
for lab, tt in (('noT1', None), ('T1', t1)):
    V = px2.UV2(pr, X, t1=tt, mu='abs')
    t = time.time()
    for k in range(2000):
        V.dV(1e9 * (1 + 1e-4 * k), 0.05 * MR ** 2 * math.sin(k), 1e11)
    print(lab, 'dV per call', (time.time() - t) / 2000, flush=True)
    fl = P.flat_barrier(V, pr.mu1)
    th = px2.thermal_history(He, 1e11, b['m_phi'], 'TD', 0.03)
    P.T_GUARD = 600.0
    t = time.time()
    r = P.run_post(V, X, He, -0.97, 1e9, th, fl, osc_bg=bg)
    print(lab, 'run_post lo', r, round(time.time() - t, 1), 's', flush=True)
