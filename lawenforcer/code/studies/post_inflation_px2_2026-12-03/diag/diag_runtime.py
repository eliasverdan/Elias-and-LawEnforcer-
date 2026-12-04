"""PX2 diagnostic (unscored): run_post wall time with and without T1 (osc, reading ii, TD 1e10, H_* 0.3468)."""
import sys, time, math, pathlib, cProfile, pstats
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import px2_run2 as Q
Q.init_proc(); P = Q.P; MR = Q._G['MR']
t1 = Q.get_t1()
m = Q._G['M']['RI_k1']; X = P.XTab(1.0, m['lam'], m['x'])
pr = P.SL.Profile(m['x'], P.xi_of(m, 'ii'), 'i', lam_x=m['lam'])
b = Q._G['BG']['E0.3468']; bg = P.load_bg('E', 0.3468); He = b['H_end']
th = Q.thermal_history(He, 1e10, b['m_phi'], 'TD', 0.03)
P.T_GUARD = 900
for h0 in (0.25, 0.32):
    for lab, tt in (('noT1', None), ('T1', t1)):
        V = Q.UV2(pr, X, t1=tt, mu='abs'); fl = P.flat_barrier(V, pr.mu1)
        t = time.time()
        pf = cProfile.Profile(); pf.enable()
        r = P.run_post(V, X, He, -0.87, h0 * MR, th, fl, osc_bg=bg)
        pf.disable()
        print(lab, h0, r, round(time.time() - t, 1), 's', flush=True)
        if lab == 'T1' and h0 == 0.25:
            pstats.Stats(pf).sort_stats('cumulative').print_stats(12)
