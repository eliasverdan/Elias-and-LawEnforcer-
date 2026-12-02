"""Referee of Test HSM, script 6: case H near tan b -> 1, beyond S2's cap (a READING: S2 is set aside, as GL-HS's
referee did in its C-M1). At 1e-05H_mpsc_t0 (and _t1), model G on one branch at tan b in TBS: the interpolant roots
(glhs_lib.roots_G on the run's saved map), exact refinement (glhs_lib.refine_G), and this referee's evaluation
(r2_reproduce.evaluate: S1, |E|, the GW point, band, two-field part, lambda(mu_m), M_h, lifetime).
Writes nothing but stdout.
Usage (from this folder): py -3.11 r6_tb1.py <setting> <sig> <tb> [<tb> ...]
"""
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np   # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
WK = HERE.parent
sys.path.insert(0, str(HERE))
import r2_reproduce as R   # noqa: E402
G = R.G

name, sig = sys.argv[1], int(sys.argv[2])
TBS = [float(x) for x in sys.argv[3:]]
T0 = time.time()
hs = G.HS(); ev = G.Evaluator(hs)
st, Lb, lN = R.setting(name)
d = np.load(WK / 'maps' / f'{name}.npz', allow_pickle=True)
ip = G.InterpLocal({k: d[k] for k in d.files}, 0)
print(f'engine built in {time.time() - T0:.0f} s; {name} sig {sig:+d}; lambda_0 {lN:.6g}', flush=True)
for tb in TBS:
    brs = G.roots_G(ip, sig, tb, Lb, st.yt, st.yb, st.ytau)
    print(f'--- tan b {tb}: {len(brs)} interpolant roots', flush=True)
    for (ua, ub, flag) in brs:
        um = math.sqrt(ua * ub)
        yv, sv = G.yt_s_of_u(sig, tb, um, st.yb, st.ytau)
        Mu, Md = ip.blocks(np.array([float(yv)]), np.array([float(sv)]))
        c = G.conditions(Mu, Md, np.array([float(yv)]), np.array([float(sv)]), sig, st.yt, st.yb, st.ytau)
        print(f"   interp: y {float(yv):.5f} s {float(sv):.5f} S1 {bool(c['S1'][0])} margin {float(c['S1_margin'][0]):+.2e} "
              f"|E| {float(c['Enorm'][0]):.3e} sigma_u {float(c['su'][0]) ** 2:.3f}", flush=True)
        if float(c['S1_margin'][0]) < -1e-4 or float(c['su'][0]) ** 2 > 0.5:
            continue
        yy = G.refine_G(ev, st, Lb, (1.0, 1.0), sig, tb, ua, ub, lN, flag=flag)
        if yy is None:
            print('   refinement failed', flush=True)
            continue
        R.evaluate(hs, ev, name, sig, 'G', yy[0], yy[1], rec=None, full=True, label=f'tb {tb} (S2 set aside)')
print(f'done in {time.time() - T0:.0f} s', flush=True)
