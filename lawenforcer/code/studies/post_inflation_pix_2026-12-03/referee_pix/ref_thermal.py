"""Referee PIX, check 3 (thermal): where does C6's X/SM thermal-mass ratio 0.67-0.70 come from? PIX evaluates the X
coefficient at a = 1e-5, but DVT clips a to the table's first node a = 0.004 m_R (h = 1.8e11 GeV), where m/T ~ 0.5 at
T = 1e11 GeV. Compare like with like: X and SM (SMR's formula) coefficients 2 DV_T / (h^2 T^2) at h = 1.8e11 and at
high T (T = 1e12, 1e13 GeV), where the first node is in the small-m/T regime."""
import sys, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; PIX = HERE.parent
sys.path.insert(0, str(PIX))
import pix_run2 as P
MR = P.sm_setup(); P.jsplines(); np = P.np
for nm in ('RI_k0.5', 'RI_k1', 'RI_k2'):
    m = P.matchings()[nm]
    X = P.XTab(m['x_X'], m['lam'], m['x'])
    pr = P.SL.Profile(m['x'], P.xi_of(m), 'i', lam_x=m['lam'])
    Vs = P.UV(pr); Vt = P.UV(pr, mode='smr')
    out = []
    for T in (1e11, 1e12, 1e13):
        for a in (1e-5, 0.004, 0.01):
            h = a * MR
            cX = 2 * float(X.DVT(np.array([a]), T / MR)[0]) * MR ** 4 / (h * h * T * T)
            cS = 2 * float(Vt(np.array([h]), 0.0, T)[0] - Vs(np.array([h]), 0.0, T)[0]) / (h * h * T * T)
            out.append(f'T {T:.0e} a {a:g}: c_X {cX:.4f} c_SM {cS:.4f} ratio {cX / cS:.3f}')
    print(nm, ' | '.join(out), flush=True)
