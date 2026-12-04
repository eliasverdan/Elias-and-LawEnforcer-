"""Referee PIX: the osc branch's 'fell within 0.21 e-folds'. Evaluate PIX's own V_U'(h) on its own oscillating background
(R_post from pix_run1_bg_E_0.4515.npz): where R < 0 and |R| > h^2 + T^2, mu^2 = h^2 + R + T^2 < 0 and log(mu^2) is NaN;
run_post then sees non-finite h and returns 'fell'."""
import sys, math, pathlib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent; PIX = HERE.parent
sys.path.insert(0, str(PIX))
import pix_run2 as P
import numpy as np
MR = P.sm_setup(); P.jsplines()
m = P.matchings()['RI_k1']
X = P.XTab(1.0, m['lam'], m['x'])
pr = P.SL.Profile(m['x'], P.xi_of(m), 'i', lam_x=m['lam'])
V = P.UV(pr, X)
bg = P.load_bg('E', 0.4515)
N, R, H = bg['N_post'], bg['R_post'], bg['H_post']
i = int(np.argmax(R < 0))
print(f'first R < 0 at N = {N[i]:.4f}; min R/H^2 over N<=0.3: {np.min((R/H**2)[N<=0.3]):+.3f}; min R over N<=3 = {R.min():.3e} GeV^2 = {R.min()/MR**2:+.4f} m_R^2')
for h in (1e9, 1e12, 1e13):
    for Rv in (3*H[0]**2, R[i:i+50].min()):
        print(f'h {h:.0e} R {Rv:+.3e}: V_U\'(h) = {V.dV(h, float(Rv), 0.0)}')
