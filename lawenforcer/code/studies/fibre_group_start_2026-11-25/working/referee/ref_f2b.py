"""Referee check B(ii): F2b at (1e16, lam 1, D 0.5681, noY). Running from the engine (RLPX basis); then my own
two-direction analysis: V4 on the great circle cos(a) D5 + sin(a) Phi_hat for several Phi orientations, at D5's own
zero. If the D5-Phi 'portal' (the c^2 s^2 coefficient) is negative there, a mixture is negative while D5 is at zero,
so D5 cannot be first. Same for F2a (control: portal should be positive)."""
import sys, math, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
FIB = pathlib.Path(__file__).resolve().parents[1] / 'fibre'
sys.path.insert(0, str(FIB))
import fg_rg as R
fo = R.FG('RLPX'); C = fo.C
NOY = dict(family='noY', sin2=None, y=R.gr.YT, s=0.0)
fam0 = [{'f': 0.5681, 'y': NOY['y'] if i == 2 else 0.0} for i in range(3)]
su = fo.run_up(R.G0, fam0, 1e16)
D5 = fo.nD5
D5L = fo.sp['D5_L']
mP = C.mask('P')
rng = np.random.default_rng(11)
phis = {}
I2 = np.eye(2)
for nm, T in (('Phi_diag10', np.diag([1.0, 0])), ('Phi_diag01', np.diag([0, 1.0])), ('Phi_id', I2),
              ('Phi_sx', np.array([[0, 1.0], [1, 0]]))):
    v = C.assemble({'P': T.astype(complex)}); phis[nm] = v / np.linalg.norm(v)
for k in range(3):
    v = np.zeros(C.n); v[mP] = rng.normal(size=mP.sum()); phis[f'Phi_rand{k}'] = v / np.linalg.norm(v)
for label, c0 in (('F2a', fo.norm_start(1.0, 'RLPX')), ('F2b', fo.norm_start(1.0, 'RLX', lamP=1.0))):
    sd = fo.run_down(su, c0, 1e16, nsave=300)
    for dname, dvec in (('D5_R', D5), ('D5_L', D5L)):
        vd = fo.M.B.val(dvec)
        ts = sd.t; cur = sd.y.T @ vd; k = np.where(cur <= 0)[0][0]
        tz = brentq(lambda t: sd.sol(t) @ vd, ts[k], ts[k - 1], xtol=1e-13)
        c = sd.sol(tz)
        print(f'{label}: {dname} zero at mu = {math.exp(tz):.6e} GeV; V4(D5) there {c @ vd:+.1e}')
        for pn, ph in phis.items():
            a = np.linspace(0, 0.4, 401)
            vals = np.array([c @ fo.M.B.val(math.cos(x) * dvec + math.sin(x) * ph) for x in a])
            # fit V(a) = A c^4 + K c^2 s^2 + P s^4 (+ odd terms check)
            cs, sn = np.cos(a), np.sin(a)
            Mfit = np.stack([cs**4, cs**2 * sn**2, sn**4, cs**3 * sn, cs * sn**3], 1)
            coef, *_ = np.linalg.lstsq(Mfit, vals, rcond=None)
            j = int(np.argmin(vals))
            print(f'   {pn:11s}: portal K = {coef[1]:+.4e}, P = {coef[2]:+.4e}, odd = {coef[3]:+.1e},{coef[4]:+.1e}; '
                  f'min on circle V = {vals[j]:+.3e} at sin^2 a = {math.sin(a[j])**2:.4f}')
