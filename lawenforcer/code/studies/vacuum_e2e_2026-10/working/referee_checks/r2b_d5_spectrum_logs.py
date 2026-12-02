"""Referee r2b: the D5 spectrum at R, kappa = 1.07 in units of w^2, so the size of ln(m^2/w^2) at mu = w can be compared
with 2t = 2 ln(w/mu0) = -3.78 (r0_indep only).  H modes at the fixed-order tuned m0^2 and at the tree m0^2; vectors,
fermions, bidoublet (a = 0)."""
import sys
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402

c = I.cfg('R')
r, w2 = c['r_w'], c['w']**2
kap = 1.07
sp = I.ray_spectrum(I.D5, kap)
m_fo, _, _, _ = I.tune_ray(sp, c, kap)
mt = -2*sp['Qtree']*r*r
print(f"2t = {2*c['t']:+.3f}", flush=True)
for label, m0 in (('FO tuned', m_fo), ('tree', mt)):
    x = (m0 + sp['k']*r*r)/w2
    xs = np.unique(np.round(x, 6))
    print(f"H modes, m0^2 {label} {m0:+.4e}: m^2/w^2 in {xs.tolist()}; ln over the nonzero ones "
          f"{np.round(np.log(np.abs(xs[np.abs(xs) > 1e-9])), 3).tolist()}", flush=True)
for name, vals in (('vectors', sp['v']), ('fermions', sp['f']), ('bidoublet', sp['mu'])):
    x = np.unique(np.round(vals*r*r/w2, 6))
    x = x[x > 1e-12]
    print(f"{name}: m^2/w^2 in {x.tolist()}; ln {np.round(np.log(x), 3).tolist()}", flush=True)
