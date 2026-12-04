"""Referee check r6: a competitor search that the symmetric point's basin cannot swallow.

Near the N1 upper edges E3F's multi-starts mostly end at H = 0 (1 of 54 on D5's orbit at kappa_ref for A(0.5),
A(0.375), A(0.3125), A(0.296875)). Here V is minimised on spheres |q| = sqrt2 r (T = r^2) at fixed r, so no start can
fall into the origin's basin: q = sqrt2 r x/|x|, L-BFGS-B in x (analytic gradient, own potential r_full.py, checked
against central differences first). Per radius: 8 Gaussian directions (seeded) + the 7 named non-D5 directions
perturbed by 0.1 + D5 perturbed by 0.05. The lowest sphere value off D5's orbit, over all radii, is compared with V_D5
(the tuned D5 point at r_w; m0^2 from the own ray tuning of r_common).
Usage: python r6_sphere_search.py <run_id> <texture> <kappa> [<radii as r/r_w, comma separated>]
"""
import sys
import json
import time
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import r_common as R  # noqa: E402
import r_full as RF  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

T0 = time.time()
RUN, TEX, KAP = sys.argv[1], sys.argv[2], float(sys.argv[3])
RADII = [float(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else [0.5, 0.75, 0.9, 1.0, 1.1, 1.3, 1.6]
JS = HERE/f'r6_sphere_search_run{RUN}.json'
OUT = dict(numpy=np.__version__, texture=TEX, kappa=KAP, radii=RADII, spheres=[])


def log(s):
    print(f'{s}  [{time.time() - T0:.0f} s]', flush=True)


contr = R.contractions(TEX)
B0, dB = R.engine_B(TEX)
ray = R.N1Ray(TEX, 'R', KAP, 'D5', contr, B0, dB)
r_w = ray.r_w
m0, roots = R.tune(ray, r_w)
VD = ray.V(m0, r_w)
d2 = ray.d2V(m0, r_w)
V0 = ray.V0(m0)
log(f'{TEX} kappa {KAP}: own tuned m0^2 {m0:+.10e} (roots {len(roots)}), V_D5 {VD:+.10e}, d2 {d2:+.4e}, V(0) {V0:+.4e}')
pot = RF.FullPot(TEX, KAP)
qD5 = r_w*R.q_of(R.DIRS['D5'])
Vf, gf = pot.V_grad(qD5, m0)
OUT.update(m0sq=m0, V_D5=VD, d2=d2, V0=V0, r_w=r_w, full_V_at_D5=Vf, full_grad_norm_at_D5=float(np.linalg.norm(gf)))
log(f'full-arena V at D5 {Vf:+.10e} (ray {VD:+.10e}, rel {abs(Vf - VD)/abs(VD):.1e}); |grad| at D5 {np.linalg.norm(gf):.2e}')
# gradient check
rng = np.random.default_rng(31337)
worst = 0.0
for i in range(3):
    q = rng.normal(size=72)
    q *= np.sqrt(2)*r_w*[0.7, 1.0, 1.4][i]/np.linalg.norm(q)
    V, g_ = pot.V_grad(q, m0)
    for _ in range(3):
        dv = rng.normal(size=72)
        dv /= np.linalg.norm(dv)
        h = 1e-6*np.linalg.norm(q)
        num = (pot.V_grad(q + h*dv, m0)[0] - pot.V_grad(q - h*dv, m0)[0])/(2*h)
        worst = max(worst, abs(num - g_ @ dv)/np.linalg.norm(g_))
OUT['grad_check'] = worst
log(f'gradient vs central differences: max rel {worst:.1e}')
scale = abs(VD)
named = [k for k in R.DIRS if k != 'D5']
best_off = None
for rr in RADII:
    s = np.sqrt(2)*rr*r_w
    starts = [('gauss%d' % i, rng.normal(size=72)) for i in range(8)]
    for k in named:
        x = R.q_of(R.DIRS[k])
        starts.append((k, x/np.linalg.norm(x) + 0.1*rng.normal(size=72)/np.sqrt(72)))
    x = R.q_of(R.DIRS['D5'])
    starts.append(('D5', x/np.linalg.norm(x) + 0.05*rng.normal(size=72)/np.sqrt(72)))
    rows = []
    for nm, x0 in starts:
        def fun(x):
            nx = np.linalg.norm(x)
            xh = x/nx
            V, gq = pot.V_grad(s*xh, m0)
            gx = (s/nx)*(gq - xh*(xh @ gq))
            return V/scale, gx/scale
        res = minimize(fun, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=3000, ftol=1e-15, gtol=1e-12, maxls=50))
        q = s*res.x/np.linalg.norm(res.x)
        cl = RF.classify(q, pot.yh2.max(), pot.mu02)
        rows.append(dict(start=nm, V=float(res.fun*scale), dV_rel=float(res.fun - VD/scale), nit=int(res.nit), **cl))
    rows.sort(key=lambda x: x['V'])
    off = [x for x in rows if not x['D5_orbit']]
    on = [x for x in rows if x['D5_orbit']]
    rec = dict(r_over_rw=rr, best=rows[0], best_off_D5=off[0] if off else None, n_on_D5=len(on),
               V_D5ray_at_r=ray.V(m0, rr*r_w))
    OUT['spheres'].append(rec)
    if off and (best_off is None or off[0]['V'] < best_off['V']):
        best_off = dict(off[0], r_over_rw=rr)
    log(f"r = {rr:.2f} r_w: lowest {rows[0]['start']} dV/|V_D5| {rows[0]['dV_rel']:+.4e} (D5 orbit {rows[0]['D5_orbit']}); "
        f"lowest off D5's orbit: " + (f"{off[0]['start']} dV/|V_D5| {off[0]['dV_rel']:+.4e} sigma {off[0]['sigma']} colour "
                                      f"{off[0]['colour']}" if off else 'none') + f"; {len(on)}/{len(rows)} on D5's orbit; "
        f"D5 ray at this r: dV/|V_D5| {(ray.V(m0, rr*r_w) - VD)/scale:+.4e}")
    JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
OUT['best_off_D5'] = best_off
OUT['D7_on_sampled_spheres'] = bool(best_off is None or best_off['V'] > VD)
JS.write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
bo = 'none' if best_off is None else f"{best_off['dV_rel']:+.4e} at r = {best_off['r_over_rw']} r_w ({best_off['start']})"
log(f"lowest off-D5 sphere value over all radii, (V - V_D5)/|V_D5|: {bo} (positive = above D5); "
    f"D7 on the sampled spheres: {OUT['D7_on_sampled_spheres']}")
