"""Referee r3d: exact one-loop identity on R's D5 ray (r0_indep only):
   V_FO(r; mu0) = V_LL,bare(r; t) + V_1(r; mu = w) + const(m0^2),
where V_LL,bare is one RG step in mu0-normalised fields (no legs): Q_bare = Q_tree + t (1/2) STr4/16pi^2 and
u_bare = 1 + t (tr K + sum_8 mu a/m0^2)/16pi^2 (a = 0 here), and V_1(w) is the one-loop potential at mu = w with the
tree masses.  So the fixed order IS the one-step leading log plus the non-log one-loop remainder V_1(w); the record's
A4 (renormalised fields) differs from V_LL,bare only by the O(t) field-rescaling (legs) term.
Checks: identical radial force/curvature at several (r, m0^2); the tuned m0^2 and curvature reproduce the record's
fixed order (run 1: 5.393287e-03, -3.4298e-03 at kappa = 1.07)."""
import sys
import json
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import r0_indep as I  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

c = I.cfg('R')
r_w, t, w2 = c['r_w'], c['t'], c['w']**2
OUT = {}
worst = 0.0
for kap in (1.03, 1.07):
    sp = I.ray_spectrum(I.D5, kap)
    s4, _ = I.str4(sp)
    Qb = sp['Qtree'] + t*0.5*s4/I.P16
    ub = 1 + t*np.sum(sp['k'])/I.P16

    def fo(r, m):
        p = I.ray_pieces(sp, r, m, c)
        return np.array([sum(v[i] for v in p.values()) for i in range(3)])

    def llw(r, m):
        p = I.ray_pieces(sp, r, m, c, mu2=w2, which=('vec', 'ferm', 'phi', 'hloop'))
        loop = np.array([sum(v[i] for v in p.values()) for i in range(3)])
        return np.array([ub*m*r*r + Qb*r**4, 2*ub*m*r + 4*Qb*r**3, 2*ub*m + 12*Qb*r*r]) + loop
    for r in (0.8*r_w, r_w, 1.3*r_w):
        for m in (-2e-3, 1e-3, 5e-3):
            a, b = fo(r, m), llw(r, m)
            e1 = abs(a[1] - b[1])/abs(a[1])
            e2 = abs(a[2] - b[2])/abs(a[2])
            worst = max(worst, e1, e2)
    mf = brentq(lambda m: fo(r_w, m)[1], -0.02, 0.02, xtol=1e-18)
    ml = brentq(lambda m: llw(r_w, m)[1], -0.02, 0.02, xtol=1e-18)
    OUT[str(kap)] = dict(m_fo=mf, m_llw=ml, d2_fo=fo(r_w, mf)[2], d2_llw=llw(r_w, ml)[2], Q_bare=Qb, u_bare=ub,
                         const_diff=float(fo(r_w, mf)[0] - llw(r_w, mf)[0]))
    print(f"k={kap}: tuned m0^2 FO {mf:+.10e} vs bare-LL + V1(w) {ml:+.10e}; d2V/dr2 {fo(r_w, mf)[2]:+.8e} vs "
          f"{llw(r_w, ml)[2]:+.8e}; V difference (constant) {OUT[str(kap)]['const_diff']:+.3e} "
          f"(expected 72 m0^4 t/32pi^2 = {72*mf*mf*t/(32*np.pi**2):+.3e}); Q_bare {Qb:+.5f}", flush=True)
print(f'max rel difference of radial force and curvature over 9 (r, m0^2) points x 2 kappa: {worst:.1e}  '
      f"{'PASS' if worst < 1e-10 else 'FAIL'}", flush=True)
OUT['worst'] = worst
(HERE/'r3d_fo_equals_ll_plus_v1w_run1.json').write_text(json.dumps(OUT, indent=1, default=float), encoding='utf-8')
