"""Checks for the unstable side (n = 4, static spherical, Lambda <= 0, wall beyond r* = 3m/2).

Lemma W (wrap).  Let R > r*, Lam_R = int_{r*}^{R} |Delta|/(f r) dr, and mu < -max(2/r_h^2, 2/(r*^2 Lam_R)).
Then b(r; mu) vanishes at some r in (r*, R).   Steps:
  (i)   d = m - m_b > 0 on (r_h, r*), where m_b = (mu r^2 - 2 f)/2;
  (ii)  d < 0 just beyond r*, and stays negative until b vanishes;
  (iii) while m < m_b (that is n_b < n = b/c < 0):  n' >= |Delta|/(f r).
Consequence: m(.; R) has a pole theta < 0, and when the mu = 0 solution has crossed m_p before R (AdS beyond R_z),
or in flat space beyond r*, there is exactly one negative eigenvalue, in (theta, 0).

U1  Lemma W and its three steps, on trajectories
U2  the pole theta, the single root in (theta, 0) of the wall determinant, and the engine's negative eigenvalue
U3  flat space: b(R; 0) != 0 and m(R; 0) > -1/3 for R > r*  (closed form and numerics)
"""
import os
import sys
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ads_beyond as ab
import secular as sc
import probe_spectrum as ps

NP = NF = 0


def report(name, ok, detail=''):
    global NP, NF
    NP += ok
    NF += (not ok)
    print('[%s] %s %s' % ('PASS' if ok else 'FAIL', name, detail))
    sys.stdout.flush()


def traj(mu, s, rh, R, npts=400):
    """m = c/b on a grid inside r* and beyond it (real mu).  Returns (r_in, m_in, r_out, m_out, b_out)."""
    m_, f = ab.setup(s, rh)
    rs = 1.5 * m_
    rin = np.linspace(rh + 1e-3 * (rs - rh), rs - 2e-3 * (rs - rh), npts // 2)
    rout = np.linspace(rs + 2e-3 * (R - rs), R, npts)
    mi = []
    for x in rin:
        b, c = ab.solve_bc(mu, s, rh, x)
        mi.append((c / b).real)
    mo, bo = [], []
    for x in rout:
        b, c = ab.solve_bc(mu, s, rh, x)
        mo.append((c / b).real if abs(b) > 0 else np.inf)
        bo.append(b.real)
    return rin, np.array(mi), rout, np.array(mo), np.array(bo)


geoms = [(1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.3, 2.5), (1, 0.45, 1.2), (1, 0.6, 2.0), (1, 1.0, 4.0),
         (0, 1.0, 1.6), (0, 1.0, 2.0), (0, 1.0, 4.0)]

# U1
ok1 = True
lines = []
for (s, rh, R) in geoms:
    m_, f = ab.setup(s, rh)
    rs = 1.5 * m_
    Delta = lambda x: 3 * m_ / x - 2
    LamR = quad(lambda x: abs(Delta(x)) / (f(x) * x), rs, R)[0]
    bound = max(2 / rh ** 2, 2 / (rs ** 2 * LamR))
    for fac in (1.02, 3.0):
        mu = -fac * bound
        rin, mi, rout, mo, bo = traj(mu, s, rh, R, npts=240)
        mb_in = (mu * rin ** 2 - 2 * f(rin)) / 2
        mb_out = (mu * rout ** 2 - 2 * f(rout)) / 2
        step_i = bool(np.all(mi - mb_in > 0))
        sign0 = np.sign(bo[0])
        wrapped = np.where(np.sign(bo) != sign0)[0]
        has_wrap = len(wrapped) > 0
        k = wrapped[0] if has_wrap else len(rout)
        step_ii = bool(np.all(mo[:k] - mb_out[:k] < 0))
        n = 1 / mo[:k]
        dn = np.gradient(n, rout[:k]) if k > 3 else np.array([1.0])
        low = np.abs(Delta(rout[:k])) / (f(rout[:k]) * rout[:k])
        step_iii = bool(np.all(dn[1:-1] >= low[1:-1] * (1 - 5e-2))) if k > 3 else True
        ok = step_i and has_wrap and step_ii and step_iii
        ok1 &= ok
        lines.append('%s rh=%.2f R=%.2f mu=%9.3f (%.2f x bound): d>0 inside %s; wraps at r=%s (r*=%.3f); d<0 until then %s; n\' bound %s' % (
            'AdS' if s else 'flat', rh, R, mu, fac, step_i, ('%.4f' % rout[k]) if has_wrap else 'NO', rs, step_ii, step_iii))
report('U1 Lemma W: b vanishes before R once mu < -max(2/r_h^2, 2/(r*^2 Lam_R))', ok1, '%d trajectories' % len(lines))
for line in lines:
    print('      ' + line)


# U2
def wall_det(mu, alpha, s, rh, R):
    """mu R (b + 3c) phi - 2 phi' (f b + q c) with b, c normalised by max(|b|,|c|) and phi(R) = 1."""
    m_, f = ab.setup(s, rh)
    b, c = ab.solve_bc(mu, s, rh, R)
    b, c = b.real, c.real
    nrm = max(abs(b), abs(c))
    fR = f(R)
    p = R * (2 * s * R + m_ / R ** 2)
    q = p / 2 + 2 * fR
    lam = alpha / 2
    L = (-3.0 * s + mu * (-(1 + 4 * lam) / 2)) / (1 + lam)
    Phi = sc.phi_log(L, s, rh, R)
    return (mu * R * (b + 3 * c) - 2 * Phi * (fR * b + q * c)) / nrm


ok2 = True
lines = []
unstable = [(1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.3, 2.5), (1, 0.45, 1.2), (0, 1.0, 1.6), (0, 1.0, 2.0), (0, 1.0, 4.0)]
for (s, rh, R) in unstable:
    m_, f = ab.setup(s, rh)
    rs = 1.5 * m_
    LamR = quad(lambda x: abs(3 * m_ / x - 2) / (f(x) * x), rs, R)[0]
    lo = -1.05 * max(2 / rh ** 2, 2 / (rs ** 2 * LamR))
    bR = lambda mu: ab.solve_bc(mu, s, rh, R)[0].real
    # the pole: the unique zero of b(R; .) on (lo, 0)
    grid = -np.logspace(np.log10(-lo), -6, 500)
    vals = np.array([bR(x) for x in grid])
    idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    npole = len(idx)
    theta = brentq(bR, grid[idx[0]], grid[idx[0] + 1], xtol=1e-13) if npole else np.nan
    for alpha in (-0.6, -1.0, -1.7):
        g = -np.logspace(np.log10(-theta * (1 - 1e-9)), -7, 500) if npole else grid
        dv = np.array([wall_det(x, alpha, s, rh, R) for x in g])
        ch = np.where(np.sign(dv[:-1]) != np.sign(dv[1:]))[0]
        root = brentq(wall_det, g[ch[0]], g[ch[0] + 1], args=(alpha, s, rh, R), xtol=1e-12) if len(ch) else np.nan
        modes = [mm for mm in ps.case(4, s, rh, R, alpha, N=48) if abs(mm['mu']) < 300]
        neg = [mm['mu'].real for mm in modes if mm['mu'].real <= 0]
        eng_mu = neg[0] if len(neg) == 1 else np.nan
        good = (npole == 1 and len(ch) == 1 and len(neg) == 1 and abs(root - eng_mu) < 2e-4 * max(1, abs(eng_mu)) and theta < root < 0)
        ok2 &= good
        lines.append('%s rh=%.2f R=%.2f alpha=%+.1f: poles %d, theta = %.6f; roots in (theta, 0): %d, at %.6f; engine %.6f' % (
            'AdS' if s else 'flat', rh, R, alpha, npole, theta, len(ch), root, eng_mu))
report('U2 one pole theta < 0, exactly one root of the wall determinant in (theta, 0), equal to the engine eigenvalue', ok2, '%d cases' % len(lines))
for line in lines:
    print('      ' + line)

# U3
ok3 = True
rhos = np.linspace(1.0, 60.0, 6000)
g = rhos ** 3 - 2 * rhos ** 2 - 2 * rhos + 6
ok3 &= bool(g.min() > 0)
mins = []
for R in (1.51, 1.6, 2.0, 3.0, 6.0, 12.0):
    b, c = ab.solve_bc(0.0, 0, 1.0, R)
    mins.append((c / b).real + 1 / 3)
    ok3 &= (abs(b) > 1e-12 and (c / b).real > -1 / 3)
report('U3 flat space, mu = 0, R > r*: b(R) != 0 (cubic rho^3 - 2 rho^2 - 2 rho + 6 > 0) and m(R) > -1/3', ok3,
       'min of the cubic on [1, 60]: %.4f; m + 1/3 at six radii: %s' % (g.min(), ' '.join('%.4f' % v for v in mins)))
print('%d passed, %d failed' % (NP, NF))
