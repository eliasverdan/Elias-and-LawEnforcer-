"""Referee scratch check 1 (Test M-J, round 1): synthetic and recorded-number checks only.  No fit, no Q solve, no
M_h or M_t; nothing with Sigma.

A. An independent re-derivation of the generalised Schur complement in a three-real-field toy (phi = Re phi_u^0,
   chi = Re chi^0, r = the X_R radial field): direct minimisation over (heavy-doublet amplitude, r) at fixed light
   amplitude h, the h^4 coefficient by a polynomial fit, against lambda_tree - (lambda_hs^eff)^2/lambda_s with
   lambda_hs^eff = (p c^2 + q s^2)/2 - k c^2 s^2 M_H^2/w^2 (k = 1: trilinear mu r phi chi).
B. lambda_light as a function of kappa_H = k M_H^2/m_R^2 at FIXED couplings: (i) the builder's dry-run-7 LRT
   proxy point (G3 anchor, s_min, f_L = 0; recorded c_k at m_R), (ii) T2's recorded f_L = 0 couplings at Test M's
   point (dt2_run.json).  The range of kappa_H that Test BAU-L's declared content allows: m_chi = c M_H > m_R/3
   (BAU-L sec. 0.1: heavier than every non-tail state, M_i <= m_R/3) up to BAU-L's stated m_chi ~ w_d = 2 m_R/g_R.
C. The phi_d diagonal mass^2 in the declared PQ-symmetric potential, s^2 M_H^2 - c_pi2R w^2/2, at the same points.
"""
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
sys.path.insert(0, str(SR / 'scripts' / '_deps'))
import numpy as np
from scipy.optimize import minimize


def light_formula(lam_phi, lam_chi, lam_x, p, q, lam_s, s2, MH2_over_w2, k=1.0):
    c2 = 1.0 - s2
    tree = c2 * c2 * lam_phi + s2 * s2 * lam_chi + c2 * s2 * lam_x
    hs = 0.5 * (p * c2 + q * s2) - k * c2 * s2 * MH2_over_w2
    return tree - hs * hs / lam_s, tree, hs


def toy_direct(lam_phi, lam_chi, lam_x, p, q, lam_s, s2, MH, w=1.0):
    """Three real fields; mass terms fixed so that at r = w the (phi, chi) mass matrix is M_H^2 n_H n_H^T, n_H = (-s, c)."""
    c, s = math.sqrt(1.0 - s2), math.sqrt(s2)
    MH2 = MH * MH
    m_phi2 = s * s * MH2 - p * w * w / 2.0
    m_chi2 = c * c * MH2 - q * w * w / 2.0
    mu = -c * s * MH2 / w
    m_r2 = -lam_s * w * w

    def V(phi, chi, r):
        return (0.5 * m_phi2 * phi ** 2 + 0.5 * m_chi2 * chi ** 2 + mu * r * phi * chi + 0.5 * m_r2 * r ** 2
                + lam_s / 4.0 * r ** 4 + p / 4.0 * r ** 2 * phi ** 2 + q / 4.0 * r ** 2 * chi ** 2
                + lam_phi / 4.0 * phi ** 4 + lam_chi / 4.0 * chi ** 4 + lam_x / 4.0 * phi ** 2 * chi ** 2)

    def Vmin(h):
        f = lambda z: V(h * c - z[0] * s, h * s + z[0] * c, w + z[1])
        best = None
        for z0 in ([0.0, 0.0], [1e-3, -1e-3]):
            res = minimize(f, np.array(z0), method='BFGS', options=dict(gtol=1e-16, maxiter=20000))
            res = minimize(f, res.x, method='Nelder-Mead', options=dict(xatol=1e-15, fatol=1e-22, maxiter=40000))
            if best is None or res.fun < best.fun:
                best = res
        return best.fun

    v0 = Vmin(0.0)
    hs = np.array([0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08])
    vals = np.array([Vmin(h) - v0 for h in hs])
    A = np.array([[h ** 2, h ** 4, h ** 6, h ** 8] for h in hs])
    coef = np.linalg.lstsq(A, vals, rcond=None)[0]
    return 4.0 * coef[1], coef[0]


print('A. toy re-derivation (k = 1): direct h^4 coefficient against the formula')
rng = np.random.default_rng(7)
worst = 0.0
for i in range(6):
    lam_phi, lam_chi, lam_x = rng.uniform(-0.02, 0.03, 3)
    p, q = rng.uniform(0.02, 0.2), rng.uniform(-0.08, 0.02)
    lam_s = rng.uniform(0.05, 0.4)
    s2 = rng.uniform(0.05, 0.5)
    MH = rng.uniform(0.2, 1.2)
    lam_d, m2 = toy_direct(lam_phi, lam_chi, lam_x, p, q, lam_s, s2, MH)
    lam_f, tree, hs = light_formula(lam_phi, lam_chi, lam_x, p, q, lam_s, s2, MH * MH)
    lam_nov = tree - (0.5 * (p * (1 - s2) + q * s2)) ** 2 / lam_s
    rel = abs(lam_d - lam_f) / max(abs(lam_f), 1e-3)
    worst = max(worst, rel)
    print('  case %d: s2 %.3f M_H/w %.3f lam_s %.3f : direct %+.8f formula %+.8f (rel %.1e; h^2 coeff %.1e) ; '
          'without the mixing vertex %+.6f' % (i, s2, MH, lam_s, lam_d, lam_f, rel, m2, lam_nov))
print('  worst relative deviation %.1e' % worst)

print('\nB. lambda_light(kappa_H) at fixed couplings (no refit)')
G3 = json.loads((HERE.parent / 'dry' / 'msj_curve_G3.json').read_text(encoding='ascii'))
D2 = json.loads((SR / 'results' / 'dt2_run.json').read_text(encoding='utf-8'))
s2 = 0.13169759452656368
c2 = 1.0 - s2
pts = []
an = G3['anchor']['mj']
pts.append(('dry run 7 G3 anchor (LRT, s_min, f_L = 0)', an['c22_m'], an['gR_mR']))
pts.append(("T2's recorded f_L = 0 couplings (Test M's point, LRT)", D2['fL0']['c_mR'], 0.54086))
for lab, cm, gR in pts:
    lam_chi = cm['tL'] + cm['qL']
    lam_x = cm['pi1L'] + cm['pi2L']
    p = cm['pi1R'] + cm['pi2R']
    q = cm['rho'] + cm['rhop']
    lam_s = cm['tR'] + cm['qR']
    gR2_4 = gR * gR / 4.0
    portal = 0.5 * (p * c2 + q * s2)
    k_star = portal / (c2 * s2 * gR2_4)
    k_lo = 1.0 / (9.0 * c2)                       # m_chi = c M_H = m_R/3
    k_wd = 4.0 / (c2 * gR * gR)                   # m_chi = w_d = 2 m_R/g_R
    print('  %s: lambda_s %.5f, portal part %+.5f, vertex per unit kappa_H %.5f -> lambda_hs^eff = 0 at kappa_H = %.2f'
          % (lab, lam_s, portal, c2 * s2 * gR2_4, k_star))
    print('     BAU-L range: kappa_H from %.3f (m_chi = m_R/3) to %.2f (m_chi = w_d); with k = 3 (kappa_T) up to %.1f'
          % (k_lo, k_wd, 3 * k_wd))
    for kH in (k_lo, 1.0 / 3.0, 1.0, k_star, 3.0, 5.0, 10.0, k_wd):
        lam, tree, hs = light_formula(cm['Phi1'], lam_chi, lam_x, p, q, lam_s, s2, gR2_4 * kH)
        print('     kappa_H %7.3f : lambda_hs^eff %+.5f, Schur penalty %.5f, lambda_light %+.5f' % (kH, hs, hs * hs / lam_s,
                                                                                                    lam))
    lam0, _, _ = light_formula(cm['Phi1'], lam_chi, lam_x, p, q, lam_s, 0.0, 0.0)
    print('     (theta = 0 at these couplings: lambda_light %+.5f)' % lam0)
    # C. the phi_d diagonal mass^2 / m_R^2 = s^2 kappa_H (k = 1) - c_pi2R (w/m_R)^2/2, w/m_R = 2/g_R
    for kH in (1.0 / 3.0, 1.0, 3.0, k_wd):
        mpd = s2 * kH - cm['pi2R'] * 2.0 / (gR * gR)
        print('     C: kappa_H %6.2f : m_phi_d^2/m_R^2 = %+.4f (c_pi2R %+.5f)' % (kH, mpd, cm['pi2R']))
