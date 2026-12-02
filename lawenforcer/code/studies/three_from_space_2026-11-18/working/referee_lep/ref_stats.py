# Referee, 19 Nov 2026. The one surviving solution of the ring texture: error propagation and chi^2 against the
# published ranges, the inverted-ordering obstruction, and stability (RG, phases, Hodge normalisation).
# Run: py -3.11 ref_stats.py > ref_stats_output.txt
import numpy as np
from scipy.optimize import brentq, fsolve, minimize
from ref_core import T, ring_from_eigs, eig_sorted, angles, nu_masses, delta_of
np.set_printoptions(linewidth=150, suppress=True)
ME0 = np.array([0.48657, 102.718, 1746.24])
def branch(ME, which):            # which: 0 -> signs (1,-1,1) (a0 > 0), 1 -> signs (-1,-1,1) (a0 < 0)
    sg = [(1, -1, 1), (-1, -1, 1)][which]
    a0, a1sq, a2 = ring_from_eigs(np.array(sg) * ME / ME[2]); return np.array([a0, np.sqrt(a1sq), a2]) / a2
def pred(s12t, r, ME=ME0, full=False):
    """the surviving solution: branch 1, neutrino signs (1,-1,1), c1 < 0, normal ordering."""
    a = branch(ME, 1); w, Oe = eig_sorted(T(a))
    def cvec(t):
        c0, c1sq, c2 = ring_from_eigs(np.array([1, -1, 1]) * nu_masses(t, r, 'NO')); return np.array([c0, -np.sqrt(max(c1sq, 0)), c2])
    f = lambda t: angles(Oe.T @ eig_sorted(T(cvec(t)))[1])[0] - s12t
    t0 = brentq(f, 0.03, 0.09, xtol=1e-15); c = cvec(t0); wn, Wn = eig_sorted(T(c)); O = Oe.T @ Wn
    s12, s13, s23 = angles(O)
    return (s13, s23, t0, a, c, Oe, O, wn) if full else np.array([s13, s23])

print('1. ERROR PROPAGATION on the two predictions (surviving solution, normal ordering)')
s12c, rc = 0.308, 7.49e-5 / 2.513e-3
p0 = pred(s12c, rc); h = 1e-4
d12 = (pred(s12c + h, rc) - pred(s12c - h, rc)) / (2 * h)
dr = (pred(s12c, rc * (1 + 1e-3)) - pred(s12c, rc * (1 - 1e-3))) / (2e-3 * rc)
MEp = ME0.copy(); MEp[2] *= 1.001; dtau = (pred(s12c, rc, MEp) - p0) / 1e-3
MEp = ME0.copy(); MEp[0] *= 1.001; de = (pred(s12c, rc, MEp) - p0) / 1e-3
print('   central (s12^2 0.308, r %.5f): s13^2 = %.5f, s23^2 = %.4f' % (rc, p0[0], p0[1]))
print('   d s13^2/d s12^2 = %.4f   d s23^2/d s12^2 = %.4f' % tuple(d12))
print('   d s13^2/d r     = %.4f   d s23^2/d r     = %.4f' % tuple(dr))
print('   d s13^2/d ln m_tau = %.5f, d s23^2/d ln m_tau = %.4f; d/d ln m_e: %.6f, %.5f' % (dtau[0], dtau[1], de[0], de[1]))
for name, e12, er in (('NuFIT 6.0 (s12^2 +-0.012, dm21 2.5%, dm31 0.8%)', 0.0115, rc * np.hypot(0.19 / 7.49, 0.02 / 2.513)),
                      ('JUNO + NuFIT 6.1 (s12^2 +0.0057 -0.0073, dm21 1.3%, dm31 0.8%)', 0.0065, rc * np.hypot(0.097 / 7.53, 0.02 / 2.519))):
    e13 = np.hypot(d12[0] * e12, dr[0] * er); e23 = np.hypot(d12[1] * e12, dr[1] * er)
    print('   %s:\n      predicted s13^2 = %.5f +- %.5f (from s12^2: %.5f, from r: %.5f);  s23^2 = %.4f +- %.4f'
          % (name, p0[0], e13, abs(d12[0] * e12), abs(dr[0] * er), p0[1], e23))
print('   => with NuFIT 6.0 errors the PREDICTION of s13^2 is less precise than the MEASUREMENT (+-0.00057).')

print('\n2. CHI^2 of the texture (4 parameters, 6 observables, charged ratios exact => minimise over s12^2 and r; 2 dof)')
def asym(x, c, up, dn): return (x - c) / (up if x > c else dn)
DATA = {
 'NuFIT 6.0 IC24 with SK-atm, NO':    dict(s12=(0.308, 0.012, 0.011), s13=(0.02215, 0.00056, 0.00058), s23=(0.470, 0.017, 0.013), dm21=(7.49, 0.19, 0.19), dm31=(2.513, 0.021, 0.019)),
 'same, s12 and dm21 from JUNO+6.1':  dict(s12=(0.3096, 0.0057, 0.0073), s13=(0.02215, 0.00056, 0.00058), s23=(0.470, 0.017, 0.013), dm21=(7.530, 0.096, 0.097), dm31=(2.519, 0.017, 0.020)),
 'NuFIT 6.0 IC19 w/o SK-atm, NO, upper-octant best fit taken as Gaussian (NOT valid: two minima)':
                                      dict(s12=(0.307, 0.012, 0.011), s13=(0.02195, 0.00054, 0.00058), s23=(0.561, 0.012, 0.015), dm21=(7.49, 0.19, 0.19), dm31=(2.534, 0.025, 0.023)),
}
for name, D in DATA.items():
    rc_ = D['dm21'][0] / D['dm31'][0] * 0.01; er = rc_ * np.hypot(D['dm21'][1] / D['dm21'][0], D['dm31'][1] / D['dm31'][0])
    def chi(x):
        s12, r = x
        try: s13, s23 = pred(s12, r)
        except Exception: return 1e6
        return asym(s12, *D['s12'])**2 + ((r - rc_) / er)**2 + asym(s13, *D['s13'])**2 + asym(s23, *D['s23'])**2
    s = minimize(chi, [D['s12'][0], rc_], method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-8))
    s13, s23 = pred(*s.x)
    print('   %s:\n      chi^2_min = %.2f at s12^2 %.4f (pull %+.2f), r %.5f (pull %+.2f), s13^2 %.5f (pull %+.2f), s23^2 %.4f (pull %+.2f)'
          % (name, s.fun, s.x[0], asym(s.x[0], *D['s12']), s.x[1], (s.x[1] - rc_) / er, s13, asym(s13, *D['s13']), s23, asym(s23, *D['s23'])))
print('   (delta is not in these chi^2 values; see the report for delta = 0 against the published profile.)')

print('\n3. THE SOLUTION in detail (input set B) and the sign of cos(delta)')
s13, s23, t0, a, c, Oe, O, wn = pred(s12c, rc, full=True)
print('   a =', np.round(a, 6), ' c/c2 =', np.round(c / c[2], 6), ' m1/m3 = %.5f' % t0)
print('   O = O_e^T O_nu (rows e, mu, tau; columns 1,2,3 ascending mass):'); print(np.round(O, 4))
print('   signed neutrino eigenvalues (Majorana parities):', np.sign(wn).astype(int))
cd = delta_of(O); print('   cos(delta) from |U_mu1|: %.5f, from |U_tau1|: %.5f, from the sign of U_e3 in the standard form: %+d' % cd)
s12 = angles(O)[0]; s_ = np.sqrt([s12, s13, s23]); c_ = np.sqrt(1 - np.array([s12, s13, s23]))
print('   |U_mu1| = %.4f; standard parametrisation gives %.4f for delta = 0 and %.4f for delta = pi'
      % (abs(O[1, 0]), s_[0] * c_[2] + c_[0] * s_[2] * s_[1], abs(s_[0] * c_[2] - c_[0] * s_[2] * s_[1])))
sc = np.sqrt(2.513e-3 / (wn[2]**2 - wn[0]**2)); m = np.abs(wn) * sc * 1e3
print('   masses (meV): %s, sum %.1f; m_bb = |sum U_ei^2 mu_i| = %.3f meV; m_beta = %.2f meV'
      % (np.round(m, 2), m.sum(), abs(np.sum(O[0]**2 * wn)) * sc * 1e3, np.sqrt(np.sum(O[0]**2 * m**2))))
print('   minimal sum for normal ordering with m1 = 0: %.1f meV' % (1e3 * (np.sqrt(7.49e-5) + np.sqrt(2.513e-3))))

print('\n4. INVERTED ORDERING: the obstruction')
for which in (0, 1):
    a_ = branch(ME0, which); w, Oe_ = eig_sorted(T(a_)); e = Oe_[:, 0]
    # m_ee = e^T T(c) e = c2 e1^2 + 2 c1 e1 e2 + c0 (e2^2 + 2 e1 e3); sup over c of |m_ee| / (largest |eigenvalue| of T(c))
    best = 0
    rng = np.random.default_rng(3)
    C = rng.normal(size=(400000, 3)); C /= np.linalg.norm(C, axis=1)[:, None]
    Ms = np.zeros((len(C), 3, 3)); Ms[:, 0, 0] = C[:, 2]; Ms[:, 0, 1] = Ms[:, 1, 0] = C[:, 1]; Ms[:, 0, 2] = Ms[:, 2, 0] = Ms[:, 1, 1] = C[:, 0]
    wv = np.linalg.eigvalsh(Ms); mee = np.abs(np.einsum('i,nij,j->n', e, Ms, e)); ratio = mee / np.abs(wv).max(axis=1)
    coef = np.array([e[1]**2 + 2 * e[0] * e[2], 2 * e[0] * e[1], e[0]**2])
    print('   branch %d: electron direction e = %s; m_ee = %.4f c0 %+.4f c1 %+.4f c2' % (which, np.round(e, 4), coef[0], coef[1], coef[2]))
    print('      sup |m_ee| / m_heaviest over the texture (400000 random directions): %.4f; crude bound sum|coef| = %.4f' % (ratio.max(), np.abs(coef).sum()))
need = (1 - 0.02215) * ((1 - 0.308) * np.sqrt(1 - 7.49e-5 / 2.484e-3) - 0.308)
print('   inverted ordering needs |m_ee| / m_heaviest >= c13^2 (c12^2 m1/m2 - s12^2) - s13^2 m3/m2 >= %.3f - 0.022 (any phases, any m3)' % need)
print('   => impossible by a factor of about ten. Reason: the electron is 99%% the basis vector p^2, where the texture has')
print('      its zero block, so m_ee is at most a few per cent of the heaviest mass; inverted ordering needs about 36 per cent.')
print('   Same bound in normal ordering: m_bb <= about 0.04 m3 = 2 meV for EVERY solution of this texture.')

print('\n5. STABILITY')
print(' (i) RG between a high scale and M_Z, estimate: m_nu(M_Z) = I m_nu(high) I in the flavour basis, I = diag(1,1,1+eps)')
ytau2 = (1.74624 / 174.10)**2; L = np.log(2e16 / 91.19)
EPS = {'SM (C = -3/2), 2e16 GeV': 1.5 * ytau2 * L / (16 * np.pi**2), 'MSSM tan(beta) = 10': -ytau2 * 101 * L / (16 * np.pi**2),
       'MSSM tan(beta) = 50': -ytau2 * 2501 * L / (16 * np.pi**2)}
def obs_low(cc, eps):
    mfl = Oe.T @ T([cc[0], cc[1], 1.0]) @ Oe; I = np.diag([1, 1, 1 + eps]); w, W = eig_sorted(I @ mfl @ I)
    mm = np.abs(w); r = (mm[1]**2 - mm[0]**2) / (mm[2]**2 - mm[0]**2); A = W**2; s13_ = A[0, 2]
    return r, A[0, 1] / (1 - s13_), s13_, A[1, 2] / (1 - s13_)
c00 = c[:2] / c[2]
for name, eps in EPS.items():
    fwd = obs_low(c00, eps)
    sol = fsolve(lambda x: [np.log(obs_low(x, eps)[0] / rc), obs_low(x, eps)[1] - s12c], c00, xtol=1e-14)
    re = obs_low(sol, eps)
    print('   %-26s eps = %+.2e: texture fixed -> r %.5f s12^2 %.4f s13^2 %.5f s23^2 %.4f; refitted to r, s12^2 -> s13^2 %.5f s23^2 %.4f'
          % (name, eps, fwd[0], fwd[1], fwd[2], fwd[3], re[2], re[3]))
print('   (not included: running of the charged-lepton ratios, thresholds above the seesaw scale, neutrino Yukawa effects.)')

print(' (ii) small complex phases: a = (a0 e^{i x0}, a1 e^{i x1}, a2), c = (c0 e^{i y0}, c1 e^{i y1}, c2); magnitudes refitted')
print('      so that the two charged ratios, r and s12^2 stay exact; then s13^2, s23^2 and delta.')
def Tcx(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0], [a[0], 0, 0]], dtype=complex)
def cobs(mag, ph):
    A = [mag[0] * np.exp(1j * ph[0]), mag[1] * np.exp(1j * ph[1]), 1.0]; Cc = [mag[2] * np.exp(1j * ph[2]), mag[3] * np.exp(1j * ph[3]), 1.0]
    Me, Mn = Tcx(A), Tcx(Cc)
    we, Ue = np.linalg.eigh(Me @ Me.conj().T); wn_, V = np.linalg.eigh(Mn @ Mn.conj().T); Un = V.conj()
    U = Ue.conj().T @ Un; P = np.abs(U)**2; s13_ = P[0, 2]; s12_ = P[0, 1] / (1 - s13_); s23_ = P[1, 2] / (1 - s13_)
    me = np.sqrt(np.abs(we)); mn = np.sqrt(np.abs(wn_)); r = (mn[1]**2 - mn[0]**2) / (mn[2]**2 - mn[0]**2)
    J = np.imag(U[0, 0] * U[1, 1] * np.conj(U[0, 1]) * np.conj(U[1, 0]))
    c12, c13, c23 = 1 - s12_, 1 - s13_, 1 - s23_
    den = np.sqrt(s12_ * c12 * s23_ * c23 * s13_)
    cosd = (P[1, 0] - s12_ * c23 - c12 * s23_ * s13_) / (2 * den); sind = J / (den * c13)
    return me[0] / me[1], me[1] / me[2], r, s12_, s13_, s23_, np.degrees(np.arctan2(sind, cosd)) % 360
mag0 = np.array([abs(a[0]), abs(a[1]), abs(c[0] / c[2]), abs(c[1] / c[2])])
ph0 = np.array([np.pi if a[0] < 0 else 0, np.pi if a[1] < 0 else 0, np.pi if c[0] / c[2] < 0 else 0, np.pi if c[1] / c[2] < 0 else 0])
base = cobs(mag0, ph0); print('      real point through the complex code: s13^2 %.5f s23^2 %.4f delta %.1f deg' % (base[4], base[5], base[6]))
tgt = np.array([ME0[0] / ME0[1], ME0[1] / ME0[2], rc, s12c])
for label, dvec in (('x0', [1, 0, 0, 0]), ('x1', [0, 1, 0, 0]), ('y0', [0, 0, 1, 0]), ('y1', [0, 0, 0, 1]), ('rephasing (2,1,2,1)', [2, 1, 2, 1])):
    out = []
    for phi in (0.02, 0.05, 0.1, 0.2):
        ph = ph0 + phi * np.array(dvec, float)
        f = lambda mg: [np.log(cobs(mg, ph)[0] / tgt[0]), np.log(cobs(mg, ph)[1] / tgt[1]), np.log(cobs(mg, ph)[2] / tgt[2]), cobs(mg, ph)[3] - tgt[3]]
        sol, info, ier, msg = fsolve(f, mag0, full_output=True, xtol=1e-13)
        o = cobs(sol, ph); out.append('phi %.2f: %s s13^2 %.5f s23^2 %.4f delta %5.1f' % (phi, 'ok ' if ier == 1 and max(abs(np.array(f(sol)))) < 1e-8 else 'NO SOLUTION', o[4], o[5], o[6]))
    print('      phase on %-20s' % label + ' | '.join(out))
print(' (iii) Hodge normalisation (section 8B): T -> N T N, N = diag(V^-1/2, 1, V^1/2), maps T(y0,y1,y2) to T(y0, y1/sqrt V, y2/V).')
print('      With ONE fibre the same N acts in both sectors, so the matrices fitted here ARE the normalised ones: the fit')
print('      is unchanged. Invariant under V: a1^2/(a0 a2) = %.3f (charged), c1^2/(c0 c2) = %.3f (neutrino).' % (a[1]**2 / (a[0] * a[2]), c[1]**2 / (c[0] * c[2])))
print('      V-dependent: a0/a2 = V y0/y2 = %.4f (charged), c0/c2 = %.4f (neutrino): ratio %.1f. A common small volume does'
      % (a[0], c[0] / c[2], (c[0] / c[2]) / a[0]))
print('      not explain both hierarchies with order-one coefficients; the two sectors differ by a factor of about 12.')
