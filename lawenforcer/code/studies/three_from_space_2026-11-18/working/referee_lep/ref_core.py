# Referee, 19 Nov 2026. Independent reproduction of NOTE.md section 10 (ring texture, leptons).
# Run: py -3.11 ref_core.py > ref_core_output.txt
# Construction differs from the author's: the texture is solved IN CLOSED FORM from its signed eigenvalues,
#   T(a) = [[a2,a1,a0],[a1,a0,0],[a0,0,0]]:  e1 = a2 + a0,  e2 = a2 a0 - a1^2 - a0^2,  e3 = det = -a0^3
#   =>  a0 = -cbrt(e3),  a2 = e1 - a0,  a1^2 = a2 a0 - a0^2 - e2   (a1 real iff the right side is >= 0).
# So for given signed eigenvalues the texture is UNIQUE up to the sign of a1, and the sign of a1 is the conjugation
# by diag(1,-1,1). Hence: charged sector = at most 4 sign patterns (overall sign unphysical), a1 > 0 w.l.o.g.;
# neutrino sector = 4 sign patterns x 2 signs of c1 x a ONE-parameter family (lightest mass), and the condition
# s12^2 = target is a one-dimensional root search on each of these curves. That makes the enumeration complete up
# to the resolution of a 1-D scan (stated below).
# Conventions: charged term e_L-bar M_e e_R with M_e = O_e diag O_e^T, neutrino term nu_L^T m nu_L, m = O_nu diag O_nu^T
# (signed eigenvalues mu_i). U_PMNS = U_e^dagger U_nu = O_e^T O_nu diag(1 or i). Rows e, mu, tau = ascending charged
# mass. Columns: NO ascending mass; IO (m3 lightest) columns = (middle, heaviest, lightest).
import itertools, sys
import numpy as np
from scipy.optimize import brentq
np.set_printoptions(linewidth=150, suppress=True)

def T(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0.0], [a[0], 0.0, 0.0]])
def ring_from_eigs(lam):
    e1 = lam[0] + lam[1] + lam[2]; e2 = lam[0] * lam[1] + lam[0] * lam[2] + lam[1] * lam[2]; e3 = lam[0] * lam[1] * lam[2]
    a0 = -np.cbrt(e3); a2 = e1 - a0; a1sq = a2 * a0 - a0 * a0 - e2
    return a0, a1sq, a2
def eig_sorted(M):
    w, W = np.linalg.eigh(M); o = np.argsort(np.abs(w)); return w[o], W[:, o]
SIGNS = [(1, 1, 1), (-1, 1, 1), (1, -1, 1), (-1, -1, 1)]

# ---- lemma: seesaw of ring textures is a ring texture (own check, by the pairing identity and numerically)
rng = np.random.default_rng(1)
def Tc(a): return np.array([[a[2], a[1], a[0]], [a[1], a[0], 0.0], [a[0], 0.0, 0.0]], dtype=complex)
def is_ring(M, tol=1e-10):
    s = np.abs(M).max()
    return (abs(M[1, 2]) < tol * s and abs(M[2, 2]) < tol * s and abs(M[2, 1]) < tol * s and abs(M[0, 2] - M[1, 1]) < tol * s
            and abs(M[0, 2] - M[2, 0]) < tol * s and abs(M[0, 1] - M[1, 0]) < tol * s)
ok = True
for _ in range(200):
    d = rng.normal(size=3) + 1j * rng.normal(size=3); R = rng.normal(size=3) + 1j * rng.normal(size=3)
    ok &= is_ring(Tc(d) @ np.linalg.inv(Tc(R)) @ Tc(d).T)
    ok &= is_ring(Tc(d) @ np.linalg.inv(Tc(R)) @ Tc(R + d).T)       # also with different left and right Dirac factors
print('LEMMA  T(d) T(R)^-1 T(d)^T is a ring texture (200 random complex cases):', bool(ok))
print('   reason (by hand): T(a) = P L(a), L(a) = multiplication by a in R[p]/(p^3), P the pairing; P L(a) = L(a)^T P;')
print('   so T(d) T(R)^-1 T(d)^T = P L(d) L(R)^-1 P^-1 L(d)^T P ... = P L(d^2/R). Needs R invertible, i.e. R0 != 0.')

# ---- charged sector, closed form
def charged_branches(ME):
    out = []
    for s in SIGNS:
        lam = np.array(s) * ME / ME[2]
        a0, a1sq, a2 = ring_from_eigs(lam)
        out.append((s, a0, a1sq, a2))
    return out
def Oe_of(a):
    w, W = eig_sorted(T(a)); return w, W

# ---- neutrino sector: one-parameter curves
def nu_masses(t, r, order):
    if order == 'NO':   # t = m1/m3, r = dm21/dm31
        m1 = t; m3 = 1.0; m2 = np.sqrt(t * t + r * (1 - t * t)); return np.array([m1, m2, m3])   # ascending
    else:               # IO: t = m3/m2, r = dm21/|dm32|, m3 < m1 < m2
        m3 = t; m2 = 1.0; m1 = np.sqrt(1 - r * (1 - t * t)); return np.array([m3, m1, m2])        # ascending
def pmns_real(Oe, c, order):
    w, W = eig_sorted(T(c))
    idx = [0, 1, 2] if order == 'NO' else [1, 2, 0]
    O = Oe.T @ W[:, idx]; return O, w[idx]
def angles(O):
    A = O**2; s13 = A[0, 2]; return A[0, 1] / (1 - s13), s13, A[1, 2] / (1 - s13)
def delta_of(O):
    # three determinations of delta (0 or pi) for a real mixing matrix
    s12, s13, s23 = angles(O); c12, c13, c23 = 1 - s12, 1 - s13, 1 - s23
    den = 2 * np.sqrt(s12 * c12 * s23 * c23 * s13)
    cd_mu1 = (O[1, 0]**2 - s12 * c23 - c12 * s23 * s13) / den
    cd_tau1 = -(O[2, 0]**2 - s12 * s23 - c12 * c23 * s13) / den
    U = O.copy()                                  # rephase to the standard form: U_e1, U_e2 > 0, U_mu3, U_tau3 > 0
    for j in (0, 1):
        if U[0, j] < 0: U[:, j] *= -1
    for i in (1, 2):
        if U[i, 2] < 0: U[i, :] *= -1
    # remaining freedom: none that keeps those four positive except flipping column 3 with rows 2,3 -> changes U_e3 sign
    # but also flips U_mu1, U_mu2, U_tau1, U_tau2; the standard form has U_mu2 > 0 for small s13:
    # U_mu2 = c12 c23 - s12 s23 s13 e^{i delta} > 0. Use it to fix the last sign.
    if U[1, 1] < 0: U[1, :] *= -1; U[2, :] *= -1; U[:, 2] *= -1
    cd_std = np.sign(U[0, 2])                     # U_e3 = s13 e^{-i delta}
    return cd_mu1, cd_tau1, cd_std
def curve_c(t, r, order, sg):
    m = nu_masses(t, r, order); lam = np.array(sg) * m
    return ring_from_eigs(lam)
def solve_sector(Oe, r, s12t, order, perm=None, ngrid=40001, verbose=False):
    """all (sign pattern, sign of c1, t) with s12^2 = s12t. perm: optional permutation of the neutrino family basis."""
    ts = np.concatenate([np.logspace(-7, -2, 4001), np.linspace(0.01, 0.99999, ngrid)]); ts = np.unique(ts)
    sols = []
    Pm = np.eye(3) if perm is None else np.eye(3)[:, list(perm)]
    for sg in SIGNS:
        for e1 in (1, -1):
            def f(t):
                c0, c1sq, c2 = curve_c(t, r, order, sg)
                if c1sq < 0: return np.nan
                c = [c0, e1 * np.sqrt(c1sq), c2]
                O, w = pmns_real(Pm.T @ Oe, c, order)
                return angles(O)[0] - s12t
            vals = np.array([f(t) for t in ts])
            for i in range(len(ts) - 1):
                if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
                    if abs(vals[i] - vals[i + 1]) > 0.2: continue      # a jump (level crossing), not a root
                    t0 = brentq(f, ts[i], ts[i + 1], xtol=1e-15)
                    c0, c1sq, c2 = curve_c(t0, r, order, sg); c = np.array([c0, e1 * np.sqrt(c1sq), c2])
                    O, w = pmns_real(Pm.T @ Oe, c, order); s12, s13, s23 = angles(O)
                    sols.append(dict(sg=sg, e1=e1, t=t0, c=c, O=O, w=w, s12=s12, s13=s13, s23=s23))
    return sols
def report(sol, Oe, dm31, order, perm=None):
    m = np.abs(sol['w'])
    if order == 'NO': sc = np.sqrt(dm31 / (m[2]**2 - m[0]**2))
    else: sc = np.sqrt(dm31 / (m[1]**2 - m[2]**2))
    mm = m * sc * 1e3
    Pm = np.eye(3) if perm is None else np.eye(3)[:, list(perm)]
    mfl = (Pm.T @ Oe).T @ (T(sol['c']) * sc) @ (Pm.T @ Oe)
    mbb = abs(mfl[0, 0]) * 1e3
    mbb2 = abs(np.sum(sol['O'][0, :]**2 * sol['w'])) * sc * 1e3      # second way: sum U_ei^2 m_i with the signs
    mbeta = np.sqrt(np.sum(sol['O'][0, :]**2 * m**2)) * sc * 1e3
    cd = delta_of(sol['O'])
    return mm, mbb, mbb2, mbeta, cd

INPUTS = {
 'A  note (from memory, NuFIT-5 size)':            dict(ME=(0.4866, 102.72, 1746.2), dm21=7.42e-5, dm3l=2.51e-3, dm3l_io=2.49e-3, s12=0.304),
 'B  NuFIT 6.0, IC24 with SK-atm (read at source)': dict(ME=(0.48657, 102.718, 1746.24), dm21=7.49e-5, dm3l=2.513e-3, dm3l_io=2.484e-3, s12=0.308),
 'B2 NuFIT 6.0, IC19 without SK-atm (at source)':   dict(ME=(0.48657, 102.718, 1746.24), dm21=7.49e-5, dm3l=2.534e-3, dm3l_io=2.510e-3, s12=0.307),
 'C  JUNO + NuFIT 6.1 (arXiv:2601.09791, eqs 11,16)': dict(ME=(0.48657, 102.718, 1746.24), dm21=7.530e-5, dm3l=2.519e-3, dm3l_io=2.49e-3, s12=0.3096),
}
if __name__ == '__main__':
    for name, I in INPUTS.items():
        ME = np.array(I['ME']); print('\n' + '=' * 110); print('INPUT SET', name)
        print('  m_e/m_mu %.6f  m_mu/m_tau %.6f  r_NO %.5f  s12^2 %.4f' % (ME[0] / ME[1], ME[1] / ME[2], I['dm21'] / I['dm3l'], I['s12']))
        br = charged_branches(ME); good = []
        print('  charged sector, closed form: sign pattern -> a0, a1^2, a2 (a2-normalised below)')
        for s, a0, a1sq, a2 in br:
            st = 'REAL' if a1sq >= 0 else 'no real a1'
            print('    signs %s: a0/a2 % .6f  a1^2/a2^2 % .6f  %s' % (s, a0 / a2, a1sq / a2**2, st) + ('  a1/a2 = +-%.6f' % (np.sqrt(a1sq) / abs(a2)) if a1sq >= 0 else ''))
            if a1sq >= 0: good.append(np.array([a0, np.sqrt(a1sq), a2]) / a2)
        print('  => %d inequivalent charged branches (sign of a1 is the conjugation diag(1,-1,1))' % len(good))
        for order in ('NO', 'IO'):
            r = I['dm21'] / (I['dm3l'] if order == 'NO' else I['dm3l_io']); tot = 0
            for ib, a in enumerate(good):
                w, Oe = Oe_of(a)
                assert np.allclose(np.abs(w) / np.abs(w[2]), ME / ME[2], rtol=1e-9)
                sols = solve_sector(Oe, r, I['s12'], order)
                sols.sort(key=lambda s: s['s13']); tot += len(sols)
                print('  %s, branch a = (%.6f, %.6f, 1), |e-row of O_e| %s: %d solutions' % (order, a[0], a[1], np.round(np.abs(Oe[:, 0]), 4), len(sols)))
                for s in sols:
                    mm, mbb, mbb2, mbeta, cd = report(s, Oe, I['dm3l'] if order == 'NO' else I['dm3l_io'], order)
                    c = s['c'] / s['c'][np.argmax(np.abs(s['c']))]
                    print('     s13^2 %.5f s23^2 %.4f | c=(%.4f,%.4f,%.4f) | m(meV) %s sum %.1f | signs %s | m_bb %.3f (%.3f) m_beta %.2f | cos(delta): %.4f %.4f %+d'
                          % (s['s13'], s['s23'], c[0], c[1], c[2], np.round(mm, 2), mm.sum(), np.sign(s['w']).astype(int), mbb, mbb2, mbeta, cd[0], cd[1], int(cd[2])))
            print('  %s: total %d solutions' % (order, tot))
