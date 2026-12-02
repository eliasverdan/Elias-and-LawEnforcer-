"""topo_domain_wall_toy.py -- does a 5D domain wall (kink) flip the Majorana shape preference?  (exploratory toy,
not pre-registered)

Why. Stage 3 (ADDENDUM_2026-09-23_other_side.md) found that the boundary part of Tr F(D^2) with a J-compatible chiral
bag is the Schur-concave mirror of the bulk, but that the bag exists only on a doubled Hilbert space; the two-region
test (RESULTS_2026-09-23) then failed because on H_F no Gamma-odd mass is Pati-Salam invariant, and because the boundary
term is area-suppressed. A fifth dimension supplies the doubling: a 5D Dirac fermion in the 16 carries both 4D
chiralities in the SAME PS representation, so its kink mass m(y) psi-bar psi is PS invariant and Gamma-odd, and the 4D
world is the wall, so nothing is area-suppressed. The SM fermions are the Jackiw-Rebbi/Kaplan zero modes.

Toy. One flavour block after Takagi decomposition (a flavour-universal kink decouples the Majorana matrix S into its
Takagi values sigma_j). Two 4D left-handed Weyl fields per y: chi1 = psi_L, chi2 = (psi_R)^c. Symmetric mass operator
      M_sigma = [[ sigma * delta_w(y) , Q^T ],
                 [ Q                  , 0   ]],     Q = d_y + m(y)   (forward difference, no doublers),
on a periodic lattice with a kink at y=0 and an antikink at y=L/2 (the antikink's zero mode sits in chi2 and does not
couple to sigma). 4D spectrum p^2 + eig(M^2). Per unit 4-volume the spectral action of this block is
      E(sigma) = int dnu(t) t^-2/(16 pi^2) * Tr_y exp(-t M_sigma^2)       for F(x) = int dnu(t) e^{-t x}  (CM cutoffs),
and the Majorana potential of the family is sum_j g(sigma_j^2), g(u) = E(sqrt u) - E(0).
Lock (flat 4D, constant S): g convex in u  -> spread preferred.   Li sign: g concave -> rank one (SM) preferred.
Test: at fixed total norm, rank one (sigma^2 = c, 0) versus spread (c/2, c/2):  D = g(c) - 2 g(c/2);  D < 0 means rank one wins.
Controls: (i) no kink (m = M constant, no zero mode): expect the lock (D > 0); (ii) zero mode alone (analytic e^{-t s^2}).
Units: Lambda = 1 (t in units of 1/Lambda^2); kink height M; wall coupling profile width w_s.
"""
import sys, pathlib, math
HERE = pathlib.Path(__file__).resolve().parent
DEPS = HERE.parents[2] / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))
import numpy as np


def build(N, L, M, sigma, w_s, kink=True):
    a = L / N
    y = (np.arange(N) - N // 2) * a
    if kink:
        m = M * np.sign(y) * np.sign(L / 2 - np.abs(y))       # kink at 0, antikink at +-L/2 (periodic)
        m[N // 2] = 0.0
    else:
        m = M * np.ones(N)
    D = (np.roll(np.eye(N), 1, axis=1) - np.eye(N)) / a        # forward difference, periodic
    Q = D + np.diag(m)
    prof = np.exp(-0.5 * (y / w_s) ** 2)
    prof = prof / (prof.sum() * a)                             # int delta dy = 1
    S = np.diag(sigma * prof)                                  # wall-localised Majorana coupling (dimensionless sigma)
    Z = np.zeros((N, N))
    Mm = np.block([[S, Q.T], [Q, Z]])
    return Mm, a


def heat_traces(N, L, M, sigmas, w_s, ts, kink=True):
    out = []
    for s in sigmas:
        Mm, a = build(N, L, M, s, w_s, kink)
        ev = np.linalg.eigvalsh(Mm)                          # real symmetric: Takagi values = |ev|
        lam2 = ev ** 2
        out.append(np.exp(-np.outer(ts, lam2)).sum(axis=1))
    return np.array(out)


def cm_mixtures(ts, Dt):
    """integrate t^-2 D(t) against CM measures: F=(1+x)^-3 (nu = t^2 e^-t/2) and F=(1+x)^-2 (nu = t e^-t)"""
    f3 = np.trapezoid(np.exp(-ts) * Dt / 2, ts)
    f2 = np.trapezoid(np.exp(-ts) * Dt / ts, ts)
    return f3, f2


def main():
    np.set_printoptions(precision=4, suppress=False)
    print(__doc__.split('\n')[0])
    N, L = 600, 60.0            # lattice spacing 0.1 / Lambda
    ts = np.linspace(0.02, 40.0, 2000)
    show = [np.argmin(abs(ts - x)) for x in (0.25, 0.5, 1.0, 2.0, 4.0)]
    print('lattice N=%d, L=%.0f (a = %.3f/Lambda); D(t) shown at t Lambda^2 = 0.25, 0.5, 1, 2, 4' % (N, L, L / N))
    for kink, M in ((False, 1.0), (True, 0.5), (True, 1.0), (True, 2.0), (True, 4.0)):
        for w_s in (0.2, 1.0):
            c = 0.5
            sig = [0.0, math.sqrt(c), math.sqrt(c / 2)]
            K = heat_traces(N, L, M, sig, w_s, ts, kink)
            g_c = K[1] - K[0]
            g_h = K[2] - K[0]
            Dt = g_c - 2 * g_h                     # per heat-kernel time: rank one minus spread
            D3, D2 = cm_mixtures(ts, Dt)
            neg = ts[Dt < 0]
            tag = 'kink M=%.1f' % M if kink else 'no kink (m=%.1f const)' % M
            print('  %-22s w_s=%.1f  D(t): %s  t with D<0: %s | F=(1+x)^-3: %+.3e  F=(1+x)^-2: %+.3e  -> %s' % (
                tag, w_s, np.array2string(Dt[show], precision=3),
                ('none' if neg.size == 0 else '[%.2f, %.2f]' % (neg.min(), neg.max())), D3, D2,
                'RANK ONE (Li sign)' if (D3 < 0 and D2 < 0) else ('spread (lock)' if (D3 > 0 and D2 > 0) else 'mixed')))
    # control (ii): zero mode alone, Majorana mass s = sigma * |phi0(0)|^2 ~ sigma M for a sharp kink
    print('\ncontrol: a single 4D Weyl zero mode with Majorana mass s has g(u) = e^{-t u} - 1 (convex): always spread.')


if __name__ == '__main__':
    main()
