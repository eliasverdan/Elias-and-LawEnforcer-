"""V1_k_p4_l1.py -- verifier V1, item 5 (K-1, K-2, P-4, L-1). Own code.

K-1  D_F = s gamma_F D_E with D_E odd (anticommuting with gamma_F): D_F^2 = -D_E^2 in every sector, Tr D_F^2 = -Tr D_E^2,
     Tr D_F^4 = Tr D_E^4 (so a Tr D^4 cross-term comparison cannot see the reflection). CONTROL: an even D_E gives +D_E^2.
K-2  Grassmann counting on a toy with n complex physical fermions, Dirac mass matrix m (n x n) and Majorana blocks:
     (a) the J-bilinear (1/2) Psi^T A Psi on (psi, zeta) independent, A antisymmetric 2n x 2n: integral = Pf(A);
     (b) the Majorana-Weyl form psibar m psi on (psi, psibar): integral = det(m);
     (c) a sesquilinear (Krein-type) form on the unrestricted (psi, zeta) with independent conjugates: det of 2n x 2n
         = det(m) * det(m^dag) up to sign: the doubling.  |Pf(A)| = |det m| for zero Majorana blocks: (a) is NOT doubled.
     CONTROL: (c) differs from (a) by the factor |det m| (fails to match), as it must.
P-4  Leading-QCD pole proxy M = m_t(mu)(1 + 4 alpha_s/3pi), alpha_s = alpha_s(M_Z) = 0.118, mu = 172.6 GeV, v = 246.22,
     versus Buttazzo (57) at the self-consistent scale (own 2-loop SM running of y_t between 172.6 and M).
L-1  Hypercharge traces per family: Tr_L Y^2 = 2/3, Tr_R Y^2 = 8/3, so U(1)_Y's form factor ~ (2/3) pi_L + (8/3) pi_R is
     >= 0 iff pi_L >= 4 |pi_R| when pi_R < 0; gluons ~ pi_L + pi_R; SU(2)_L ~ pi_L.
"""
import math
import numpy as np
rng = np.random.default_rng(11)

def say(*a):
    print(*a, flush=True)

# ---------------------------------------------------------------- K-1
n = 6
gF = np.diag([1.0] * n + [-1.0] * n)
B = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
DE = np.block([[np.zeros((n, n)), B], [B.conj().T, np.zeros((n, n))]])     # odd: {gF, DE} = 0
assert np.allclose(gF @ DE + DE @ gF, 0)
DF = gF @ DE
ok_sq = np.allclose(DF @ DF, -DE @ DE)
say('K-1: D_F^2 = -D_E^2: %s ; Tr D_F^2 = %.4f, Tr D_E^2 = %.4f ; Tr D_F^4 = %.4f, Tr D_E^4 = %.4f'
    % (ok_sq, np.trace(DF @ DF).real, np.trace(DE @ DE).real, np.trace(np.linalg.matrix_power(DF, 4)).real,
       np.trace(np.linalg.matrix_power(DE, 4)).real))
C = rng.normal(size=(2 * n, 2 * n)); C = C + C.T                              # generic (not odd)
Ceven = np.block([[C[:n, :n], np.zeros((n, n))], [np.zeros((n, n)), C[n:, n:]]])
say('     CONTROL even D_E (commutes with gamma_F): (gamma_F D_E)^2 = -D_E^2 ? %s (must be False)'
    % np.allclose((gF @ Ceven) @ (gF @ Ceven), -Ceven @ Ceven))

# ---------------------------------------------------------------- K-2
def pfaffian(A):
    """Pfaffian by expansion along the first row (small matrices)."""
    A = np.asarray(A)
    m = A.shape[0]
    if m == 0:
        return 1.0
    if m % 2:
        return 0.0
    tot = 0.0
    for j in range(1, m):
        if A[0, j] == 0:
            continue
        idx = [k for k in range(m) if k not in (0, j)]
        tot += (-1) ** (j - 1) * A[0, j] * pfaffian(A[np.ix_(idx, idx)])
    return tot

k = 3
mD = rng.normal(size=(k, k)) + 1j * rng.normal(size=(k, k))
A = np.block([[np.zeros((k, k)), mD], [-mD.T, np.zeros((k, k))]])            # J-bilinear, (psi, zeta) basis
pf = pfaffian(A)
say('K-2: (a) |Pf(A)| = %.10f ; (b) |det m| = %.10f -> one copy each: %s' % (abs(pf), abs(np.linalg.det(mD)),
    abs(abs(pf) - abs(np.linalg.det(mD))) < 1e-10))
Kmat = np.block([[np.zeros((k, k)), mD], [mD.conj().T, np.zeros((k, k))]])  # sesquilinear on unrestricted (psi, zeta)
dsesq = np.linalg.det(Kmat)
say('     (c) sesquilinear on unrestricted H_+ with conjugates: |det| = %.10f = |det m|^2 = %.10f -> doubled: %s'
    % (abs(dsesq), abs(np.linalg.det(mD)) ** 2, abs(abs(dsesq) - abs(np.linalg.det(mD)) ** 2) < 1e-8))
say('     CONTROL: (c) equals (a)? %s (must be False unless |det m| = 1)' % (abs(abs(dsesq) - abs(pf)) < 1e-8))
# with a Majorana block on zeta-zeta and psi-psi (antisymmetric part survives for Grassmann)
Mpp = rng.normal(size=(k, k)); Mpp = Mpp - Mpp.T
A2 = np.block([[Mpp, mD], [-mD.T, np.zeros((k, k))]])
say('     with a psi-psi block: Pf^2 = %.6f vs det(A2) = %.6f (Pf is the square root of det: %s)'
    % (abs(pfaffian(A2)) ** 2, abs(np.linalg.det(A2)), abs(abs(pfaffian(A2)) ** 2 - abs(np.linalg.det(A2))) < 1e-8))

# ---------------------------------------------------------------- P-4
K16 = 1.0 / (16 * math.pi ** 2)
def beta_sm(y):
    gY, g2, g3, yt = y
    b1 = np.array([41 / 6 * gY ** 3, -19 / 6 * g2 ** 3, -7 * g3 ** 3,
                   yt * (4.5 * yt ** 2 - 17 / 12 * gY ** 2 - 9 / 4 * g2 ** 2 - 8 * g3 ** 2)]) * K16
    b2yt = yt * (-12 * yt ** 4 + yt ** 2 * (131 / 16 * gY ** 2 + 225 / 16 * g2 ** 2 + 36 * g3 ** 2 - 12 * 0.126)
                 + 6 * 0.126 ** 2 - 108 * g3 ** 4 - 23 / 4 * g2 ** 4 + 1187 / 216 * gY ** 4 + 9 * g2 ** 2 * g3 ** 2
                 + 19 / 9 * gY ** 2 * g3 ** 2 - 0.75 * g2 ** 2 * gY ** 2)
    b2 = np.array([gY ** 3 * (199 / 18 * gY ** 2 + 4.5 * g2 ** 2 + 44 / 3 * g3 ** 2 - 17 / 6 * yt ** 2),
                   g2 ** 3 * (1.5 * gY ** 2 + 35 / 6 * g2 ** 2 + 12 * g3 ** 2 - 1.5 * yt ** 2),
                   g3 ** 3 * (11 / 6 * gY ** 2 + 4.5 * g2 ** 2 - 26 * g3 ** 2 - 2 * yt ** 2), b2yt]) * K16 * K16
    return b1 + b2
def run(y, mu0, mu1, steps=400):
    t0, t1 = math.log(mu0), math.log(mu1); h = (t1 - t0) / steps; y = np.array(y, float)
    for _ in range(steps):
        k1 = beta_sm(y); k2 = beta_sm(y + h / 2 * k1); k3 = beta_sm(y + h / 2 * k2); k4 = beta_sm(y + h * k3)
        y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return y
als, mu0, v = 0.118, 172.6, 246.22
gin = [0.35830 + 0.00011 * (mu0 - 173.34) - 0.00020 * (80.3692 - 80.384) / 0.014,
       0.64779 + 0.00004 * (mu0 - 173.34) + 0.00011 * (80.3692 - 80.384) / 0.014,
       1.1666 + 0.00314 * (0.1180 - 0.1184) / 0.0007 - 0.00046 * (mu0 - 173.34)]
fit = lambda M: 0.93690 + 0.00556 * (M - 173.34) - 0.00042 * (0.1180 - 0.1184) / 0.0007
for lab, Mproxy in [('RA sec7 l.58-60 (pure 10)', 186.0), ('RA sec7 l.76-79 (x ~ 2.07)', 176.0),
                    ('RA sec7 l.149 (canonical Higgs)', 173.537)]:
    mt = Mproxy / (1 + 4 * als / (3 * math.pi))
    yt0 = mt * math.sqrt(2) / v
    Mfix = 173.34 + (yt0 - fit(173.34) + 0.00556 * 0 ) / 0.00556 if False else 173.34 + (yt0 - 0.93690 + 0.00042 * (0.1180 - 0.1184) / 0.0007) / 0.00556
    lo, hi = 150.0, 230.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if run(gin + [yt0], mu0, mid)[3] - fit(mid) > 0:
            lo = mid
        else:
            hi = mid
    say('P-4: %-32s proxy %.3f -> y_t(172.6) = %.5f -> Buttazzo NNLO (fixed 172.6) %.2f, self-consistent %.2f '
        '(bias %+.2f GeV)' % (lab, Mproxy, yt0, Mfix, mid, mid - Mproxy))
say('     CONTROL: proxy re-applied to its own m_t returns the input: %.6f' % (
    (173.537 / (1 + 4 * als / (3 * math.pi))) * (1 + 4 * als / (3 * math.pi))))

# ---------------------------------------------------------------- L-1
YL = [1 / 6] * 6 + [-1 / 2] * 2                       # Q_L (3 colours x 2) and L_L (2), per family, particles
YR = [2 / 3] * 3 + [-1 / 3] * 3 + [0.0] + [-1.0]       # u_R, d_R, nu_R, e_R
tL, tR = sum(y * y for y in YL), sum(y * y for y in YR)
say('L-1: Tr_L Y^2 = %.6f, Tr_R Y^2 = %.6f, ratio %.6f -> U(1)_Y healthy iff pi_L >= %.1f |pi_R| (pi_R < 0)'
    % (tL, tR, tR / tL, tR / tL))
say('     CONTROL: Tr over all 16 particles of Y^2 = %.6f must equal 10/3 (= 5/3 x 2 x (1/2) GUT check): %s'
    % (tL + tR, abs(tL + tR - 10 / 3) < 1e-12))
