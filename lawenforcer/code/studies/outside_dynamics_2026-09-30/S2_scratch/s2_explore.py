"""s2_explore.py -- EXPLORATORY scratch for the Test S scoping report (30 Sep 2026). Not a protocol, not decisive.

Deliberately unit-free: nothing here converts the twisted gap or the tachyon to GeV, and the decisive Test S quantity
(gap^2 against 2 c2 at the physical scale) is NOT computed.

Parts
  A. Twisted spectra of the W_B = diag(w,w,w,1) sector on model internal spaces (S^1, L(3,1) = S^3/Z3, S^5/Z3):
     lowest eigenvalue per character, for scalars (= the 4D-vector A_mu towers and the bulk X towers) and for
     co-exact 1-forms on S^3/Z3 (the A_y towers).
  B. The one-loop tower factor t_K = mu_*/gap, where mu_* is the scale at which alpha3 = alpha~ holds in the
     low-energy extrapolation, for one SU(4) multiplet whose internal operator is the scalar Laplacian
     (zeta-regularised; S^1 analytic and numeric; L(3,1) numeric with the full-S^3 determinant as control).
  C. Three-family cone identity: with H = composite(X) (x) G_fam, the shape eigenvalues in the kinetic metric
     G = 2|dH|^2 stay -2 c2, and 2 c2 = 4 c4 sum M^4 / sum M^2.
  D. W_B bookkeeping on the 40 coordinates (F, S, X) of the physical-hierarchy Hessian model and on su(4).
  E. One-loop slope bookkeeping of alpha3 - alpha~ (SM-extrapolated vs left-right with doublet content).
  F. KK-extended one-family X block (pure Majorana, c2 units): adding lambda * G on the twisted coordinates.
Run: python s2_explore.py  (numpy, mpmath from SR/scripts/_deps)
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
import mpmath as mp

mp.mp.dps = 30
out = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    out.append(s)


w3 = np.exp(2j * np.pi / 3)

# =====================================================================================================================
say('=' * 100)
say('A. Twisted spectra (lowest eigenvalue per W_B character; radius 1)')
say('=' * 100)
# A1: S^1, twist a = k/3: masses |n + a|
for k in (0, 1, 2):
    ev = sorted({round((n + k / 3.0) ** 2, 12) for n in range(-5, 6)})
    say('S^1   character w^%d: lowest nonzero m^2 R^2 = %s  (zero mode: %s)' % (
        k, [e for e in ev if e > 1e-12][0], 0.0 in ev))


# A2: S^3/Z3, scalar harmonics of degree l = (l/2, l/2) of SU(2)_L x SU(2)_R; Hopf Z3 in SU(2)_R:
#     character w^(2 m_R), 2 m_R in {-l, -l+2, ..., l}, each with multiplicity (l + 1); eigenvalue l(l+2).
def s3_scalar_mult(l, c):
    return (l + 1) * sum(1 for twom in range(-l, l + 1, 2) if twom % 3 == c)


say('L(3,1) scalar Laplacian, eigenvalue l(l+2): multiplicities per character c = 0, 1, 2')
for l in range(0, 7):
    m = [s3_scalar_mult(l, c) for c in range(3)]
    say('  l=%d  lambda=%3d  mult %s  (sum %d = (l+1)^2 %d)' % (l, l * (l + 2), m, sum(m), (l + 1) ** 2))
for c in range(3):
    l0 = next(l for l in range(0, 20) if s3_scalar_mult(l, c) > 0 and (l > 0 or c != 0))
    say('  character %d: lowest nonzero scalar eigenvalue = %d' % (c, l0 * (l0 + 2)))


# A3: co-exact 1-forms on S^3: eigenvalue (k+1)^2, k >= 1, reps ((k+1)/2,(k-1)/2) + ((k-1)/2,(k+1)/2)
def s3_coexact_mult(k, c):
    tot = 0
    for jL2, jR2 in ((k + 1, k - 1), (k - 1, k + 1)):          # twice the spins
        tot += (jL2 + 1) * sum(1 for twom in range(-jR2, jR2 + 1, 2) if twom % 3 == c)
    return tot


say('L(3,1) co-exact 1-forms, eigenvalue (k+1)^2: multiplicities per character')
for k in range(1, 6):
    m = [s3_coexact_mult(k, c) for c in range(3)]
    say('  k=%d  lambda=%3d  mult %s  (sum %d = 2k(k+2) %d)' % (k, (k + 1) ** 2, m, sum(m), 2 * k * (k + 2)))
for c in range(3):
    k0 = next(k for k in range(1, 20) if s3_coexact_mult(k, c) > 0)
    say('  character %d: lowest co-exact 1-form eigenvalue = %d' % (c, (k0 + 1) ** 2))


# A4: S^5/Z3 (Hopf on C^3): harmonics H_{p,q}, dim (p+1)(q+1)(p+q+2)/2, eigenvalue l(l+4), character w^(p-q)
def s5_mult(l, c):
    return sum((p + 1) * (l - p + 1) * (l + 2) // 2 for p in range(l + 1) if (p - (l - p)) % 3 == c)


say('S^5/Z3 scalar Laplacian, eigenvalue l(l+4): multiplicities per character')
for l in range(0, 5):
    m = [s5_mult(l, c) for c in range(3)]
    full = (l + 1) * (l + 2) ** 2 * (l + 3) // 12
    say('  l=%d  lambda=%3d  mult %s  (sum %d = S^5 harmonic dim %d)' % (l, l * (l + 4), m, sum(m), full))

# =====================================================================================================================
say('')
say('=' * 100)
say('B. One-loop tower factor t_K = mu_*/gap for scalar-Laplacian towers (zeta-regularised)')
say('=' * 100)
# S^1 analytic: mu_* R = sqrt(3)/(2 pi), gap R = 1/3
Z0p = 4 * mp.zeta(0, derivative=1)                                   # Z_0(s) = 2 zeta(2s), n != 0
Z1p = 2 * (mp.zeta(0, mp.mpf(1) / 3, 1) + mp.zeta(0, mp.mpf(2) / 3, 1))  # Hurwitz a = 1/3, 2/3
muR_S1 = mp.e ** ((Z0p - Z1p) / 2)
say('S^1: Z0\'(0) = %s (exact -2 ln 2pi = %s); Z1\'(0) = %s (exact -ln 3 = %s)' % (
    mp.nstr(Z0p, 15), mp.nstr(-2 * mp.log(2 * mp.pi), 15), mp.nstr(Z1p, 15), mp.nstr(-mp.log(3), 15)))
say('S^1: mu_* R = %s (sqrt3/2pi = %s); gap R = 1/3; t_K = %s (3 sqrt3/2pi = %s)' % (
    mp.nstr(muR_S1, 12), mp.nstr(mp.sqrt(3) / (2 * mp.pi), 12), mp.nstr(muR_S1 * 3, 12),
    mp.nstr(3 * mp.sqrt(3) / (2 * mp.pi), 12)))


# L(3,1): Z_c(s) = sum_{nu>=2} d_c(nu) (nu^2 - 1)^(-s), nu = l + 1, d_c(nu) = nu * c_c(nu - 1)
def cnt(l, c):
    return sum(1 for p in range(l + 1) if (2 * p - l) % 3 == c)


# d_c(nu) = nu^2/3 + e_c(nu mod 3) * nu ; find e_c and verify on a range
E = {}
for c in range(3):
    E[c] = {}
    for rho in range(3):
        vals = [mp.mpf(cnt(nu - 1, c)) - mp.mpf(nu) / 3 for nu in range(max(rho, 1), 60) if nu % 3 == rho and nu >= 1]
        assert max(abs(v - vals[0]) for v in vals) < 1e-20, (c, rho)
        E[c][rho] = vals[0]
    say('L(3,1) character %d: d_c(nu) = nu^2/3 + e(nu mod 3) nu, e = %s' % (c, [mp.nstr(E[c][r], 6) for r in range(3)]))


def S_c(c, wv):
    """S_c(w) = sum_{nu >= 2} d_c(nu) nu^(-w)."""
    t = (mp.zeta(wv - 2) - 1) / 3
    z = wv - 1
    t += E[c][0] * 3 ** (-z) * mp.zeta(z)
    t += E[c][1] * (3 ** (-z) * mp.zeta(z, mp.mpf(1) / 3) - 1)
    t += E[c][2] * 3 ** (-z) * mp.zeta(z, mp.mpf(2) / 3)
    return t


def S_full(wv):
    return mp.zeta(wv - 2) - 1


def Zdata(Sfun):
    eps = mp.mpf('1e-12')
    A = (Sfun(2 + eps) - Sfun(2 - eps)) * eps / 2          # residue at w = 2
    FP = (Sfun(2 + eps) + Sfun(2 - eps)) / 2               # finite part at w = 2
    Z0 = Sfun(0) + A / 2
    Zp = 2 * mp.diff(Sfun, 0) + FP + mp.nsum(lambda j: Sfun(2 * j) / j, [2, mp.inf])
    return Z0, Zp


Zf0, Zfp = Zdata(S_full)
say('control full S^3 (nu^2 multiplicity, lambda = nu^2 - 1): Z(0) = %s (exact -1); Z\'(0) = %s (exact %s)' % (
    mp.nstr(Zf0, 12), mp.nstr(Zfp, 14), mp.nstr(-mp.zeta(3) / (2 * mp.pi ** 2) - mp.log(mp.pi), 14)))
Zc = {c: Zdata(lambda wv, c=c: S_c(c, wv)) for c in range(3)}
for c in range(3):
    say('L(3,1) character %d: Z(0) = %s, Z\'(0) = %s' % (c, mp.nstr(Zc[c][0], 12), mp.nstr(Zc[c][1], 14)))
say('sum over characters of Z\'(0) = %s (must equal the full S^3 value)' % mp.nstr(sum(Zc[c][1] for c in range(3)), 14))
muR_L31 = mp.e ** ((Zc[0][1] - Zc[1][1]) / 2)
say('L(3,1) scalar towers: mu_* R = %s ; gap R = sqrt3 = %s ; t_K = mu_*/gap = %s' % (
    mp.nstr(muR_L31, 10), mp.nstr(mp.sqrt(3), 10), mp.nstr(muR_L31 / mp.sqrt(3), 10)))


# co-exact 1-forms on L(3,1): zeta_c(s) = sum_{nu>=2} d1_c(nu) nu^(-2s); d1 quasi-polynomial of degree 2 in nu
def d1(nu, c):
    return s3_coexact_mult(nu - 1, c)


# fit d1_c(nu) = a nu^2 + b(rho) nu + e(rho) on residue classes (degree 2), verify
D1 = {}
for c in range(3):
    D1[c] = {}
    for rho in range(3):
        nus = [nu for nu in range(2, 80) if nu % 3 == rho]
        Mx = np.array([[nu ** 2, nu, 1.0] for nu in nus])
        y = np.array([d1(nu, c) for nu in nus], float)
        coef, *_ = np.linalg.lstsq(Mx, y, rcond=None)
        coef = np.round(coef * 3) / 3
        assert np.max(np.abs(Mx @ coef - y)) < 1e-9, (c, rho)
        D1[c][rho] = [mp.mpf(int(round(3 * x))) / 3 for x in coef]


def S1_c(c, wv):
    t = mp.mpf(0)
    for rho in range(3):
        a2, a1, a0 = D1[c][rho]
        for coef, pw in ((a2, 2), (a1, 1), (a0, 0)):
            if coef == 0:
                continue
            z = wv - pw
            if rho == 0:
                s = 3 ** (-z) * mp.zeta(z)
            elif rho == 1:
                s = 3 ** (-z) * mp.zeta(z, mp.mpf(1) / 3) - 1
            else:
                s = 3 ** (-z) * mp.zeta(z, mp.mpf(2) / 3)
            t += coef * s
    return t


for c in range(3):
    z0 = S1_c(c, 0)
    zp = 2 * mp.diff(lambda wv: S1_c(c, wv), 0)
    say('L(3,1) co-exact 1-forms, character %d: zeta(0) = %s, zeta\'(0) = %s' % (c, mp.nstr(z0, 10), mp.nstr(zp, 12)))
say('(co-exact 1-form towers: zeta_c(0) = dim ker(scalar)_c, so untwisted and twisted A_y towers also differ in')
say(' their log running; the full gauge-fixed threshold is content- and gauge-dependent: a protocol item.)')

# =====================================================================================================================
say('')
say('=' * 100)
say('C. Three-family cone identity (pure Majorana, kinetic metric G = 2|dH|^2)')
say('=' * 100)


def composite(X):
    H = np.empty((8, 8), complex)
    for i in range(8):
        for j in range(8):
            H[i, j] = X[j // 2, i % 2] * X[i // 2, j % 2]
    return H


def xvec_to_X(x):
    return np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])


def V3(x, Gf, c2, c4):
    H = np.kron(composite(xvec_to_X(x)), Gf)
    HH = H @ H.conj().T
    return c4 * 2 * np.trace(HH @ HH).real - c2 * 2 * np.sum(np.abs(H) ** 2)


def metric3(x, Gf):
    X = xvec_to_X(x)
    L = []
    for k in range(16):
        e = np.zeros(16); e[k] = 1
        dX = xvec_to_X(e)
        L.append(np.kron(composite(X + dX) - composite(X) - composite(dX), Gf))
    G = np.array([[2 * np.real(np.vdot(L[i], L[j])) for j in range(16)] for i in range(16)])
    return G


NODES = np.cos(np.pi * (np.arange(11) + 0.5) / 11)


def hess(f, q, tau=0.05):
    n = len(q)
    E_ = np.eye(n)

    def d2(d):
        vals = np.array([f(q + tau * t * d) for t in NODES])
        c = np.polynomial.polynomial.polyfit(NODES, vals, 8)
        return 2 * c[2] / tau ** 2, c[1] / tau
    Q = np.zeros(n); g = np.zeros(n)
    for i in range(n):
        Q[i], g[i] = d2(E_[i])
    Hm = np.diag(Q)
    for i in range(n):
        for j in range(i + 1, n):
            Hm[i, j] = Hm[j, i] = 0.5 * (d2(E_[i] + E_[j])[0] - Q[i] - Q[j])
    return g, Hm


def gen_eig(Hm, G):
    w_, U = np.linalg.eigh(G)
    keep = w_ > 1e-10 * w_.max()
    P = U[:, keep] / np.sqrt(w_[keep])
    return np.sort(np.linalg.eigvalsh(P.T @ Hm @ P))


rng = np.random.default_rng(930)
for trial in range(3):
    A = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    Gf = (A + A.T) / 2 * np.array([1.0, 0.3, 0.05])[:, None] * np.array([1.0, 0.3, 0.05])[None, :]
    c2, c4 = 1.7, 0.6
    p = np.sum(np.abs(Gf) ** 2)
    GG = Gf @ Gf.conj().T
    qq = np.trace(GG @ GG).real
    r = (c2 * p / (2 * c4 * qq)) ** 0.25
    x0 = np.zeros(16); x0[2 * (2 * 3 + 0)] = r
    g, Hm = hess(lambda x: V3(x, Gf, c2, c4), x0)
    lam = gen_eig(Hm, metric3(x0, Gf))
    Mi = r ** 2 * np.linalg.svd(Gf, compute_uv=False)
    Meff2 = np.sum(Mi ** 4) / np.sum(Mi ** 2)
    shape = [l for l in lam if l < -1e-6]
    say('trial %d: |grad| %.1e; masses M_i (units r^2 g_i) = %s' % (trial, np.max(np.abs(g)), np.array2string(Mi, precision=4)))
    say('   negative eigenvalues (count %d): %s ; -2 c2 = %.6f' % (len(shape), np.array2string(np.array(shape), precision=6), -2 * c2))
    say('   radial eigenvalue %.6f (4 c2 = %.6f); zeros %d; 4 c4 sumM^4/sumM^2 = %.6f vs 2 c2 = %.6f; M_eff/M_3 = %.4f' % (
        lam[-1], 4 * c2, sum(1 for l in lam if abs(l) < 1e-6), 4 * c4 * Meff2, 2 * c2, math.sqrt(Meff2) / Mi.max()))

# =====================================================================================================================
say('')
say('=' * 100)
say('D. W_B bookkeeping on the Hessian model (colour index I = 0,1,2; lepton I = 3) and on su(4)')
say('=' * 100)
W = np.diag([w3, w3, w3, 1.0])
tw = {'F': 0, 'S': 0, 'X': 0}
un = {'F': 8, 'S': 0, 'X': 0}
for i in range(4):
    for j in range(i, 4):
        ph = W[i, i] * np.conj(W[j, j])
        n = 1 if i == j else 2
        if abs(ph - 1) < 1e-12:
            un['S'] += n
        else:
            tw['S'] += n
for I in range(4):
    for a in range(2):
        if abs(W[I, I] - 1) < 1e-12:
            un['X'] += 2
        else:
            tw['X'] += 2
say('real coordinates  untwisted %s (total %d)  twisted %s (total %d)' % (un, sum(un.values()), tw, sum(tw.values())))
say('shape directions e_j (x) e_1, j = 0,1,2: phase under W_B = %s (twisted)' % np.round(W[0, 0], 6))
say('leptoquark generators E_(j3): Ad(W_B) phase = %s ; B-L charge 4/3 -> exp(2 pi i 4/3) = %s' % (
    np.round(W[0, 0] * np.conj(W[3, 3]), 6), np.round(np.exp(2j * np.pi * 4 / 3), 6)))
say('=> the six shape modes and the leptoquark vectors carry characters w^(+-1): same twisted internal operator,')
say('   so at tree level the lowest shape-mode KK gradient mass equals the geometric leptoquark mass.')

# =====================================================================================================================
say('')
say('=' * 100)
say('E. One-loop slope of 1/alpha~ - 1/alpha3 (alpha~ = SU(4)-normalised B-L coupling)')
say('=' * 100)
b3 = -7.0
bY, b2 = 41 / 6, -19 / 6
bt_SM = 1.5 * (bY - b2)
# G_3221, 3 families + nu_R, U(1) charge (B-L)/2; complex scalars chi_L (1,2,1)_{-1/2}, chi_R (1,1,2)_{-1/2}, Phi (0)
ferm = 3 * (6 * (1 / 6) ** 2 + 6 * (1 / 6) ** 2 + 2 * 0.25 + 2 * 0.25)
scal = 2 * 0.25 + 2 * 0.25
bBL = (2 / 3) * ferm + (1 / 3) * scal
bt_LR = 1.5 * bBL
say('b3 = %.4f; SM-extrapolated b~ = (3/2)(bY - b2) = %.4f; slope below m_WR = (b~ - b3) = %.4f' % (b3, bt_SM, bt_SM - b3))
say('G_3221 (Phi + chi_L + chi_R): b_(B-L)/2 = %.4f, b~ = %.4f; slope above m_WR = %.4f' % (bBL, bt_LR, bt_LR - b3))
say('one loop: mu_* / mu_c = (mu_c / m_WR)^(%.4f), mu_c = the single-scale crossing' % ((bt_SM - b3) / (bt_LR - b3) - 1))
say('(structural only: the two-loop value, T_L/T_R, thresholds and the tower factor are protocol items)')

# =====================================================================================================================
say('')
say('=' * 100)
say('F. KK-extended one-family X block (pure Majorana, c2 = 1, c4 = 1/2 used only as a unit choice)')
say('=' * 100)
Gf1 = np.array([[1.0 + 0j]])
c2, c4 = 1.0, 0.5
r = (c2 / (2 * c4)) ** 0.25
x0 = np.zeros(16); x0[2 * (2 * 3 + 0)] = r
g, Hm = hess(lambda x: V3(x, Gf1, c2, c4), x0)
G = metric3(x0, Gf1)
twisted = [2 * (2 * I + a) + p for I in range(3) for a in range(2) for p in range(2)]
Pt = np.zeros((16, 16))
for k in twisted:
    Pt[k, k] = 1.0
# block structure: Hess and G must not couple twisted and untwisted coordinates
unt = [k for k in range(16) if k not in twisted]
say('max |Hess(tw, untw)| = %.2e ; max |G(tw, untw)| = %.2e' % (
    np.max(np.abs(Hm[np.ix_(twisted, unt)])), np.max(np.abs(G[np.ix_(twisted, unt)]))))
for lam_kk in (0.0, 1.0, 2.0, 3.0):
    Ht = Hm + lam_kk * (Pt @ G @ Pt)
    lam = gen_eig(Ht, G)
    say('lambda_KK = %.1f c2: spectrum %s' % (lam_kk, np.array2string(np.round(lam, 6), max_line_width=160)))
say('=> only the six shape modes are negative; they cross zero exactly at lambda_KK = 2 c2 (in the metric G).')

path = str(_REPO / "code/studies/outside_dynamics_2026-09-30/S2_scratch/s2_explore_output.txt")
with open(path, 'w', encoding='utf-8') as fh:
    fh.write('\n'.join(out) + '\n')
print('written', path)
