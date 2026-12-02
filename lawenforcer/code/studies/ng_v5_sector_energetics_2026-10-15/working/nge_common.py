"""nge_common.py -- machinery for the NG-V5-dagger scoping (15 Oct 2026): tree level plus one loop over the 16 Z3
holonomy sectors of Test S's setting (M^4 x L(3,1), bulk Pati-Salam gauge fields, the cone carrier X_R, its P image X_L,
brane families).

Nothing here imports a record script. Copied (with the source named at each copy):
  - the cone model (composite, xvec_to_X, the one-family V and metric, line_poly, grad_hess, gen_eig):
    SR/scripts/tss_common.py secs. 3-4 (itself copied from SR/scripts/phh_run.py and s2_explore.py);
  - the Hopf-weight multiplicities and the quasi-polynomial fit, the Hurwitz path (S_of, zeta_closed, zeta_closed_s):
    SR/scripts/tss_common.py sec. 5;
  - the sector exponent vectors: notes/door_h22_sector_selection_2026-10/working/h22_twist_identity.py.
New here:
  - closed-form character-resolved heat traces of L(3,1) by images on S^3 (Poisson), and zeta'(-2) of every tower with a
    4D mass (the one-loop vacuum energy in total dimension 7);
  - the sector vacua, the vev-shifted gauge, Goldstone and X spectra by character, and the sector energy.

Units. Radius R of L(3,1) = 1 inside the zeta functions; physical energies in units of M_eff^4 with 1/R^2 = (2 sigma/3)
M_eff^2 (Test S: sigma = (3/R^2)/(2 M_eff^2)). The cone model has c2 = 1, c4 = 1/2, so M_eff = 1, the H singular value
mu^2 = 1 at every minimum, and the physical X masses are the generalized eigenvalues of (Hess V, G).
"""
import os
import sys
import math
import cmath
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
DEPS = os.path.join(SR, 'scripts', '_deps')
if DEPS not in sys.path:
    sys.path.insert(0, DEPS)
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np                      # noqa: E402
import scipy                            # noqa: E402
from scipy import integrate, special    # noqa: E402
import mpmath as mp                     # noqa: E402

PI = math.pi
SQPI = math.sqrt(PI)
THETA = 2.0 * PI / 3.0                  # the deck generator moves every point of S^3 by 2 pi/3 (Clifford translation)
SINT = math.sin(THETA)
COST = math.cos(THETA)
W3 = cmath.exp(2j * PI / 3)

# ======================================================================================================================
# 1. character-resolved spectra of L(3,1) = S^3/Z3 (Z3 in one SU(2) factor; radius 1)
#    scalars: eigenvalue nu^2 - 1 (nu >= 1), multiplicity d^S_nu(k);  co-exact 1-forms: nu^2 (nu >= 2), d^C_nu(k);
#    exact 1-forms: nu^2 - 1 (nu >= 2), d^S_nu(k).  k = 0 untwisted, k = 1, 2 twisted (equal spectra).
# ======================================================================================================================
def chi_s(nu):
    """trace of the deck generator on the scalar eigenspace nu: nu sin(nu theta)/sin(theta) = nu (0, 1, -1)[nu mod 3]."""
    return nu * (0, 1, -1)[nu % 3]


def chi_c(nu):
    """trace on the co-exact eigenspace nu: [(nu+1) sin((nu-1)th) + (nu-1) sin((nu+1)th)]/sin th
    = 2 nu cos(th) sin(nu th)/sin th - 2 cos(nu th) = (-2, 1 - nu, nu + 1)[nu mod 3]."""
    return (-2, 1 - nu, nu + 1)[nu % 3]


def dS(nu, k):
    w = 2 if k % 3 == 0 else -1
    v = nu * nu + w * chi_s(nu)
    assert v % 3 == 0
    return v // 3


def dC(nu, k):
    if nu < 2:
        return 0
    w = 2 if k % 3 == 0 else -1
    v = 2 * (nu * nu - 1) + w * chi_c(nu)
    assert v % 3 == 0
    return v // 3


# ---- COPIED from SR/scripts/tss_common.py sec. 5 (Hopf-weight formulas), for control C4 ------------------------------
def s3_scalar_mult(l, c):
    return (l + 1) * sum(1 for twom in range(-l, l + 1, 2) if twom % 3 == c)


def s3_coexact_mult(k, c):
    tot = 0
    for jL2, jR2 in ((k + 1, k - 1), (k - 1, k + 1)):
        tot += (jL2 + 1) * sum(1 for twom in range(-jR2, jR2 + 1, 2) if twom % 3 == c)
    return tot


# ======================================================================================================================
# 2. heat traces (operators with eigenvalue nu^2) : spectral sums and image (Poisson) closed forms
# ======================================================================================================================
NIMG = 4


def _img_terms(t):
    """the exponentially small image parts at small t:
       dK0 = K0 - sqrt(pi)/(4 t^1.5)              (K0 = sum_{nu>=1} nu^2 e^{-t nu^2})
       Kx  = sum_{nu>=1} chi_s(nu) e^{-t nu^2}     (pure image)
       dS1 = S1 - (sqrt(pi/t) - 1)/2               (S1 = sum_{nu>=1} e^{-t nu^2})
       dSc = Sc + 1/2                               (Sc = sum_{nu>=1} cos(nu th) e^{-t nu^2})"""
    dK0 = 0.0
    dS1 = 0.0
    for n in range(1, NIMG + 1):
        x = PI * PI * n * n / t
        e = math.exp(-x)
        dK0 += 2.0 * (1.0 - 2.0 * x) * e
        dS1 += e
    dK0 *= SQPI / (4.0 * t ** 1.5)
    dS1 *= math.sqrt(PI / t)
    Kx = 0.0
    sc = 0.0
    for n in range(-NIMG, NIMG + 1):
        y = THETA + 2.0 * PI * n
        e = math.exp(-y * y / (4.0 * t))
        Kx += y * e
        sc += e
    Kx *= SQPI / (4.0 * SINT * t ** 1.5)
    dSc = 0.5 * math.sqrt(PI / t) * sc
    return dK0, Kx, dS1, dSc


def wk(k):
    return 2.0 if k % 3 == 0 else -1.0


# ---- tower definitions ---------------------------------------------------------------------------------------------
# 'S'  : scalar tower, eigenvalues nu^2 - 1 + a, nu >= 1, multiplicity dS(nu, k)
# 'AY' : the internal gauge components A_y = exact (nu^2 - 1 + a, nu >= 2, dS) + co-exact (nu^2 + a, nu >= 2, dC)
# Each is local (no t^0 term) and has zeta(-2) = 0; E = -zeta'(-2)/(64 pi^2) per real tower (units R^-4).
def tower_modes(typ, k, a, numax):
    """list of (eigenvalue, multiplicity) up to numax."""
    out = []
    if typ == 'S':
        for nu in range(1, numax + 1):
            d = dS(nu, k)
            if d:
                out.append((nu * nu - 1 + a, d))
    elif typ == 'AY':
        for nu in range(2, numax + 1):
            d = dS(nu, k)
            if d:
                out.append((nu * nu - 1 + a, d))
            d = dC(nu, k)
            if d:
                out.append((nu * nu + a, d))
    else:
        raise ValueError(typ)
    return out


def local_terms(typ, a):
    """small-t asymptotic part of the tower's heat trace: list of (coefficient c, power p, decay beta): c t^p e^{-beta t}."""
    if typ == 'S':
        return [(SQPI / 12.0, -1.5, a - 1.0)]
    if typ == 'AY':
        return [(SQPI / 12.0, -1.5, a - 1.0), (SQPI / 6.0, -1.5, a), (-SQPI / 3.0, -0.5, a)]
    raise ValueError(typ)


def image_rest(typ, k, a, t):
    """heat trace minus its local part, at small t (exponentially small)."""
    dK0, Kx, dS1, dSc = _img_terms(t)
    w = wk(k)
    rs = (dK0 + w * Kx) / 3.0
    if typ == 'S':
        return math.exp(-t * (a - 1.0)) * rs
    rc = (2.0 * dK0 - 2.0 * dS1 + w * (2.0 * COST * Kx - 2.0 * dSc)) / 3.0
    return math.exp(-t * (a - 1.0)) * rs + math.exp(-t * a) * rc


def heat_trace_spec(typ, k, a, t, numax=None):
    if numax is None:
        numax = int(math.sqrt(60.0 / t)) + 3
    return sum(d * math.exp(-t * lam) for lam, d in tower_modes(typ, k, a, numax))


def heat_trace_img(typ, k, a, t):
    loc = sum(c * t ** p * math.exp(-b * t) for c, p, b in local_terms(typ, a))
    return loc + image_rest(typ, k, a, t)


# ---- zeta'(s0) at s0 = -2 (and generic s0 for checks) by the split at t0 -------------------------------------------
def _local_cont(c, p, beta, t0, s0, jmax=400):
    """analytic continuation of int_0^t0 t^(s0-1) c t^p e^{-beta t} dt (p + s0 + j never 0: half-integers)."""
    with mp.workdps(40):
        tot = mp.mpf(0)
        bt = mp.mpf(-beta) * mp.mpf(t0)
        term = mp.mpf(1)                     # (-beta t0)^j / j!
        for j in range(jmax):
            if j > 0:
                term *= bt / j
            e = mp.mpf(p) + mp.mpf(s0) + j
            tot += term / e
            if j > 10 and abs(term) < mp.mpf('1e-45') * (1 + abs(tot)):
                break
        return float(mp.mpf(c) * mp.power(mp.mpf(t0), mp.mpf(p) + mp.mpf(s0)) * tot)


def _large_int(typ, k, a, t0, s0):
    """int_t0^inf t^(s0-1) K(t) dt = sum_lambda d t0^s0 E_{1-s0}(lambda t0) (generalized exponential integral)."""
    numax = int(math.sqrt(80.0 / t0)) + 4
    tot = 0.0
    for lam, d in tower_modes(typ, k, a, numax):
        if lam < -1e-14:
            raise ValueError('tachyonic tower: eigenvalue %g (typ %s, k %d, a %g)' % (lam, typ, k, a))
        x = max(lam, 0.0) * t0
        n = 1 - s0
        if abs(n - round(n)) < 1e-12:
            en = special.expn(int(round(n)), x)
        else:
            en = float(mp.expint(n, x))
        tot += d * t0 ** s0 * en
    return tot


def _rem_int(typ, k, a, t0, s0):
    f = lambda t: t ** (s0 - 1.0) * image_rest(typ, k, a, t)
    v, err = integrate.quad(f, 0.0, t0, limit=200, epsabs=1e-15, epsrel=1e-13)
    return v


def lowest_eig(typ, k, a):
    return min(lam for lam, d in tower_modes(typ, k, a, 6))


def J_cont(typ, k, a, s0=-2.0, t0=None):
    """continued int_0^inf t^(s0-1) K(t) dt.  zeta(s) = J(s)/Gamma(s)."""
    if t0 is None:
        t0 = min(0.5, 4.0 / max(1.0, abs(a) + 1.0))
    loc = sum(_local_cont(c, p, b, t0, s0) for c, p, b in local_terms(typ, a))
    return loc + _rem_int(typ, k, a, t0, s0) + _large_int(typ, k, a, t0, s0)


def zeta_prime(typ, k, a, s0=-2, t0=None):
    """zeta'(s0) for s0 = 0 or a negative integer where zeta(s0) = 0 (no t^0, t^1, ... terms): J(s0) d(1/Gamma)(s0)."""
    n = -int(s0)
    return J_cont(typ, k, a, float(s0), t0) * ((-1) ** n) * math.factorial(n)


def E1(typ, k, a, t0=None):
    """one-loop 4D vacuum energy of one real tower, units R^-4: -zeta'(-2)/(64 pi^2)."""
    return -zeta_prime(typ, k, a, -2, t0) / (64.0 * PI * PI)


_ECACHE = {}


def Ecached(typ, k, a):
    key = (typ, 0 if k % 3 == 0 else 1, round(float(a), 12))
    if key not in _ECACHE:
        _ECACHE[key] = E1(typ, key[1], key[2])
    return _ECACHE[key]


# ======================================================================================================================
# 3. independent path for checks: binomial series in c0/nu^2 with Hurwitz zetas (COPIED logic, tss_common sec. 5)
# ======================================================================================================================
def fit_quasipoly(dfun, nu0, deg, period=3):
    coef = {}
    for rho in range(period):
        nus = [nu for nu in range(nu0, nu0 + period * (deg + 1) * 4) if nu % period == rho][:deg + 1]
        n = deg + 1
        M = [[Fr(nu) ** kk for kk in range(n)] + [Fr(dfun(nu))] for nu in nus]
        for i in range(n):
            piv = next(r for r in range(i, n) if M[r][i] != 0)
            M[i], M[piv] = M[piv], M[i]
            for r in range(n):
                if r != i and M[r][i] != 0:
                    f = M[r][i] / M[i][i]
                    M[r] = [x - f * y for x, y in zip(M[r], M[i])]
        coef[rho] = [M[i][n] / M[i][i] for i in range(n)]
    for nu in range(nu0, nu0 + 400):
        v = sum(coef[nu % period][kk] * nu ** kk for kk in range(deg + 1))
        if v != dfun(nu):
            raise AssertionError('quasi-polynomial fit fails at nu = %d' % nu)
    return coef


def _mpf(fr):
    return mp.mpf(fr.numerator) / fr.denominator


def _hz(z, rho):
    b = rho if rho else 3
    return mp.power(3, -z) * mp.zeta(z, mp.mpf(b) / 3)


def S_of(coef, nu0, w, deriv=0):
    deg = len(coef[0]) - 1

    def f(ww):
        t = mp.mpf(0)
        for rho, ak in coef.items():
            for kk, a in enumerate(ak):
                if a != 0:
                    t += _mpf(a) * _hz(ww - kk, rho)
        for nu in range(1, nu0):
            d = sum(coef[nu % 3][kk] * nu ** kk for kk in range(deg + 1))
            t -= _mpf(d) * mp.power(nu, -ww)
        return t
    return f(w) if deriv == 0 else mp.diff(f, w)


def zeta_closed(coef, nu0, c0):
    """tss_common PATH A: zeta(0), zeta'(0) of lambda = nu^2 - c0, nu >= nu0."""
    deg = len(coef[0]) - 1
    poles = set(kk + 1 for kk in range(deg + 1))
    eps = mp.mpf('1e-15')
    c0 = mp.mpf(c0)
    z0 = S_of(coef, nu0, 0)
    zp = 2 * S_of(coef, nu0, 0, deriv=1)
    for j in range(1, 400):
        w = 2 * j
        Hj = sum(mp.mpf(1) / i for i in range(1, j))
        if w in poles:
            A = (S_of(coef, nu0, w + eps) - S_of(coef, nu0, w - eps)) * eps / 2
            FP = (S_of(coef, nu0, w + eps) + S_of(coef, nu0, w - eps)) / 2
            z0 += c0 ** j * A / (2 * j)
            zp += c0 ** j * (FP / j + A * Hj / (2 * j))
        else:
            term = c0 ** j * S_of(coef, nu0, w) / j
            zp += term
            if w > max(poles) and abs(term) < mp.mpf('1e-32'):
                break
    return z0, zp


def zeta_closed_s(coef, nu0, c0, s, jmax=160):
    """tss_common: zeta(s) = sum_j (s)_j/j! c0^j S(2s + 2j) (binomial series; converges for |c0| < nu0^2)."""
    t = mp.mpf(0)
    for j in range(0, jmax):
        t += mp.rf(s, j) / mp.factorial(j) * mp.power(c0, j) * S_of(coef, nu0, 2 * s + 2 * j)
    return t


# ======================================================================================================================
# 4. the cone model (COPIED from tss_common secs. 3: composite, xvec_to_X, V3, metric3; line_poly, grad_hess, gen_eig)
# ======================================================================================================================
def composite(X):
    H = np.empty((8, 8), complex)
    for i in range(8):
        for j in range(8):
            H[i, j] = X[j // 2, i % 2] * X[i // 2, j % 2]
    return H


def xvec_to_X(x):
    return np.array([[x[2 * (2 * I + a)] + 1j * x[2 * (2 * I + a) + 1] for a in range(2)] for I in range(4)])


def X_to_xvec(X):
    x = np.zeros(16)
    for I in range(4):
        for a in range(2):
            x[2 * (2 * I + a)] = X[I, a].real
            x[2 * (2 * I + a) + 1] = X[I, a].imag
    return x


C2_MODEL, C4_MODEL = 1.0, 0.5


def Vcone(x, c2=C2_MODEL, c4=C4_MODEL):
    H = composite(xvec_to_X(x))
    HH = H @ H.conj().T
    return c4 * 2 * np.trace(HH @ HH).real - c2 * 2 * np.sum(np.abs(H) ** 2)


def metric_cone(x):
    X = xvec_to_X(x)
    L = []
    for k in range(16):
        e = np.zeros(16); e[k] = 1
        dX = xvec_to_X(e)
        L.append(composite(X + dX) - composite(X) - composite(dX))
    return np.array([[2 * np.real(np.vdot(L[i], L[j])) for j in range(16)] for i in range(16)])


def G_of(x, u, v):
    """the cone metric G(u, v) = 2 Re <dH(u), dH(v)> at x (u, v real 16-vectors)."""
    X = xvec_to_X(x)
    U, W = xvec_to_X(u), xvec_to_X(v)
    dHu = composite(X + U) - composite(X) - composite(U)
    dHw = composite(X + W) - composite(X) - composite(W)
    return 2 * np.real(np.vdot(dHu, dHw))


NODES = np.cos(np.pi * (np.arange(11) + 0.5) / 11)


def line_poly(f, q, d, tau=0.5):
    vals = np.array([f(q + tau * t * d) for t in NODES])
    c = np.polynomial.polynomial.polyfit(NODES, vals, 8)
    return c[1] / tau, 2 * c[2] / tau ** 2


def grad_hess(f, q, dirs, tau=0.5):
    n = len(dirs)
    g = np.zeros(n)
    Q = np.zeros(n)
    for i, d in enumerate(dirs):
        g[i], Q[i] = line_poly(f, q, d, tau)
    Hm = np.diag(Q.copy())
    for i in range(n):
        for j in range(i + 1, n):
            _, Qij = line_poly(f, q, dirs[i] + dirs[j], tau)
            Hm[i, j] = Hm[j, i] = 0.5 * (Qij - Q[i] - Q[j])
    return g, Hm


def gen_eig_full(Hm, G, tol=1e-10):
    """generalized eigenvalues of (Hm, G) on the range of G, with the null dimension of G."""
    w, U = np.linalg.eigh(G)
    keep = w > tol * max(w.max(), 1e-300)
    P = U[:, keep] / np.sqrt(w[keep])
    lam = np.linalg.eigvalsh(P.T @ Hm @ P) if keep.sum() else np.zeros(0)
    return np.sort(lam), int((~keep).sum())


# ======================================================================================================================
# 5. sectors, characters, generators
# ======================================================================================================================
SU4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'C': (0, 0, 1, 2), 'D': (1, 1, 2, 2)}   # exponents of w on the 4 (lepton = 3)
SU2 = {'I': (0, 0), 'w': (1, 2)}
SECTORS = [(a, b, c) for a in SU4 for b in SU2 for c in SU2]      # B^-1 merged with B (16 sectors)


def sname(s):
    return '%s-%s-%s' % s


def herm_basis(n):
    """Hermitian generators with Tr T^a T^b = delta/2 on the fundamental; each tagged (i, j) (off-diagonal) or None."""
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            m = np.zeros((n, n), complex); m[i, j] = m[j, i] = 0.5; out.append((m, (i, j)))
            m = np.zeros((n, n), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; out.append((m, (i, j)))
    for k in range(n - 1):
        d = np.zeros(n); d[:k + 1] = 1.0; d[k + 1] = -(k + 1)
        d = d / math.sqrt(2.0 * np.sum(d * d))
        out.append((np.diag(d).astype(complex), None))
    return out


GEN4 = herm_basis(4)
GEN2 = herm_basis(2)


def generators(sector):
    """the 21 generators with (group, matrix, twisted flag): su(4) 15, su(2)_L 3, su(2)_R 3."""
    e = SU4[sector[0]]
    fL = SU2[sector[1]]
    fR = SU2[sector[2]]
    out = []
    for T, ij in GEN4:
        tw = ij is not None and (e[ij[0]] - e[ij[1]]) % 3 != 0
        out.append(('4', T, tw))
    for T, ij in GEN2:
        tw = ij is not None and (fL[ij[0]] - fL[ij[1]]) % 3 != 0
        out.append(('L', T, tw))
    for T, ij in GEN2:
        tw = ij is not None and (fR[ij[0]] - fR[ij[1]]) % 3 != 0
        out.append(('R', T, tw))
    return out


def xr_twisted_coords(sector):
    """X_R component (I, a) carries w^(e_I + fR_a) in the model's convention X -> D4 X D_R^T (tss_common gauge_vectors)."""
    e = SU4[sector[0]]
    fR = SU2[sector[2]]
    tw = np.zeros(16, bool)
    for I in range(4):
        for a in range(2):
            t = (e[I] + fR[a]) % 3 != 0
            tw[2 * (2 * I + a)] = t
            tw[2 * (2 * I + a) + 1] = t
    return tw


def xl_twist_count(sector):
    """X_L (4,2,1): number of twisted complex components (characters +-e_I + fL_a give the same count)."""
    e = SU4[sector[0]]
    fL = SU2[sector[1]]
    return sum(1 for I in range(4) for a in range(2) if (e[I] + fL[a]) % 3 != 0)


def bidoublet_twist_count(sector):
    fL = SU2[sector[1]]
    fR = SU2[sector[2]]
    return sum(1 for a in range(2) for b in range(2) if (fL[a] + fR[b]) % 3 != 0)


def arena_rank(sector):
    """maximal rank of X_R supported on the untwisted components (bipartite matching on rows x columns)."""
    tw = xr_twisted_coords(sector)
    ok = [[not tw[2 * (2 * I + a)] for a in range(2)] for I in range(4)]
    best = 0
    for I1 in range(4):
        for a1 in range(2):
            if ok[I1][a1]:
                best = max(best, 1)
                for I2 in range(4):
                    if I2 != I1 and ok[I2][1 - a1]:
                        best = 2
    return best, ok


def vacuum_points(sector, nsample=0, seed=0):
    """representative minima of V on the arena: entries 1 (H singular values mu^2 = 1 = c2/(2 c4)); for rank two also
    random points of the degenerate set (polar part of a random arena matrix)."""
    r, ok = arena_rank(sector)
    pts = []
    if r == 0:
        pts.append(np.zeros((4, 2), complex))
        return r, pts
    if r == 1:
        for I in range(4):
            for a in range(2):
                if ok[I][a]:
                    X = np.zeros((4, 2), complex); X[I, a] = 1.0
                    pts.append(X)
                    return r, pts
    # rank two: every coordinate matching of size two (distinct up to relabelling), plus random polar points
    seen = set()
    for I1 in range(4):
        for a1 in range(2):
            if not ok[I1][a1]:
                continue
            for I2 in range(4):
                if I2 != I1 and ok[I2][1 - a1]:
                    key = tuple(sorted([(I1, a1), (I2, 1 - a1)]))
                    if key in seen:
                        continue
                    seen.add(key)
                    X = np.zeros((4, 2), complex); X[I1, a1] = 1.0; X[I2, 1 - a1] = 1.0
                    pts.append(X)
    rng = np.random.default_rng(seed)
    mask = np.array([[ok[I][a] for a in range(2)] for I in range(4)])
    for _ in range(nsample):
        Z = (rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))) * mask
        U, s, Vh = np.linalg.svd(Z, full_matrices=False)
        X = U @ Vh
        pts.append(X * mask)
    return r, pts


# ======================================================================================================================
# 6. the spectrum at a sector vacuum
# ======================================================================================================================
def gauge_vec(group, T, X0):
    if group == '4':
        return X_to_xvec(1j * T @ X0)
    if group == 'R':
        return X_to_xvec(1j * X0 @ T.T)
    return np.zeros(16)


def sector_raw(sector, X0):
    """the coupling-independent pieces at X0: Gab = G(T_a X0, T_b X0) over the 21 generators, their groups and twist
    flags, and the X-block generalized spectra by character (None at the tip)."""
    x0 = X_to_xvec(X0)
    gens = generators(sector)
    vecs = [gauge_vec(gp, T, X0) for gp, T, tw in gens]
    n = len(gens)
    Gab = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            if np.any(vecs[i]) and np.any(vecs[j]):
                Gab[i, j] = Gab[j, i] = G_of(x0, vecs[i], vecs[j])
    groups = [gp for gp, T, tw in gens]
    twg = np.array([tw for gp, T, tw in gens])
    if np.allclose(X0, 0):
        return dict(Gab=Gab, groups=groups, twg=twg, xspec=None)
    twx = xr_twisted_coords(sector)
    E = np.eye(16)
    g, Hm = grad_hess(Vcone, x0, [E[i] for i in range(16)])
    Gm = metric_cone(x0)
    xspec = {}
    for flag in (False, True):
        idx = np.where(twx == flag)[0]
        if len(idx):
            xspec[flag] = gen_eig_full(Hm[np.ix_(idx, idx)], Gm[np.ix_(idx, idx)])[0]
    return dict(Gab=Gab, groups=groups, twg=twg, xspec=xspec, grad=float(np.max(np.abs(g))))


def assemble_modes(raw, gR, g4, rho, tol=1e-9):
    """modes from the raw pieces (as sector_spectrum): gauge 'V', Goldstones 'G', physical X_R 'X'."""
    coup = {'4': g4, 'L': gR, 'R': gR}
    cvec = np.array([coup[gp] for gp in raw['groups']])
    M2 = rho * np.outer(cvec, cvec) * raw['Gab'] / gR ** 2
    twg = raw['twg']
    modes = []
    nbroken = {False: 0, True: 0}
    for flag in (False, True):
        idx = np.where(twg == flag)[0]
        if len(idx) == 0:
            continue
        for m2 in np.linalg.eigvalsh(M2[np.ix_(idx, idx)]):
            m2 = float(m2)
            modes.append(dict(kind='V', tw=flag, m2=m2 if m2 > tol else 0.0))
            if m2 > tol:
                modes.append(dict(kind='G', tw=flag, m2=m2))
                nbroken[flag] += 1
    if raw['xspec'] is None:
        return modes
    for flag, lam in raw['xspec'].items():
        lam = list(lam)
        zeros = [i for i, v in enumerate(lam) if abs(v) < 1e-7]
        if len(zeros) < nbroken[flag]:
            raise AssertionError('fewer zero modes than broken generators')
        for i in sorted(zeros[:nbroken[flag]], reverse=True):
            lam.pop(i)
        for v in lam:
            modes.append(dict(kind='X', tw=flag, m2=0.0 if abs(v) < 1e-7 else float(v)))
    return modes


def sector_spectrum(sector, X0, gR=1.0, g4=1.0, rho=1.0, tol=1e-9):
    """modes at the vacuum X0 of sector: list of dicts {kind, tw, m2 (units M_eff^2)}.
    kind 'V' = one gauge generator (2 scalar towers + A_y), 'G' = its Goldstone (scalar), 'X' = physical X_R mode
    (scalar).  Gauge masses M^2 = rho (g_a g_b/g_R^2) G(T_a X0, T_b X0) in units M_eff^2 (G normalised: W_R at D5 = 1).
    Returns also diagnostics.  X_L and the bidoublet are added by the caller (counts only)."""
    x0 = X_to_xvec(X0)
    gens = generators(sector)
    coup = {'4': g4, 'L': gR, 'R': gR}
    vecs = [gauge_vec(gp, T, X0) for gp, T, tw in gens]
    n = len(gens)
    Gab = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            if np.any(vecs[i]) and np.any(vecs[j]):
                Gab[i, j] = Gab[j, i] = G_of(x0, vecs[i], vecs[j])
    cvec = np.array([coup[gp] for gp, T, tw in gens])
    M2 = rho * np.outer(cvec, cvec) * Gab / gR ** 2
    twg = np.array([tw for gp, T, tw in gens])
    modes = []
    diag = {}
    off = np.max(np.abs(M2[np.ix_(twg, ~twg)])) if twg.any() and (~twg).any() else 0.0
    diag['gauge_mix_offblock'] = float(off)
    nbroken = {False: 0, True: 0}
    for flag in (False, True):
        idx = np.where(twg == flag)[0]
        if len(idx) == 0:
            continue
        ev = np.linalg.eigvalsh(M2[np.ix_(idx, idx)])
        for m2 in ev:
            m2 = max(float(m2), 0.0) if m2 > -1e-9 else float(m2)
            modes.append(dict(kind='V', tw=flag, m2=m2 if m2 > tol else 0.0))
            if m2 > tol:
                modes.append(dict(kind='G', tw=flag, m2=m2))
                nbroken[flag] += 1
    # X_R block
    twx = xr_twisted_coords(sector)
    diag['xr_tw'] = int(twx.sum())
    if np.allclose(X0, 0):
        diag['tip'] = True
        diag['nbroken'] = nbroken
        return modes, diag
    diag['tip'] = False
    E = np.eye(16)
    g, Hm = grad_hess(Vcone, x0, [E[i] for i in range(16)])
    Gm = metric_cone(x0)
    diag['grad'] = float(np.max(np.abs(g)))
    diag['V'] = float(Vcone(x0))
    diag['hess_mix'] = float(np.max(np.abs(Hm[np.ix_(twx, ~twx)]))) if twx.any() and (~twx).any() else 0.0
    diag['G_mix'] = float(np.max(np.abs(Gm[np.ix_(twx, ~twx)]))) if twx.any() and (~twx).any() else 0.0
    allx = []
    diag['xspec'] = {}
    for flag in (False, True):
        idx = np.where(twx == flag)[0]
        if len(idx) == 0:
            continue
        lam, nnull = gen_eig_full(Hm[np.ix_(idx, idx)], Gm[np.ix_(idx, idx)])
        diag['xspec'][flag] = (lam.copy(), nnull)
        lam = list(lam)
        # remove one zero per broken generator of this character (the Goldstones)
        nz = nbroken[flag]
        zeros = [i for i, v in enumerate(lam) if abs(v) < 1e-7]
        if len(zeros) < nz:
            raise AssertionError('fewer zero modes (%d) than broken generators (%d) in %s, tw=%s'
                                 % (len(zeros), nz, sname(sector), flag))
        for i in sorted(zeros[:nz], reverse=True):
            lam.pop(i)
        for v in lam:
            v = 0.0 if abs(v) < 1e-7 else float(v)
            modes.append(dict(kind='X', tw=flag, m2=v))
            allx.append(v)
    diag['nbroken'] = nbroken
    diag['nmoduli'] = sum(1 for m in modes if m['kind'] == 'X' and m['m2'] == 0.0)
    return modes, diag


# ======================================================================================================================
# 7. the sector energy
# ======================================================================================================================
def mode_energy(kind, tw, m2, sig):
    """one-loop energy of one mode (units M_eff^4) at sigma: a = m2 R^2 = 3 m2/(2 sigma); (2 sigma/3)^2 E-hat."""
    a = 3.0 * m2 / (2.0 * sig)
    k = 1 if tw else 0
    pref = (2.0 * sig / 3.0) ** 2
    if kind == 'V':
        return pref * (2.0 * Ecached('S', k, a) + Ecached('AY', k, a))
    return pref * Ecached('S', k, a)


def sector_energy(sector, modes, rank, sig, rho, gR, orient=+1, kappaL=1.0, tip='T1', bidoublet=False,
                  xl_vev_scaling='portal', return_parts=False, phi_k=0.0):
    """E(s) = V_tree + orient * V_1loop, units M_eff^4.
    V_tree = -(rho/gR^2) rank^2.  X_L: 16 real, twisted count from xl_twist_count, mass^2 = kappaL w^2/2 with
    w^2 = (2/gR)^2 M_WR^2 at D5 (Test BAU-L: m_chi^2 = kappa_L w_d^2/2, w_d = 2 m_R/g_R), scaled by |X_R|^2 relative to
    D5 ('portal': the spread vacuum has twice the |X_R|^2 of D5; rank zero: none).
    bidoublet (8 real): massless, or (post-referee F6, a stand-in for its condensate-dependent masses) with
    m^2 = phi_k * rank * 2 rho/gR^2 (a portal-like scaling; the spectral potential's 8 c4 tr(K HH^dag) is not computed)."""
    tree = -(rho / gR ** 2) * rank * rank
    loop = 0.0
    parts = {'gauge': 0.0, 'gold': 0.0, 'xr': 0.0, 'xl': 0.0, 'phi': 0.0}
    for m in modes:
        e = mode_energy(m['kind'], m['tw'], m['m2'], sig)
        loop += e
        parts['gauge' if m['kind'] == 'V' else ('gold' if m['kind'] == 'G' else 'xr')] += e
    if rank == 0 and tip == 'T1':
        tw = int(xr_twisted_coords(sector).sum())          # real coordinates
        e = tw * mode_energy('X', True, 0.0, sig) + (16 - tw) * mode_energy('X', False, 0.0, sig)
        loop += e
        parts['xr'] += e
    # X_L
    mWR2 = rho                                             # M_WR^2 / M_eff^2 at D5
    w2_d5 = 4.0 * mWR2 / gR ** 2
    vscale = {0: 0.0, 1: 1.0, 2: 2.0}[rank] if xl_vev_scaling == 'portal' else (1.0 if rank > 0 else 0.0)
    mL2 = kappaL * w2_d5 / 2.0 * vscale
    ntw = 2 * xl_twist_count(sector)                       # real
    e = ntw * mode_energy('X', True, mL2, sig) + (16 - ntw) * mode_energy('X', False, mL2, sig)
    loop += e
    parts['xl'] = e
    if bidoublet:
        ntw = 2 * bidoublet_twist_count(sector)
        mphi2 = phi_k * rank * 2.0 * rho / gR ** 2
        e = ntw * mode_energy('X', True, mphi2, sig) + (8 - ntw) * mode_energy('X', False, mphi2, sig)
        loop += e
        parts['phi'] = e
    tot = tree + orient * loop
    if return_parts:
        return tot, tree, loop, parts
    return tot
