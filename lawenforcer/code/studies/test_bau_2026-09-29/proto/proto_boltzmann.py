"""Derivation-stage prototype for Test BAU: flavoured Boltzmann stage solver, CP asymmetries (CRV type I + type-II
vertex in the EFT limit), and the literature benchmark tau_A of Di Bari & Hu (arXiv:2507.06144, Table 1).
Controls only: no card of Test BAU is evaluated here.

Conventions (Di Bari): eps_{i alpha} = (Gammabar - Gamma)/(Gamma + Gammabar) (positive = B-L excess);
mhat = m_D M^{-1} m_D^T = U D_m U^T (overall sign dropped); h = m_D'/v in the heavy mass basis, v = 174 GeV;
K_{i alpha} = |m_D' alpha i|^2 / (M_i m_*), m_* = 1.08e-3 eV; eta_B = 0.96e-2 N_{B-L}.
"""
import sys
import math
import pathlib
import time

HERE = pathlib.Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / 'scripts' / '_deps'))
sys.path.insert(0, str(HERE.parent))
import numpy as np  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402
from scipy.special import kv, kve  # noqa: E402
from proto_reconstruction import takagi  # noqa: E402

V_EW = 174.0
M_STAR = 1.08e-12          # GeV
ETA_CONV = 0.96e-2
PI = math.pi


# ---------------------------------------------------------------------------------------------------- PMNS / V_L
def pdg(t12, t13, t23, delta):
    s12, c12, s13, c13, s23, c23 = math.sin(t12), math.cos(t12), math.sin(t13), math.cos(t13), math.sin(t23), math.cos(t23)
    e = np.exp(-1j * delta)
    return np.array([[c12 * c13, s12 * c13, s13 * e],
                     [-s12 * c23 - c12 * s23 * s13 / e, c12 * c23 - s12 * s23 * s13 / e, s23 * c13],
                     [s12 * s23 - c12 * c23 * s13 / e, -c12 * s23 - s12 * c23 * s13 / e, c23 * c13]])


def with_phases(U, rho, sigma):
    return U @ np.diag([np.exp(1j * rho), 1.0, np.exp(1j * sigma)])


# ---------------------------------------------------------------------------------------------------- CP asymmetries
def xi(x):
    """xi(x) = (2/3) x [(1+x) ln((1+x)/x) - (2-x)/(1-x)], numerically stable for large x (series) and x != 1."""
    x = float(x)
    if x > 1e4:
        return 1.0 + 5.0 / (9 * x) + 13.0 / (18 * x * x)
    return (2.0 / 3.0) * x * ((1 + x) * math.log1p(1.0 / x) - (2 - x) / (1 - x))


def eps_typeI(h, M):
    """Full one-loop CRV flavoured asymmetries, Di Bari sign (1012.2343 eq. 19): eps[i, alpha]."""
    hh = h.conj().T @ h
    n = len(M)
    eps = np.zeros((n, 3))
    for i in range(n):
        for j in range(n):
            if j == i:
                continue
            x = (M[j] / M[i]) ** 2
            t1 = np.imag(h[:, i].conj() * h[:, j] * hh[i, j]) * xi(x) / math.sqrt(x)
            t2 = np.imag(h[:, i].conj() * h[:, j] * hh[j, i]) * (2.0 / 3.0) / (x - 1.0)
            eps[i] += t1 + t2
        eps[i] *= 3.0 / (16 * PI * hh[i, i].real)
    return eps


def eps_eft(h, M, mheavy):
    """EFT (hierarchical) asymmetry from a heavy contribution mheavy to mhat (Di Bari sign; Antusch-King form):
    eps[i, alpha] = 3 M_i / (16 pi v^2 (h^dag h)_ii) Im[h*_{alpha i} (mheavy h^*)_{alpha i}]."""
    hh = h.conj().T @ h
    eps = np.zeros((len(M), 3))
    for i in range(len(M)):
        eps[i] = 3 * M[i] / (16 * PI * V_EW ** 2 * hh[i, i].real) * np.imag(h[:, i].conj() * (mheavy @ h[:, i].conj()))
    return eps


# ---------------------------------------------------------------------------------------------------- Boltzmann stage
def stage(K, Ka, eps_a, z0=1e-4, initial='zero', zend=None):
    """One N stage in its own z = M/T: N_N' = -D (N_N - N_eq), N_a' = eps_a D (N_N - N_eq) - (K_a/K) W N_a.
    Returns final N_a (produced, starting from zero asymmetry) and the washout factor exp(-int (K_a/K) W dz) of a
    pre-existing asymmetry over the stage."""
    Ka = np.atleast_1d(np.asarray(Ka, float))
    eps_a = np.atleast_1d(np.asarray(eps_a, float))
    if zend is None:
        zend = max(60.0, 30.0 + 0.0 * K)

    def neq(z):
        return 0.5 * z * z * kv(2, z)

    def D(z):
        return K * z * kve(1, z) / kve(2, z)

    def W(z):
        return 0.25 * K * z ** 3 * kv(1, z)

    def rhs(z, y):
        nn = y[0]
        d = D(z) * (nn - neq(z))
        out = np.empty_like(y)
        out[0] = -d
        out[1:1 + len(Ka)] = eps_a * d - (Ka / K) * W(z) * y[1:1 + len(Ka)]
        out[1 + len(Ka):] = -(Ka / K) * W(z) * y[1 + len(Ka):]
        return out

    y0 = np.zeros(1 + 2 * len(Ka))
    y0[0] = 0.0 if initial == 'zero' else neq(z0)
    y0[1 + len(Ka):] = 1.0
    sol = solve_ivp(rhs, (z0, zend), y0, method='Radau', rtol=1e-9, atol=1e-14)
    yf = sol.y[:, -1]
    return yf[1:1 + len(Ka)], yf[1 + len(Ka):]


def kappa_fit_thermal(K):
    zB = 2 + 4 * K ** 0.13 * math.exp(-2.5 / K)
    return 2 / (zB * K) * (1 - math.exp(-K * zB / 2))


# ---------------------------------------------------------------------------------------------------- pipeline
def regime(M):
    return 'U' if M > 5e11 else ('2F' if M > 5e8 else '3F')


def lepto_N2N1(h, M, eps, initial='zero'):
    """Literature N2-dominated case (N2 production in its regime, N1 washout in 3F; N3 not produced):
    decoherent projection, no phantom terms."""
    K = np.abs(h) ** 2 * V_EW ** 2 / (M[None, :] * M_STAR)        # K[alpha, i]
    Ki = K.sum(axis=0)
    r2 = regime(M[1])
    if r2 == '2F':
        Kt, Kp = K[2, 1], K[0, 1] + K[1, 1]
        et, ep = eps[1, 2], eps[1, 0] + eps[1, 1]
        prod, _ = stage(Ki[1], [Kt, Kp], [et, ep], initial=initial)
        Nt, Np = prod
        pe, pm = K[0, 1] / Kp, K[1, 1] / Kp
        Na = np.array([pe * Np, pm * Np, Nt])
    elif r2 == '3F':
        prod, _ = stage(Ki[1], K[:, 1], eps[1], initial=initial)
        Na = prod
    else:
        prod, _ = stage(Ki[1], [Ki[1]], [eps[1].sum()], initial=initial)
        Na = prod[0] * K[:, 1] / Ki[1]
    # N1 washout, three flavours (the literature's exp(-3 pi K_1alpha / 8))
    _, wash = stage(Ki[0], K[:, 0], np.zeros(3), initial=initial)
    Nf = Na * wash
    return Nf.sum(), dict(K=K, Ki=Ki, Na=Na, wash=wash)


def benchmark_tauA(m1):
    t12, t13, t23, dl = [math.radians(a) for a in (33.44, 8.61, 43.12, -62.4)]
    U = with_phases(pdg(t12, t13, t23, dl), 0.31 * PI, 0.92 * PI)
    VL = with_phases(pdg(math.radians(9.46), math.radians(0.16), math.radians(0.0445), 1.59 * PI), 0.35 * PI, 0.49 * PI)
    msol, matm = 8.65e-12, 50.1e-12
    m = np.array([m1, math.sqrt(m1 ** 2 + msol ** 2), math.sqrt(m1 ** 2 + matm ** 2)])
    mhat = U @ np.diag(m) @ U.T
    D = np.array([1e-3, 5 * 0.4, 100.0])
    mD = VL.conj().T @ np.diag(D)
    Mmat = mD.T @ np.linalg.inv(mhat) @ mD
    sig, UM = takagi(Mmat)
    hprime = (mD @ UM.conj()) / V_EW
    eps = eps_typeI(hprime, sig)
    N, info = lepto_N2N1(hprime, sig, eps)
    return ETA_CONV * N, sig, eps, info


def main():
    print('(a) thermal-initial kappa: numerical stage vs the Blanchet-Di Bari fit (eq. 37 of 2507.06144)')
    for K in (0.1, 0.3, 1, 3, 10, 30, 100, 1000):
        k_num, _ = stage(K, [K], [1.0], initial='thermal')
        print('    K = %7.1f : numerical %.4e ; fit %.4e ; ratio %.3f' % (K, k_num[0], kappa_fit_thermal(K), k_num[0] / kappa_fit_thermal(K)))
    print('(b) zero-initial kappa and the washout integral int W dz = 3 pi K / 8')
    for K in (0.1, 1, 10, 100):
        k0, wash = stage(K, [K], [1.0], initial='zero')
        print('    K = %6.1f : kappa(zero) %.4e ; washout factor %.4e vs exp(-3 pi K/8) %.4e' % (K, k0[0], wash[0], math.exp(-3 * PI * K / 8)))
    print('(c) EFT form of the N3 loop vs full CRV at large M3/M2')
    rng = np.random.default_rng(1)
    h = (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))) * 0.01
    M = np.array([1e7, 1e10, 1e18])
    e_full = eps_typeI(h, M)
    m3 = V_EW ** 2 * np.outer(h[:, 2], h[:, 2]) / M[2]
    e_eft = eps_eft(h, M, m3)
    hh = h.conj().T @ h
    only3 = np.zeros((3, 3))
    i = 1
    x = (M[2] / M[1]) ** 2
    only3[i] = 3 / (16 * PI * hh[i, i].real) * (np.imag(h[:, i].conj() * h[:, 2] * hh[i, 2]) * xi(x) / math.sqrt(x)
                                                 + np.imag(h[:, i].conj() * h[:, 2] * hh[2, i]) * (2 / 3) / (x - 1))
    print('    N2, N3-loop: CRV %s ; EFT %s ; max rel diff %.2e' % (np.round(only3[1], 20), np.round(e_eft[1], 20),
                                                                  np.max(np.abs(only3[1] - e_eft[1])) / np.max(np.abs(only3[1]))))
    print('    conjugation check: eps(h*) = -eps(h): %.2e' % np.max(np.abs(eps_typeI(h.conj(), M) + e_full)))
    print('(d) benchmark tau_A (2507.06144 Table 1, alpha = (1,5,1), zero initial N2 abundance)')
    t0 = time.time()
    for m1 in (1.5e-12, 2.05e-12, 2.6e-12, 3.5e-12, 5.3e-12, 8e-12):
        eta, M, eps, info = benchmark_tauA(m1)
        print('    m1 = %.2f meV : eta_B = %+.3e (ratio %.2f) ; M = %s ; K2(e,mu,tau) = %s ; K1 = %s ; regime N2 %s'
              % (m1 * 1e12, eta, eta / 6.1e-10, np.array2string(M, precision=2), np.round(info['K'][:, 1], 2),
                 np.round(info['K'][:, 0], 2), regime(M[1])))
    print('    [%.1f s]' % (time.time() - t0))


if __name__ == '__main__':
    main()
