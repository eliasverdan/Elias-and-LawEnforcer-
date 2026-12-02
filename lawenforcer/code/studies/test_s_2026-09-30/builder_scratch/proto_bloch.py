"""Prototype: kinetic and quartic coefficients of Tr f(D^2) for D = -i gamma.d + gamma5 sigma(x), sigma = eps cos(k x1),
by exact Bloch diagonalisation (no heat kernel, no Dyson series). D^2 = p_perp^2 + [-d1^2 + sigma^2 + i g1 g5 sigma'],
i g1 g5 has eigenvalues +-1 (each twice): Tr_spin f(D^2) = 2 sum_+- f(p_perp^2 + H_+-), H_+- = -d^2 + sigma^2 +- sigma'."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np

PI = math.pi
C43 = (4 * PI) ** -1.5


def g_exp(lam):          # f(v) = e^{-v}: int d^3p/(2pi)^3 f(p^2 + lam)
    return C43 * np.exp(-lam)


def g_lin(lam):          # f(v) = (1 + v) e^{-v}
    return C43 * np.exp(-lam) * (lam + 2.5)


def trace_1d(eps, k, g, sign, nq=48, pmax=7.5):
    N = int(math.ceil(pmax / k)) + 6
    n = np.arange(-N, N + 1)
    tot = 0.0
    qs = (np.arange(nq) + 0.5) / nq * k - k / 2          # midpoint (periodic trapezoid) on the Brillouin zone
    off1 = sign * 1j * eps * k / 2
    for q in qs:
        H = np.diag((q + n * k) ** 2 + eps * eps / 2).astype(complex)
        idx = np.arange(len(n) - 1)
        H[idx + 1, idx] += off1                            # e^{ikx}: n -> n+1, coefficient +- i eps k/2
        H[idx, idx + 1] += np.conj(off1)
        idx2 = np.arange(len(n) - 2)
        H[idx2 + 2, idx2] += eps * eps / 4
        H[idx2, idx2 + 2] += eps * eps / 4
        lam = np.linalg.eigvalsh(H)
        tot += np.sum(g(lam))
    return tot * (k / nq) / (2 * PI)


def dT(eps, k, g):
    t = 0.0
    for s in (+1, -1):
        t += 2 * (trace_1d(eps, k, g, s) - trace_1d(0.0, k, g, s))
    return t


for name, g, f0, f2 in (('exp', g_exp, 1.0, 1.0), ('lin', g_lin, 1.0, 2.0)):
    ks = [0.05, 0.1, 0.15, 0.2, 0.25]
    e1, e2 = 0.01, 0.02
    rows = []
    for k in ks:
        a1 = dT(e1, k, g) / e1 ** 2
        a2 = dT(e2, k, g) / e2 ** 2
        eps2coef = (4 * a1 - a2) / 3                       # Richardson: remove the eps^2 (quartic) term
        eps4coef = (a2 - a1) / (e2 ** 2 - e1 ** 2)
        rows.append((k, eps2coef, eps4coef))
    K = np.array([r[0] for r in rows]); Y = np.array([r[1] for r in rows]); Z = np.array([r[2] for r in rows])
    c = np.polynomial.polynomial.polyfit(K ** 2, Y, 3)
    d = np.polynomial.polynomial.polyfit(K ** 2, Z, 2)
    A, B = c[0], c[1]
    D = d[0]
    print('%s: A = %.10f (pred %.10f)  B = %.10f (pred %.10f)  D = %.10f (pred %.10f)' % (
        name, A, -f2 / (8 * PI ** 2), B, f0 / (16 * PI ** 2), D, f0 / (8 * PI ** 2) * 3 / 8))
    ckin = B / 0.5
    cq = D / (3 / 8)
    print('    kinetic coefficient %.10f ; quartic coefficient %.10f ; ratio %.10f ; chat4 = cq/(2 ckin) = %.10f' % (
        ckin, cq, ckin / cq, cq / (2 * ckin)))
