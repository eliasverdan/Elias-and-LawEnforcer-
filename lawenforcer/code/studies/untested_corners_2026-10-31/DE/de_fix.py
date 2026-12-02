"""de_fix.py -- Test DE, after the registered run (31 Oct 2026). Two additions, both reported as deviations in REPORT.txt.

D1 (DE-3 corrected). The registered DE-3 check fitted log P(eps) against log eps on an eps grid that turned out to be
   pre-asymptotic (P up to 0.25), so the n = 4 fit failed its tolerance. Here the exponent is checked exactly instead:
   with the density prod|x_i - x_j| exp(-sum x) (verified in DE-1), substituting x_j = eps x_1 y_j (j >= 2) gives
       P(eps) = n eps^k Gamma(k+n) E[ prod_j (1 - eps y_j) prod_{i<j} |y_i - y_j| exp(-eps x1 sum_j y_j) ] / Z,
   k = n(n-1)/2, x1 ~ Gamma(k+n), y ~ U[0,1]^{n-1}, and Z the Selberg integral
       Z = prod_{j=0}^{n-1} Gamma(1 + j/2) Gamma(1 + (j+1)/2) / Gamma(3/2).
   (a) the formula reproduces the direct-sampling P(eps) at the registered eps values (validates it);
   (b) P(eps)/eps^k tends to a finite positive constant as eps -> 0 (the exponent is exactly k).
D2 (supplementary, not registered). DE-4 found eta_ens of order one because the bidoublet condenses at the Majorana
   scale in this finite model (no hierarchy). The same integral is run here for the Li comparison, S8 against D5,
   with phi integrated out, including the H-only part, and also classically (min over phi).
Run:  python de_fix.py   (writes de_fix_output.txt)
"""
import itertools
import math
import os

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, 'de_fix_output.txt'), 'w', encoding='utf-8')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')
    OUT.flush()


rng = np.random.default_rng(31011)


def gaussian_sym(n, size, rng):
    A = (rng.normal(size=(size, n, n)) + 1j * rng.normal(size=(size, n, n)))
    H = np.triu(A, 1) * 0.5
    H = H + np.transpose(H, (0, 2, 1))
    d = (rng.normal(size=(size, n)) + 1j * rng.normal(size=(size, n))) * np.sqrt(0.5)
    return H + np.einsum('ni,ij->nij', d, np.eye(n))


# ============================================================== D1
say('=== D1  DE-3 corrected: exact scaling formula for P(x_(2) <= eps x_(1)), validated, then eps -> 0')
for n, size, epss in [(2, 400000, [0.02, 0.05, 0.1]), (3, 1000000, [0.05, 0.1, 0.2]), (4, 2000000, [0.15, 0.25, 0.35])]:
    k = n * (n - 1) // 2
    Z = np.prod([math.gamma(1 + j / 2) * math.gamma(1 + (j + 1) / 2) / math.gamma(1.5) for j in range(n)])
    # direct sampling (same procedure as the registered DE-3, fresh seed)
    cnt = np.zeros(len(epss))
    tot = 0
    for chunk in range(size // 200000):
        xn = np.sort(np.linalg.svd(gaussian_sym(n, 200000, rng), compute_uv=False) ** 2, axis=1)
        ratio = xn[:, -2] / xn[:, -1]
        cnt += np.array([(ratio <= e).sum() for e in epss])
        tot += len(ratio)
    Pd = cnt / tot
    se_d = np.sqrt(Pd * (1 - Pd) / tot)
    # the formula by Monte Carlo
    NS = 2000000
    x1 = rng.gamma(k + n, size=NS)
    y = rng.uniform(size=(NS, n - 1))
    vd = np.ones(NS)
    for i, j in itertools.combinations(range(n - 1), 2):
        vd *= np.abs(y[:, i] - y[:, j])

    def P_formula(eps):
        g = np.prod(1 - eps * y, axis=1) * vd * np.exp(-eps * x1 * y.sum(1))
        return n * eps ** k * math.gamma(k + n) * g.mean() / Z, n * eps ** k * math.gamma(k + n) * g.std() / Z / np.sqrt(NS)

    Pf = [P_formula(e) for e in epss]
    zs = [abs(Pd[i] - Pf[i][0]) / np.hypot(se_d[i], Pf[i][1]) for i in range(len(epss))]
    small = [1e-1, 1e-2, 1e-3, 1e-4]
    ratios = [P_formula(e)[0] / e ** k for e in small]
    limit = n * math.gamma(k + n) * vd.mean() / Z
    say(f'  n = {n} (k = {k}): direct P = {", ".join(f"{p:.4e}" for p in Pd)}; formula = '
        f'{", ".join(f"{p[0]:.4e}" for p in Pf)}  (|z| max {max(zs):.2f})')
    say(f'          P(eps)/eps^k at eps = {small}: {", ".join(f"{r:.5g}" for r in ratios)};  eps -> 0 limit '
        f'{limit:.5g} (finite, positive: exponent exactly {k})')
say('  For n = 8 the same substitution gives exponent k = 8*7/2 = 28.')

# ============================================================== D2 (supplementary)
say('\n=== D2  supplementary: Li comparison S8 vs D5 in the restricted-span ensemble (phi integrated), W1 g = -1')
I2 = np.eye(2, dtype=complex)
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def kr(*ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def close(a, b, tol=1e-9):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))) < tol


def real_structures(G):
    n_, dim, found = len(G), G[0].shape[0], {}
    for eta in (+1, -1):
        for r in range(n_ + 1):
            for T in itertools.combinations(range(n_), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ G[a]
                Ci = np.linalg.inv(C)
                if all(close(C @ np.conj(G[a]) @ Ci, eta * G[a]) for a in range(n_)):
                    found[eta] = (T, C)
                    break
            if eta in found:
                break
    return found


g6 = [kr(s1, I2, I2), kr(s2, I2, I2), kr(s3, s1, I2), kr(s3, s2, I2), kr(s3, s3, s1), kr(s3, s3, s2)]
chi6 = 1j * g6[0] @ g6[1] @ g6[2] @ g6[3] @ g6[4] @ g6[5]
g4 = [1j * kr(s1, I2), 1j * kr(s2, I2), 1j * kr(s3, s1), 1j * kr(s3, s2)]
chi4 = g4[0] @ g4[1] @ g4[2] @ g4[3]
I8, I4, N = np.eye(8), np.eye(4), 32
Gam = [np.kron(g, I4) for g in g6] + [np.kron(chi6, g) for g in g4]
T_C, C = real_structures(Gam)[+1]
Ci = np.linalg.inv(C)
Jop = lambda X: C @ np.conj(X) @ Ci
Jv = lambda v: C @ np.conj(v)


def basis_in(P):
    vs = []
    for i in np.where(np.abs(np.diag(P)) > 0.5)[0]:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = basis_in((I8 + chi6) / 2)
e2R = basis_in((I4 - chi4) / 2)
e2L = basis_in((I4 + chi4) / 2)
rb = [np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2)]
MAJ_B = np.array([[np.outer(Jv(rb[a]), rb[b].conj()) for b in range(8)] for a in range(8)])
Dmaj = lambda H: (lambda M: M + M.conj().T)(np.einsum('ab,abij->ij', H, MAJ_B))


def dirac_complex(phi):
    Y = np.zeros((N, N), complex)
    for I in range(4):
        for s_ in range(2):
            for t_ in range(2):
                Y += phi[s_, t_] * np.outer(np.kron(e4[I], e2L[s_]), np.kron(e4[I], e2R[t_]).conj())
    Z_ = Y + Y.conj().T
    return (Z_ + Jop(Z_)) / 2


PH_B = []
for s_ in range(2):
    for t_ in range(2):
        for part in (1.0, 1j):
            ph = np.zeros((2, 2), complex)
            ph[s_, t_] = part
            PH_B.append(dirac_complex(ph))
PH_B = np.array(PH_B)
g_ = -1.0
s_star = np.sqrt(-g_ / 2)


def vec(I, t):
    v = np.zeros(8, complex)
    v[2 * I + t] = 1.0
    return v


H_D5 = np.outer(vec(3, 0), vec(3, 0))
H_S8 = np.eye(8) / np.sqrt(8)
w_E = (vec(3, 0) + vec(0, 1)) / np.sqrt(2)
H_E = np.outer(w_E, w_E)


def S_of(phis, DH):
    D = np.einsum('ni,ijk->njk', phis, PH_B) + DH[None]
    D2 = D @ D
    return g_ * np.real(np.einsum('njj->n', D2)) + np.real(np.einsum('njk,njk->n', D2, D2.conj()))


N_DIR = 40000
dirs = np.random.default_rng(31101).normal(size=(N_DIR, 8))
dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)


def logR_of(H, beta, s):
    DH = Dmaj(s * H)
    S0 = S_of(np.zeros((1, 8)), DH)[0]
    A2, A4 = [], []
    for k_ in range(0, N_DIR, 5000):
        d = dirs[k_:k_ + 5000]
        S1 = S_of(d, DH) - S0
        S2 = S_of(2 * d, DH) - S0
        A2.append((16 * S1 - S2) / 12)
        A4.append((S2 - 4 * S1) / 12)
    A2, A4 = np.concatenate(A2), np.concatenate(A4)
    ustar = np.maximum(-A2 / (2 * A4), 0)
    umax = float(np.max(ustar + 12 / np.sqrt(beta * A4)) + 1.0)
    u = np.linspace(0, umax, 6001)[None, :]
    lg = 3 * np.log(u + 1e-300) - beta * (A2[:, None] * u + A4[:, None] * u ** 2)
    m = lg.max(1, keepdims=True)
    ex = np.exp(lg - m)
    du = u[0, 1] - u[0, 0]
    return S0, m[:, 0] + np.log(du * (ex.sum(1) - 0.5 * (ex[:, 0] + ex[:, -1]))) + np.log(0.5)


def lme(a):
    mm = a.max()
    return mm + np.log(np.mean(np.exp(a - mm)))


def classical_min(H, s, starts=24):
    DH = Dmaj(s * H)
    f = lambda p: S_of(p[None, :], DH)[0]
    rr = np.random.default_rng(31012)
    best = f(np.zeros(8))
    for _ in range(starts):
        res = minimize(f, rr.normal(size=8) * 0.6, method='BFGS')
        best = min(best, res.fun)
    return best


say(f'  {"s/s*":>5s} | {"Li gap at phi=0 (S8-D5)":>24s} | {"classical min_phi (S8-D5)":>26s} | '
    f'{"W(S8)-W(D5) beta=1, 10, 100":>34s}')
for sf in [0.1, 0.2, 0.35, 0.5, 1.0, 2.0]:
    s = sf * s_star
    gap0 = S_of(np.zeros((1, 8)), Dmaj(s * H_S8))[0] - S_of(np.zeros((1, 8)), Dmaj(s * H_D5))[0]
    cl = classical_min(H_S8, s) - classical_min(H_D5, s)
    ws = []
    for beta in [1.0, 10.0, 100.0]:
        S0a, la = logR_of(H_S8, beta, s)
        S0b, lb = logR_of(H_D5, beta, s)
        ws.append((S0a - lme(la) / beta) - (S0b - lme(lb) / beta))
    say(f'  {sf:5.2f} | {gap0:+24.6f} | {cl:+26.6f} | {"  ".join(f"{w:+.6f}" for w in ws):>34s}')
say('  positive = D5 (rank one) lower. Reading: see REPORT.txt, deviation D2.')
OUT.close()
