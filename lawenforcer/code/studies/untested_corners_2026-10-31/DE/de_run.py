"""de_run.py -- Test DE (door H17): finite Dirac ensembles on the strict-K2 linear arena (31 Oct 2026).

Frozen protocol: PROTOCOL.txt (sha256 in ../FREEZE.txt). Parts DE-1 .. DE-5. numpy only.
Conventions: the record's one-family finite space (copied from
notes/indefinite_trace_lemma_2026-10-28/working/itl_checks.py l.24-155 and l.466-476; not imported).
Run:  python de_run.py   (writes de_output.txt and de_results.json beside this file)
"""
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = open(os.path.join(HERE, 'de_output.txt'), 'w', encoding='utf-8')
RES = {}


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s)
    OUT.write(s + '\n')
    OUT.flush()


T0 = time.time()

# ============================================================== the record's finite space (itl_checks.py)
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
    n, dim, found = len(G), G[0].shape[0], {}
    for eta in (+1, -1):
        for r in range(n + 1):
            for T in itertools.combinations(range(n), r):
                C = np.eye(dim, dtype=complex)
                for a in T:
                    C = C @ G[a]
                Ci = np.linalg.inv(C)
                if all(close(C @ np.conj(G[a]) @ Ci, eta * G[a]) for a in range(n)):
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
chi_p = np.kron(chi6, I4)
chi_m = np.kron(I8, chi4)
gF = chi_p @ chi_m
T_C, C = real_structures(Gam)[+1]
Ci = np.linalg.inv(C)


def Jop(X):
    return C @ np.conj(X) @ Ci


def Jv(v):
    return C @ np.conj(v)


def basis_in(P):
    idx = np.where(np.abs(np.diag(P)) > 0.5)[0]
    vs = []
    for i in idx:
        v = np.zeros(P.shape[0], complex)
        v[i] = 1.0
        vs.append(v)
    return vs


e4 = [np.asarray(v) for v in basis_in((I8 + chi6) / 2)]
e2R = [np.asarray(v) for v in basis_in((I4 - chi4) / 2)]
e2L = [np.asarray(v) for v in basis_in((I4 + chi4) / 2)]
rb = [np.kron(e4[I], e2R[t]) for I in range(4) for t in range(2)]      # r_(I,t), index a = 2I + t
MAJ_B = np.array([[np.outer(Jv(rb[a]), rb[b].conj()) for b in range(8)] for a in range(8)])  # 8x8x32x32


def Dmaj(H):
    M = np.einsum('ab,abij->ij', H, MAJ_B)
    return M + M.conj().T


def dirac_complex(phi):
    """itl_checks.py l.469-476: colour-universal complex bidoublet phi (2x2), J-completed."""
    Y = np.zeros((N, N), complex)
    for I in range(4):
        for s_ in range(2):
            for t_ in range(2):
                Y += phi[s_, t_] * np.outer(np.kron(e4[I], e2L[s_]), np.kron(e4[I], e2R[t_]).conj())
    Z = Y + Y.conj().T
    return (Z + Jop(Z)) / 2


def dirac_full(Y8):
    """The full LR menu (1,2,2)+(15,2,2): an arbitrary 8x8 complex Y from R (r-basis) to L (l-basis), J-completed."""
    lb = [np.kron(e4[I], e2L[s]) for I in range(4) for s in range(2)]
    Y = sum(Y8[i, j] * np.outer(lb[i], rb[j].conj()) for i in range(8) for j in range(8))
    Z = Y + Y.conj().T
    return (Z + Jop(Z)) / 2


# reference points (index a = 2I + t; lepton I = 3, nu = t = 0: any product vector is in D5's PS orbit)
def vec(I, t):
    v = np.zeros(8, complex)
    v[2 * I + t] = 1.0
    return v


w_D5 = vec(3, 0)
w_E = (vec(3, 0) + vec(0, 1)) / np.sqrt(2)          # maximally entangled: orthonormal colours (3, 0), weak (0, 1)
H_D5 = np.outer(w_D5, w_D5)
H_E = np.outer(w_E, w_E)
H_S8 = np.eye(8) / np.sqrt(8)
ok_ref = (close(np.linalg.svd(H_D5, compute_uv=False), np.linalg.svd(H_E, compute_uv=False))
          and close(np.linalg.norm(H_D5), 1) and close(np.linalg.norm(H_S8), 1))
say('[setup] record module rebuilt; D5, E isospectral and unit norm:', ok_ref, f'(J = Gam{T_C})')

# ============================================================== DE-1: the measure
say('\n=== DE-1  Lebesgue measure on Sym^2(C^8) -> x = sigma^2 has density prod|x_i - x_j| (beta = 1, no x^a)')
rng = np.random.default_rng(31001)


def gaussian_sym(n, size, rng):
    """density proportional to exp(-tr H H^dag) on Sym^2(C^n): diag Re,Im ~ N(0,1/2), off-diag Re,Im ~ N(0,1/4)."""
    A = (rng.normal(size=(size, n, n)) + 1j * rng.normal(size=(size, n, n)))
    H = np.triu(A, 1) * 0.5
    H = H + np.transpose(H, (0, 2, 1))
    d = (rng.normal(size=(size, n)) + 1j * rng.normal(size=(size, n))) * np.sqrt(0.5)
    H = H + np.einsum('ni,ij->nij', d, np.eye(n))
    return H


def stats_x(x):
    s = x.sum(1)
    p = (x ** 2).sum(1) / s ** 2
    return np.array([s.mean(), x.min(1).mean(), x.max(1).mean(), p.mean()]), \
        np.array([s.std(), x.min(1).std(), x.max(1).std(), p.std()]) / np.sqrt(len(s))


Hs = gaussian_sym(8, 100000, rng)
xs_direct = np.linalg.svd(Hs, compute_uv=False) ** 2
m_dir, se_dir = stats_x(xs_direct)


def mcmc(logw, n_chains, n_sweeps, burn, rng, x0, vand=True, step0=0.5, n=8):
    """Metropolis on x in R_+^n, one coordinate at a time, all chains vectorised.
    log density = vand * sum_{i<j} log|x_i - x_j| + logw(x) (logw acts per coordinate, summed)."""
    x = x0.copy()
    step = np.full(n_chains, step0)
    acc_win = np.zeros(n_chains)
    samples = []
    for sweep in range(n_sweeps):
        for k in range(n):
            prop = x[:, k] + step * rng.normal(size=n_chains)
            prop = np.abs(prop)                                   # reflection at 0 (symmetric proposal)
            others = np.delete(x, k, axis=1)
            dl = logw(prop) - logw(x[:, k])
            if vand:
                dl += (np.log(np.abs(others - prop[:, None]) + 1e-300).sum(1)
                       - np.log(np.abs(others - x[:, k][:, None]) + 1e-300).sum(1))
            a = np.log(rng.uniform(size=n_chains)) < dl
            x[a, k] = prop[a]
            acc_win += a
        if sweep < burn and (sweep + 1) % 20 == 0:                # adapt during burn-in only
            rate = acc_win / (20 * n)
            step *= np.where(rate > 0.45, 1.3, np.where(rate < 0.25, 0.75, 1.0))
            acc_win[:] = 0
        if sweep >= burn and (sweep - burn) % 5 == 0:
            samples.append(x.copy())
    return np.concatenate(samples, 0), x


x0 = rng.exponential(4.5, size=(2000, 8))
xs_mc, _ = mcmc(lambda u: -u, 2000, 1400, 400, rng, x0, vand=True, step0=1.0)
m_mc, _ = stats_x(xs_mc)
# standard errors for the chain estimate: batch means over chains
chain_means = xs_mc.reshape(-1, 2000, 8)
sb = chain_means.sum(2)
pb = (chain_means ** 2).sum(2) / sb ** 2
se_mc = np.array([sb.mean(0).std(), chain_means.min(2).mean(0).std(), chain_means.max(2).mean(0).std(),
                  pb.mean(0).std()]) / np.sqrt(2000)
z = np.abs(m_dir - m_mc) / np.sqrt(se_dir ** 2 + se_mc ** 2)
names = ['sum x', 'min x', 'max x', 'p']
for i, nm in enumerate(names):
    say(f'  {nm:6s}: direct {m_dir[i]:.4f} +- {se_dir[i]:.4f}   chain {m_mc[i]:.4f} +- {se_mc[i]:.4f}   |z| = {z[i]:.2f}')
say(f'  exact mean of sum x = 72/2 = 36 (Gamma(36) by homogeneity: degree 28 + 8 dims)')
# alternative hypothesis control: with an extra factor prod x_k (a "beta=2-like" or x^1 law) the chain disagrees
xs_alt, _ = mcmc(lambda u: -u + np.log(u + 1e-300), 2000, 900, 300, rng, x0, vand=True, step0=1.0)
m_alt, _ = stats_x(xs_alt)
say(f'  control: with an extra factor prod x_k the chain gives sum x = {m_alt[0]:.3f} (expected 44), '
    f'min x = {m_alt[1]:.3f}: the direct sample rejects it')
DE1_ok = bool(np.all(z < 3.0) and abs(m_dir[0] - 36) < 3 * se_dir[0] and abs(m_alt[0] - 36) > 5)
RES['DE1'] = dict(direct=m_dir.tolist(), chain=m_mc.tolist(), z=z.tolist(), alt_sum=float(m_alt[0]), ok=DE1_ok)
say('  DE-1:', 'PASS' if DE1_ok else 'FAIL', f'({time.time() - T0:.0f} s)')

# ============================================================== DE-2: the shape distribution
say('\n=== DE-2  shape distribution under w = exp(-beta * 2 sum_k P(x_k)); with and without the Vandermonde')
BETAS = [0.1, 0.3, 1, 3, 10, 30, 100, 1000]
WEIGHTS = [('W1 g=-4', lambda u: -4 * u + u ** 2), ('W1 g=-2', lambda u: -2 * u + u ** 2),
           ('W1 g=-1', lambda u: -1 * u + u ** 2), ('W1 g=0', lambda u: u ** 2), ('W1 g=+1', lambda u: u + u ** 2),
           ('W2 eps=0.01', lambda u: np.exp(-u) + 0.01 * u ** 2), ('W2 eps=0.1', lambda u: np.exp(-u) + 0.1 * u ** 2)]


def indep_sample(P, beta, size, rng):
    """exact sampler of independent x >= 0 with density ~ exp(-2 beta P(x)), by inverse CDF on a fine grid."""
    # locate the support: where 2 beta (P(x) - min P) < 60
    xg = np.linspace(0, 1, 2001)
    hi = 1.0
    while True:
        xg = np.linspace(0, hi, 200001)
        lw = -2 * beta * P(xg)
        if lw[-1] - lw.max() < -60:
            break
        hi *= 2
    w = np.exp(lw - lw.max())
    cdf = np.cumsum(w)
    cdf /= cdf[-1]
    u = rng.uniform(size=size)
    return np.interp(u, cdf, xg)


def shape_obs(x):
    s = x.sum(1)
    p = (x ** 2).sum(1) / s ** 2
    r = x.max(1) / s
    return p, r


rows2 = []
say(f'  {"weight":12s} {"beta":>7s} | {"<p> vand":>9s} {"se":>7s} {"<p> indep":>9s} | {"P(r>.9)":>8s} {"P(r>.99)":>8s}'
    f' {"indep P(r>.9)":>13s} | classical fixed-norm min')
for wname, P in WEIGHTS:
    for beta in BETAS:
        logw = (lambda P_, b_: (lambda u: -2 * b_ * P_(u)))(P, beta)
        xi = np.stack([indep_sample(P, beta, 40000, rng) for _ in range(8)], 1)
        x0 = xi[:1000].copy() + 1e-3 * rng.uniform(size=(1000, 8))
        scale = max(np.median(np.abs(xi[:, 0] - np.median(xi[:, 0]))), 1e-3)
        xv, _ = mcmc(logw, 1000, 900, 300, rng, x0, vand=True, step0=scale)
        pv, rv = shape_obs(xv)
        pi_, ri_ = shape_obs(xi)
        cm = xv.reshape(-1, 1000, 8)
        pcm = ((cm ** 2).sum(2) / cm.sum(2) ** 2).mean(0)
        se = pcm.std() / np.sqrt(1000)
        row = dict(weight=wname, beta=beta, p_vand=float(pv.mean()), se_vand=float(se), p_indep=float(pi_.mean()),
                   Pr09=float((rv > 0.9).mean()), Pr099=float((rv > 0.99).mean()),
                   Pr09_indep=float((ri_ > 0.9).mean()))
        rows2.append(row)
        say(f'  {wname:12s} {beta:7.1f} | {row["p_vand"]:9.4f} {se:7.4f} {row["p_indep"]:9.4f} | {row["Pr09"]:8.4f} '
            f'{row["Pr099"]:8.4f} {row["Pr09_indep"]:13.4f} | S8 (P convex)')
    say(f'    ({time.time() - T0:.0f} s)')
li_quantum = any(r_['Pr09'] > 0.5 for r_ in rows2)
big = [r_ for r_ in rows2 if r_['beta'] >= 1]
unequal = all(r_['p_vand'] > r_['p_indep'] for r_ in big)
equal = all(r_['p_vand'] < r_['p_indep'] for r_ in big)
measure = 'REPULSION-UNEQUALISES' if unequal else ('REPULSION-EQUALISES' if equal else 'MIXED')
maxPr = max(r_['Pr09'] for r_ in rows2)
say(f'  LI-QUANTUM: {li_quantum} (largest P(r > 0.9) over the grid = {maxPr:.4g});  MEASURE: {measure}')
# convexity check of the classical claim: every P on the grid is convex on [0, inf)
ug = np.linspace(0, 50, 5001)
conv = all(np.all(np.diff(P(ug), 2) > -1e-12) for _, P in WEIGHTS)
say(f'  every weight convex on [0, 50] (so the classical fixed-norm minimum is S8 by Karamata): {conv}')
RES['DE2'] = dict(rows=rows2, li_quantum=li_quantum, measure=measure, maxPr09=maxPr, convex=conv)

# ============================================================== DE-3: the rank-one neighbourhood
say('\n=== DE-3  P(x_(2) <= eps x_(1)) ~ eps^{n(n-1)/2} for n x n complex symmetric (n = 8: 28)')
rows3 = []
for n, size, epss in [(2, 400000, [0.02, 0.05, 0.1]), (3, 1000000, [0.05, 0.1, 0.2]),
                      (4, 2000000, [0.15, 0.25, 0.35])]:
    cnt = np.zeros(len(epss))
    tot = 0
    for chunk in range(size // 200000):
        Hn = gaussian_sym(n, 200000, rng)
        xn = np.sort(np.linalg.svd(Hn, compute_uv=False) ** 2, axis=1)
        ratio = xn[:, -2] / xn[:, -1]
        cnt += np.array([(ratio <= e).sum() for e in epss])
        tot += len(ratio)
    Pe = cnt / tot
    slope = np.polyfit(np.log(epss), np.log(np.maximum(Pe, 1e-300)), 1)[0]
    rows3.append(dict(n=n, eps=epss, P=Pe.tolist(), counts=cnt.tolist(), slope=float(slope), expected=n * (n - 1) / 2))
    say(f'  n = {n}: P = {", ".join(f"{p:.3e}" for p in Pe)} at eps = {epss} (counts {cnt.astype(int).tolist()}); '
        f'fitted exponent {slope:.2f}, expected {n * (n - 1) // 2}')
DE3_ok = all(abs(r_['slope'] - r_['expected']) < 0.35 * r_['expected'] + 0.3 for r_ in rows3)
say('  DE-3:', 'PASS' if DE3_ok else 'FAIL', '-> for n = 8 the exponent is 7 + 21 = 28',
    f'({time.time() - T0:.0f} s)')
RES['DE3'] = dict(rows=rows3, ok=DE3_ok)

# ============================================================== DE-4: the restricted span (eta)
say('\n=== DE-4  ensemble over (H, phi), phi the colour-universal complex bidoublet; eta_ens = W(E) - W(D5)')
PH_B = []
for s_ in range(2):
    for t_ in range(2):
        for part in (1.0, 1j):
            ph = np.zeros((2, 2), complex)
            ph[s_, t_] = part
            PH_B.append(dirac_complex(ph))
PH_B = np.array(PH_B)                                        # 8 real directions, 8 x 32 x 32
lin_ok = close(dirac_complex(np.array([[0.3 + 0.2j, -0.1], [0.5j, 0.7]])),
               np.einsum('i,ijk->jk', np.array([0.3, 0.2, -0.1, 0, 0, 0.5, 0.7, 0]), PH_B))
herm_ok = all(close(B, B.conj().T) and close(B @ gF + gF @ B, 0 * B) and close(Jop(B), B) for B in PH_B)


def traces(phis, DH):
    """Tr D^2 and Tr D^4 for D = sum_i phi_i B_i + DH, batched over rows of phis."""
    D = np.einsum('ni,ijk->njk', phis, PH_B) + DH[None]
    D2 = D @ D
    t2 = np.real(np.einsum('njj->n', D2))
    t4 = np.real(np.einsum('njk,njk->n', D2, D2.conj()))
    return t2, t4


g_ = -1.0
# classical radial scale s*: minimise 2 sum P(x_k) over the D5 ray with phi = 0: S = 2(g s^2 + s^4) -> s*^2 = -g/2
s_star = np.sqrt(-g_ / 2)
say(f'  phi-blocks linear: {lin_ok}; Hermitian, odd, J-real: {herm_ok}; W1 with g = -1; s* = {s_star:.4f}')
# controls (i) phi = 0: isospectral; (ii) full LR menu: S(Y, H) = S(Y U, W H W^T) exactly
t2a, t4a = traces(np.zeros((1, 8)), Dmaj(s_star * H_D5))
t2b, t4b = traces(np.zeros((1, 8)), Dmaj(s_star * H_E))
ctrl1 = abs(t2a[0] - t2b[0]) + abs(t4a[0] - t4b[0])
rngc = np.random.default_rng(31002)
devs = []
for _ in range(5):
    Y8 = rngc.normal(size=(8, 8)) + 1j * rngc.normal(size=(8, 8))
    Hr = rngc.normal(size=(8, 8)) + 1j * rngc.normal(size=(8, 8))
    Hr = (Hr + Hr.T) / 2
    Zq = rngc.normal(size=(8, 8)) + 1j * rngc.normal(size=(8, 8))
    W, _ = np.linalg.qr(Zq)
    D1 = dirac_full(Y8) + Dmaj(Hr)
    # find the compensating rotation: H -> W H W^T acts on the r-basis as conj(W) (rc1 R4); compensate Y -> Y W^T
    D2_ = dirac_full(Y8 @ W.T) + Dmaj(W @ Hr @ W.T)
    e1 = np.sort(np.linalg.eigvalsh(D1))
    e2 = np.sort(np.linalg.eigvalsh(D2_))
    devs.append(float(np.max(np.abs(e1 - e2))))
ctrl2 = max(devs)
# and with the colour-universal block the same rotation does NOT compensate (up != down)
phi0 = np.array([[1.0, 0.0], [0.0, 0.3]])
D1 = dirac_complex(phi0) + Dmaj(Hr)
D2_ = dirac_complex(phi0) + Dmaj(W @ Hr @ W.T)
brk = float(np.max(np.abs(np.sort(np.linalg.eigvalsh(D1)) - np.sort(np.linalg.eigvalsh(D2_)))))
say(f'  control (i) phi = 0: |S(E) - S(D5)| = {ctrl1:.1e} (Fact 1);  control (ii) full LR menu: '
    f'spec D(Y W^T, W H W^T) = spec D(Y, H) to {ctrl2:.1e} (so Z(H) is exactly U(8)-invariant, eta_ens = 0); '
    f'colour-universal block: the same rotation moves the spectrum by {brk:.2f} (a U(8)-breaking carrier)')

# affinity in the weak marginal: S(phi, H) - S(phi, H') is linear in rho_B along the rank-one orbit (the theorem's premise)
phis_t = rngc.normal(size=(6, 8))
H_mix = lambda th: np.outer(np.cos(th) * vec(3, 0) + np.sin(th) * vec(0, 1), np.cos(th) * vec(3, 0) + np.sin(th) * vec(0, 1))
ths = np.linspace(0, np.pi / 4, 6)
vals = []
for th in ths:
    t2_, t4_ = traces(phis_t, Dmaj(s_star * H_mix(th)))
    vals.append(g_ * t2_ + t4_)
vals = np.array(vals)                                  # 6 angles x 6 phis
# weak-marginal purity along the path: p_B = cos^4 + sin^4 ; affine in rho_B means affine in (cos^2, sin^2) here
xB = np.cos(ths) ** 2
fit_dev = 0.0
for j in range(6):
    cfit = np.polyfit(xB, vals[:, j], 1)
    fit_dev = max(fit_dev, float(np.max(np.abs(np.polyval(cfit, xB) - vals[:, j]))))
say(f'  premise: along the rank-one path D5 -> E the action is affine in rho_B (max deviation from a line in cos^2: '
    f'{fit_dev:.1e})')


# S(r n, H) = S0(H) + r^2 A2(n, H) + r^4 A4(n) exactly (odd powers vanish: a Phi must be paired to return to a
# sector); check this, then integrate r exactly by quadrature in u = r^2 and average the direction n over S^7.
n_chk = rngc.normal(size=(5, 8))
n_chk /= np.linalg.norm(n_chk, axis=1, keepdims=True)
DHc = Dmaj(0.8 * H_E)
Sr = lambda r: (lambda a: g_ * a[0] + a[1])(traces(r * n_chk, DHc))
S0c = Sr(0.0)
A2c = (16 * (Sr(1.0) - S0c) - (Sr(2.0) - S0c)) / 12
A4c = ((Sr(2.0) - S0c) - 4 * (Sr(1.0) - S0c)) / 12
poly_dev = float(np.max(np.abs(Sr(1.7) - (S0c + 1.7 ** 2 * A2c + 1.7 ** 4 * A4c))))
say(f'  S(r n) = S0 + r^2 A2 + r^4 A4 exactly: deviation at r = 1.7: {poly_dev:.1e}; A4 > 0: {bool(np.all(A4c > 0))}')
N_DIR = 40000
dirs = np.random.default_rng(31101).normal(size=(N_DIR, 8))
dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)


def W_of(H, beta, s):
    """-(1/beta) log int d^8 phi exp(-beta S(phi, sH)), up to an H-independent constant (Vol S^7), and
    without the H-only part S0 (equal for isospectral H). Radial integral exact on a u = r^2 grid."""
    DH = Dmaj(s * H)
    S0 = (lambda a: g_ * a[0] + a[1])(traces(np.zeros((1, 8)), DH))[0]
    A2, A4 = [], []
    for k in range(0, N_DIR, 5000):
        d = dirs[k:k + 5000]
        S1 = (lambda a: g_ * a[0] + a[1])(traces(d, DH)) - S0
        S2 = (lambda a: g_ * a[0] + a[1])(traces(2 * d, DH)) - S0
        A2.append((16 * S1 - S2) / 12)
        A4.append((S2 - 4 * S1) / 12)
    A2, A4 = np.concatenate(A2), np.concatenate(A4)
    ustar = np.maximum(-A2 / (2 * A4), 0)
    umax = float(np.max(ustar + 12 / np.sqrt(beta * A4)) + 1.0)
    u = np.linspace(0, umax, 6001)[None, :]
    lg = 3 * np.log(u + 1e-300) - beta * (A2[:, None] * u + A4[:, None] * u ** 2)
    m = lg.max(1, keepdims=True)
    du = u[0, 1] - u[0, 0]
    ex = np.exp(lg - m)
    trap = du * (ex.sum(1) - 0.5 * (ex[:, 0] + ex[:, -1]))
    return m[:, 0] + np.log(trap) + np.log(0.5)            # log of the radial integral, per direction


def logmeanexp(a):
    mm = a.max()
    return mm + np.log(np.mean(np.exp(a - mm)))


rows4 = []
for beta in [0.3, 1.0, 3.0, 10.0, 100.0]:
    for sf in [0.5, 1.0, 2.0]:
        s = sf * s_star
        lD = W_of(H_D5, beta, s)
        lE = W_of(H_E, beta, s)                              # common directions: paired estimate of the difference
        eta = (logmeanexp(lD) - logmeanexp(lE)) / beta
        bat = [(logmeanexp(lD[b::10]) - logmeanexp(lE[b::10])) / beta for b in range(10)]
        err = float(np.std(bat) / np.sqrt(10))
        rows4.append(dict(beta=beta, s_factor=sf, eta=float(eta), err=err))
        say(f'  beta = {beta:6.1f}, s = {sf:.1f} s*: eta_ens = W(E) - W(D5) = {eta:+.6f} +- {err:.1e}')
eta_pos = all(r_['eta'] > 0 for r_ in rows4)
say(f'  eta_ens > 0 (D5 favoured) at every point: {eta_pos}  ({time.time() - T0:.0f} s)')
RES['DE4'] = dict(rows=rows4, ctrl_phi0=ctrl1, ctrl_fullmenu=ctrl2, break_cu=brk, affine_dev=fit_dev,
                  eta_pos=eta_pos)

# ============================================================== DE-5: averaged geometries
say('\n=== DE-5  -log E_X[exp(-2 sum_k sum_mu f(mu + x_k))] is Schur-convex for convex f, any positive spectra')
rng5 = np.random.default_rng(31005)
FC = {'heat e^-u': lambda u: np.exp(-u), 'CM (1+u)^-3': lambda u: (1 + u) ** -3.0, 'CM 1/(1+u)': lambda u: 1 / (1 + u)}
step = lambda u: 1.0 / (1.0 + np.exp((u - 1.0) / 0.05))          # positive, not convex: a smooth step at the cutoff


def make_ensemble(rngx, n_geo=12, scale=1.0):
    geos = []
    for _ in range(n_geo):
        L = rngx.uniform(0.5, 3.0)                               # fuzzy-sphere-like spectrum j(j+1)/L^2, mult 2j+1
        jmax = int(rngx.integers(3, 12))
        mus = np.array([j * (j + 1) / L ** 2 for j in range(jmax)]) * scale
        mult = np.array([2 * j + 1 for j in range(jmax)], float)
        geos.append((mus, mult, rngx.normal()))                  # third entry: S_0(X), arbitrary
    return geos


def W_ens(x, f, geos):
    lw = []
    for mus, mult, S0 in geos:
        Phi = 2 * np.sum(mult[:, None] * f(mus[:, None] + x[None, :]))
        lw.append(-S0 - Phi)
    lw = np.array(lw)
    m = lw.max()
    return -(m + np.log(np.exp(lw - m).sum()))


def t_transform(x, rngx):
    """move mass from a larger to a smaller entry: the result is majorised by x."""
    i, j = rngx.choice(8, 2, replace=False)
    if x[i] < x[j]:
        i, j = j, i
    d = rngx.uniform(0, (x[i] - x[j]) / 2)
    y = x.copy()
    y[i] -= d
    y[j] += d
    return y


viol = {k: 0 for k in FC}
viol_step = 0
ntest = 0
for trial in range(300):
    geos = make_ensemble(rng5)
    Mn = rng5.uniform(0.05, 3.0)
    x = rng5.dirichlet(np.full(8, 0.4)) * Mn
    y = t_transform(x, rng5)                                     # y is majorised by x: Schur-convex W needs W(y) <= W(x)
    ntest += 1
    for k, f in FC.items():
        if W_ens(y, f, geos) > W_ens(x, f, geos) + 1e-12:
            viol[k] += 1
# the reference ordering D5 (rank one) >= random >= S8 for the three CM cutoffs
ref_ok = True
for trial in range(50):
    geos = make_ensemble(rng5)
    Mn = rng5.uniform(0.05, 3.0)
    xr = rng5.dirichlet(np.full(8, 0.5)) * Mn
    x1 = np.zeros(8)
    x1[0] = Mn
    x8 = np.full(8, Mn / 8)
    for k, f in FC.items():
        a, b, c = W_ens(x1, f, geos), W_ens(xr, f, geos), W_ens(x8, f, geos)
        ref_ok = ref_ok and (a >= b - 1e-12) and (b >= c - 1e-12)
# control: a positive non-convex step on spectra at the cutoff scale violates the order somewhere
for trial in range(600):
    geos = make_ensemble(rng5, n_geo=1, scale=1.0)
    Mn = rng5.uniform(0.05, 2.0)
    x = rng5.dirichlet(np.full(8, 0.4)) * Mn
    y = t_transform(x, rng5)
    if W_ens(y, step, geos) > W_ens(x, step, geos) + 1e-9:
        viol_step += 1
say(f'  {ntest} majorisation pairs (x, T x) x 3 CM cutoffs: violations {viol}; '
    f'reference order rank one >= random >= S8 holds: {ref_ok}')
say(f'  control: positive non-convex smooth step on spectra at the cutoff scale: {viol_step} violations in 600 pairs')
DE5_ok = all(v == 0 for v in viol.values()) and ref_ok and viol_step > 0
say('  DE-5:', 'PASS' if DE5_ok else 'FAIL', f'({time.time() - T0:.0f} s)')
RES['DE5'] = dict(violations=viol, ref_ok=ref_ok, control_step_violations=viol_step, ok=DE5_ok)

# ============================================================== verdict (frozen rule)
closed = (not li_quantum) and DE3_ok and DE5_ok and eta_pos and ctrl2 < 1e-9 and ctrl1 < 1e-9 and DE1_ok
verdict = 'CLOSED (theorem + tested)' if closed else 'SEE PARTS (rule not met for CLOSED)'
say('\n=== VERDICT (frozen rule):', verdict, '| MEASURE:', measure, '| LI-QUANTUM:', li_quantum)
RES['verdict'] = verdict
with open(os.path.join(HERE, 'de_results.json'), 'w') as fh:
    json.dump(RES, fh, indent=1, default=float)
say(f'total {time.time() - T0:.0f} s')
OUT.close()
