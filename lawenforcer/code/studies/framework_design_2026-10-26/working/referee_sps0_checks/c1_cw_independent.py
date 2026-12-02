"""Referee check c1: independent one-loop beta functions for the SU(4) toy (complex symmetric S in the 10,
N_S Weyl flavours psi (4) and psitilde (4bar), L = -1/2 y S* psi psi - 1/2 yt S psitilde psitilde + h.c.,
V = u (Tr S^dag S)^2 + v Tr (S^dag S)^2), via the Coleman-Weinberg supertrace in Landau gauge:

  16 pi^2 beta_V(phi) = 1/2 Tr[(V'')^2] + 3/2 Tr[M_V^4] - N_S Tr[(M_F^dag M_F)^2] + phi . gamma . grad V,
  16 pi^2 gamma = N_S * (Yukawa wave-function) - 3 g^2 C2(S)   (Landau gauge)

Everything is built directly from the matrix S (no lambda tensors, no theta generators of the engine).
Then compared with the SPS-0 engine (sps0_mv / sps0_toys) at random couplings.
Also: engine checks against textbook results (O(N), cubic anisotropy, scalar QED).
"""
import sys, pathlib, itertools
import numpy as np
SCR = pathlib.Path(__file__).resolve().parents[4] / 'scripts'
sys.path.insert(0, str(SCR))
from sps0_mv import Theory, sym4_from_poly
from sps0_toys import su4_toy

rng = np.random.default_rng(12345)
n = 4

# ---------- own SU(4) generators (generalised Gell-Mann, built here) ----------
def gens(n):
    out = []
    for i in range(n):
        for j in range(i + 1, n):
            a = np.zeros((n, n), complex); a[i, j] = 1; a[j, i] = 1; out.append(a / 2)
            b = np.zeros((n, n), complex); b[i, j] = -1j; b[j, i] = 1j; out.append(b / 2)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d) / np.sqrt(2 * k * (k + 1)) + 0j)
    return out
T = gens(n)
assert all(abs(np.trace(a @ b) - 0.5 * (i == j)) < 1e-14 for i, a in enumerate(T) for j, b in enumerate(T))

# ---------- real coordinates for S: 10 complex entries, canonical Tr dS^dag dS = 1/2 sum dphi^2 ----------
pairs = [(a, b) for a in range(n) for b in range(a, n)]
NZ = len(pairs); NR = 2 * NZ
def S_of(phi):
    S = np.zeros((n, n), complex)
    for k, (a, b) in enumerate(pairs):
        z = phi[k] + 1j * phi[NZ + k]
        if a == b:
            S[a, a] = z / np.sqrt(2)
        else:
            S[a, b] = S[b, a] = z / 2
    return S
def phi_of(S):
    phi = np.zeros(NR)
    for k, (a, b) in enumerate(pairs):
        z = S[a, a] * np.sqrt(2) if a == b else S[a, b] * 2
        phi[k] = z.real; phi[NZ + k] = z.imag
    return phi
# canonical check
p = rng.normal(size=NR); S = S_of(p)
assert abs(np.trace(S.conj().T @ S).real - 0.5 * p @ p) < 1e-12

def V(phi, u, v):
    S = S_of(phi); A = S.conj().T @ S
    return u * np.trace(A).real ** 2 + v * np.trace(A @ A).real

def grad(f, x, h=1e-3):
    g = np.zeros_like(x)
    for i in range(len(x)):
        e = np.zeros_like(x); e[i] = h
        # quartic: 5-point stencil exact for degree <= 4
        g[i] = (-f(x + 2 * e) + 8 * f(x + e) - 8 * f(x - e) + f(x - 2 * e)) / (12 * h)
    return g

def hess(f, x, h=0.5):
    """exact Hessian of a quartic via Richardson on the 4-point mixed difference (error is exactly c h^2)."""
    N = len(x); H = np.zeros((N, N))
    def D(i, j, hh):
        ei = np.zeros(N); ej = np.zeros(N); ei[i] = hh; ej[j] = hh
        return (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * hh * hh)
    for i in range(N):
        for j in range(i, N):
            H[i, j] = H[j, i] = (4 * D(i, j, h) - D(i, j, 2 * h)) / 3
    return H

# gauge: X_A = T_A S + S T_A^T ; M_V^2_AB = 2 g^2 Re Tr X_A^dag X_B
def MV2(phi, g):
    S = S_of(phi)
    X = [t @ S + S @ t.T for t in T]
    return np.array([[2 * g * g * np.trace(a.conj().T @ b).real for b in X] for a in X])

# C2 action on S: sum_A D_A(D_A S), D_A S = T_A S + S T_A^T
def C2S_phi(phi):
    S = S_of(phi)
    out = np.zeros_like(S)
    for t in T:
        d = t @ S + S @ t.T
        out += t @ d + d @ t.T
    return phi_of(out)

# fermions: per flavour 8 Weyl; M_F = blockdiag(y S*, yt S)
def MF(phi, y, yt):
    S = S_of(phi)
    M = np.zeros((8, 8), complex)
    M[:4, :4] = y * S.conj(); M[4:, 4:] = yt * S
    return M

def gammaY(y, yt, NS):
    # Yukawa wave function: gamma_ab = 1/2 sum_flav Tr(Y_a^dag Y_b + Y_b^dag Y_a) (2 kappa = 1), Y_a = dM/dphi_a
    Ys = []
    for a in range(NR):
        e = np.zeros(NR); e[a] = 1.0
        Ys.append(MF(e, y, yt))
    G = np.array([[0.5 * NS * np.trace(Ya.conj().T @ Yb + Yb.conj().T @ Ya).real for Yb in Ys] for Ya in Ys])
    return G

def betaV_cw(phi, g, y, yt, u, v, NS):
    f = lambda x: V(x, u, v)
    H = hess(f, phi)
    scal = 0.5 * np.trace(H @ H)
    M2 = MV2(phi, g)
    gaug = 1.5 * np.trace(M2 @ M2)
    M = MF(phi, y, yt)
    MM = M.conj().T @ M
    ferm = -NS * np.trace(MM @ MM).real
    gv = grad(f, phi)
    gam = gammaY(y, yt, NS) @ phi - 3 * g * g * C2S_phi(phi)
    anom = gam @ gv
    return scal + gaug + ferm + anom

def fit_uv(fun, npts=4):
    rows, rhs = [], []
    for _ in range(npts):
        p = rng.normal(size=NR)
        S = S_of(p); A = S.conj().T @ S
        rows.append([np.trace(A).real ** 2, np.trace(A @ A).real]); rhs.append(fun(p))
    rows = np.array(rows); rhs = np.array(rhs)
    c, *_ = np.linalg.lstsq(rows, rhs, rcond=None)
    res = np.max(np.abs(rows @ c - rhs)) / np.max(np.abs(rhs))
    return c, res

print('=== c1: independent CW check of the SU(4) toy one-loop quartic betas ===')
th = su4_toy(1)
maxdev = 0
for trial in range(4):
    g, y, yt, u, v = rng.uniform(0.2, 1.0, 5) * np.array([1, 1, 1, 1, rng.choice([-1, 1])])
    NS = int(rng.integers(1, 7))
    c, res = fit_uv(lambda p: betaV_cw(p, g, y, yt, u, v, NS))
    th.fm = NS
    d, _ = th.project_L(th.beta_L(g, th.Y([y, yt]), th.L([u, v])))
    dev = np.max(np.abs(c - d)) / np.max(np.abs(d))
    maxdev = max(maxdev, dev)
    print('trial %d NS=%d g=%.3f y=%.3f yt=%.3f u=%.3f v=%.3f | CW (bu,bv)=(%.10f, %.10f) fitres %.1e | engine (%.10f, %.10f) | rel dev %.1e'
          % (trial, NS, g, y, yt, u, v, c[0], c[1], res, d[0], d[1], dev))
print('max relative deviation CW vs engine: %.2e' % maxdev)

# extract exact coefficients from the CW route (NS as parameter)
def coeffs_cw(NS):
    base = lambda g, y, yt, u, v: fit_uv(lambda p: betaV_cw(p, g, y, yt, u, v, NS))[0]
    C = {}
    C['g4'] = base(1, 0, 0, 0, 0)
    C['y4'] = base(0, 1, 0, 0, 0)
    C['uu'] = base(0, 0, 0, 1, 0)
    C['vv'] = base(0, 0, 0, 0, 1)
    C['uv'] = base(0, 0, 0, 1, 1) - C['uu'] - C['vv']
    C['g2u'] = base(1, 0, 0, 1, 0) - C['g4'] - C['uu']
    C['g2v'] = base(1, 0, 0, 0, 1) - C['g4'] - C['vv']
    C['y2u'] = base(0, 1, 0, 1, 0) - C['y4'] - C['uu']
    C['y2v'] = base(0, 1, 0, 0, 1) - C['y4'] - C['vv']
    C['y2yt2'] = base(0, 1, 1, 0, 0) - 2 * C['y4']
    return C
for NS in (1, 2):
    C = coeffs_cw(NS)
    print('NS=%d CW coefficients [beta_u, beta_v]:' % NS)
    for k, val in C.items():
        print('   %-6s %s' % (k, np.round(val, 8)))

# Yukawa beta check against analytic 16pi^2 beta_y = y[5/2 y^2 + NS (y^2+yt^2)/2 - 45/4 g^2]
print('\n=== Yukawa: engine vs analytic y[5/2 y^2 + N_S(y^2+yt^2)/2 - 45/4 g^2] ===')
for NS in (1, 3, 22):
    th.fm = NS
    g, y, yt = 0.7, 0.5, 0.3
    cY, _ = th.project_Y(th.beta_Y(g, th.Y([y, yt])))
    an_y = y * (2.5 * y * y + NS * (y * y + yt * yt) / 2 - 45 / 4 * g * g)
    an_t = yt * (2.5 * yt * yt + NS * (y * y + yt * yt) / 2 - 45 / 4 * g * g)
    print('NS=%d engine (%.12f, %.12f) analytic (%.12f, %.12f)' % (NS, cY[0].real, cY[1].real, an_y, an_t))

# ---------- textbook checks of the engine ----------
print('\n=== engine vs textbook ===')
for N in (1, 2, 4, 7):
    TS = [np.zeros((N, N), complex)]
    lam = sym4_from_poly(N, lambda p: (p @ p) ** 2, None)   # V = 1/24 lam (phi^2)^2 *24?  lam tensor of (phi^2)^2 means V=(phi^2)^2 with coefficient 1
    th0 = Theory([np.zeros((1, 1), complex)], TS, 0.0, [('y', np.zeros((N, 1, 1), complex))], [('l', lam)])
    # V = c (phi^2)^2 = (lam'/24)(phi^2)^2, lam' = 24 c ; beta_lam' = (N+8)/3 lam'^2  => beta_c = (N+8)/3 * 24 c^2
    c0 = 0.37
    b, _ = th0.project_L(th0.beta_L(0.0, np.zeros((N, 1, 1), complex), c0 * lam))
    print('O(%d): engine beta_c/c^2 = %.10f, textbook (N+8)/3*24 = %.10f' % (N, b[0] / c0 ** 2, (N + 8) / 3 * 24))
# cubic anisotropy V = u/24 (phi^2)^2 + w/24 sum phi_i^4 : beta_u = (N+8)/3 u^2 + 2 u w, beta_w = 3 w^2 + 4 u w
N = 3
lu = sym4_from_poly(N, lambda p: (p @ p) ** 2 / 24, None)
lw = sym4_from_poly(N, lambda p: np.sum(p ** 4) / 24, None)
th0 = Theory([np.zeros((1, 1), complex)], [np.zeros((N, N), complex)], 0.0, [('y', np.zeros((N, 1, 1), complex))], [('u', lu), ('w', lw)])
uu, ww = 0.3, -0.2
b, r = th0.project_L(th0.beta_L(0.0, np.zeros((N, 1, 1), complex), uu * lu + ww * lw))
print('cubic N=3: engine (%.10f, %.10f) textbook (%.10f, %.10f) resid %.1e' % (b[0], b[1], (N + 8) / 3 * uu ** 2 + 2 * uu * ww, 3 * ww ** 2 + 4 * uu * ww, r))
# scalar QED: V = lam |phi|^4, phi = (x + i y)/sqrt2; 16pi^2 beta = 20 lam^2 - 12 e^2 lam + 6 e^4  (charge 1)
TS = [-1j * np.array([[0, -1], [1, 0]], complex)]   # theta = -i * R, R the real rotation generator
TF = [np.zeros((1, 1), complex)]
lq = sym4_from_poly(2, lambda p: (0.5 * p @ p) ** 2, None)
th0 = Theory(TF, TS, 0.0, [('y', np.zeros((2, 1, 1), complex))], [('l', lq)])
e, lm = 0.6, 0.25
b, _ = th0.project_L(th0.beta_L(e, np.zeros((2, 1, 1), complex), lm * lq))
print('scalar QED: engine %.12f textbook %.12f' % (b[0], 20 * lm ** 2 - 12 * e ** 2 * lm + 6 * e ** 4))
