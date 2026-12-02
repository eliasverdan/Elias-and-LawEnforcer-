"""Referee check of W3 C3 (R3): poles of the mixed and Lorentz blocks with Yang-Mills terms, by exact/complete methods,
and a test of the author's pole/residue method (functions copied verbatim from w3/w3_gravity.py) on known systems.
Mixed block, one internal direction, G_II = g, units M = 1, s_P = -1, rest frame k = (w,0,0,0), s = w^2:
  L = X^dag M(s) X, M(s) = s K + A, K = -kappa g diag(eta_a) on X[a,i] (i spatial), 0 on X[a,0] (auxiliary);
  A from: Palatini -(1/2) g [(tr X)^2 - tr(X X)] x s_P, torsion tV g eta eta T T, sigma -(f^2/8) g eta_a eta_mu X^2.
  All 16 roots of det M(s) = 0 (a polynomial in s, by Lorentz invariance valid for s < 0 too) via the generalised
  eigenproblem; residue sign = sign(v^dag K v) at each real root (Hellmann-Feynman)."""
import sys, json
import numpy as np
import scipy.linalg as sla
from scipy.optimize import brentq
import sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
eta = np.array([1., -1., -1., -1.])
out = {}
# ------------------------------------------------------------------ author's method, copied verbatim (w3_gravity.py)
def Mk(n, Q, k):
    T = np.zeros((5 * n, n), complex); T[:n] = np.eye(n)
    for nu in range(4): T[n + nu * n: n + (nu + 1) * n] = -1j * k[nu] * np.eye(n)
    M = T.conj().T @ Q @ T
    return 0.5 * (M + M.conj().T)
def kvec(s):
    return np.array([np.sqrt(s), 0, 0, 0]) if s > 0 else np.array([0, 0, 0, np.sqrt(-s)])
def scan_poles(n, Q, smin, smax, npts=6001, tol=1e-9):
    ss = np.concatenate([np.linspace(smin, -1e-4, npts // 2), np.linspace(1e-4, smax, npts // 2)])
    def counts(s):
        e = np.linalg.eigvalsh(Mk(n, Q, kvec(s))); sc = max(1.0, np.abs(e).max())
        return int((e > tol * sc).sum()), int((e < -tol * sc).sum())
    br = []; prev = None
    for s in ss:
        c = counts(s)
        if prev is not None and np.sign(prev[0]) == np.sign(s) and prev[1] != c:
            br.append((prev[0], s, prev[1], c))
        prev = (s, c)
    return br
def pole_sign(n, Q, a, b):
    def g(s):
        e = np.linalg.eigvalsh(Mk(n, Q, kvec(s))); sc = max(1.0, np.abs(e).max())
        e = e[np.abs(e) > 1e-11 * sc]
        return e[np.argmin(np.abs(e))] if len(e) else 0.0
    try:
        r = brentq(g, a, b, xtol=1e-13)
    except ValueError:
        r = 0.5 * (a + b)
    M = Mk(n, Q, kvec(r)); ev, vec = np.linalg.eigh(M); i = np.argmin(np.abs(ev)); v = vec[:, i]
    h = 1e-6 * max(1.0, abs(r))
    dM = (Mk(n, Q, kvec(r + h)) - Mk(n, Q, kvec(r - h))) / (2 * h)
    sc = max(1.0, np.abs(ev).max()); mult = int((np.abs(ev) < 1e-7 * sc).sum())
    return r, float(np.real(v.conj() @ dM @ v)), mult
def author_poles(n, Q, rng_):
    br = scan_poles(n, Q, -rng_, rng_)
    res = []
    for (a, b, ca, cb) in br:
        r, slope, mult = pole_sign(n, Q, a, b)
        res.append((round(r, 5), 'ghost' if slope < 0 else 'healthy', mult))
    return res
def hessian_from(Lfun, N):
    I = np.eye(N); Q = np.zeros((N, N)); base = [Lfun(I[i]) for i in range(N)]
    for i in range(N):
        Q[i, i] = Lfun(2 * I[i]) - 2 * base[i]
        for j in range(i + 1, N):
            Q[i, j] = Q[j, i] = Lfun(I[i] + I[j]) - base[i] - base[j]
    return Q
# ------------------------------------------------------------------ A. Proca tests of the author's method
def proca_L(m2, sign=1.0, nf=1, m2b=None, signb=None, mix=0.0):
    """nf = 1: one Proca field; nf = 2: two (second with m2b, signb), optional mass mixing eps A1.A2"""
    n = 4 * nf
    def L(v):
        phi = v[:n]; d = v[n:].reshape(4, n)
        tot = 0.0
        for f in range(nf):
            A = phi[4 * f: 4 * f + 4]; dA = d[:, 4 * f: 4 * f + 4]          # dA[nu, mu] = d_nu A_mu
            F = dA - dA.T
            mm = m2 if f == 0 else m2b; sg = sign if f == 0 else signb
            tot += sg * (-0.25 * np.einsum('m,n,mn,mn->', eta, eta, F, F) + 0.5 * mm * np.sum(eta * A * A))
        if nf == 2 and mix:
            tot += mix * np.sum(eta * phi[:4] * phi[4:8])
        return tot
    return L, n
print('A. Author\'s pole method on known systems (expected in brackets):')
tests = [('healthy Proca m^2 = 0.5', dict(m2=0.5), '[healthy at 0.5, x3]'),
         ('ghost Proca (overall minus) m^2 = 0.5', dict(m2=0.5, sign=-1.0), '[ghost at 0.5]'),
         ('tachyonic Proca m^2 = -0.5', dict(m2=-0.5), '[pole at -0.5]'),
         ('healthy + ghost Proca, both m^2 = 0.5', dict(m2=0.5, nf=2, m2b=0.5, signb=-1.0), '[poles at 0.5: x3 healthy, x3 ghost]'),
         ('healthy m^2 = 0.5 + ghost m^2 = 0.5 mixed by eps = 0.1', dict(m2=0.5, nf=2, m2b=0.5, signb=-1.0, mix=0.1),
          '[complex pair s = 0.5 +- 0.1 i: an instability]')]
resA = []
for lab, kw, exp in tests:
    L, n = proca_L(**kw)
    Q = hessian_from(L, 5 * n)
    p = author_poles(n, Q, 3.0)
    print(f'   {lab}: {p}   {exp}')
    resA.append((lab, p))
out['A'] = resA
# ------------------------------------------------------------------ B. mixed block, own construction, all roots
def mixed_KA(g, kappa, tV, f2):
    I16 = np.eye(16)
    def Lmass(x):
        X = x.reshape(4, 4)
        pal = (-1.0) * 0.5 * (-g) * (np.trace(X) ** 2 - np.sum(X * X.T))
        T = eta[:, None] * X - (eta[:, None] * X).T
        tor = tV * g * np.sum(eta[:, None] * eta[None, :] * T * T)
        sig = -(f2 / 8.0) * g * np.sum(eta[:, None] * eta[None, :] * X * X)
        return pal + tor + sig
    A = 0.5 * hessian_from(Lmass, 16)                 # L = x^T A x
    K = np.zeros((16, 16))
    for a in range(4):
        for i in (1, 2, 3):
            K[4 * a + i, 4 * a + i] = -kappa * g * eta[a]
    return K, A
def all_roots(K, A, tol=1e-9):
    w, V = sla.eig(A, -K)                              # (s K + A) v = 0  <=>  A v = s (-K) v
    rows = []
    for s, v in zip(w, V.T):
        if not np.isfinite(s) or abs(s) > 1e8: continue
        if abs(s.imag) > 1e-8 * max(1, abs(s)):
            rows.append((complex(np.round(s, 6)), 'complex')); continue
        s = s.real
        M = s * K + A; e, U = np.linalg.eigh(M)
        nul = U[:, np.abs(e) < 1e-7 * max(1, np.abs(e).max())]
        sl = np.linalg.eigvalsh(nul.T @ K @ nul) if nul.shape[1] else np.array([np.nan])
        rows.append((round(s, 6), 'healthy' if np.all(sl > 0) else ('ghost' if np.all(sl < 0) else 'mixed')))
    # group
    grp = {}
    for r in rows: grp[r] = grp.get(r, 0) + 1
    return sorted(grp.items(), key=lambda t: (np.real(t[0][0]) if not isinstance(t[0][0], complex) else t[0][0].real))
configs = [(0.0, 0.0), (0.5, 0.0), (-0.5, 0.0), (0.0, 1.0), (1.0, 0.5)]
print('\nB. Mixed block with a Yang-Mills term, kappa_P = +-1 (poles scale exactly as 1/kappa): own complete roots')
print('   (s in units of M^2/|kappa|; entries (s, residue) : multiplicity; tachyon = s < 0)')
resB = {}
for g, lab in ((+1, 'V+'), (-1, 'V-')):
    for kap in (+1.0, -1.0):
        for (tV, f2) in configs:
            K, A = mixed_KA(g, kap, tV, f2)
            r = all_roots(K, A)
            bad = [abs(np.real(x[0][0])) for x in r if (x[0][1] != 'healthy') or (not isinstance(x[0][0], complex) and x[0][0] < 0)]
            resB[f'{lab} k{kap:+.0f} tV{tV:+.1f} f2{f2:.1f}'] = [(str(x[0][0]), x[0][1], x[1]) for x in r]
            print(f'   {lab} kappa {kap:+.0f} tV {tV:+.1f} f2 {f2:.1f}: {[(x[0][0], x[0][1], x[1]) for x in r]}; smallest bad |s| {min(bad) if bad else None}')
out['B'] = resB
# exact check of three key configurations with sympy
print('\n   exact det M(s) (sympy, rational coefficients), V+ kappa = 1:')
sS = sp.symbols('s')
for (tV, f2) in ((0, 0), (sp.Rational(1, 2), 0), (0, 1)):
    K, A = mixed_KA(+1, 1.0, float(tV), float(f2))
    Ks = sp.Matrix(16, 16, lambda i, j: sp.nsimplify(K[i, j]))
    As = sp.Matrix(16, 16, lambda i, j: sp.nsimplify(round(A[i, j], 12)))
    d = sp.factor((sS * Ks + As).det())
    print(f'     tV = {tV}, f^2 = {f2}: det = {d}')
    out[f'exact_tV{tV}_f2{f2}'] = str(d)
# author's method on the same mixed block (my Q in the author's (field, derivative) layout) to locate the discrepancy
print('\n   author\'s scan + residue method applied to MY mixed block (V+, kappa = 1):')
def mixed_Q_author_layout(g, kappa, tV, f2):
    K, A = mixed_KA(g, kappa, tV, f2)
    def L(v):
        x = v[:16]; d = v[16:].reshape(4, 16)
        X = x.reshape(4, 4)
        val = x @ A @ x
        # YM: (kappa g / 2) sum_a eta_a sum_{mu nu} eta_mu eta_nu F^a_{mu nu}^2, F^a_{mu nu} = d_mu X[a,nu] - d_nu X[a,mu]
        dX = d.reshape(4, 4, 4)                         # dX[mu, a, nu] = d_mu X[a, nu]
        F = dX.transpose(1, 0, 2) - dX.transpose(1, 2, 0)  # F[a, mu, nu]
        val += 0.5 * kappa * g * np.einsum('a,m,n,amn,amn->', eta, eta, eta, F, F)
        return val
    return hessian_from(L, 80)
for (tV, f2) in configs[:4]:
    Q = mixed_Q_author_layout(+1, 1.0, tV, f2)
    # consistency: rest-frame M from this Q equals s K + A (author's normalisation is twice mine)
    K, A = mixed_KA(+1, 1.0, tV, f2)
    Mr = Mk(16, Q, np.array([np.sqrt(0.7), 0, 0, 0]))
    ok = np.allclose(Mr, 2 * (0.7 * K + A), atol=1e-10)
    print(f'     tV {tV:+.1f} f2 {f2:.1f}: layout check {ok}; author-method poles {author_poles(16, Q, 60.0)}')
# ------------------------------------------------------------------ C. is the V+ block alone ever healthy?
print('\nC. V+ block alone (one internal direction with G_II = +1, i.e. any definite internal space), random scan:')
rng = np.random.default_rng(5)
nhealthy = 0; ntot = 0; worst = []
for _ in range(3000):
    kap = rng.choice([-1.0, 1.0]) * 10 ** rng.uniform(-1, 1); tV = rng.uniform(-2, 2); f2 = rng.uniform(0, 20)
    K, A = mixed_KA(+1, kap, tV, f2)
    r = all_roots(K, A)
    healthy = all((not isinstance(x[0][0], complex)) and x[0][0] > 0 and x[0][1] == 'healthy' for x in r)
    ntot += 1; nhealthy += healthy
print(f'   fully healthy configurations: {nhealthy} of {ntot} (kappa in +-[0.1,10], tV in [-2,2], f^2 in [0,20])')
out['C'] = dict(healthy=nhealthy, total=ntot)
# mirror relation with equal coefficients, and with independent V- coefficients
K1, A1 = mixed_KA(+1, 0.7, 0.3, 0.4); K2, A2 = mixed_KA(-1, 0.7, 0.3, 0.4)
print('   mirror with equal coefficients: K(V-) = -K(V+), A(V-) = -A(V+):', np.allclose(K2, -K1), np.allclose(A2, -A1))
# ------------------------------------------------------------------ D. Lorentz block + h with a Yang-Mills term
import r_common as rc
def qep_poles(coef, delete):
    n = rc.nh + rc.nw
    M0 = rc.Mk(np.zeros(4), coef); Mp = rc.Mk(np.array([1., 0, 0, 0]), coef); Mm = rc.Mk(np.array([-1., 0, 0, 0]), coef)
    K0 = M0; K2 = 0.5 * (Mp + Mm) - M0; K1 = 0.5 * (Mp - Mm)
    keep = [i for i in range(n) if i not in delete]
    K0, K1, K2 = (X[np.ix_(keep, keep)] for X in (K0, K1, K2))
    m = len(keep); Z = np.zeros((m, m)); I = np.eye(m)
    Ac = np.block([[Z, I], [-K0, -K1]]); Bc = np.block([[I, Z], [Z, K2]])
    w, V = sla.eig(Ac, Bc)
    rows = []
    for om, z in zip(w, V.T):
        if not np.isfinite(om) or abs(om) > 1e6 or abs(om) < 1e-7: continue
        s = om * om
        if abs(s.imag) > 1e-7 * max(1, abs(s)):
            rows.append((complex(np.round(s, 5)), 'complex')); continue
        s = s.real
        if s > 0:
            om_r = np.sqrt(s); Mw = K0 + om_r * K1 + s * K2
            e, U = np.linalg.eigh(0.5 * (Mw + Mw.conj().T)); nul = U[:, np.abs(e) < 1e-7 * max(1, np.abs(e).max())]
            dM = K2 + K1 / (2 * om_r)
            sl = np.linalg.eigvalsh(nul.conj().T @ dM @ nul) if nul.shape[1] else np.array([np.nan])
            lab = 'healthy' if np.all(sl > 0) else ('ghost' if np.all(sl < 0) else f'mixed{np.round(sl, 3).tolist()}')
        else:
            lab = 'tachyon'
        rows.append((round(s, 5), lab))
    grp = {}
    for r in rows: grp[r] = grp.get(r, 0) + 1
    # each root s appears twice (w = +-sqrt(s)): halve the counts
    return sorted([(k, v // 2 if v > 1 else v) for k, v in grp.items()], key=lambda t: np.real(t[0][0]))
delete = [4 * a + 0 for a in range(4)] + [16 + 4 * j + 0 for j in range(6)]     # h^a_0 and w^{ab}_0 (temporal gauge)
print('\nD. Lorentz block + h with a Yang-Mills term (own builder, temporal-gauge deletion, all roots of the QEP):')
resD = {}
for kL in (1.0, -1.0, 10.0):
    for t in ((0., 0., 0.), (0.5, -0.3, 0.2)):
        coef = {'pal': -1.0, 'kL': kL, 't1': t[0], 't2': t[1], 't3': t[2]}
        r = qep_poles(coef, delete)
        resD[f'kL{kL:+.0f} t{t}'] = [(str(x[0][0]), x[0][1], x[1]) for x in r]
        print(f'   kL {kL:+.0f} t {t}: {[(x[0][0], x[0][1], x[1]) for x in r]}')
out['D'] = resD
json.dump(out, open(__file__.replace('.py', '_output.json'), 'w'), indent=1, default=str)
print('done')
