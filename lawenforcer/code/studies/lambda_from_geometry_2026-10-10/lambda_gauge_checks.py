"""Can lambda be fixed by the metric bundle's own symmetry? (exploratory, 10 Oct 2026; NOT a frozen protocol)

Setting: F0-Y (the bundle of Lorentzian metrics, a natural bundle: diffeomorphisms act on it) and F1-G (the invariant
fibre forms a G_lambda).  An infinitesimal diffeomorphism xi changes g by L_xi g; its principal symbol at a covector k is
xi -> k (.) xi := k (x) xi + xi (x) k.  For a plane wave xi = eps e^{ik.x}, L_xi eta = i (k (.) eps) e^{ik.x}: the image
N_k = k (.) T* is the space of pure-gauge (diffeomorphism) modes of a plane wave with wave covector k.

Checks (n = 3..6 unless stated; Lorentzian eta = diag(1,-1,...,-1)):
 1. G_lam(k(.)xi, k(.)xi') = 2 g(k,k) g(xi,xi') + (2 + 4 lam) g(k,xi) g(k,xi')                     [exact, n = 4]
 2. for null k: N_k is totally null iff lam = -1/2 (rank of the restricted form: 1 otherwise)
 3. at lam = -1/2: N_k^perp = {h : k^mu (T h)_{mu nu} = 0}, the harmonic (de Donder) condition, and N_k is inside it
 4. N_k^perp / N_k has inertia (n(n-3)/2, 0): the graviton polarisations (0 in n = 3, 2 in n = 4, 5 in n = 5, ...)
 5. inertia of G_lam is (n(n-1)/2, n) for lam < -1/n and (n(n-1)/2 + 1, n - 1) above: an n-dimensional totally null
    subspace (N_k) exists only below -1/n, so the condition also forces the signature
 6. uniqueness WITHOUT assuming Lorentz invariance: all symmetric bilinear forms B on Sym^2 with
    B(k(.)xi, k(.)xi') = 2 g(k,k) g(xi,xi') for all k, xi, xi' (the gauge symbol is homothetic, i.e. the orbit
    operator is of Laplace type) -- dimension of the solution space; and the weaker 'null k only' version
 7. the orbit (ghost) operator symbol S(k) = sigma_k^* G sigma_k is a multiple of g on xi-space iff lam = -1/2
"""
import sys
from itertools import combinations_with_replacement
from pathlib import Path

HERE = Path(__file__).resolve()
DEPS = HERE.parents[2] / 'scripts' / '_deps'
if DEPS.exists():
    sys.path.insert(0, str(DEPS))

import numpy as np
import sympy as sp

rng = np.random.default_rng(20261010)
results = []


def report(name, ok):
    results.append(bool(ok))
    print('   %-92s %s' % (name, 'PASS' if ok else 'FAIL'))


def odot(a, b):
    return np.outer(a, b) + np.outer(b, a)


def frob_basis(n):
    B = []
    for i in range(n):
        for j in range(i, n):
            E = np.zeros((n, n))
            if i == j:
                E[i, i] = 1.0
            else:
                E[i, j] = E[j, i] = 2 ** -0.5
            B.append(E)
    return B


def G(x, y, lam, gi):
    return np.trace(gi @ x @ gi @ y) + lam * np.trace(gi @ x) * np.trace(gi @ y)


def gram(vectors, lam, gi):
    return np.array([[G(a, b, lam, gi) for b in vectors] for a in vectors])


def inertia(M, tol=1e-9):
    w = np.linalg.eigvalsh((M + M.T) / 2)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


def null_space(A, tol=1e-9):
    u, s, vt = np.linalg.svd(A)
    r = int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
    return vt[r:].T


print('1. the gauge symbol in the fibre metric [exact, n = 4]')
lam = sp.Symbol('lam')
eta = sp.diag(1, -1, -1, -1)
k = sp.Matrix(sp.symbols('k0:4'))
x = sp.Matrix(sp.symbols('x0:4'))
y = sp.Matrix(sp.symbols('y0:4'))
dot = lambda a, b: (a.T * eta.inv() * b)[0]          # g^{-1}(a, b) on covectors
od = lambda a, b: a * b.T + b * a.T
Gs = lambda h1, h2: sp.expand((eta.inv() * h1 * eta.inv() * h2).trace() + lam * (eta.inv() * h1).trace() * (eta.inv() * h2).trace())
lhs = Gs(od(k, x), od(k, y))
rhs = 2 * dot(k, k) * dot(x, y) + (2 + 4 * lam) * dot(k, x) * dot(k, y)
report('G_lam(k.x, k.y) = 2 g(k,k) g(x,y) + (2+4 lam) g(k,x) g(k,y)', sp.simplify(lhs - sp.expand(rhs)) == 0)
# pure-gauge plane wave: L_xi eta for xi_mu = eps_mu exp(i k.x)
X = sp.symbols('X0:4')
eps = sp.Matrix(sp.symbols('e0:4'))
phase = sp.exp(sp.I * sum(k[m] * X[m] for m in range(4)))
xi = [eps[m] * phase for m in range(4)]
Lxi = sp.Matrix(4, 4, lambda m, nn: sp.diff(xi[nn], X[m]) + sp.diff(xi[m], X[nn]))
report('L_xi eta for a plane wave = i (k (.) eps) e^{ik.x}', sp.simplify(Lxi - sp.I * od(k, eps) * phase) == sp.zeros(4, 4))

print('2-5. null wave covectors, n = 3..6')
for n in (3, 4, 5, 6):
    g = np.diag([1.0] + [-1.0] * (n - 1))
    gi = np.linalg.inv(g)
    kv = np.zeros(n); kv[0] = 1.0; kv[1] = 1.0            # null covector: g^{-1}(k,k) = 1 - 1 = 0
    Nk = [odot(kv, e) for e in np.eye(n)]
    ranks = {}
    for l in (-1.0, -0.75, -0.5, -0.3, 0.0, 0.5):
        ranks[l] = np.linalg.matrix_rank(gram(Nk, l, gi), tol=1e-9)
    report('n = %d: rank of G_lam on N_k = 0 only at lam = -1/2 (ranks %s)' % (n, ranks),
           ranks[-0.5] == 0 and all(r == 1 for l, r in ranks.items() if l != -0.5))
    # harmonic condition and N_k^perp at lam = -1/2
    B = frob_basis(n)
    coords = lambda M: np.array([np.trace(E @ M) for E in B])
    Gm = gram(B, -0.5, gi)
    Nk_c = np.array([coords(h) for h in Nk]).T                   # columns
    perp = null_space((Gm @ Nk_c).T)                             # {h : G(h, N_k) = 0}
    T = lambda h: h - 0.5 * g * np.trace(gi @ h)
    harm_rows = []
    for nu in range(n):
        row = []
        for E in B:
            row.append((gi @ kv) @ T(E)[:, nu])                 # k^mu (T h)_{mu nu}
        harm_rows.append(row)
    harm = null_space(np.array(harm_rows))
    same = (perp.shape[1] == harm.shape[1] and
            np.linalg.matrix_rank(np.hstack([perp, harm]), tol=1e-9) == perp.shape[1])
    report('n = %d: N_k^perp (dim %d) = harmonic condition k^mu (Th)_{mu nu} = 0 (dim %d)'
           % (n, perp.shape[1], harm.shape[1]), same)
    inside = np.linalg.matrix_rank(np.hstack([perp, Nk_c]), tol=1e-9) == perp.shape[1]
    report('n = %d: N_k lies inside N_k^perp' % n, inside)
    # quotient N_k^perp / N_k: restrict G to a complement of N_k inside N_k^perp
    P = perp
    Q, _ = np.linalg.qr(Nk_c)
    comp = P - Q @ (Q.T @ P)
    U, s, Vt = np.linalg.svd(comp)
    compb = U[:, :int((s > 1e-9).sum())]
    q_in = inertia(compb.T @ Gm @ compb)
    report('n = %d: N_k^perp/N_k has inertia %s = (n(n-3)/2, 0) = (%d, 0)' % (n, q_in[:2], n * (n - 3) // 2),
           q_in[:2] == (n * (n - 3) // 2, 0))
    full_low = inertia(gram(B, -0.5, gi))
    full_high = inertia(gram(B, 0.0, gi))
    report('n = %d: inertia (n(n-1)/2, n) = %s below -1/n; %s above (max totally null %d < n)'
           % (n, full_low[:2], full_high[:2], min(full_high[:2])),
           full_low[:2] == (n * (n - 1) // 2, n) and min(full_high[:2]) == n - 1)

print('6. uniqueness without assuming Lorentz invariance (n = 4)')
n = 4
g = np.diag([1.0, -1.0, -1.0, -1.0])
gi = np.linalg.inv(g)
B = frob_basis(n)
coords = lambda M: np.array([np.trace(E @ M) for E in B])
m = len(B)                                                       # 10
pairs = list(combinations_with_replacement(range(m), 2))         # 55 unknowns: symmetric bilinear form on V


def bilin_row(u, v):
    # coefficient row so that sum_{a<=b} Bsym[a,b] * (u_a v_b + u_b v_a)/(1 or 2) = B(u, v)
    row = np.zeros(len(pairs))
    for idx, (a, b) in enumerate(pairs):
        row[idx] = u[a] * v[b] + (u[b] * v[a] if a != b else 0.0)
    return row


rows, rhs_vals, rows_null = [], [], []
for _ in range(600):
    kv = rng.normal(size=4)
    xv = rng.normal(size=4)
    yv = rng.normal(size=4)
    u, v = coords(odot(kv, xv)), coords(odot(kv, yv))
    rows.append(bilin_row(u, v))
    rhs_vals.append(2 * (kv @ gi @ kv) * (xv @ gi @ yv))
for _ in range(600):
    a = rng.normal(size=3); a /= np.linalg.norm(a)
    kv = np.concatenate([[1.0], a])                               # null: 1 - |a|^2 = 0
    xv, yv = rng.normal(size=4), rng.normal(size=4)
    rows_null.append(bilin_row(coords(odot(kv, xv)), coords(odot(kv, yv))))
A = np.array(rows)
sol, res, rk, sv = np.linalg.lstsq(A, np.array(rhs_vals), rcond=None)
hom_dim = len(pairs) - np.linalg.matrix_rank(A, tol=1e-8)
# rebuild the solution as a matrix and compare with G_{-1/2}
Bsol = np.zeros((m, m))
for idx, (a, b) in enumerate(pairs):
    Bsol[a, b] = Bsol[b, a] = sol[idx]
Gm = gram(B, -0.5, gi)
report('homothetic gauge symbol: solution space has dimension %d (affine), unique' % hom_dim, hom_dim == 0)
report('the unique solution is G_{-1/2} (max deviation %.1e)' % np.abs(Bsol - Gm).max(), np.abs(Bsol - Gm).max() < 1e-8)
An = np.array(rows_null)
null_dim = len(pairs) - np.linalg.matrix_rank(An, tol=1e-8)
Ns = null_space(An)
# how many of these are Lorentz invariant? project onto the 2-dim invariant span {G_0, trace x trace}
G0 = gram(B, 0.0, gi)
TT = np.array([[np.trace(gi @ a) * np.trace(gi @ b) for b in B] for a in B])
vec = lambda M: np.array([M[a, b] for (a, b) in pairs])
inv_span = np.array([vec(G0), vec(TT)]).T
inter = np.linalg.matrix_rank(np.hstack([Ns, inv_span]), tol=1e-8)
print('   null-k-only condition: %d-dimensional space of bilinear forms; with Lorentz invariance it meets the'
      ' invariant span in dimension %d' % (null_dim, Ns.shape[1] + inv_span.shape[1] - inter))

print('7. the orbit (ghost) operator symbol')
for l in (-0.5, -0.25, 0.0):
    kv = rng.normal(size=4)
    S = np.array([[G(odot(kv, e1), odot(kv, e2), l, gi) for e2 in np.eye(4)] for e1 in np.eye(4)])
    scal = 2 * (kv @ gi @ kv) * gi
    report('lam = %+.2f: S(k) %s a multiple of g^{-1} on xi-space (|S - 2 g(k,k) g^-1| = %.1e)'
           % (l, 'IS' if l == -0.5 else 'is NOT', np.abs(S - scal).max()),
           (np.abs(S - scal).max() < 1e-10) == (l == -0.5))

print()
print('SUMMARY: %d/%d PASS' % (sum(results), len(results)))
