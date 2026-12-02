"""Referee W5, item 1: the boost threshold coefficients, from explicit generators (own code, no project module).

(a) Dynkin indices of the coset (6,2,2) under SU(4), SU(2)_L, SU(2)_R, from 10x10 generators of so(10) and so(6,4)
    (W3's convention X[A,B] = 1, X[B,A] = -eta_A eta_B on the internal V; h = so(6)+so(4) block-diagonal).
(b) Delta b for vectors that are gauge fields of a compact parent (gyromagnetic ratio 2): (11/3 - 1/6) T.
(c) The sign of the PS-boost-boost 'magnetic' vertex relative to the minimal one, with the positive (majorant) metric:
    compact so(10), K = -tr(XY), is ad-invariant: K(X,[Y,Z]) = +K([X,Y],Z);
    healthy so(6,4) with W3's involutive majorant K = -tr(X Psi Y Psi), Psi = diag(1^6,-1^4): K(X,[Y,Z]) = -K([X,Y],Z).
(d) The sigma-model operator (kappa_b - kappa_h) tr([pi,F]^2): second derivative in pi of K_g(F,F),
    K_g(X,Y) = K(g^-1 X g, g^-1 Y g), g = exp(pi), pi a coset element, F in h.
(e) Background-Feynman-gauge, dimension-4 estimate of the threshold step for a spin coupling s (s = 1 for a gauge
    field): vectors + FP ghosts (4 s^2 - 1/3) T, eaten Goldstones -1/6 T.  s = (1 + r g_b^2/g_h^2)/2, r = ratio of (c).
"""
import sys, json, math, pathlib
import numpy as np
from scipy.linalg import expm
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
rng = np.random.default_rng(20261106)
OUT = {}

def algebra(eta):
    n = len(eta); h, p = [], []
    for A in range(n):
        for B in range(A + 1, n):
            X = np.zeros((n, n)); X[A, B] = 1.0; X[B, A] = -eta[A] * eta[B]
            assert np.allclose(X.T @ np.diag(eta) + np.diag(eta) @ X, 0)
            (h if (A < 6) == (B < 6) else p).append(X)
    return h, p

eta10 = np.ones(10); eta64 = np.array([1.0] * 6 + [-1.0] * 4)
h10, p10 = algebra(eta10); h64, p64 = algebra(eta64)
assert all(np.allclose(a, b) for a, b in zip(h10, h64))          # h is the same set of matrices
print(f'dim h = {len(h10)}, dim coset = {len(p10)} (so(10)) / {len(p64)} (so(6,4))')

# su(4) = so(6) on indices 0..5; su(2)_L, su(2)_R = (anti-)self-dual so(4) on indices 6..9
def X(i, j):
    M = np.zeros((10, 10)); M[i, j] = 1.0; M[j, i] = -1.0; return M
su4 = [X(i, j) / math.sqrt(2) for i in range(6) for j in range(i + 1, 6)]        # i X/sqrt2 has tr_6 (tX tX) = 1 -> T(6)=1
o = 6
L = [(X(o + 2, o + 3) + X(o + 0, o + 1)) / 2, (X(o + 3, o + 1) + X(o + 0, o + 2)) / 2, (X(o + 1, o + 2) + X(o + 0, o + 3)) / 2]
R = [(X(o + 2, o + 3) - X(o + 0, o + 1)) / 2, (X(o + 3, o + 1) - X(o + 0, o + 2)) / 2, (X(o + 1, o + 2) - X(o + 0, o + 3)) / 2]
comm = lambda a, b: a @ b - b @ a
print('su(2)_L x su(2)_R commute:', max(np.abs(comm(a, b)).max() for a in L for b in R) < 1e-14)
# normalisation: hermitian t = i X; on the vector 10 the 6 and 4 carry T(6) = 1 for su(4) (T(4) = 1/2) and T(4) = 1 for su(2)
T6 = np.mean([-np.trace(x @ x)[()] for x in su4]); T4L = np.mean([-np.trace(x @ x) for x in L])
print(f'normalisation on the vector rep: T_su4(6 + 1+1+1+1) = {T6:.6f} (want 1); T_su2L(4 = (2,2)) = {T4L:.6f} (want 1)')

def basis_on(space):
    """orthonormal (Frobenius) basis of a list of matrices, and the coordinate map"""
    M = np.array([m.reshape(-1) for m in space]); Q, _ = np.linalg.qr(M.T)
    return Q                                                           # columns
def T_index(gens, space):
    Q = basis_on(space)
    tot = 0.0
    for x in gens:
        A = np.array([Q.T @ comm(x, Q[:, k].reshape(10, 10)).reshape(-1) for k in range(Q.shape[1])]).T
        tot += -np.trace(A @ A)
    return tot / len(gens)
res = {}
for name, (h, p) in {'so(10)': (h10, p10), 'so(6,4)': (h64, p64)}.items():
    r = dict(T_su4_adj_h=T_index(su4, h), T_su4_coset=T_index(su4, p), T_su2L_adj_h=T_index(L, h),
             T_su2L_coset=T_index(L, p), T_su2R_coset=T_index(R, p))
    res[name] = r
    print(f'{name}: T_su4(h) = {r["T_su4_adj_h"]:.6f} (adjoint 15 -> 4), T_su4(coset) = {r["T_su4_coset"]:.6f}; '
          f'T_su2L(h) = {r["T_su2L_adj_h"]:.6f} (adjoint 3 -> 2), T_su2L(coset) = {r["T_su2L_coset"]:.6f}, '
          f'T_su2R(coset) = {r["T_su2R_coset"]:.6f}')
OUT['dynkin'] = res
T = np.array([res['so(6,4)']['T_su4_coset'], res['so(6,4)']['T_su2L_coset'], res['so(6,4)']['T_su2R_coset']])
print(f'C2 of the parent in this normalisation, T(adj h) + T(coset): su(4) {res["so(10)"]["T_su4_adj_h"] + T[0]:.4f}, '
      f'su(2) {res["so(10)"]["T_su2L_adj_h"] + T[1]:.4f} (SO(10): 8, 8 -> 11/3 x 8 = 88/3)')
db_compact = (11 / 3 - 1 / 6) * T
print(f'(b) compact-parent gauge vectors + eaten Goldstones: Delta b = (11/3 - 1/6) T = {np.round(db_compact, 9).tolist()} '
      '(W5 P4: (14, 21, 21))')
OUT['T_coset'] = T.tolist(); OUT['db_compact'] = db_compact.tolist()

# (c) the magnetic vertex sign with the positive metric
Psi = np.diag(eta64)
K10 = lambda a, b: -np.trace(a @ b)                         # SO(10): -tr, ad-invariant, positive
K64 = lambda a, b: -np.trace(a @ Psi @ b @ Psi)             # W3's involutive majorant on so(6,4)
for h, p, K, name in ((h10, p10, K10, 'so(10), K = -tr XY'), (h64, p64, K64, 'so(6,4), K = -tr X Psi Y Psi')):
    pos_h = min(K(x, x) for x in h); pos_p = min(K(y, y) for y in p)
    ratios = []
    for _ in range(200):
        x = sum(rng.normal() * m for m in h); y = sum(rng.normal() * m for m in p); z = sum(rng.normal() * m for m in p)
        a = K(x, comm(y, z)); b = K(comm(x, y), z)
        ratios.append(a / b)
    ratios = np.array(ratios)
    print(f'(c) {name}: K positive on h and coset: {pos_h > 0 and pos_p > 0} (min {pos_h:.1f}, {pos_p:.1f}); '
          f'K(X,[Y,Z]) / K([X,Y],Z) over 200 random triples: [{ratios.min():+.12f}, {ratios.max():+.12f}]')
    OUT[f'ratio {name}'] = [float(ratios.min()), float(ratios.max())]
    # the same-coordinates commutator: [Y,Z] in so(6,4) vs so(10) for the same off-diagonal block b, c
bmat = rng.normal(size=(6, 4)); cmat = rng.normal(size=(6, 4))
def emb(b, sym):
    M = np.zeros((10, 10)); M[:6, 6:] = b; M[6:, :6] = (b.T if sym else -b.T); return M
d = comm(emb(bmat, True), emb(cmat, True)) + comm(emb(bmat, False), emb(cmat, False))
print(f'    [B,C]_(6,4) + [B,C]_(10) for the same real coordinates (b, c): max |.| = {np.abs(d).max():.1e}  (they are opposite)')
a1 = sum(rng.normal() * m for m in h10)
d2 = comm(a1, emb(bmat, True))[:6, 6:] - comm(a1, emb(bmat, False))[:6, 6:]
print(f'    h acts on the coset coordinates b identically in both: max |difference| = {np.abs(d2).max():.1e}')

# (d) the sigma-model operator: K_g(F,F) with g = exp(eps pi), second derivative at eps = 0
def Kg(K, F, pi, eps):
    g = expm(eps * pi); gi = np.linalg.inv(g)
    Fg = gi @ F @ g
    return K(Fg, Fg)
for p, K, name in ((p10, K10, 'so(10), G-invariant metric'), (p64, K64, 'so(6,4), involutive majorant')):
    vals = []
    for _ in range(20):
        F = sum(rng.normal() * m for m in L)                        # an su(2)_L background field strength
        pi = sum(rng.normal() * m for m in p); pi /= math.sqrt(K(pi, pi))
        e = 1e-3
        d2K = (Kg(K, F, pi, e) - 2 * Kg(K, F, pi, 0.0) + Kg(K, F, pi, -e)) / e**2
        cp = comm(pi, F)
        vals.append(d2K / (2 * K(cp, cp)))                          # in units of |[pi,F]|^2
    vals = np.array(vals)
    print(f'(d) {name}: coefficient of |[pi,F]|^2 in K_g(F,F) at second order (units of K([pi,F],[pi,F])): '
          f'[{vals.min():+.6f}, {vals.max():+.6f}]')
    OUT[f'sigma operator {name}'] = [float(vals.min()), float(vals.max())]

# (e) the dimension-4, background-Feynman-gauge estimate
def db_of(r, x):
    s = (1 + r * x) / 2
    return (4 * s * s - 1 / 3 - 1 / 6) * T, s
for r, nm in ((+1, 'compact (r = +1)'), (-1, 'healthy noncompact (r = -1)')):
    for x in (1.0, 0.9, 1.1):
        db, s = db_of(r, x)
        print(f'(e) {nm}, g_b^2/g_h^2 = {x}: spin coupling s = {s:+.3f}; Delta b = {np.round(db, 4).tolist()}')
OUT['db_noncompact_equal'] = db_of(-1, 1.0)[0].tolist()
print('    calibration: s = 1 gives 11/3 T for vectors + ghosts (4 paramagnetic - 1/3 diamagnetic), the textbook split.')
json.dump(OUT, open(HERE / 'ref_dbeta_output.json', 'w'), indent=1)
print('done')
