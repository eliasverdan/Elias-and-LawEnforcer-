# Test MAS, rung B5 (polarisation field P) and the counts of part C.
# Written 20 Nov 2026 BEFORE the first run.  Run: py -3.11 mas_b5_projected.py  (output -> mas_b5_projected_output.txt)
# Model: flat spacetime, E = R^{6,4} in a G-orthonormal frame, I = diag(1^6,-1^4); P(x) = g(x).P0, g(x) = exp(phi(x)),
# phi(x) in p a random quadratic polynomial in x.  alpha = g^-1 dg = alpha_k + alpha_p; projected connection A = alpha_k
# (frame form), or A_amb = (1/2) eps d eps with eps = g I g^-1 (ambient form).
#
# EXPECTED OUTCOMES (stated before the first run; not edited afterwards)
#  B5a F(A) = dA + A^A computed by finite differences equals -[alpha_p, alpha_p] (frame form) and
#      (1/4)[d eps, d eps] (ambient form), to finite-difference accuracy (<1e-5 relative).
#  B5b F is NON-ZERO on flat spacetime for generic P(x); no linear term: |F(s phi)| scales as s^2.
#  B5c pointwise: for 4 generic beta_mu in p the six F_mu_nu = -[beta_mu,beta_nu] are independent (span 6) and
#      generate all of k (21).  The map beta -> F (96 -> 126 components) has Jacobian rank < 126 (prediction: 96 or a
#      little less), so F obeys pointwise algebraic constraints; the linear span of its image is all 126.
#  B5d for polarisations in the Lorentz orbit of the observer's (beta in rho(boosts)) F lies in rho(so(3)): span 3;
#      adding the rotation-invariant direction of p: algebra generated stays small (prediction: 3 or 6; uncertain).
#  B5e the G-skew part of rho(gl(4)) [found 15-dim in mas_b_algebra, against my expectation of 6] generates so(6,4)
#      (45); its k-part for the observer generates a 9-dim algebra so(4)+so(3) (prediction after seeing run 1 of the
#      other script: 9).
#  B5f k = spin 1 x3 + spin 2 + spin 3 under the observer's so(3): the three spin-1 triples generate 9; adding a
#      spin-2 element gives 21; adding a spin-3 element gives 16 (so(5)+so(4)).
#  C   counts printed: jets of N functions against gauge classes of jets of K-connections.
import numpy as np, itertools
from math import comb
from scipy.linalg import expm, null_space
rng = np.random.default_rng(1120)
out = open(__file__.replace('.py', '_output.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
def rank(M, tol=1e-9): return int(np.linalg.matrix_rank(np.atleast_2d(M), tol))
def span_rank(mats): return rank(np.array([m.ravel() for m in mats])) if len(mats) else 0
def comm(a, b): return a @ b - b @ a
def basis_of(mats):
    b = []
    for m in mats:
        if span_rank(b + [m]) > len(b): b.append(m)
    return b
def closure(gens):
    basis = basis_of(gens); changed = True
    while changed:
        changed = False
        for a, b in itertools.combinations(list(basis), 2):
            m = comm(a, b)
            if span_rank(basis + [m]) > len(basis): basis.append(m); changed = True
    return basis

I = np.diag([1.] * 6 + [-1.] * 4)
def kpart(X): return 0.5 * (X + I @ X @ I)
def ppart(X): return 0.5 * (X - I @ X @ I)
def pel(B):                       # B: 6x4 -> element of p (G-skew: X^T I + I X = 0)
    X = np.zeros((10, 10)); X[:6, 6:] = B; X[6:, :6] = B.T; return X
pb = []
for i in range(6):
    for j in range(4):
        B = np.zeros((6, 4)); B[i, j] = 1; pb.append(pel(B))
kb = []
for i in range(10):
    for j in range(i + 1, 10):
        if (i < 6) == (j < 6):
            X = np.zeros((10, 10)); X[i, j] = 1; X[j, i] = -1; kb.append(X)
assert all(np.allclose(x.T @ I + I @ x, 0) for x in pb + kb) and len(kb) == 21 and len(pb) == 24

# ---------- B5a: finite-difference check
phi1 = [pel(rng.normal(size=(6, 4))) * 0.3 for _ in range(4)]
phi2 = [[pel(rng.normal(size=(6, 4))) * 0.3 for _ in range(4)] for _ in range(4)]
phi0 = pel(rng.normal(size=(6, 4))) * 0.2
def g_of(x, s=1.0):
    ph = phi0 * 0 + sum(x[m] * phi1[m] for m in range(4)) + 0.5 * sum(x[m] * x[n] * (phi2[m][n] + phi2[n][m]) for m in range(4) for n in range(4))
    return expm(s * ph)
def d4(f, x, m, h):               # 4th-order central difference
    e = np.zeros(4); e[m] = h
    return (-f(x + 2 * e) + 8 * f(x + e) - 8 * f(x - e) + f(x - 2 * e)) / (12 * h)
h1 = 2e-3
def alpha(x, m, s=1.0):
    g = g_of(x, s); return np.linalg.inv(g) @ d4(lambda y: g_of(y, s), x, m, h1)
def Afr(x, m, s=1.0): return kpart(alpha(x, m, s))
def Ffr(x, m, n, s=1.0):
    h2 = 2e-2
    return d4(lambda y: Afr(y, n, s), x, m, h2) - d4(lambda y: Afr(y, m, s), x, n, h2) + comm(Afr(x, m, s), Afr(x, n, s))
x0 = np.array([0.31, -0.22, 0.17, 0.4])
err = 0; nrm = 0; Fvals = {}
for m, n in itertools.combinations(range(4), 2):
    F = Ffr(x0, m, n); bm, bn = ppart(alpha(x0, m)), ppart(alpha(x0, n))
    pred = -comm(bm, bn); Fvals[(m, n)] = F
    err = max(err, np.abs(F - pred).max()); nrm = max(nrm, np.abs(pred).max())
    assert np.allclose(ppart(F), 0, atol=1e-6)
P('B5a frame form: max |F_fd - (-[alpha_p,alpha_p])| = %.2e ; max |F| = %.3f ; F is k-valued: True' % (err, nrm))
def eps_of(x): g = g_of(x); return g @ I @ np.linalg.inv(g)
def Aamb(x, m): return 0.5 * eps_of(x) @ d4(eps_of, x, m, h1)
err2 = 0; nrm2 = 0
for m, n in itertools.combinations(range(4), 2):
    h2 = 2e-2
    F = d4(lambda y: Aamb(y, n), x0, m, h2) - d4(lambda y: Aamb(y, m), x0, n, h2) + comm(Aamb(x0, m), Aamb(x0, n))
    pred = 0.25 * comm(d4(eps_of, x0, m, h1), d4(eps_of, x0, n, h1))
    err2 = max(err2, np.abs(F - pred).max()); nrm2 = max(nrm2, np.abs(pred).max())
    g = g_of(x0)
    assert np.allclose(np.linalg.inv(g) @ F @ g, Fvals[(m, n)], atol=1e-5)   # same curvature, conjugated
P('B5a ambient form: max |F_fd - (1/4)[d eps, d eps]| = %.2e ; max |F| = %.3f ; conjugate to the frame form: True' % (err2, nrm2))
P('B5a span of the six F_mu_nu at the point: dim', span_rank(list(Fvals.values())), '; Lie algebra they generate: dim', len(closure(list(Fvals.values()))))

# ---------- B5b: no linear term
xs = np.array([0.0, 0.0, 0.0, 0.0])
def Fnorm(s): return max(np.abs(Ffr(xs, m, n, s)).max() for m, n in itertools.combinations(range(4), 2))
f1, f2, f3 = Fnorm(0.2), Fnorm(0.1), Fnorm(0.05)
P('B5b |F| at s = 0.2, 0.1, 0.05: %.4e %.4e %.4e ; ratios %.3f %.3f (4 = quadratic, 2 = linear)' % (f1, f2, f3, f1 / f2, f2 / f3))

# ---------- B5c: pointwise structure of F = -[beta,beta]
def Fmap(betas):
    return np.concatenate([np.array([np.sum(-comm(betas[m], betas[n]) * kx) / 2 for kx in kb]) for m, n in itertools.combinations(range(4), 2)])
def betas_from(v): return [sum(v[24 * m + a] * pb[a] for a in range(24)) for m in range(4)]
v0 = rng.normal(size=96)
F0 = Fmap(betas_from(v0))
Jac = np.zeros((126, 96))
for a in range(96):
    e = np.zeros(96); e[a] = 1e-6
    Jac[:, a] = (Fmap(betas_from(v0 + e)) - Fmap(betas_from(v0 - e))) / 2e-6
sv = np.linalg.svd(Jac, compute_uv=False)
P('B5c Jacobian of beta -> F at a generic point: rank', int((sv > 1e-6 * sv[0]).sum()), 'of min(96,126); smallest singular values', np.round(sv[-4:], 6))
samples = np.array([Fmap(betas_from(rng.normal(size=96))) for _ in range(300)])
P('B5c linear span of the image of beta -> F in Lambda^2 (x) k: dim', rank(samples, 1e-8), 'of 126')
bet = betas_from(v0); Fs = [-comm(bet[m], bet[n]) for m, n in itertools.combinations(range(4), 2)]
P('B5c generic point: span of F_mu_nu: dim', span_rank(Fs), '; generated Lie algebra: dim', len(closure(Fs)))

# ---------- B5d / B5e / B5f need the tensor realisation: rebuild Sym^2 and pass to the G-orthonormal observer frame
eta = np.diag([1., -1., -1., -1.])
pairs = [(a, b) for a in range(4) for b in range(a, 4)]
def Bm(a, b):
    m = np.zeros((4, 4)); m[a, b] = 1; m[b, a] = 1; return m
Bs = [Bm(a, b) for a, b in pairs]
def vec(h): return np.array([h[a, b] for a, b in pairs])
G = np.array([[np.trace(eta @ x @ eta @ y) - 0.5 * np.trace(eta @ x) * np.trace(eta @ y) for y in Bs] for x in Bs])
def rho(A): return np.array([vec(-(A.T @ b + b @ A)) for b in Bs]).T
Vp = [Bm(1, 2), Bm(1, 3), Bm(2, 3), np.diag([0, 1., -1, 0]), np.diag([0, 1., 1, -2]), np.diag([1, 1 / 3, 1 / 3, 1 / 3])]
Vm = [Bm(0, 1), Bm(0, 2), Bm(0, 3), eta.copy()]
S = np.array([vec(h) for h in Vp + Vm]).T
S = S / np.sqrt(np.abs(np.diag(S.T @ G @ S)))
assert np.allclose(S.T @ G @ S, I)
Si = np.linalg.inv(S)
def fr(X): return Si @ X @ S
def Jgen(i):
    m = np.zeros((4, 4)); j, k = [(1, 2), (2, 0), (0, 1)][i]; m[1 + j, 1 + k] = -1; m[1 + k, 1 + j] = 1; return m
def Kgen(i):
    m = np.zeros((4, 4)); m[0, 1 + i] = 1; m[1 + i, 0] = 1; return m
rJ = [fr(rho(Jgen(i))) for i in range(3)]; rK = [fr(rho(Kgen(i))) for i in range(3)]
assert all(np.allclose(ppart(x), 0) for x in rJ) and all(np.allclose(kpart(x), 0) for x in rK)
# B5d
bb = [sum(rng.normal() * x for x in rK) for _ in range(4)]
Fo = [-comm(bb[m], bb[n]) for m, n in itertools.combinations(range(4), 2)]
P('B5d beta in rho(boosts) (P = observer polarisation of a varying u): span F dim', span_rank(Fo), '; inside rho(so(3)):', span_rank(Fo + rJ) == 3)
# rotation-invariant direction of p
Mx = np.array([np.concatenate([comm(j, x).ravel() for j in rJ]) for x in pb]).T
nsx = null_space(Mx, 1e-9); s_inv = sum(nsx[a, 0] * pb[a] for a in range(24))
P('B5d dim of the rotation-invariant part of p:', nsx.shape[1])
bb2 = [sum(rng.normal() * x for x in rK) + rng.normal() * s_inv for _ in range(4)]
Fo2 = [-comm(bb2[m], bb2[n]) for m, n in itertools.combinations(range(4), 2)]
P('B5d beta in rho(boosts) + invariant direction: span F dim', span_rank(Fo2), '; generated algebra dim', len(closure(Fo2)),
  '; algebra generated by rho(K_i) and the invariant direction: dim', len(closure(rK + [s_inv])))
# B5e
E16 = []
for i in range(16):
    m = np.zeros((4, 4)); m[i // 4, i % 4] = 1; E16.append(fr(rho(m)))
skew = [0.5 * (r - I @ r.T @ I) for r in E16]
P('B5e G-skew parts of rho(gl(4)): dim', span_rank(skew), '; generated algebra dim', len(closure(skew)))
ksk = basis_of([kpart(x) for x in skew])
P('B5e their k-parts (observer): dim', len(ksk), '; generated algebra dim', len(closure(ksk)),
  '; contains all of so(V_-):', span_rank(closure(ksk) + [x for x in kb if abs(x[6:, 6:]).sum() > 0]) == len(closure(ksk)))
# B5f
kB = np.array([m.ravel() for m in kb]).T
def kc(m): return np.linalg.lstsq(kB, m.ravel(), rcond=None)[0]
C = np.zeros((21, 21))
for x in rJ:
    ad = np.array([kc(comm(x, m)) for m in kb]).T; C -= ad @ ad
w, U = np.linalg.eig(C); w = w.real; U = U.real
def part(j): return [sum(U[a, c] * kb[a] for a in range(21)) for c in range(21) if abs(w[c] - j * (j + 1)) < 1e-6]
s1, s2, s3 = part(1), part(2), part(3)
P('B5f spin-1, spin-2, spin-3 parts of k: dims', len(s1), len(s2), len(s3))
a1 = closure(s1)
P('B5f algebra generated by the spin-1 part: dim', len(a1), '; + one spin-2 element: dim', len(closure(a1 + [s2[0]])),
  '; + one spin-3 element: dim', len(closure(a1 + [s3[0]])))

# ---------- C: counts
P('C  components: K-connection 4*21 =', 4 * 21, '; modulo gauge', 4 * 21 - 21, '; polarisations 2*21 =', 42,
  '; P:', 6 * 4, '; affine connection:', 64, '; so(6,4) connection:', 4 * 45, '; gl(10) connection:', 400, '; metric: 10, mod diffeos 6, polarisations 2')
def jets(N, r): return N * comb(r + 4, 4)
def conn_classes(s): return 84 * comb(s + 4, 4) - 21 * (comb(s + 5, 4) - 1)
for N in (3, 13, 24, 62, 63, 64, 84):
    row = []
    for r in (5, 20, 80, 320):
        row.append('%s' % ('>=' if jets(N, r) >= conn_classes(r - 1) else '<'))
    P('C  N = %3d fields, operator of order 1: dim J^r(fields) vs gauge classes of J^(r-1)(connections), r = 5,20,80,320: %s' % (N, ' '.join(row)))
out.close()
