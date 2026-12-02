# Suggestion 2 of the external referee (18 Nov 2026): a BRST origin of the spinor module?
# Exploratory, not registered. Run: py -3.11 brst_check.py > brst_check_output.txt
# V = Sym^2(R^{1,3}) with G = G_{-1/2}; k null, l null with <k,l> = 1; e1, e2 transverse.
#   N  = k (.) V                      gauge plane (ghost directions)
#   N' = span(l(.)l, l(.)e1, l(.)e2, e1e1+e2e2)   candidate dual null plane (antighost / gauge-condition directions)
#   TT = span(e1e1-e2e2, e1(.)e2)     the two graviton polarisations
import itertools, numpy as np
np.set_printoptions(linewidth=150, suppress=True, precision=4)
eta = np.diag([-1.0, 1, 1, 1])
idx = [(i, j) for i in range(4) for j in range(i, 4)]
def Emat(i, j):
    M = np.zeros((4, 4)); M[i, j] = 1; M[j, i] = 1; return M
E = [Emat(i, j) for (i, j) in idx]
def Gf(h, hp, lam=-0.5): return np.trace(eta @ h @ eta @ hp) + lam * np.trace(eta @ h) * np.trace(eta @ hp)
def sym(a, b): return np.outer(a, b) + np.outer(b, a)
k = np.array([1.0, 0, 0, 1]); l = np.array([-0.5, 0, 0, 0.5]); e1 = np.array([0.0, 1, 0, 0]); e2 = np.array([0.0, 0, 1, 0])
dot = lambda a, b: a @ eta @ b
print('<k,k> =', dot(k, k), ' <l,l> =', dot(l, l), ' <k,l> =', dot(k, l))
N = [sym(k, k) / 2, sym(k, e1), sym(k, e2), sym(k, l)]
Np = [sym(l, l) / 2, sym(l, e1), sym(l, e2), np.outer(e1, e1) + np.outer(e2, e2)]
TT = [np.outer(e1, e1) - np.outer(e2, e2), sym(e1, e2)]
gm = lambda A, B, lam=-0.5: np.array([[Gf(a, b, lam) for b in B] for a in A])
print('(1) G on N:\n', gm(N, N)); print('    G on N\':\n', gm(Np, Np)); print('    pairing N x N\':\n', gm(N, Np))
print('    G on TT:\n', gm(TT, TT), '\n    TT orthogonal to N and N\':', np.allclose(gm(TT, N), 0) and np.allclose(gm(TT, Np), 0))
for lam in (-0.45, -1.0):
    print(f'    at lambda = {lam}: N null: {np.allclose(gm(N, N, lam), 0)}, N\' null: {np.allclose(gm(Np, Np, lam), 0)}')
rng = np.random.default_rng(3)
ok = True
for t in range(20):
    h = rng.normal(size=(4, 4)); h = h + h.T; xi = rng.normal(size=4)
    F = (eta @ k) @ h @ (eta @ xi) - 0.5 * dot(k, xi) * np.trace(eta @ h)        # de Donder functional (i_k h - tr h k/2)(xi)
    ok &= abs(F - Gf(h, sym(k, xi)) / 2) < 1e-10
print('(2) de Donder condition F_xi(h) = G(h, k(.)xi)/2 for random h, xi:', ok)

# Clifford algebra of (V, G): orthonormal basis, ten 32x32 gamma matrices
Gram = gm(E, E)
w, O = np.linalg.eigh(Gram)
f = [sum(O[a, c] * E[a] for a in range(10)) / np.sqrt(abs(w[c])) for c in range(10)]
sg = np.sign(w)
print('    signature of G:', (int((sg > 0).sum()), int((sg < 0).sum())))
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
Gam = []
for j in range(5):
    Gam.append(kron(*([sz] * j + [sx] + [s0] * (4 - j)))); Gam.append(kron(*([sz] * j + [sy] + [s0] * (4 - j))))
gam = [Gam[c] if sg[c] > 0 else 1j * Gam[c] for c in range(10)]
def cl(v): return sum(sg[c] * Gf(f[c], v) * gam[c] for c in range(10))
h1 = rng.normal(size=(4, 4)); h1 = h1 + h1.T; h2 = rng.normal(size=(4, 4)); h2 = h2 + h2.T
print('    {c(u),c(v)} = 2 G(u,v):', np.allclose(cl(h1) @ cl(h2) + cl(h2) @ cl(h1), 2 * Gf(h1, h2) * np.eye(32)))
a = [cl(n) for n in N]; b = [cl(n) for n in Np]; t = [cl(x) for x in TT]
def nullsp(Ms, tol=1e-9):
    A = np.vstack(Ms); u, s, vh = np.linalg.svd(A); r = int((s > tol).sum()); return vh[r:].conj().T
def rk(M, tol=1e-9): return int((np.linalg.svd(M, compute_uv=False) > tol).sum())
print('(3) the four c(n), n in N: anticommute and square to zero:',
      all(np.allclose(a[i] @ a[j] + a[j] @ a[i], 0) for i in range(4) for j in range(4)))
print('    the four c(n\'), n\' in N\': the same:', all(np.allclose(b[i] @ b[j] + b[j] @ b[i], 0) for i in range(4) for j in range(4)))
AB = np.array([[np.trace(a[i] @ b[j] + b[j] @ a[i]).real / 32 for j in range(4)] for i in range(4)])
print('    {c(n_i), c(n\'_j)} = 2 G(n_i, n\'_j) 1, matrix of coefficients:\n', AB)
print('    so c(N), c(N\') generate Cl(4,4), and c(TT) generate Cl(2,0); they anticommute with each other:',
      all(np.allclose(x @ y + y @ x, 0) for x in a + b for y in t))
vac = nullsp(b)
print('    vacuum (joint kernel of the c(n\')): dimension', vac.shape[1], '; joint kernel of the c(n):', nullsp(a).shape[1])
states = []
for p in range(5):
    for S in itertools.combinations(range(4), p):
        M = np.eye(32, dtype=complex)
        for i in S: M = M @ a[i]
        states.append((p, M @ vac))
print('    span of {c(n_S) vacuum} over subsets S:', rk(np.hstack([x for _, x in states])), 'of 32   (the Fock space Lambda(N) (x) C^2)')
chi = np.eye(32, dtype=complex)
for c in range(10): chi = chi @ gam[c]
chi = chi / np.sqrt((chi @ chi)[0, 0])
Pp = (np.eye(32) + chi) / 2
cnt = []
for p in range(5):
    blk = np.hstack([x for q, x in states if q == p])
    cnt.append((p, rk(blk), rk(Pp @ blk)))
print('    ghost number p: (p, dim, dim inside S+):', cnt, ' total in S+:', sum(c[2] for c in cnt))

# Lorentz content
def lorentz_gen(mu, nu):                       # so(1,3) generator on covectors, then on Sym^2
    L = np.zeros((4, 4)); L[mu, nu] = eta[nu, nu]; L[nu, mu] = -eta[mu, mu]      # (L)_a^b preserving eta
    return L
def act(L, h): return L @ h + h @ L.T
def spin_lift(L):
    # so(V,G) element X_ab = G(f_a, L.f_b); lift = (1/4) sum_ab s_a s_b X_ab gam_a gam_b
    X = np.array([[Gf(f[c], act(L, f[d])) for d in range(10)] for c in range(10)])
    return sum(sg[c] * sg[d] * X[c, d] * gam[c] @ gam[d] for c in range(10) for d in range(10)) / 4
Jx, Jy, Jz = [spin_lift(lorentz_gen(i, j)) for (i, j) in ((2, 3), (3, 1), (1, 2))]
Kx, Ky, Kz = [spin_lift(lorentz_gen(0, i)) for i in (1, 2, 3)]
# check the lift is a representation: [Jx,Jy] = +-Jz
print('(4) spin lift closes: [Jx,Jy] proportional to Jz:', np.allclose(Jx @ Jy - Jy @ Jx, Jz) or np.allclose(Jx @ Jy - Jy @ Jx, -Jz))
Aop = [(J + 1j * K) / 2 for J, K in ((Jx, Kx), (Jy, Ky), (Jz, Kz))]
Bop = [(J - 1j * K) / 2 for J, K in ((Jx, Kx), (Jy, Ky), (Jz, Kz))]
wv, vv = np.linalg.eigh(chi); Bp = vv[:, wv > 0]
def casimirs(ops):
    C = -sum(o @ o for o in ops); C = Bp.conj().T @ C @ Bp
    ev = np.round(np.linalg.eigvals(C).real, 4); return sorted({float(x): int((ev == x).sum()) for x in set(ev)}.items())
print('    on S+ (16): Casimir of the first su(2):', casimirs(Aop), ' of the second:', casimirs(Bop))
print('    j(j+1): 0.75 is j = 1/2, 3.75 is j = 3/2. So S+ = (3/2,1/2) + (1/2,3/2) would show {0.75: 8, 3.75: 8} twice.')
print('    The exterior algebra of a Lorentz vector ghost, Lambda(C^4) = 2(0,0) + 2(1/2,1/2) + (1,0) + (0,1), has Casimirs {0: 5, 0.75: 8, 2: 3}.')
# ghost number against the boost along k
Hb = spin_lift(lorentz_gen(0, 3))
ABinv = np.linalg.inv(AB)
Ng = sum(ABinv[i, j] * (a[i] @ b[j]) for i in range(4) for j in range(4))   # number operator sum a_i ({a,b}^-1)_ij b_j
print('(5) ghost-number operator has integer spectrum:', sorted(set(np.round(np.linalg.eigvals(Ng).real, 6))))
print('    it commutes with the boost along k:', np.allclose(Ng @ Hb, Hb @ Ng), ' with the rotation about k:', np.allclose(Ng @ Jz, Jz @ Ng),
      ' with the other rotations:', np.allclose(Ng @ Jx, Jx @ Ng))
