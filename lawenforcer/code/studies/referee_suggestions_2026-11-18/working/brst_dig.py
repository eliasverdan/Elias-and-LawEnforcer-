# Digging further on the BRST line (18 Nov 2026, side session). Exploratory, not registered.
# Run: py -3.11 brst_dig.py > brst_dig_output.txt
# PART A. The part of Pati-Salam (K = SO(6) x SO(4), fixed by an observer u) that preserves the gauge plane N_k.
# PART B. The ghost-extended field space as graded-symmetric tensors of the superspace R^{3,1|2}: is the DeWitt form at
#         lambda = -1/2 the restriction of the OSp(3,1|2)-invariant form on SUPERTRACELESS tensors? Is the momentum-space
#         BRST operator k.Q nilpotent at null k as a consequence of the osp algebra?
import itertools, numpy as np
np.set_printoptions(linewidth=160, suppress=True, precision=4)
rng = np.random.default_rng(11)
def rk(M, tol=1e-9):
    s = np.linalg.svd(M, compute_uv=False); return int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
def nullsp(A, tol=1e-9):
    u, s, vh = np.linalg.svd(A); r = int((s > tol * max(1.0, s[0])).sum()); return vh[r:].conj().T

# ---------------------------------------------------------------- PART A
eta = np.diag([-1.0, 1, 1, 1])
def Gf(h, hp, lam=-0.5): return np.trace(eta @ h @ eta @ hp) + lam * np.trace(eta @ h) * np.trace(eta @ hp)
def sym(a, b): return np.outer(a, b) + np.outer(b, a)
u = np.array([1.0, 0, 0, 0]); sp = [np.array([0.0, 1, 0, 0]), np.array([0.0, 0, 1, 0]), np.array([0.0, 0, 0, 1])]
g = eta.copy()
Vp = [np.outer(sp[0], sp[0]) - np.outer(sp[1], sp[1]), sym(sp[0], sp[1]),
      np.outer(sp[0], sp[0]) + np.outer(sp[1], sp[1]) - 2 * np.outer(sp[2], sp[2]), sym(sp[0], sp[2]), sym(sp[1], sp[2]), g + 4 * np.outer(u, u)]
Vm = [sym(u, e) for e in sp] + [g]
basis = Vp + Vm
Gram = np.array([[Gf(a, b) for b in basis] for a in basis]); assert np.allclose(Gram, np.diag(np.diag(Gram)))
sg = np.sign(np.diag(Gram)); f = [basis[c] / np.sqrt(abs(Gram[c, c])) for c in range(10)]
def comp(v): return np.array([sg[c] * Gf(f[c], v) for c in range(10)])
k = np.array([1.0, 0, 0, 1]); l = np.array([-0.5, 0, 0, 0.5]); e1, e2 = sp[0], sp[1]
N = np.array([comp(x) for x in (sym(k, k) / 2, sym(k, e1), sym(k, e2), sym(k, l))]).T          # 10 x 4
TT = np.array([comp(x) for x in (np.outer(e1, e1) - np.outer(e2, e2), sym(e1, e2))]).T
# generators of Lie(K) on coordinates: rotations inside the positive block (0..5) and the negative block (6..9)
def rot(a, b):
    X = np.zeros((10, 10)); X[a, b] = 1; X[b, a] = -1; return X
Kgen = [rot(a, b) for a in range(6) for b in range(a + 1, 6)] + [rot(a, b) for a in range(6, 10) for b in range(a + 1, 10)]
Gd = np.diag(sg)
assert all(np.allclose(X.T @ Gd + Gd @ X, 0) for X in Kgen)
# stabiliser of N: X N inside N  <=>  (1 - P_N) X N = 0
PN = N @ np.linalg.pinv(N)
A = np.array([((np.eye(10) - PN) @ X @ N).ravel() for X in Kgen]).T
coef = nullsp(A)
stab = [sum(c[i] * Kgen[i] for i in range(21)) for c in coef.T]
print('PART A')
print('(A1) stabiliser of the gauge plane N_k in Lie(K): dimension', len(stab))
def span_dim(Ms): return rk(np.array([M.ravel() for M in Ms])) if Ms else 0
comm = [X @ Y - Y @ X for X in stab for Y in stab]
print('     derived algebra: dimension', span_dim(comm), '; centre: dimension',
      coef.shape[1] - rk(np.array([np.concatenate([(sum(c[i] * stab[i] for i in range(len(stab))) @ Y - Y @ sum(c[i] * stab[i] for i in range(len(stab)))).ravel() for Y in stab]) for c in np.eye(len(stab))])))
kill = np.array([[np.trace(sum(np.outer((X @ Z - Z @ X).ravel(), 1).ravel()[:0]) if False else 0) for Z in stab] for X in stab]) if False else None
ad = []
Sm = np.array([M.ravel() for M in stab]).T
for X in stab:
    cols = [np.linalg.lstsq(Sm, (X @ Y - Y @ X).ravel(), rcond=None)[0] for Y in stab]
    ad.append(np.array(cols).T)
Kil = np.array([[np.trace(a @ b) for b in ad] for a in ad])
ev = np.linalg.eigvalsh(Kil)
print('     Killing form: negative', int((ev < -1e-9).sum()), ' zero', int((abs(ev) < 1e-9).sum()), ' positive', int((ev > 1e-9).sum()), ' (compact semisimple part of dimension 6 with a one-dimensional centre is so(4) + so(2))')
# its action on N, on TT, on V+ and V-
Nact = [np.linalg.lstsq(N, X @ N, rcond=None)[0] for X in stab]
print('     acts on N (4 dims) through an algebra of dimension', span_dim(Nact), '; on TT (2 dims) through dimension', span_dim([np.linalg.lstsq(TT, X @ TT, rcond=None)[0] for X in stab]))
# is there a positive definite form on N preserved by the action?
rows = []
for Xn in Nact:
    rows.append(np.kron(Xn.T, np.eye(4)) + np.kron(np.eye(4), Xn.T))
inv = nullsp(np.vstack(rows))
symm = [m.reshape(4, 4) for m in inv.T]
symm = [(m + m.T) / 2 for m in symm if np.linalg.norm(m + m.T) > 1e-8]
print('     invariant symmetric forms on N: ', len(symm), '; definite:', [bool(np.all(np.linalg.eigvalsh(m) > 1e-9) or np.all(np.linalg.eigvalsh(m) < -1e-9)) for m in symm])
print('     projection of the stabiliser to so(6) has dimension', span_dim([X[:6, :6] for X in stab]), ', to so(4) has dimension', span_dim([X[6:, 6:] for X in stab]),
      '; elements acting only on V+:', len(stab) - rk(np.array([X[6:, 6:].ravel() for X in stab])), '; only on V-:', len(stab) - rk(np.array([X[:6, :6].ravel() for X in stab])))
# rotation about the axis of k (a Lorentz generator, which lies in K): is it in the stabiliser?
def lorentz_on_V(Lg):
    return np.array([comp(Lg @ fb + fb @ Lg.T) for fb in f]).T
Lz = np.zeros((4, 4)); Lz[1, 2] = 1; Lz[2, 1] = -1
Jz = lorentz_on_V(Lz)
print('     the rotation about the axis of k lies in the stabiliser:', rk(np.vstack([Sm.T, Jz.ravel()])) == rk(Sm.T),
      '; the other observer rotations:', [rk(np.vstack([Sm.T, lorentz_on_V(Lr).ravel()])) == rk(Sm.T) for Lr in (np.array([[0,0,0,0],[0,0,0,0],[0,0,0,1],[0,0,-1,0.0]]), np.array([[0,0,0,0],[0,0,0,-1],[0,0,0,0],[0,1,0,0.0]]))])
# spinor content
s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def kron(*a):
    m = np.eye(1, dtype=complex)
    for x in a: m = np.kron(m, x)
    return m
Gam = []
for j in range(5):
    Gam.append(kron(*([sz] * j + [sx] + [s0] * (4 - j)))); Gam.append(kron(*([sz] * j + [sy] + [s0] * (4 - j))))
gam = [Gam[c] if sg[c] > 0 else 1j * Gam[c] for c in range(10)]
chi = np.eye(32, dtype=complex)
for c in range(10): chi = chi @ gam[c]
chi = chi / np.sqrt((chi @ chi)[0, 0])
wv, vv = np.linalg.eigh(chi); Bp = vv[:, wv > 0]
def lift(X):
    # X^a_b on coordinates, X^T Gd + Gd X = 0; lift = (1/4) sum X^a_b s_b gam_a gam_b
    return sum(X[a, b] * sg[b] * gam[a] @ gam[b] for a in range(10) for b in range(10)) / 4
SL = [Bp.conj().T @ lift(X) @ Bp for X in stab]
cen_coef = nullsp(np.array([np.concatenate([(ad[i]).ravel()]) for i in range(len(stab))]).T) if False else None
# split: centre (commutes with everything) and semisimple part
cmat = np.array([np.concatenate([(sum(c[i] * stab[i] for i in range(len(stab))) @ Y - Y @ sum(c[i] * stab[i] for i in range(len(stab)))).ravel() for Y in stab]) for c in np.eye(len(stab))])
zc = nullsp(cmat.T)
Z = sum(zc[i, 0] * stab[i] for i in range(len(stab)))
ZS = Bp.conj().T @ lift(Z) @ Bp
zev = np.round(np.linalg.eigvals(ZS).imag, 5); zev = zev / max(abs(zev))
print('(A2) on S+ (16): the central generator has eigenvalues (normalised):', sorted({float(x): int((zev == x).sum()) for x in set(zev)}.items()))
ss = comm
Cas = -sum((Bp.conj().T @ lift(X) @ Bp) @ (Bp.conj().T @ lift(X) @ Bp) for X in [stab[i] for i in range(len(stab))])
# Casimir of the semisimple part with respect to its Killing form: use an orthonormal basis of the derived algebra
Dm = np.array([M.ravel() for M in comm]); uD, sD, vD = np.linalg.svd(Dm, full_matrices=False)
der = [vD[i].reshape(10, 10) for i in range(int((sD > 1e-9).sum()))]
norm = lambda X, Y: -np.trace(X @ Y)
Gk = np.array([[norm(X, Y) for Y in der] for X in der]); Gi = np.linalg.inv(Gk)
C2 = sum(Gi[i, j] * (Bp.conj().T @ lift(der[i]) @ Bp) @ (Bp.conj().T @ lift(der[j]) @ Bp) for i in range(len(der)) for j in range(len(der)))
cev = np.round(np.linalg.eigvals(-C2).real, 4)
print('     Casimir of the six-dimensional part (trace-form normalisation) on S+:', sorted({float(x): int((cev == x).sum()) for x in set(cev)}.items()))
C2N = sum(Gi[i, j] * np.linalg.lstsq(N, der[i] @ N, rcond=None)[0] @ np.linalg.lstsq(N, der[j] @ N, rcond=None)[0] for i in range(len(der)) for j in range(len(der)))
print('     the same Casimir on N (the gauge-parameter index):', sorted(set(np.round(np.linalg.eigvals(-C2N).real, 4))),
      ' so S+ splits into pieces with Casimir 0 (scalars), that of N (vectors) and others (two-forms): forms on R^4 if the multiplicities are 2, 8, 6.')

# ---------------------------------------------------------------- PART B
print('PART B')
# superspace R^{3,1|2}: basis e_0..e_3 even, th_1, th_2 odd; metric g = eta (+) eps
par = np.array([0, 0, 0, 0, 1, 1])
eps = np.array([[0.0, 1], [-1, 0]])
gs = np.zeros((6, 6)); gs[:4, :4] = eta; gs[4:, 4:] = eps
sig = np.diag((-1.0) ** par)
def osp_basis(p):
    # homogeneous X of parity p with g(Xu,v) + (-1)^{p|u|} g(u,Xv) = 0
    idxs = [(i, j) for i in range(6) for j in range(6) if (par[i] + par[j]) % 2 == p]
    rows = []
    for a in range(6):
        for b in range(6):
            row = np.zeros(len(idxs))
            for n_, (i, j) in enumerate(idxs):
                # X = E_ij: X e_a = delta_ja e_i ;  g(X e_a, e_b) = delta_ja g[i,b] ;  g(e_a, X e_b) = delta_jb g[a,i]
                row[n_] = (1 if j == a else 0) * gs[i, b] + ((-1) ** (p * par[a])) * (1 if j == b else 0) * gs[a, i]
            rows.append(row)
    ns = nullsp(np.array(rows))
    out = []
    for c in ns.T:
        X = np.zeros((6, 6))
        for n_, (i, j) in enumerate(idxs): X[i, j] = c[n_]
        out.append(X)
    return out
even, odd = osp_basis(0), osp_basis(1)
print('(B1) osp(3,1|2): even dimension', len(even), '(so(3,1) + sp(2) = 6 + 3), odd dimension', len(odd), '(4 x 2 = 8)')
# module V (x) V with parity; rho(X)(u (x) v) = Xu (x) v + (-1)^{|X||u|} u (x) Xv
P2 = np.array([(par[a] + par[b]) % 2 for a in range(6) for b in range(6)])
def rho(X, p): return np.kron(X, np.eye(6)) + np.kron(np.linalg.matrix_power(sig, p), X)
# graded symmetriser tau(e_a (x) e_b) = (-1)^{|a||b|} e_b (x) e_a
tau = np.zeros((36, 36))
for a in range(6):
    for b in range(6):
        tau[b * 6 + a, a * 6 + b] = (-1) ** (par[a] * par[b])
Sy = nullsp(tau - np.eye(36)).real                           # 36 x 19, basis of graded-symmetric tensors
Sy, _ = np.linalg.qr(Sy)
# make the basis homogeneous in parity
Pm = np.diag((-1.0) ** P2)
wS, vS = np.linalg.eigh(Sy.T @ Pm @ Sy); Sy = Sy @ vS; pS = np.where(wS > 0, 0, 1)
print('     graded-symmetric tensors: even dimension', int((pS == 0).sum()), ', odd dimension', int((pS == 1).sum()))
def rep(X, p): return Sy.T @ rho(X, p) @ Sy
gens = [(rep(X, 0), 0) for X in even] + [(rep(X, 1), 1) for X in odd]
assert all(np.allclose(Sy @ (Sy.T @ rho(X, p) @ Sy), rho(X, p) @ Sy, atol=1e-9) for X, p in [(X, 0) for X in even] + [(X, 1) for X in odd])
d = Sy.shape[1]
# invariant even bilinear forms beta: beta(Xm, m') + (-1)^{|X||m|} beta(m, Xm') = 0, beta(m,m') = 0 unless |m| = |m'|
unk = [(i, j) for i in range(d) for j in range(d) if pS[i] == pS[j]]
rows = []
for (R, p) in gens:
    for i in range(d):
        for j in range(d):
            row = np.zeros(len(unk)); hit = False
            for n_, (a, b) in enumerate(unk):
                v = 0.0
                if b == j: v += R[a, i]                                   # beta(X m_i, m_j) = sum_a R[a,i] beta[a,j]
                if a == i: v += ((-1) ** (p * pS[i])) * R[b, j]          # beta(m_i, X m_j)
                if v != 0: row[n_] = v; hit = True
            if hit: rows.append(row)
ns = nullsp(np.array(rows))
print('     invariant even bilinear forms on the graded-symmetric tensors: dimension', ns.shape[1], '(expected 2: str(HH\') and str H str H\')')
# invariant linear functional (the supertrace)
tf = nullsp(np.vstack([R.T for (R, p) in gens]))
print('     invariant linear functionals: dimension', tf.shape[1])
t = tf[:, 0]
ker = nullsp(t.reshape(1, -1)).real
kpar = np.round(ker.T @ np.diag((-1.0) ** pS) @ ker); wk, vk = np.linalg.eigh(ker.T @ np.diag((-1.0) ** pS) @ ker); ker = ker @ vk; kp = np.where(wk > 0, 0, 1)
print('     supertraceless tensors: even dimension', int((kp == 0).sum()), ', odd dimension', int((kp == 1).sum()))
forms = []
for c in ns.T:
    Bf = np.zeros((d, d))
    for n_, (a, b) in enumerate(unk): Bf[a, b] = c[n_]
    forms.append(Bf)
restr = [ker.T @ Bf @ ker for Bf in forms]
print('     the invariant forms restricted to the supertraceless tensors span dimension', rk(np.array([r.ravel() for r in restr])))
Br = max(restr, key=lambda r: np.linalg.norm(r))
ke = ker[:, kp == 0]                                           # even supertraceless part, 10-dim, in the Sy basis
# identify it with Sym^2(R^4): the component h^{mu nu} of the tensor
def hpart(vec19):
    T = (Sy @ vec19).reshape(6, 6); return T[:4, :4]
H = [hpart(ke[:, i]) for i in range(ke.shape[1])]
print('     the even supertraceless tensors project onto Sym^2(R^4) isomorphically:', rk(np.array([h.ravel() for h in H])) == 10)
Bee = ke.T @ np.diag(np.ones(d)) @ np.zeros((d, d)) @ ke if False else (ke.T @ max(forms, key=lambda r: np.linalg.norm(ker.T @ r @ ker)) @ ke)
# fit Bee(i,j) = a * [ tr(eta h_i eta h_j) + lam tr(eta h_i) tr(eta h_j) ]   (h has upper indices here; eta = eta^-1)
A1 = np.array([[np.trace(eta @ H[i] @ eta @ H[j]) for j in range(10)] for i in range(10)])
A2 = np.array([[np.trace(eta @ H[i]) * np.trace(eta @ H[j]) for j in range(10)] for i in range(10)])
sol, res, _, _ = np.linalg.lstsq(np.array([A1.ravel(), A2.ravel()]).T, Bee.ravel(), rcond=None)
fit = np.abs(sol[0] * A1 + sol[1] * A2 - Bee).max()
print('(B2) restricted to the graviton part, the invariant form is a * (tr(hh\') + lam tr h tr h\') with lam = %.6f   (fit error %.1e)' % (sol[1] / sol[0], fit))
ev = np.linalg.eigvalsh((Bee + Bee.T) / 2) * np.sign(sol[0])
print('     signature of that form on the graviton part:', (int((ev > 1e-9).sum()), int((ev < -1e-9).sum())))
# (B3) the momentum-space BRST operators Q_alpha = k_mu Q^{mu alpha} and their squares
# odd generators: X maps e_mu <-> theta. Build Q^{mu alpha}: the odd generator with X theta_alpha = e_mu (and the adjoint part fixed by the osp condition)
def odd_gen(mu, al):
    for comb in [None]:
        rows = []; tgt = []
        Mx = np.array([X.ravel() for X in odd]).T
        # choose the combination whose block (even row, odd column) is E_{mu, 4+al}
        blk = np.array([X[:4, 4:].ravel() for X in odd]).T
        want = np.zeros((4, 2)); want[mu, al] = 1
        c = np.linalg.lstsq(blk, want.ravel(), rcond=None)[0]
        return sum(c[i] * odd[i] for i in range(len(odd)))
def Qk(kv, al): return sum(kv[mu] * odd_gen(mu, al) for mu in range(4))
for name, kv in (('null k = (1,0,0,1)', np.array([1.0, 0, 0, 1])), ('timelike k = (1,0,0,0)', np.array([1.0, 0, 0, 0])), ('spacelike k = (0,1,0,0)', np.array([0.0, 1, 0, 0]))):
    Q0, Q1 = Qk(kv, 0), Qk(kv, 1)
    k2 = kv @ eta @ kv
    R0, R1 = ker.T @ rep(Q0, 1) @ ker, ker.T @ rep(Q1, 1) @ ker
    print(f'(B3) {name}: <k,k> = {k2:+.0f};  |Q_1^2| = {np.abs(R0 @ R0).max():.2e}, |Q_2^2| = {np.abs(R1 @ R1).max():.2e}, |Q_1 Q_2 + Q_2 Q_1| = {np.abs(R0 @ R1 + R1 @ R0).max():.2e} on the supertraceless tensors')
    if abs(k2) < 1e-12:
        # image of the even (graviton-type) part under Q: does h -> ghost reproduce the pattern k (.) c, and which h are annihilated?
        ke_idx = np.where(kp == 0)[0]; ko_idx = np.where(kp == 1)[0]
        Qeo = R0[np.ix_(ke_idx, ko_idx)]                       # odd -> even: delta h from the ghosts
        img = [hpart((ker[:, ke_idx] @ Qeo)[:, j]) for j in range(len(ko_idx))]
        img = [m for m in img if np.linalg.norm(m) > 1e-9]
        gauge = [np.outer(kv, x) + np.outer(x, kv) for x in np.eye(4)]      # the tensor has upper indices, and Q carries k with an upper index
        G1 = np.array([m.ravel() for m in gauge]); I1 = np.array([m.ravel() for m in img])
        print('     image of the ghosts in the graviton part under Q_1: dimension', rk(I1), '; contained in k (.) V:', rk(np.vstack([G1, I1])) == rk(G1))
