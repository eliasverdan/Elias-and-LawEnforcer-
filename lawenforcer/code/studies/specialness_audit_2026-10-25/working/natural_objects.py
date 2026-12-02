"""NOTE section 4(b): other natural objects of 4D Lorentzian geometry (29 Oct 2026).

For each natural object we build the so(1,3) representation explicitly (tensors as subspaces of tensor powers of
T*, defined by their symmetries and traces; spinors through a real Majorana module), and compute:
  - its Lorentz content (j1, j2) from the two Casimirs;
  - the space of ALL SO+(1,3)-invariant symmetric bilinear forms, and of the O(1,3)-invariant ones (also invariant
    under P = diag(1,-1,-1,-1)), and the signatures their nondegenerate members take (sampled: 4000 random
    members plus the basis forms; signatures can only change across the degenerate locus);
  - det rho(P) and det rho(T) (a reflection must act with det -1 to be compatible with one chiral family: see
    referee_checks.py, part D);
  - the verdict of the one-family criterion (NOTE section 1 and nonblock_embeddings.py):
      N < 8: no (so(N) has rank < 4, the SM algebra does not embed);
      N odd or N = 0 mod 4: no, for EVERY embedding (the spinor is self-conjugate);
      N = 10: yes iff the signature is (6,4), (4,6) or definite;
      N = 14, 18, ...: block embeddings give families plus as many mirrors; non-block not examined.
Run: python natural_objects.py > natural_objects_output.txt
"""
import itertools
import numpy as np

rng = np.random.default_rng(2026)
eta = np.diag([1., -1, -1, -1])
OUT = []


def check(name, cond):
    OUT.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


# so(1,3) generators on vectors: X_ab = E_ab eta_b - E_ba eta_a
pairs4 = list(itertools.combinations(range(4), 2))


def Xab(a, b):
    X = np.zeros((4, 4))
    X[a, b] = eta[b, b]
    X[b, a] = -eta[a, a]
    return X


GEN = [Xab(a, b) for a, b in pairs4]
ROT = [Xab(2, 3), -Xab(1, 3), Xab(1, 2)]
BOO = [Xab(0, 1), Xab(0, 2), Xab(0, 3)]
P4 = np.diag([1., -1, -1, -1])
T4 = np.diag([-1., 1, 1, 1])


# ---------------------------------------------------------------- tensor machinery (all indices covariant)
def rho_tensor(X, k):
    """Action of X on (T*)^{(x)k}: derivation built from -X^T."""
    A = -X.T
    I = np.eye(4)
    out = np.zeros((4 ** k, 4 ** k))
    for i in range(k):
        mats = [I] * k
        mats[i] = A
        M = mats[0]
        for m in mats[1:]:
            M = np.kron(M, m)
        out += M
    return out


def group_tensor(A, k):
    B = np.linalg.inv(A).T          # covectors transform with A^{-T}; for P, T this equals A
    M = B
    for _ in range(k - 1):
        M = np.kron(M, B)
    return M


def perm_matrix(perm, k):
    """Matrix of T_{i1..ik} -> T_{i_perm(1)..i_perm(k)} on (R^4)^{(x)k}."""
    n = 4 ** k
    M = np.zeros((n, n))
    for idx in itertools.product(range(4), repeat=k):
        src = sum(idx[j] * 4 ** (k - 1 - j) for j in range(k))
        new = tuple(idx[perm[j]] for j in range(k))
        dst = sum(new[j] * 4 ** (k - 1 - j) for j in range(k))
        M[dst, src] = 1
    return M


def trace_matrix(k, i, j):
    """Contraction eta^{ab} on slots i, j: (R^4)^k -> (R^4)^{k-2}."""
    rest = [s for s in range(k) if s not in (i, j)]
    M = np.zeros((4 ** (k - 2), 4 ** k))
    for idx in itertools.product(range(4), repeat=k):
        if idx[i] != idx[j]:
            continue
        src = sum(idx[s] * 4 ** (k - 1 - s) for s in range(k))
        dst = sum(idx[rest[t]] * 4 ** (k - 3 - t) for t in range(k - 2)) if k > 2 else 0
        M[dst, src] += eta[idx[i], idx[i]]
    return M


def null_space(M, tol=1e-9):
    if M.shape[0] == 0:
        return np.eye(M.shape[1])
    u, s, vh = np.linalg.svd(M)
    rank = int((s > tol).sum())
    return vh[rank:].T


def subspace(k, sym_conditions, traces=()):
    """Basis (columns) of the subspace of (T*)^{(x)k} cut out by T = sign * (permuted T) and by vanishing traces."""
    n = 4 ** k
    rows = []
    for perm, sign in sym_conditions:
        rows.append(perm_matrix(perm, k) - sign * np.eye(n))
    for (i, j) in traces:
        rows.append(trace_matrix(k, i, j))
    M = np.vstack(rows) if rows else np.zeros((0, n))
    return null_space(M)


class Module:
    def __init__(self, name, gens, P=None, T=None, natural=None):
        self.name, self.gens, self.P, self.T = name, gens, P, T
        self.N = gens[0].shape[0]
        self.natural = natural or {}


def restrict(Bs, mats):
    pinv = np.linalg.pinv(Bs)
    return [pinv @ M @ Bs for M in mats]


def tensor_module(name, k, sym_conditions, traces=(), natural=None):
    Bs = subspace(k, sym_conditions, traces)
    gens = restrict(Bs, [rho_tensor(X, k) for X in GEN])
    P, T = restrict(Bs, [group_tensor(P4, k), group_tensor(T4, k)])
    m = Module(name, gens, P, T)
    m.basis = Bs
    m.k = k
    # natural form eta^{(x)k} restricted
    Gk = eta
    for _ in range(k - 1):
        Gk = np.kron(Gk, eta)
    m.natural = {'eta^(x)%d' % k: Bs.T @ Gk @ Bs}
    if natural:
        m.natural.update(natural(Bs))
    return m


def direct_sum(name, *mods):
    from scipy.linalg import block_diag
    gens = [block_diag(*gs) for gs in zip(*[m.gens for m in mods])]
    P = block_diag(*[m.P for m in mods])
    T = block_diag(*[m.T for m in mods])
    return Module(name, gens, P, T)


def lorentz_content(mod):
    """(j1, j2) labels from J = (L + iK)/2, Jt = (L - iK)/2 built from the module's rotation and boost generators."""
    idx = {pq: n for n, pq in enumerate(pairs4)}
    Lr = [mod.gens[idx[(2, 3)]], -mod.gens[idx[(1, 3)]], mod.gens[idx[(1, 2)]]]
    Kb = [mod.gens[idx[(0, 1)]], mod.gens[idx[(0, 2)]], mod.gens[idx[(0, 3)]]]
    J = [(a + 1j * b) / 2 for a, b in zip(Lr, Kb)]
    Jt = [(a - 1j * b) / 2 for a, b in zip(Lr, Kb)]
    C1 = -sum(x @ x for x in J)
    C2 = -sum(x @ x for x in Jt)
    w = np.linalg.eigvals(C1 + np.pi * C2)
    out = {}
    for val in w:
        best = None
        for a2 in range(0, 9):
            for b2 in range(0, 9):
                j1, j2 = a2 / 2, b2 / 2
                if abs(j1 * (j1 + 1) + np.pi * j2 * (j2 + 1) - val) < 1e-6:
                    best = (j1, j2)
        out[best] = out.get(best, 0) + 1
    # convert eigenvalue multiplicities to irreducible multiplicities
    return {k: v // int((2 * k[0] + 1) * (2 * k[1] + 1)) for k, v in sorted(out.items(), key=lambda t: str(t[0]))}


def invariant_forms(mod, parity=False):
    """Basis of symmetric B with rho(X)^T B + B rho(X) = 0 for all generators (and P^T B P = B if parity)."""
    N = mod.N
    iu = [(i, j) for i in range(N) for j in range(i, N)]

    def sym_from_vec(v):
        B = np.zeros((N, N))
        for c, (i, j) in zip(v, iu):
            B[i, j] = B[j, i] = c
        return B

    rows = []
    E = [sym_from_vec(np.eye(len(iu))[k]) for k in range(len(iu))]
    for g in mod.gens:
        rows.append(np.array([(g.T @ Ek + Ek @ g).ravel() for Ek in E]).T)
    if parity:
        rows.append(np.array([(mod.P.T @ Ek @ mod.P - Ek).ravel() for Ek in E]).T)
    M = np.vstack(rows)
    ns = null_space(M, 1e-8)
    return [sym_from_vec(ns[:, k]) for k in range(ns.shape[1])]


def signature(B, tol=1e-7):
    w = np.linalg.eigvalsh((B + B.T) / 2)
    scale = max(1.0, np.abs(w).max())
    return int((w > tol * scale).sum()), int((w < -tol * scale).sum()), int((np.abs(w) <= tol * scale).sum())


def signatures_attained(forms, samples=4000):
    found = set()
    if not forms:
        return found
    cands = list(forms) + [sum(rng.normal() * f for f in forms) for _ in range(samples)]
    for B in cands:
        p, q, z = signature(B)
        if z == 0:
            found.add((p, q))
    return found


HIT10 = {(6, 4), (4, 6), (10, 0), (0, 10)}


def verdict(N, sigs):
    if N < 8:
        return 'no: rank so(%d) < 4' % N
    if N % 4 != 2:
        return 'no for every embedding: spinor self-conjugate (N = %d)' % N
    if N == 10:
        hits = sorted(sigs & HIT10, reverse=True)
        return ('YES for %s' % hits) if hits else 'no: signatures %s not PS/SO(10)' % sorted(sigs, reverse=True)
    return 'block embeddings: families = mirrors; non-block not examined (N = %d)' % N


def report(mod, extra=''):
    lc = lorentz_content(mod)
    f_all = invariant_forms(mod, parity=False)
    f_par = invariant_forms(mod, parity=True)
    s_all = signatures_attained(f_all)
    s_par = signatures_attained(f_par)
    dP = np.linalg.det(mod.P)
    dT = np.linalg.det(mod.T)
    print('-' * 100)
    print('%s   (N = %d)%s' % (mod.name, mod.N, extra))
    print('   Lorentz content: %s' % ' + '.join('%s(%g,%g)' % ('' if m == 1 else '%d x ' % m, j1, j2)
                                                for (j1, j2), m in lc.items()))
    print('   invariant symmetric forms: SO+(1,3) %d-dim, signatures %s' % (len(f_all), sorted(s_all, reverse=True)))
    print('                              O(1,3)   %d-dim, signatures %s' % (len(f_par), sorted(s_par, reverse=True)))
    for nm, B in mod.natural.items():
        print('   natural form %-26s signature %s' % (nm, signature(B)[:2]))
    print('   det rho(P) = %+.0f, det rho(T) = %+.0f' % (dP, dT))
    print('   criterion: %s' % verdict(mod.N, s_all))
    return dict(N=mod.N, lc=lc, s_all=s_all, s_par=s_par, dP=round(dP), dT=round(dT))


R = {}
# ---------------------------------------------------------------- the objects
print('=' * 100)
print('Natural objects of a 4D Lorentzian base (eta = diag(1,-1,-1,-1)); all tensors covariant')
print('=' * 100)
S01 = [((1, 0), 1)]
A01 = [((1, 0), -1)]


def dewitt_forms(Bs):
    out = {}
    for lam in (-0.5, 0.0):
        G = np.zeros((Bs.shape[1], Bs.shape[1]))
        for a in range(Bs.shape[1]):
            for b in range(Bs.shape[1]):
                h = Bs[:, a].reshape(4, 4)
                k = Bs[:, b].reshape(4, 4)
                G[a, b] = np.trace(eta @ h @ eta @ k) + lam * np.trace(eta @ h) * np.trace(eta @ k)
        out['DeWitt lambda=%g' % lam] = G
    return out


sym2 = tensor_module('Sym^2 T* (the metric fibre; also the Ricci tensors)', 2, S01, natural=dewitt_forms)
R['Sym2'] = report(sym2)
lam2 = tensor_module('Lambda^2 T* (= so(1,3); = Lambda^2_+ with the complex structure *)', 2, A01)
R['Lam2'] = report(lam2)
lam1 = tensor_module('Lambda^1 = T*', 1, [])
R['Lam1'] = report(lam1)
l1l2 = direct_sum('Lambda^1 + Lambda^2 (the Lorentz module of so(1,4), so(2,3), iso(1,3))', lam1, lam2)
R['L1L2'] = report(l1l2)
# Riemann and Weyl tensors: R_abcd = -R_bacd = -R_abdc = R_cdab, first Bianchi, (Weyl: traceless)
riem_sym = [((1, 0, 2, 3), -1), ((0, 1, 3, 2), -1), ((2, 3, 0, 1), 1)]


def bianchi_rows():
    k = 4
    n = 4 ** k
    # R_abcd + R_acdb + R_adbc = 0  <=>  (I + perm(a c d b) + perm(a d b c)) R = 0
    return np.eye(n) + perm_matrix((0, 2, 3, 1), k) + perm_matrix((0, 3, 1, 2), k)


def riemann_basis(traceless):
    k = 4
    n = 4 ** k
    rows = [perm_matrix(p, k) - s * np.eye(n) for p, s in riem_sym] + [bianchi_rows()]
    if traceless:
        rows.append(trace_matrix(k, 0, 2))
    return null_space(np.vstack(rows))


for nm, tl in (('Riemann tensors (2-jets of the metric mod diffeomorphisms)', False), ('Weyl tensors', True)):
    Bs = riemann_basis(tl)
    gens = restrict(Bs, [rho_tensor(X, 4) for X in GEN])
    Pm, Tm = restrict(Bs, [group_tensor(P4, 4), group_tensor(T4, 4)])
    m = Module(nm, gens, Pm, Tm)
    G4 = np.kron(np.kron(eta, eta), np.kron(eta, eta))
    m.natural = {'C.C (eta^(x)4)': Bs.T @ G4 @ Bs}
    R[nm.split()[0]] = report(m)
# torsion / contorsion space Lambda^2 (x) T* (24) and its irreducible 16
tor = tensor_module('Lambda^2 (x) T* (torsion; also Lorentz connection coefficients T* (x) so(1,3))', 3,
                    [((1, 0, 2), -1)])
R['tor'] = report(tor)
tor16 = tensor_module('irreducible part of Lambda^2 (x) T*: traceless, no totally antisymmetric part', 3,
                      [((1, 0, 2), -1)], traces=[(0, 2)])
# remove the totally antisymmetric part: T_[abc] = 0  <=>  T_abc + T_bca + T_cab = 0
Bs = tor16.basis
cyc = np.eye(64) + perm_matrix((1, 2, 0), 3) + perm_matrix((2, 0, 1), 3)
Bs2 = Bs @ null_space(cyc @ Bs)
gens = restrict(Bs2, [rho_tensor(X, 3) for X in GEN])
Pm, Tm = restrict(Bs2, [group_tensor(P4, 3), group_tensor(T4, 3)])
m = Module('irreducible part of Lambda^2 (x) T* (the "tensor torsion")', gens, Pm, Tm)
R['tor16'] = report(m)
s3 = tensor_module('Sym^3_0 T* (traceless symmetric rank 3)', 3, [((1, 0, 2), 1), ((0, 2, 1), 1)], traces=[(0, 1)])
R['sym3'] = report(s3)
chr_ = tensor_module('Sym^2 T* (x) T* (first jets of the metric; Christoffel symbols)', 3, [((1, 0, 2), 1)])
R['chr'] = report(chr_)
gl4 = tensor_module('T* (x) T* = gl(4)', 2, [])
R['gl4'] = report(gl4)

# ---------------------------------------------------------------- spinors: a real Majorana module
print('-' * 100)
print('Spinor bilinears: real Majorana spinor S = R^4 (Cl(3,1) real gammas)')
s1 = np.array([[0., 1], [1, 0]])
s3m = np.array([[1., 0], [0, -1]])
is2 = np.array([[0., 1], [-1, 0]])
I2 = np.eye(2)
Gm = [np.kron(is2, I2), np.kron(s1, I2), np.kron(s3m, s1), np.kron(s3m, s3m)]   # Gm_0^2 = -1, Gm_i^2 = +1
ok = all(np.allclose(Gm[a] @ Gm[b] + Gm[b] @ Gm[a], -2 * eta[a, b] * np.eye(4)) for a in range(4) for b in range(4))
check('S0  real Majorana gammas: {G_a, G_b} = -2 eta_ab', ok)


def spin_gen(X):
    """rho(X) in span{G_a G_b} with [rho(X), G(v)] = G(X v)."""
    basis = [Gm[a] @ Gm[b] for a, b in pairs4]
    rows, rhs = [], []
    for c in range(4):
        lhs = np.array([(Bm @ Gm[c] - Gm[c] @ Bm).ravel() for Bm in basis]).T
        tgt = sum(X[d, c] * Gm[d] for d in range(4)).ravel()
        rows.append(lhs)
        rhs.append(tgt)
    coef, res, rk, sv = np.linalg.lstsq(np.vstack(rows), np.concatenate(rhs), rcond=None)
    rho = sum(c * Bm for c, Bm in zip(coef, basis))
    return rho


SG = [spin_gen(X) for X in GEN]
ok = all(np.allclose(SG[i] @ Gm[c] - Gm[c] @ SG[i], sum(GEN[i][d, c] * Gm[d] for d in range(4))) for i in range(6)
         for c in range(4))
check('S0  the Majorana spin generators implement the vector representation', ok)
# invariant bilinear forms on S: all antisymmetric
# solve rho^T C + C rho = 0 for general C (16 unknowns)
rows = []
Eb = [np.eye(16)[k].reshape(4, 4) for k in range(16)]
for g in SG:
    rows.append(np.array([(g.T @ E_ + E_ @ g).ravel() for E_ in Eb]).T)
ns = null_space(np.vstack(rows))
Cforms = [ns[:, k].reshape(4, 4) for k in range(ns.shape[1])]
check('S1  invariant bilinear forms on the Majorana spinor: 2-dim, all antisymmetric (no symmetric form)',
      len(Cforms) == 2 and all(np.allclose(C_, -C_.T) for C_ in Cforms))
C0 = Cforms[0]
# Sym^2 S and Lambda^2 S
iu_s = [(i, j) for i in range(4) for j in range(i, 4)]
iu_a = [(i, j) for i in range(4) for j in range(i + 1, 4)]


def sym2_rep(M, sym=True):
    idx = iu_s if sym else iu_a
    out = np.zeros((len(idx), len(idx)))
    for col, (i, j) in enumerate(idx):
        # M acts on s_i s_j: (M s_i) s_j + s_i (M s_j)
        T = np.zeros((4, 4))
        for a in range(4):
            T[a, j] += M[a, i]
            T[i, a] += M[a, j]
        T = (T + T.T) / 2 if sym else (T - T.T) / 2
        for row, (k, l) in enumerate(idx):
            out[row, col] = T[k, l] * (2 if (sym and k != l) or not sym else 1)
    return out


for sym, nm in ((True, 'Sym^2 S (symmetric spinor bilinears; = sp(4,R) = so(2,3))'), (False, 'Lambda^2 S')):
    gens = [sym2_rep(g, sym) for g in SG]
    # P on spinors: a Pin lift of P (G_1 G_2 G_3); T: G_0
    PS_ = Gm[1] @ Gm[2] @ Gm[3]
    TS_ = Gm[0]
    m = Module(nm, gens, None, None)
    # group action on bilinears: s_i s_j -> (A s_i)(A s_j)

    def grp(A, sym=sym):
        idx = iu_s if sym else iu_a
        out = np.zeros((len(idx), len(idx)))
        for col, (i, j) in enumerate(idx):
            T = np.outer(A[:, i], A[:, j])
            T = (T + T.T) / 2 if sym else (T - T.T) / 2
            for row, (k, l) in enumerate(idx):
                out[row, col] = T[k, l] * (2 if (sym and k != l) or not sym else 1)
        return out
    m.P, m.T = grp(PS_), grp(TS_)
    if sym:
        # the form induced by the symplectic C on Sym^2 S: B(s_i s_j, s_k s_l) = C_ik C_jl + C_il C_jk
        Bf = np.zeros((10, 10))
        for r, (i, j) in enumerate(iu_s):
            for c, (k, l) in enumerate(iu_s):
                Bf[r, c] = C0[i, k] * C0[j, l] + C0[i, l] * C0[j, k]
        m.natural = {'induced by C (x) C (sp(4) Killing)': Bf}
    R[nm.split()[0] + nm.split()[1]] = report(m)

# a few 14-dimensional (N = 2 mod 4) combinations, for the record
R['Sym2+L1'] = report(direct_sum('Sym^2 T* + T* (N = 14)', sym2, lam1))

# ---------------------------------------------------------------- checks on the named claims
print('-' * 100)
check('N1  Sym^2: Lorentz content (1,1)+(0,0); invariant forms give (7,3),(6,4),(4,6),(3,7); hit only for '
      '(6,4)/(4,6), i.e. the lambda window', R['Sym2']['lc'] == {(0.0, 0.0): 1, (1.0, 1.0): 1}
      and R['Sym2']['s_all'] == {(7, 3), (6, 4), (4, 6), (3, 7)})
check('N2  Lambda^1+Lambda^2: EVERY nondegenerate invariant form has signature (6,4) or (4,6)',
      R['L1L2']['s_all'] == {(6, 4), (4, 6)} and R['L1L2']['s_par'] == {(6, 4), (4, 6)})
check('N3  Weyl tensors: every nondegenerate invariant form has signature (5,5) (no PS)', R['Weyl']['s_all'] == {(5, 5)})
check('N4  Riemann tensors: N = 20 (self-conjugate spinor, no chiral family for any embedding)', R['Riemann']['N'] == 20)
check('N5  Sym^2 of the Majorana spinor is the Lorentz module Lambda^1+Lambda^2, signatures (6,4)/(4,6)',
      R['Sym^2S']['lc'] == {(0.0, 1.0): 1, (0.5, 0.5): 1, (1.0, 0.0): 1} and R['Sym^2S']['s_all'] == {(6, 4), (4, 6)})
check('N6  det rho(P) = det rho(T) = -1 on Sym^2 (compatible with one chiral family); +1 on Lambda^1+Lambda^2',
      R['Sym2']['dP'] == -1 and R['Sym2']['dT'] == -1 and R['L1L2']['dP'] == 1 and R['L1L2']['dT'] == 1)
check('N7  Lambda^2 (= Lambda^2_+ with its complex structure): N = 6, every form (3,3)',
      R['Lam2']['N'] == 6 and R['Lam2']['s_all'] == {(3, 3)})
check('N8  first jets and torsion (Sym^2 (x) T*: 40, Lambda^2 (x) T*: 24, its irreducible 16, Sym^3_0: 16, gl(4): 16)'
      ' all have N = 0 mod 4', all(R[k]['N'] % 4 == 0 for k in ('chr', 'tor', 'tor16', 'sym3', 'gl4')))
print()
print('SUMMARY: %d PASS, %d FAIL' % (sum(1 for _, c in OUT if c), sum(1 for _, c in OUT if not c)))
