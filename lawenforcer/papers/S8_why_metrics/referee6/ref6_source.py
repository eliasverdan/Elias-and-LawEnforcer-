# Referee 6, item (a),(b),(d): the source side.  py -3.11 ref6_source.py
# Exact where stated (rank mod a large prime is a rigorous LOWER bound on the rational rank).
import itertools, random, sys
from fractions import Fraction as Fr
import numpy as np
import sympy as sp

random.seed(6)
P = 2_147_483_647
ok_all = True
def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print(('PASS  ' if ok else 'FAIL  ') + name + ('   ' + extra if extra else ''))

def eta(n):
    return [1] + [-1] * (n - 1)

def rational_null(n):
    # a rational null covector: k = (1, x) with |x| = 1, x rational (stereographic)
    while True:
        t = [Fr(random.randint(-5, 5), random.randint(1, 4)) for _ in range(n - 2)]
        d = 1 + sum(x * x for x in t)
        x = [2 * a / d for a in t] + [(d - 2) / d]   # unit vector in R^{n-1}
        if any(x):
            sc = Fr(random.randint(1, 4))
            sg = random.choice([1, -1])
            return [sg * sc] + [sc * a for a in x]

def sym_basis(n):
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    return idx

def modrank(rows, ncols):
    # rank mod P by Gaussian elimination (numpy int64; P < 2^31 so products fit); rows: lists of Fractions
    M = np.array([[(x.numerator % P) * pow(x.denominator % P, -1, P) % P for x in r] for r in rows], dtype=np.int64)
    rank = 0
    for c in range(ncols):
        nz = np.nonzero(M[rank:, c])[0]
        if len(nz) == 0:
            continue
        pr = rank + nz[0]
        if pr != rank:
            M[[rank, pr]] = M[[pr, rank]]
        M[rank] = (M[rank] * pow(int(M[rank, c]), -1, P)) % P
        f = M[:, c].copy(); f[rank] = 0
        idx = np.nonzero(f)[0]
        if len(idx):
            M[idx] = (M[idx] - (f[idx, None] * M[rank][None, :]) % P) % P
        rank += 1
        if rank == M.shape[0]:
            break
    return rank

def kernel_basis(k, n):
    # rational basis of ker k (vectors v with k(v)=0)
    piv = next(i for i in range(n) if k[i] != 0)
    bas = []
    for j in range(n):
        if j == piv: continue
        v = [Fr(0)] * n
        v[j] = Fr(1); v[piv] = -k[j] / k[piv]
        bas.append(v)
    return bas

def sym_tensor(u, v, n):
    # (u v + v u)/2 as full n x n list
    return [[(u[i] * v[j] + u[j] * v[i]) / 2 for j in range(n)] for i in range(n)]

def Gstar(mu, t1, t2, n):
    e = eta(n)
    a = sum(e[i] * e[j] * t1[i][j] * t2[i][j] for i in range(n) for j in range(n))
    tr1 = sum(e[i] * t1[i][i] for i in range(n)); tr2 = sum(e[i] * t2[i][i] for i in range(n))
    return a + mu * tr1 * tr2

def coords(t, n):
    # coordinates of symmetric tensor in the basis E_ij (i<=j): t = sum c_ij E_ij, E_ii = e_i e_i, E_ij = e_i e_j + e_j e_i
    return [t[i][j] for (i, j) in sym_basis(n)]

for n in (3, 4, 5, 6):
    e = eta(n)
    N = n * (n + 1) // 2
    # --- inverse formula: G_lambda^{-1} = G*_mu, mu = -lam/(1+n lam)
    lam = sp.symbols('lam')
    idx = sym_basis(n)
    def Ebas(i, j):
        m = sp.zeros(n, n)
        if i == j: m[i, i] = 1
        else: m[i, j] = 1; m[j, i] = 1
        return m
    g = sp.diag(*e); gi = g.inv()
    B = [Ebas(i, j) for (i, j) in idx]
    Gl = sp.Matrix(N, N, lambda a, b: (gi * B[a] * gi * B[b]).trace() + lam * (gi * B[a]).trace() * (gi * B[b]).trace())
    mu = -lam / (1 + n * lam)
    # dual basis of V* w.r.t. pairing <h,tau> = h_{mu nu} tau^{mu nu}: pairing matrix
    Pair = sp.Matrix(N, N, lambda a, b: sum(B[a][i, j] * B[b][i, j] for i in range(n) for j in range(n)))
    Gs = sp.Matrix(N, N, lambda a, b: (g * B[a] * g * B[b]).trace() + mu * (g * B[a]).trace() * (g * B[b]).trace())
    # inverse form on V*: in the basis B (of V*) its Gram matrix must be Pair * Gl^{-1} * Pair
    # the inverse FORM on V*: Gram matrix Pair * Gl^{-1} * Pair in the basis B of V*; equivalently Gl * Pair^{-1} * Gs = Pair
    lhs = (Gl * Pair.inv() * Gs - Pair).applyfunc(sp.simplify)
    report(f'n={n}: inverse of G_lambda is G*_mu, mu=-lam/(1+n lam) (symbolic lam)', lhs == sp.zeros(N, N))
    report(f'n={n}: mu(-1/2) = -1/(n-2);  mu(-1) = -1/(n-1)',
           sp.simplify(mu.subs(lam, sp.Rational(-1, 2)) + sp.Rational(1, n - 2)) == 0 and
           sp.simplify(mu.subs(lam, -1) + sp.Rational(1, n - 1)) == 0)

    # --- C_k and the helicity sum
    ks = [rational_null(n) for _ in range(8 if n <= 4 else 6)]
    okdim = True; okR = True
    rows_b = []     # equations Q(t_a,t_b) = Gstar_{-1/(n-2)}(t_a,t_b) for the uniqueness test: homogeneous part
    for k in ks:
        assert sum(e[i] * k[i] * k[i] for i in range(n)) == 0
        kb = kernel_basis(k, n)
        Ck = [sym_tensor(kb[a], kb[b], n) for a in range(n - 1) for b in range(a, n - 1)]
        okdim &= (len(Ck) == n * (n - 1) // 2)
        # all in annihilator of N_k: tau k = 0
        okdim &= all(sum(t[i][j] * k[j] for j in range(n)) == 0 for t in Ck for i in range(n))
        # annihilator has exactly this dimension: N_k has dimension n
        # rank of G*_{-1/(n-2)} on C_k, positivity (floating eigenvalues of exact matrix)
        Gm = [[Gstar(Fr(-1, n - 2), a, b, n) for b in Ck] for a in Ck]
        ev = np.linalg.eigvalsh(np.array(Gm, dtype=float))
        r = int((abs(ev) > 1e-9).sum())
        okR &= (r == n * (n - 3) // 2) and ev.min() > -1e-9
        cs = [coords(t, n) for t in Ck]
        for a in cs:
            for b in cs:
                rows_b.append([x * y for x in a for y in b])
    report(f'n={n}: C_k = Sym^2(ker k) annihilates N_k, dim n(n-1)/2', okdim)
    report(f'n={n}: G*_(-1/(n-2)) on C_k is PSD of rank n(n-3)/2', okR)

    # helicity sum computed independently from an explicit transverse basis (floating), compare with G*
    kf = np.array([float(x) for x in ks[0]]); ef = np.array(e, dtype=float)
    lf = kf.copy(); lf[1:] *= -1                       # null, <k,l> = 2 k0^2 != 0
    # transverse covectors: orthogonal (w.r.t. g^{-1}=eta) to k and l
    A = np.array([ef * kf, ef * lf])
    _, _, Vt = np.linalg.svd(A); Etr = Vt[2:]          # rows: xi with <k,xi>=<l,xi>=0
    # orthonormalise for -eta (positive on transverse)
    Gr = -(Etr * ef) @ Etr.T
    L = np.linalg.cholesky(Gr); Etr = np.linalg.solve(L, Etr)
    m = n - 2
    S = []
    for a in range(m):
        for b in range(a, m):
            h = np.outer(Etr[a], Etr[b]); h = (h + h.T) / (1 if a == b else np.sqrt(2))
            S.append(h)
    S = np.array(S)
    G0 = lambda h1, h2: np.einsum('i,j,ij,ij->', ef, ef, h1, h2)
    tr = lambda h: np.einsum('i,ii->', ef, h)
    # traceless projection then orthonormalise in G_0
    gE = sum(-np.outer(Etr[a], Etr[a]) for a in range(m))   # restriction of g to E (tr = m)
    S0 = [h - tr(h) / m * gE for h in S]
    Gm0 = np.array([[G0(a, b) for b in S0] for a in S0])
    w, U = np.linalg.eigh(Gm0)
    eas = [sum(U[i, j] * S0[i] for i in range(len(S0))) / np.sqrt(w[j]) for j in range(len(S0)) if w[j] > 1e-9]
    kb = kernel_basis(ks[0], n)
    Ck = [np.array(sym_tensor(kb[a], kb[b], n), dtype=float) for a in range(n - 1) for b in range(a, n - 1)]
    Rk = np.array([[sum(np.sum(ea * t1) * np.sum(ea * t2) for ea in eas) for t2 in Ck] for t1 in Ck])
    Gk = np.array([[float(Gstar(Fr(-1, n - 2), [[Fr(x).limit_denominator(10**9) for x in r] for r in t1.tolist()],
                                 [[Fr(x).limit_denominator(10**9) for x in r] for r in t2.tolist()], n)) for t2 in Ck] for t1 in Ck])
    report(f'n={n}: helicity sum R_k = G*_(-1/(n-2)) on C_k (float, explicit e_a; {len(eas)} polarisations)',
           np.abs(Rk - Gk).max() < 1e-8 and len(eas) == n * (n - 3) // 2, f'max diff {np.abs(Rk - Gk).max():.1e}')

    # --- uniqueness (b)/(c): the homogeneous system D(t,t') = 0 on C_k x C_k for the sampled k
    rk = modrank(rows_b, N * N)
    null = N * N - rk
    if n >= 4:
        report(f'n={n}: (b) a bilinear D vanishing on C_k x C_k for {len(ks)} null k is zero (rank mod p = {rk} = {N*N})', null == 0)
    else:
        # n=3: nullity exactly 1 (G*_{-1} is a solution, so nullity >= 1; rank mod p >= 35 gives nullity <= 1)
        ks2 = ks + [rational_null(n) for _ in range(20)]
        rows = []
        for k in ks2:
            kb = kernel_basis(k, n)
            cs = [coords(sym_tensor(kb[a], kb[b], n), n) for a in range(n - 1) for b in range(a, n - 1)]
            for a in cs:
                for b in cs:
                    rows.append([x * y for x in a for y in b])
        rk = modrank(rows, N * N)
        report(f'n=3: (c) forms vanishing on all C_k x C_k: one-dimensional (rank mod p = {rk} of {N*N}, {len(ks2)} null k)', rk == N * N - 1)
        zero = all(Gstar(Fr(-1), sym_tensor(kb[a], kb[b], n), sym_tensor(kb[c], kb[d], n), n) == 0
                   for k in ks2 for kb in [kernel_basis(k, n)]
                   for a in range(2) for b in range(2) for c in range(2) for d in range(2))
        report('n=3: G*_{-1} vanishes on C_k x C_k (exact, sampled k)', zero)

# --- Delta for n=3: irreducibility over Q and over Q(i); F = -c Delta
u = sp.symbols('u0:3'); v = sp.symbols('v0:3'); e3 = eta(3)
g3 = lambda a, b: sum(e3[i] * a[i] * b[i] for i in range(3))
Delta = sp.expand(g3(u, u) * g3(v, v) - g3(u, v) ** 2)
f1 = sp.factor_list(Delta); f2 = sp.factor_list(Delta, gaussian=True)   # a larger extension did not finish; absolute irreducibility is by the argument in the report
report('n=3: Delta irreducible over Q and over Q(i) (sympy factor_list)', len(f1[1]) == 1 and f1[1][0][1] == 1 and len(f2[1]) == 1 and f2[1][0][1] == 1)
# absolute irreducibility: Delta = q(u x v) with q nondegenerate of rank 3 (see report); check the identity
cross = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
q = cross[0] ** 2 - cross[1] ** 2 - cross[2] ** 2       # the form induced by g on Lambda^2 T_xX, of rank three
report('n=3: Delta(u,v) = q(u x v), q nondegenerate (rank three)', sp.expand(Delta - q) == 0)

# --- limiting remark 1: n=4, tr(g tau)tr(g tau') + tr(delta tau)tr(delta tau') has rank 2, PSD on every C_k
n = 4; e = eta(4); okr = True
for _ in range(20):
    k = rational_null(4); kb = kernel_basis(k, 4)
    Ck = [sym_tensor(kb[a], kb[b], 4) for a in range(3) for b in range(a, 3)]
    # delta: random positive definite rational form
    A = [[Fr(random.randint(-3, 3)) for _ in range(4)] for _ in range(4)]
    dl = [[sum(A[m][i] * A[m][j] for m in range(4)) + (1 if i == j else 0) for j in range(4)] for i in range(4)]
    f1 = [sum(e[i] * t[i][i] for i in range(4)) for t in Ck]
    f2 = [sum(dl[i][j] * t[i][j] for i in range(4) for j in range(4)) for t in Ck]
    okr &= sp.Matrix([f1, f2]).rank() == 2
report('n=4: tr(g.)tr(g.)+tr(delta.)tr(delta.) is PSD of rank two on C_k (20 k, 20 delta, exact rank)', okr)

# --- limiting remark 2: inverse of G_lambda on C_k, 1+n lam < 0
for n in (4, 5):
    e = eta(n); res = []
    k = rational_null(n); kb = kernel_basis(k, n)
    Ck = [sym_tensor(kb[a], kb[b], n) for a in range(n - 1) for b in range(a, n - 1)]
    okl = True
    for lamv in (Fr(-3), Fr(-1), Fr(-3, 4), Fr(-1, 2), Fr(-9, 20), Fr(-2, 5), Fr(-3, 10), Fr(-13, 50)):
        if 1 + n * lamv >= 0: continue
        muv = -lamv / (1 + n * lamv)
        Gm = np.array([[float(Gstar(muv, a, b, n)) for b in Ck] for a in Ck])
        ev = np.linalg.eigvalsh(Gm); r = int((abs(ev) > 1e-9).sum()); psd = ev.min() > -1e-9
        exp_psd = lamv <= Fr(-1, 2)
        exp_rank = n * (n - 3) // 2 + (0 if lamv == Fr(-1, 2) else 1)
        okl &= (psd == exp_psd) and (r == exp_rank)
        res.append((str(lamv), psd, r))
    report(f'n={n}: inverse of G_lam on C_k: PSD iff lam<=-1/2; rank n(n-3)/2+1 unless lam=-1/2', okl, str(res))
    # and for 1+n lam > 0 (not stated in the paper): PSD with rank +1
    lamv = Fr(1, 3); muv = -lamv / (1 + n * lamv)
    ev = np.linalg.eigvalsh(np.array([[float(Gstar(muv, a, b, n)) for b in Ck] for a in Ck]))
    print(f'      note n={n}, lam=1/3 (1+n lam>0): PSD={ev.min() > -1e-9}, rank={(abs(ev) > 1e-9).sum()}')

# --- limiting remark 3: two-form sources in n=4: epsilon pairing vanishes on Lambda^2(ker k), any k
okeps = True
for _ in range(10):
    k = rational_null(4) if _ < 5 else [Fr(random.randint(1, 5)) for _ in range(4)]
    kb = kernel_basis(k, 4)
    biv = [[[kb[a][i] * kb[b][j] - kb[a][j] * kb[b][i] for j in range(4)] for i in range(4)] for a in range(3) for b in range(a + 1, 3)]
    for t1 in biv:
        for t2 in biv:
            s = sum(sp.LeviCivita(i, j, m, l) * t1[i][j] * t2[m][l] for i in range(4) for j in range(4) for m in range(4) for l in range(4))
            okeps &= (s == 0)
report('n=4: parity-odd pairing vanishes on conserved two-form sources Lambda^2(ker k) (null and non-null k)', okeps)

# --- n=3 and the last clause of Proposition fib:prop:dual: for n=3 both signs of c give "positive" (vacuous)
n = 3; k = rational_null(3); kb = kernel_basis(k, 3)
Ck = [sym_tensor(kb[a], kb[b], 3) for a in range(2) for b in range(a, 2)]
z = all(Gstar(Fr(-1), a, b, 3) == 0 for a in Ck for b in Ck)
report('n=3: B^{-1} = c^{-1} G*_{-1} is ZERO on C_k, so PSD for c>0 AND c<0: "the second for c>0" fails at n=3', z)

# --- item (d): Maxwell + two-form on Lambda^2 + V_1, n=4
e = eta(4)
kf = np.array([1., 0, 0, 1.]); lf = np.array([1., 0, 0, -1.]) / 2
E4 = np.diag(e).astype(float)
ip = lambda a, b: a @ E4 @ b          # <.,.> on covectors (eta^{-1} = eta)
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
def wedge(a, b): return np.array([a[i] * b[j] - a[j] * b[i] for (i, j) in pairs])
def form2(x, y):
    # metric form on two-forms in the basis e_i ^ e_j
    return sum(x[a] * y[a] * e[i] * e[j] for a, (i, j) in enumerate(pairs))
Bm = np.zeros((10, 10))
for a, (i, j) in enumerate(pairs): Bm[a, a] = e[i] * e[j]
Bm[6:, 6:] = -E4
sig = np.linalg.eigvalsh(Bm)
report('(d) Lambda^2 + V_1 with <,> on Lambda^2 and -<,> on V_1: signature (6,4)', (sig > 0).sum() == 6 and (sig < 0).sum() == 4)
I4 = np.eye(4)
Pk = np.array([np.concatenate([wedge(kf, I4[m]), np.zeros(4)]) for m in range(4)] + [np.concatenate([np.zeros(6), kf])])
r = np.linalg.matrix_rank(Pk)
u_, s_, vt = np.linalg.svd(Pk); Pb = vt[:r]
gram = Pb @ Bm @ Pb.T
rad = r - np.linalg.matrix_rank(gram, tol=1e-9)
kl = np.concatenate([wedge(kf, lf), np.zeros(4)])
report('(d) on-shell gauge plane (k^V_1) + R k: dim 4, not null, k^l has norm -<k,l>^2', r == 4 and abs(kl @ Bm @ kl + ip(kf, lf) ** 2) < 1e-12 and rad == 3, f'dim(P cap P^perp) = {rad}')
# annihilator C of P in T*, B^{-1} on it
_, _, vt = np.linalg.svd(Pb); C = vt[r:]          # covectors c with c(P)=0
Q = C @ np.linalg.inv(Bm) @ C.T
ev = np.linalg.eigvalsh(Q)
report('(d) B^{-1} on the annihilator: PSD of rank three; dim T - 2 dim P = 2', ev.min() > -1e-9 and (abs(ev) > 1e-9).sum() == 3, f'eigenvalues {np.round(ev, 6)}')
report('(d) rank formula dim T - dim P - dim(P cap P^perp) = 10-4-3 = 3', 10 - r - rad == 3)

print('\nALL PASS' if ok_all else '\nSOME FAIL')
