# Referee 6, items (f),(g),(c): spot checks of the module tables, bounds, reach, the helicity claim and the
# on-shell limit.  Floating point (numpy) with explicit generators; independent of app_check.py.
# py -3.11 ref6_modules.py
import itertools
import numpy as np
rng = np.random.default_rng(618)
ok_all = True
def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print(('PASS  ' if ok else 'FAIL  ') + name + ('   ' + extra if extra else ''))

eta = np.diag([1., -1, -1, -1])
def E(i, j):
    m = np.zeros((4, 4)); m[i, j] = 1; return m
# generators on covector components: J_a (rotations), K_a (boosts); [J1,J2]=J3, [J1,K2]=K3, [K1,K2]=-J3
Jv = [-(E(1, 2) - E(2, 1)), -(E(2, 0 + 3) * 0 + E(2, 3) - E(3, 2)) * 0, None]
Jv = [np.zeros((4, 4)) for _ in range(3)]
eps = np.zeros((3, 3, 3))
for a, b, c in itertools.permutations(range(3)):
    eps[a, b, c] = np.linalg.det(np.eye(3)[[a, b, c]])
for a in range(3):
    for b in range(3):
        for c in range(3):
            Jv[a][1 + b, 1 + c] = -eps[a, b, c]
Kv = [E(0, a + 1) + E(a + 1, 0) for a in range(3)]
V1 = Jv + Kv

def brackets_ok(G):
    J, K = G[:3], G[3:]
    com = lambda x, y: x @ y - y @ x
    ok = True
    for a, b, c in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        ok &= np.allclose(com(J[a], J[b]), J[c]) and np.allclose(com(J[a], K[b]), K[c]) and np.allclose(com(K[a], K[b]), -J[c])
        ok &= np.allclose(com(K[a], J[b]), K[c])
    return ok

def tensor2(G, sym):
    # induced rep on Sym^2 or Lambda^2 of V_1, basis pairs (i<=j) or (i<j); tensor t = sum c_ij (e_i e_j +- e_j e_i)
    pairs = [(i, j) for i in range(4) for j in range(i if sym else i + 1, 4)]
    def tomat(c):
        m = np.zeros((4, 4))
        for x, (i, j) in zip(c, pairs):
            if i == j: m[i, i] += x
            else: m[i, j] += x; m[j, i] += x if sym else -x
        return m
    def tovec(m): return np.array([m[i, j] for (i, j) in pairs])
    out = []
    for X in G:
        out.append(np.array([tovec(X @ tomat(e) + tomat(e) @ X.T) for e in np.eye(len(pairs))]).T)
    return out, pairs, tomat, tovec
S2, spairs, s_tomat, s_tovec = tensor2(V1, True)
L2, lpairs, l_tomat, l_tovec = tensor2(V1, False)
# Majorana: realification of C^2, J_a = -i sigma_a/2, K_a = sigma_a/2
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
def realify(m): return np.block([[m.real, -m.imag], [m.imag, m.real]])
Mj = [realify(-0.5j * s) for s in sig] + [realify(0.5 * s) for s in sig]
One = [np.zeros((1, 1)) for _ in range(6)]
for nm, G in [('V_1', V1), ('Sym^2', S2), ('Lambda^2', L2), ('M', Mj)]:
    report(f'so(1,3) brackets on {nm}', brackets_ok(G))

def dsum(*Gs):
    out = []
    for a in range(6):
        d = sum(G[a].shape[0] for G in Gs); m = np.zeros((d, d)); o = 0
        for G in Gs:
            n = G[a].shape[0]; m[o:o + n, o:o + n] = G[a]; o += n
        out.append(m)
    return out
modules = {
    'Y+1 (=Sym^2 V_1)': S2,
    'L2+V': dsum(L2, V1),
    'M+M+2.1': dsum(Mj, Mj, One, One),
    'V+V+2.1': dsum(V1, V1, One, One),
    'L2+4.1': dsum(L2, One, One, One, One),
    'V+6.1': dsum(V1, *[One] * 6),
    'L2+M': dsum(L2, Mj),
    'V+M+2.1': dsum(V1, Mj, One, One),
}
expect = {  # forms, dim T_0, positive weights, sectors, bound, polyn, null rank
    'Y+1 (=Sym^2 V_1)': (2, 4, {1: 2, 2: 1}, {2: 2, 0: 2}, 4, 5, 4),
    'L2+V': (3, 4, {1: 3}, {1: 2, 0: 2}, 3, 6, 3),
    'M+M+2.1': (5, 2, {0.5: 4}, {0: 2}, 0, 12, 0),
    'V+V+2.1': (6, 6, {1: 2}, {1: 4, 0: 2}, 2, 12, 2),
    'L2+4.1': (12, 6, {1: 2}, {0: 6}, 2, 20, 2),
    'V+6.1': (22, 8, {1: 1}, {1: 2, 0: 6}, 1, 38, 1),
    'L2+M': (2, 2, {0.5: 2, 1: 2}, {0: 2}, 2, 6, 2),
    'V+M+2.1': (4, 4, {0.5: 2, 1: 1}, {1: 2, 0: 2}, 1, 8, 1),
}
def nullspace(A, tol=1e-9):
    A = np.atleast_2d(A)
    if A.shape[0] >= A.shape[1]:
        # nullspace from the Gram matrix would square the condition number; reduced SVD keeps all right vectors
        u, s, vt = np.linalg.svd(A, full_matrices=False)
    else:
        u, s, vt = np.linalg.svd(A, full_matrices=True)
    r = int((s > tol * max(1, s[0])).sum())
    return vt[r:].T
def inv_forms(G):
    d = G[0].shape[0]
    pairs = [(i, j) for i in range(d) for j in range(i, d)]
    cols = []
    for (i, j) in pairs:
        B = np.zeros((d, d)); B[i, j] = 1; B[j, i] = 1
        cols.append(np.concatenate([(X.T @ B + B @ X).ravel() for X in G]))
    ns = nullspace(np.array(cols).T)
    out = []
    for v in ns.T:
        B = np.zeros((d, d))
        for x, (i, j) in zip(v, pairs):
            B[i, j] = x; B[j, i] = x
        out.append(B)
    return out
def weights(G):
    H = G[5]                     # K_3: H k = k for k = (1,0,0,1)
    w, U = np.linalg.eig(H)
    assert np.allclose(w.imag, 0)
    return np.round(w.real * 2) / 2, U.real
def sig_of(Mx, tol=1e-8):
    ev = np.linalg.eigvalsh((Mx + Mx.T) / 2)
    return int((ev > tol).sum()), int((ev < -tol).sum())
kn = np.array([1., 0, 0, 1.])

def cov_polys(G):
    # Hom_L(Sym^2 V_1 (x) T, T): Pi(k) = sum_{m<=n} k_m k_n A_mn; equations sampled at random k
    d = G[0].shape[0]; mons = [(m, n) for m in range(4) for n in range(m, 4)]
    nun = len(mons) * d * d
    rows = []
    ks = rng.normal(size=(14, 4))
    I = np.eye(d)
    for X4, X in zip(V1, G):
        # [X, A] as operator on vec(A) (row-major): X A - A X  ->  kron(X, I) - kron(I, X^T)
        ad = np.kron(X, I) - np.kron(I, X.T)
        for k in ks:
            dk = X4 @ k
            blk = np.zeros((d * d, nun))
            for t, (m, n) in enumerate(mons):
                dcoef = dk[m] * k[n] + k[m] * dk[n]
                coef = k[m] * k[n]
                blk[:, t * d * d:(t + 1) * d * d] = dcoef * np.eye(d * d) - coef * ad
            rows.append(blk)
    ns = nullspace(np.vstack(rows), tol=1e-10)
    def make(v):
        A = v.reshape(len(mons), d, d)
        return lambda k: sum(k[m] * k[n] * A[t] for t, (m, n) in enumerate(mons))
    return ns, make

for name, G in modules.items():
    ex = expect[name]
    d = G[0].shape[0]
    forms = inv_forms(G)
    w, U = weights(G)
    mult = {}
    for x in w: mult[x] = mult.get(x, 0) + 1
    pos = {a: m for a, m in mult.items() if a > 0}
    T0 = U[:, np.isclose(w, 0)]
    # helicity sectors: J_3^2 = -m^2 on T_0
    J = G[2]
    J0 = np.linalg.lstsq(T0, J @ T0, rcond=None)[0]
    ev = np.linalg.eigvals(J0 @ J0)
    sectors = {}
    for x in ev:
        m = round(float(np.sqrt(max(0, -x.real))) * 2) / 2
        sectors[m] = sectors.get(m, 0) + 1
    bound = sum(min(m, mult.get(a + 2, 0)) for a, m in mult.items())
    ns, make = cov_polys(G)
    npoly = ns.shape[1]
    nullrank = 0
    for _ in range(5):
        Pi = make(ns @ rng.normal(size=npoly)) if npoly else (lambda k: np.zeros((d, d)))
        nullrank = max(nullrank, np.linalg.matrix_rank(Pi(kn), tol=1e-8))
    got = (len(forms), T0.shape[1], pos, sectors, bound, npoly, nullrank)
    report(f'{name}: forms, dim T_0, weights, sectors, bound, polyn., null rank', d == 10 and got[0] == ex[0] and got[1] == ex[1] and
           {float(a): m for a, m in pos.items()} == {float(a): m for a, m in ex[2].items()} and
           {float(a): m for a, m in sectors.items()} == {float(a): m for a, m in ex[3].items()} and got[4:] == ex[4:], str(got))
    # degenerate modules
    if name in ('L2+M', 'V+M+2.1'):
        deg = all(abs(np.linalg.det(sum(c * B for c, B in zip(rng.normal(size=len(forms)), forms)))) < 1e-9 for _ in range(20))
        report(f'{name}: every invariant symmetric form is degenerate', deg)
        continue
    # criterion on random forms
    counts = {}
    npass = 0; allok = True
    for _ in range(300):
        B = sum(c * Bf for c, Bf in zip(rng.normal(size=len(forms)), forms))
        if abs(np.linalg.det(B)) < 1e-6: continue
        # sector signatures
        secsig = {}
        Jc = J0
        for m in sectors:
            # sector subspace: kernel of J0^2 + m^2
            sub = T0 @ nullspace(Jc @ Jc + m * m * np.eye(T0.shape[1]), tol=1e-7)
            secsig[m] = sig_of(sub.T @ B @ sub)
        special = [m for m, (p, q) in secsig.items() if p == q + 2]
        split = [m for m, (p, q) in secsig.items() if p == q]
        crit = len(special) == 1 and len(split) == len(secsig) - 1
        key = (tuple(sorted(secsig.items())), crit)
        counts[key] = counts.get(key, 0) + 1
        if crit:
            npass += 1
            # build P = T_{>0} + P_0 with P_0 a maximal J-invariant null subspace of T_0
            Tpos = U[:, w > 0]
            P0 = []
            for m, (p, q) in secsig.items():
                sub = T0 @ nullspace(Jc @ Jc + m * m * np.eye(T0.shape[1]), tol=1e-7)
                g = sub.T @ B @ sub
                if q == 0: continue
                if m == 0:
                    evs, evec = np.linalg.eigh(g)
                    pv = [evec[:, i] / np.sqrt(evs[i]) for i in range(len(evs)) if evs[i] > 0]
                    nv = [evec[:, i] / np.sqrt(-evs[i]) for i in range(len(evs)) if evs[i] < 0]
                    for a in range(q): P0.append(sub @ (pv[a] + nv[a]))
                else:
                    # complex structure J/m; pick positive vector x and negative y (complex-orthogonal), null complex line
                    Js = np.linalg.lstsq(sub, J @ sub, rcond=None)[0] / m
                    evs, evec = np.linalg.eigh(g)
                    x = evec[:, -1] / np.sqrt(evs[-1]);
                    # negative vector orthogonal to x and Jx
                    comp = nullspace(np.array([x @ g, (Js @ x) @ g]), tol=1e-9)
                    gc = comp.T @ g @ comp; e2, v2 = np.linalg.eigh(gc)
                    y = comp @ v2[:, 0] / np.sqrt(-e2[0])
                    P0 += [sub @ (x + y), sub @ (Js @ (x + y))]
            Pk = np.hstack([Tpos] + [np.array(P0).T] if P0 else [Tpos])
            dimP = np.linalg.matrix_rank(Pk, tol=1e-8)
            null = np.abs(Pk.T @ B @ Pk).max() < 1e-7
            Nrot = [G[3] - G[1], G[4] + G[0]]          # candidates for the null rotations: K1 - J2, K2 + J1
            inv = all(np.linalg.matrix_rank(np.hstack([Pk, X @ Pk]), tol=1e-7) == dimP for X in [G[5], G[2]] + Nrot)
            Pperp = nullspace(Pk.T @ B, tol=1e-9)
            q_ = Pperp.T @ B @ Pperp
            sq = sig_of(q_, 1e-7)
            allok &= dimP == 4 and null and inv and sq == (2, 0) and sig_of(B) == (6, 4)
    report(f'{name}: {npass} random forms meet the criterion; for each, P = T_>0 + P_0 is 4-dim, p-invariant, null, quotient (2,0), B (6,4)', allok and (npass > 0))
    for key, n in sorted(counts.items(), key=lambda kv: -kv[1])[:6]:
        print(f'        sector signatures {key[0]}  criterion {key[1]}: {n} forms')

# null rotations really annihilate k and have weight +1
for X in [V1[3] - V1[1], V1[4] + V1[0]]:
    report('null rotation N: N k = 0, [H,N] = N (on V_1)', np.allclose(X @ kn, 0) and np.allclose(V1[5] @ X - X @ V1[5], X))

# ---- helicity-two claim of Remark wn:rem:source: vectors with boost weight 0 and helicity 2
def has_hel2(G):
    w, U = weights(G); T0 = U[:, np.isclose(w, 0)]
    if T0.shape[1] == 0: return False
    J0 = np.linalg.lstsq(T0, G[2] @ T0, rcond=None)[0]
    return bool(np.any(np.isclose(np.linalg.eigvals(J0 @ J0).real, -4)))
res = {n: has_hel2(G) for n, G in modules.items()}
# the remaining irreducibles: W = (2,0)+(0,2) and S_3 = (3/2,0)+(0,3/2) as realified Sym^n C^2
def symn(n):
    # Sym^n C^2 with basis x^a y^(n-a); action of 2x2 matrix m as derivation
    def der(m):
        D = np.zeros((n + 1, n + 1), complex)
        for a in range(n + 1):               # monomial x^(n-a) y^a
            # x -> m00 x + m10 y ; y -> m01 x + m11 y
            if n - a > 0:
                D[a, a] += (n - a) * m[0, 0]; D[a + 1, a] += (n - a) * m[1, 0]
            if a > 0:
                D[a, a] += a * m[1, 1]; D[a - 1, a] += a * m[0, 1]
        return D
    return [realify(der(-0.5j * s)) for s in sig] + [realify(der(0.5 * s)) for s in sig]
S3, W = symn(3), symn(4)
report('so(1,3) brackets on S_3 and W', brackets_ok(S3) and brackets_ok(W))
res['W'] = has_hel2(W); res['S3+2.1'] = has_hel2(dsum(S3, One, One)); res['M+6.1'] = has_hel2(dsum(Mj, *[One] * 6))
report('only Y+1 among the eleven modules has a vector of helicity two and boost weight zero', [n for n, v in res.items() if v] == ['Y+1 (=Sym^2 V_1)'] and len(res) == 11, str(res))
# W and S3+2.1 rows
for name, G, ex in [('W', W, (2, 2, {1: 2, 2: 2}, 6, 2, 0)), ('S3+2.1', dsum(S3, One, One), (3, 2, {0.5: 2, 1.5: 2}, 4, 6, 0))]:
    forms = inv_forms(G); w, U = weights(G); mult = {}
    for x in w: mult[x] = mult.get(x, 0) + 1
    bound = sum(min(m, mult.get(a + 2, 0)) for a, m in mult.items())
    ns, make = cov_polys(G); nr = max(np.linalg.matrix_rank(make(ns @ rng.normal(size=ns.shape[1]))(kn), tol=1e-8) for _ in range(4))
    got = (len(forms), mult.get(0.0, 0), {float(a): m for a, m in mult.items() if a > 0}, bound, ns.shape[1], nr)
    report(f'{name}: forms, dim T_0, weights, bound, polyn., null rank', got == (ex[0], ex[1], {float(a): m for a, m in ex[2].items()}, ex[3], ex[4], ex[5]), str(got))
    if name == 'W':
        T0 = U[:, np.isclose(w, 0)]
        oks = all(sig_of(T0.T @ B @ T0) == (1, 1) for B in [sum(c * Bf for c, Bf in zip(rng.normal(size=2), forms)) for _ in range(50)])
        report('W: weight-zero plane has signature (1,1) for every form (50 random)', oks)

# ---- reach table, j = 0,1,2, targets 1, V_1, Lambda^2, Sym^2 (= Y + 1)
def reach(j, GU):
    dU = GU[0].shape[0]
    mons = list(itertools.combinations_with_replacement(range(4), j + 1))
    nun = 4 * len(mons) * dU                 # phi(xi,k)_u = sum_{a,mon} xi_a k^mon C[a,mon,u]
    npts = 6 * len(mons) + 10
    ks = rng.normal(size=(npts, 4)); xs = rng.normal(size=(npts, 4))
    rows = []
    def feat(xi, k):                          # vector of xi_a k^mon
        return np.array([xi[a] * np.prod([k[i] for i in mon]) for a in range(4) for mon in mons])
    for X4, XU in zip(V1, GU):
        for k, xi in zip(ks, xs):
            h = 1e-0
            # derivative of feat along (X xi, X k): exact via product rule
            dxi = X4 @ xi; dk = X4 @ k
            f0 = feat(xi, k)
            df = np.array([dxi[a] * np.prod([k[i] for i in mon]) +
                           xi[a] * sum(dk[mon[p]] * np.prod([k[mon[q]] for q in range(len(mon)) if q != p]) for p in range(len(mon)))
                           for a in range(4) for mon in mons])
            # equation: C^T df - XU (C^T f0) = 0, C: (features, dU)
            blk = np.kron(df[None, :], np.eye(dU)) - np.kron(f0[None, :], XU)
            rows.append(blk)
    ns = nullspace(np.vstack(rows), tol=1e-9)
    d = ns.shape[1]
    vecs = []
    for v in ns.T:
        C = v.reshape(len(feat(xs[0], ks[0])), dU)
        for xi in np.eye(4):
            vecs.append(C.T @ feat(xi, kn))
    r = np.linalg.matrix_rank(np.array(vecs), tol=1e-8) if vecs else 0
    return d, r, ns, feat, mons
tab = {}
for j in range(3):
    for nm, GU in [('1', One), ('V_1', V1), ('L2', L2), ('Sym2', S2)]:
        d, r, *_ = reach(j, GU); tab[(j, nm)] = (d, r)
dY = {j: (tab[(j, 'Sym2')][0] - tab[(j, '1')][0]) for j in range(3)}
print('      reach (d,r):', tab)
exp = {(0, '1'): (1, 1), (0, 'V_1'): (0, 0), (0, 'L2'): (2, 4), (1, '1'): (0, 0), (1, 'V_1'): (2, 1), (1, 'L2'): (0, 0),
       (2, '1'): (1, 0), (2, 'V_1'): (0, 0), (2, 'L2'): (2, 0)}
report('reach table rows j=0,1,2 for 1, V_1, Lambda^2', all(tab[k_] == v for k_, v in exp.items()))
report('reach table: dim Hom into Y is 1, 0, 2 for j=0,1,2; span into Sym^2 at null k has dim 5(=4+1), 0, 1', dY == {0: 1, 1: 0, 2: 2} and
       [tab[(j, 'Sym2')][1] for j in range(3)] == [5, 0, 1], str([tab[(j, 'Sym2')] for j in range(3)]))

# ---- (g)(1): the on-shell limit of im Pi(k') for rank-dropping structures on Lambda^2 + V_1
# On Lambda^2: P(k) b = k ^ i_k b, star; structures  Pi_L = s*(x 1 + y star) + (z + w star) P  with Pi^2 = s Pi.
def wedge(a, b): return l_tovec(np.outer(a, b) - np.outer(b, a)) / 1.0
def ikb(k, bvec):
    m = l_tomat(bvec)                      # antisymmetric matrix b_{mu nu}
    return (eta @ k) @ m
def Pop(k): return np.array([wedge(k, ikb(k, e)) for e in np.eye(6)]).T
# Hodge star on Lambda^2 in the basis lpairs
perm_sign = lambda p: np.linalg.det(np.eye(4)[list(p)])
star = np.zeros((6, 6))
for a, (i, j) in enumerate(lpairs):
    for b, (m, n) in enumerate(lpairs):
        if len({i, j, m, n}) == 4:
            star[b, a] = perm_sign((i, j, m, n)) * eta[i, i] * eta[j, j]
report('star^2 = -1 on Lambda^2 and star commutes with so(1,3)', np.allclose(star @ star, -np.eye(6)) and all(np.allclose(star @ X, X @ star) for X in L2))
def struct(theta, phi):
    # projector (times s) onto (cos theta + sin theta star)(k ^ V) along (cos phi + sin phi star) star (k ^ V)
    def Pi(k):
        s = k @ eta @ k
        Pk = Pop(k)                           # = s * projector onto k^V along star(k^V)
        Q = s * np.eye(6) - Pk                # s * projector onto star(k^V)
        u = np.cos(theta) * np.eye(6) + np.sin(theta) * star
        # image line u*(k^V); kernel v*star(k^V): Pi = u Pk (a + b star) with coefficients from 2x2 linear algebra
        # multiplicity space basis: e1 = k^V, e2 = star(k^V); 1 -> I, star -> [[0,-1],[1,0]], Pk/s -> diag(1,0)
        I2 = np.eye(2); Jm = np.array([[0., -1], [1, 0]]); D = np.diag([1., 0])
        img = np.array([np.cos(theta), np.sin(theta)]); ker = np.array([-np.sin(phi), np.cos(phi)])
        Mproj = np.outer(img, np.array([ker[1], -ker[0]])) / (img[0] * ker[1] - img[1] * ker[0])
        # expand Mproj = x I + y J + z D + w J D
        A = np.array([I2.ravel(), Jm.ravel(), D.ravel(), (Jm @ D).ravel()]).T
        x, y, z, w_ = np.linalg.solve(A, Mproj.ravel())
        PiL = s * (x * np.eye(6) + y * star) + (z * np.eye(6) + w_ * star) @ Pk
        PiV = np.outer(k, eta @ k)            # Maxwell: A -> <k,A> k
        out = np.zeros((10, 10)); out[:6, :6] = PiL; out[6:, 6:] = PiV
        return out
    return Pi
def plane(Mx, r):
    u, s, vt = np.linalg.svd(Mx); return u[:, :r]
def gap(P1, P2):
    return np.linalg.norm(P1 @ P1.T - P2 @ P2.T, 2)
okl = True; worst = 0; tang = []
for theta, phi in [(0.0, 0.0), (0.7, 0.2), (1.1, -0.4), (-0.5, 0.9)]:
    Pi = struct(theta, phi)
    k1 = rng.normal(size=4); s1 = k1 @ eta @ k1
    idem = np.allclose(Pi(k1) @ Pi(k1), s1 * Pi(k1)) and np.linalg.matrix_rank(Pi(k1), tol=1e-9) == 4
    rn = np.linalg.matrix_rank(Pi(kn), tol=1e-9)
    # expected limit: (cos theta + sin theta star)(k ^ V_1) + R k
    u = np.cos(theta) * np.eye(6) + np.sin(theta) * star
    lim = np.zeros((10, 4));
    kv = np.array([wedge(kn, e) for e in np.eye(4)]).T
    lim[:6, :3] = plane(u @ kv, 3); lim[6:, 3] = kn / np.linalg.norm(kn)
    for _ in range(40):
        t = rng.normal(size=4)
        for epsv in (1e-5,):
            Pl = plane(Pi(kn + epsv * t), 4)
            gp = gap(Pl, lim)
            kt = abs(kn @ eta @ t)
            tang.append((kt, gp))
            if kt > 0.3:
                worst = max(worst, gp)
    okl &= idem and rn == 3
report('(g1) rank-dropping covariant structures on Lambda^2+V_1 (generic rank 4, null rank 3): the plane im Pi(k+eps t) at eps=1e-5 '
       'is within 1e-3 of ONE limit plane for all directions t with |<k,t>|>0.3', okl and worst < 1e-3, f'worst gap {worst:.2e}')
tang.sort()
print('      smallest |<k,t>| and gap at eps=1e-5 (no growth as <k,t> -> 0: the plane is a smooth function of k near the cone):')
for kt, gp in tang[:5]:
    print(f'         |<k,t>| = {kt:.3e}   gap = {gp:.3e}')
# convergence along a nearly tangent direction as eps -> 0
Pi = struct(0.7, 0.2); u = np.cos(0.7) * np.eye(6) + np.sin(0.7) * star
lim = np.zeros((10, 4)); lim[:6, :3] = plane(u @ np.array([wedge(kn, e) for e in np.eye(4)]).T, 3); lim[6:, 3] = kn / np.linalg.norm(kn)
t = np.array([0.3, 1.0, -0.4, 0.3 - 0.01])     # <k,t> = 0.01
gaps = [gap(plane(Pi(kn + e_ * t), 4), lim) for e_ in (1e-3, 1e-4, 1e-5, 1e-6)]
report('(g1) along a nearly tangent direction (<k,t>=0.01) the plane still converges to the same limit as eps -> 0', gaps[-1] < 1e-3 and gaps[0] > gaps[-1], str([f'{g:.2e}' for g in gaps]))
# exactly tangent direction: <k,t> = 0
t = np.array([0.3, 1.0, -0.4, 0.3])
gaps = [gap(plane(Pi(kn + e_ * t), 4), lim) for e_ in (1e-2, 1e-3, 1e-4)]
report('(g1) along an exactly tangent direction (<k,t>=0, <t,t> != 0) the same limit is reached', gaps[-1] < 1e-2 and gaps[0] > gaps[-1], str([f'{g:.2e}' for g in gaps]))

print('\nALL PASS' if ok_all else '\nSOME FAIL')
