"""Beyond the content (NOTE section 4, third "Not done" bullet), one cheap check (29 Oct 2026).

Is the record's zero centraliser (restatement prop:centraliser / mt:separate: the centraliser of the Lorentz algebra
in so(V, G_lambda) is zero, and in gl(V) it is abelian) specific to Sym^2, or shared by the de Sitter and anti-de
Sitter algebras?  And how does the Lorentz algebra act on the internal 16 in each construction?
For each construction: the Lorentz generators on the 10-dim fibre in a G-orthonormal basis (6-block first), the
centralisers by linear algebra, and the spin lift to the explicit Cl(6,4) module restricted to {gamma_F = +1}.
Run: python centraliser_check.py > centraliser_check_output.txt
"""
import itertools
import numpy as np

OUT = []


def check(name, cond):
    OUT.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


def null_space(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M)
    return vh[int((s > tol).sum()):].T


eta4 = np.diag([1., -1, -1, -1])
pairs4 = list(itertools.combinations(range(4), 2))


def Xab(a, b, eta):
    n = len(eta)
    X = np.zeros((n, n))
    X[a, b] = eta[b, b]
    X[b, a] = -eta[a, a]
    return X


LOR = [Xab(a, b, eta4) for a, b in pairs4]


def orthonormal_from_gram(Gm, B):
    """Given a Gram matrix Gm of a basis B (list of vectors/matrices flattened), return a G-orthonormal basis with
    the positive vectors first, as coefficient matrix C (columns = new basis in old coordinates)."""
    w, U = np.linalg.eigh(Gm)
    order = np.argsort(-w)
    w, U = w[order], U[:, order]
    C = U / np.sqrt(np.abs(w))
    return C, np.sign(w)


# ---------------------------------------------------------------- the three constructions
def sym2_data(lam=-0.5):
    B = []
    for i in range(4):
        for j in range(i, 4):
            E = np.zeros((4, 4))
            E[i, j] = E[j, i] = 1
            B.append(E)
    G = np.array([[np.trace(eta4 @ a @ eta4 @ b) + lam * np.trace(eta4 @ a) * np.trace(eta4 @ b) for b in B] for a in B])
    coords = lambda h: np.array([h[i, j] for i in range(4) for j in range(i, 4)])
    gens = [np.array([coords(-(X.T @ b) - b @ X) for b in B]).T for X in LOR]
    return G, gens


def lam2_data(eta5, sign):
    ps = list(itertools.combinations(range(5), 2))
    G = sign * np.diag([eta5[a, a] * eta5[b, b] for a, b in ps])

    def wedge(a, b):
        W = np.zeros((5, 5))
        W[a, b], W[b, a] = 1, -1
        return W
    gens = []
    for X4 in LOR:
        X = np.zeros((5, 5))
        X[:4, :4] = X4
        M = np.zeros((10, 10))
        for k, (a, b) in enumerate(ps):
            W = X @ wedge(a, b) + wedge(a, b) @ X.T
            for l, (c, d) in enumerate(ps):
                M[l, k] = W[c, d]
        gens.append(M)
    return G, gens


cons = {'Sym^2, DeWitt lambda=-1/2': sym2_data(-0.5),
        'so(1,4), -Killing': lam2_data(np.diag([1., -1, -1, -1, -1]), +1),
        'so(2,3), +Killing (6-block positive)': lam2_data(np.diag([1., -1, -1, -1, 1]), -1)}

# ---------------------------------------------------------------- Cl(6,4)
s0 = np.eye(2)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]])
s3 = np.array([[1, 0], [0, -1]], dtype=complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


eg = []
for k in range(5):
    pre, post = [s3] * k, [s0] * (4 - k)
    eg.append(kron(*(pre + [s1] + post)))
    eg.append(kron(*(pre + [s2] + post)))
Gam = [eg[a] if a < 6 else 1j * eg[a] for a in range(10)]
gF = (1j * Gam[0] @ Gam[1] @ Gam[2] @ Gam[3] @ Gam[4] @ Gam[5]) @ (Gam[6] @ Gam[7] @ Gam[8] @ Gam[9])
w, U = np.linalg.eigh((gF + gF.conj().T) / 2)
Splus = U[:, w > 0]                                    # 32 x 16
biv = [(a, b) for a, b in itertools.combinations(range(10), 2)]
BIV = [Gam[a] @ Gam[b] for a, b in biv]


def spin_lift(Y):
    """sigma(Y) in span{Gamma_a Gamma_b} with [sigma(Y), Gamma_c] = sum_d Y_dc Gamma_d."""
    rows, rhs = [], []
    for c in range(10):
        rows.append(np.array([(Bm @ Gam[c] - Gam[c] @ Bm).ravel() for Bm in BIV]).T)
        rhs.append(sum(Y[d, c] * Gam[d] for d in range(10)).ravel())
    coef = np.linalg.lstsq(np.vstack(rows), np.concatenate(rhs), rcond=None)[0]
    S = sum(c_ * Bm for c_, Bm in zip(coef, BIV))
    ok = all(np.allclose(S @ Gam[c] - Gam[c] @ S, sum(Y[d, c] * Gam[d] for d in range(10))) for c in range(10))
    return S, ok


def lorentz_labels(mats):
    idx = {pq: n for n, pq in enumerate(pairs4)}
    Lr = [mats[idx[(2, 3)]], -mats[idx[(1, 3)]], mats[idx[(1, 2)]]]
    Kb = [mats[idx[(0, 1)]], mats[idx[(0, 2)]], mats[idx[(0, 3)]]]
    J = [(a + 1j * b) / 2 for a, b in zip(Lr, Kb)]
    Jt = [(a - 1j * b) / 2 for a, b in zip(Lr, Kb)]
    C1 = -sum(x @ x for x in J)
    C2 = -sum(x @ x for x in Jt)
    ev = np.linalg.eigvals(C1 + np.pi * C2)
    out = {}
    for val in ev:
        for a2 in range(0, 9):
            for b2 in range(0, 9):
                j1, j2 = a2 / 2, b2 / 2
                if abs(j1 * (j1 + 1) + np.pi * j2 * (j2 + 1) - val) < 1e-6:
                    out[(j1, j2)] = out.get((j1, j2), 0) + 1
    return {k: v // int((2 * k[0] + 1) * (2 * k[1] + 1)) for k, v in sorted(out.items())}


res = {}
for name, (G, gens) in cons.items():
    print('-' * 100)
    print(name)
    # G-orthonormal basis, 6-block positive first
    C, sg = orthonormal_from_gram(G, None)
    assert list(sg) == [1] * 6 + [-1] * 4, sg
    Ci = np.linalg.inv(C)
    Y = [Ci @ g @ C for g in gens]                     # Lorentz generators in the orthonormal basis
    Gd = np.diag(sg)
    check('   %s: Lorentz generators preserve G' % name, all(np.allclose(y.T @ Gd + Gd @ y, 0) for y in Y))
    # centralisers
    n = 10
    E = [np.eye(n * n)[k].reshape(n, n) for k in range(n * n)]
    comm_rows = np.vstack([np.array([(A @ y - y @ A).ravel() for A in E]).T for y in Y])
    cen_gl = null_space(comm_rows)
    anti_rows = np.array([(A.T @ Gd + Gd @ A).ravel() for A in E]).T
    cen_so = null_space(np.vstack([comm_rows, anti_rows]))
    # is the gl centraliser abelian?
    mats = [cen_gl[:, k].reshape(n, n) for k in range(cen_gl.shape[1])]
    abelian = all(np.allclose(a @ b, b @ a) for a in mats for b in mats)
    print('   centraliser of so(1,3) in gl(V): dim %d (%s); in so(V,G): dim %d'
          % (cen_gl.shape[1], 'abelian' if abelian else 'non-abelian', cen_so.shape[1]))
    # spin lift and the internal 16 as a Lorentz module
    lifts = [spin_lift(y) for y in Y]
    okl = all(o for _, o in lifts)
    S16 = [Splus.conj().T @ s @ Splus for s, _ in lifts]
    lab = lorentz_labels(S16)
    print('   spin lift exact: %s; so(1,3) content of the internal 16: %s' % (okl, lab))
    res[name] = (cen_gl.shape[1], abelian, cen_so.shape[1], lab)

print('-' * 100)
# Kostant: the spin module of Cl(g, Killing) restricts to g (acting by ad) as copies of V_rho; for B2, dim V_rho = 16.
# Check: the full so(1,4) acting on V = so(1,4) by ad, lifted to S+, acts irreducibly (commutant of dimension 1).
G5, _ = lam2_data(np.diag([1., -1, -1, -1, -1]), +1)
eta5 = np.diag([1., -1, -1, -1, -1])
ps5 = list(itertools.combinations(range(5), 2))


def wedge5(a, b):
    W = np.zeros((5, 5))
    W[a, b], W[b, a] = 1, -1
    return W


def ad_on_lam2(X):
    M = np.zeros((10, 10))
    for k, (a, b) in enumerate(ps5):
        W = X @ wedge5(a, b) + wedge5(a, b) @ X.T
        for l, (c, d) in enumerate(ps5):
            M[l, k] = W[c, d]
    return M


gens5 = [ad_on_lam2(Xab(a, b, eta5)) for a, b in ps5]
C5, sg5 = orthonormal_from_gram(G5, None)
Y5 = [np.linalg.inv(C5) @ g @ C5 for g in gens5]
L5 = [Splus.conj().T @ spin_lift(y)[0] @ Splus for y in Y5]
n16 = 16
E16 = [np.eye(n16 * n16)[k].reshape(n16, n16) for k in range(n16 * n16)]
rows16 = np.vstack([np.array([(A @ l - l @ A).ravel() for A in E16]).T for l in L5])
comm16 = null_space(rows16)
check('C0  Kostant: so(1,4), acting on itself by ad and lifted to Cl(6,4), acts IRREDUCIBLY on the 16 (commutant dim 1)',
      comm16.shape[1] == 1)
check('C1  Sym^2: centraliser in so(V,G) is zero and in gl(V) abelian (reproduces prop:centraliser)',
      res['Sym^2, DeWitt lambda=-1/2'][2] == 0 and res['Sym^2, DeWitt lambda=-1/2'][1])
check('C2  so(1,4) and so(2,3): the centraliser in so(V,G) is zero as well (the zero centraliser is NOT Sym^2-specific)',
      res['so(1,4), -Killing'][2] == 0 and res['so(2,3), +Killing (6-block positive)'][2] == 0)
same = res['so(1,4), -Killing'][3] == res['so(2,3), +Killing (6-block positive)'][3]
check('C3  the internal 16 is a different Lorentz module for Sym^2 than for so(1,4)/so(2,3)',
      res['Sym^2, DeWitt lambda=-1/2'][3] != res['so(1,4), -Killing'][3])
print('   (so(1,4) and so(2,3) give the same Lorentz content: %s)' % same)
print()
print('SUMMARY: %d PASS, %d FAIL' % (sum(1 for _, c in OUT if c), sum(1 for _, c in OUT if not c)))
