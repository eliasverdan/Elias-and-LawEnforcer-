"""Check of an unrefereed inference passed on by the parent session (29 Oct 2026): the V + Lambda^2 family.

Claims checked (V = R^{1,3}, eta = diag(1,-1,-1,-1); the module of so(1,4), so(2,3), iso(1,3), Sym^2 of a Majorana
spinor):
  1. every Lorentz-invariant symmetric form on V + Lambda^2 is block-diagonal: alpha*eta on V,
     a*<,> + b*eps on Lambda^2 (<,> the eta-contraction, eps the wedge pairing);
  2. every nondegenerate one has signature (6,4) or (4,6); in n dimensions "the same count" gives (n(n-1)/2, n);
  3. b != 0: P is not an isometry.  b = 0: for the four sign choices of (alpha, a) the parity table is
     A spatial+rotations positive: P (-1,-1), T (+1,+1); B time+rotations positive: P (+1,+1), T (-1,-1);
     C spatial+boosts positive: P (+1,+1), T (-1,-1); D time+boosts positive: P (-1,-1), T (+1,+1);
     none gives (+1,-1); Sym^2 gives (+1,-1) for P and T with PT trivial.
Method: a grid over (alpha, a, b), b != 0 included; block determinants on the form's own eigenspaces as in parity.py
(with a check that the reflection preserves them); and, as in referee_checks.py part D, explicit Cl(6,4) (x) Cl(1,3)
Pin lifts and the total chirality gamma_5 (x) gamma_F.  Also the n = 5 version of the module, for claim 2's last part.
Run: python vl2_family_check.py > vl2_family_check_output.txt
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


eta = np.diag([1., -1, -1, -1])
pairs = list(itertools.combinations(range(4), 2))          # Lambda^2 basis e_a ^ e_b, a < b
ROT = [p for p in pairs if 0 not in p]
BOO = [p for p in pairs if 0 in p]


def Xab(a, b, et):
    n = len(et)
    X = np.zeros((n, n))
    X[a, b] = et[b, b]
    X[b, a] = -et[a, a]
    return X


GEN = [Xab(a, b, eta) for a, b in pairs]


def wedge(a, b, n=4):
    W = np.zeros((n, n))
    W[a, b], W[b, a] = 1, -1
    return W


def rho_V_L2(X, n=4, prs=pairs):
    """Action of X on V + Lambda^2 V (vectors: X; bivectors: X W + W X^T)."""
    nb = len(prs)
    M = np.zeros((n + nb, n + nb))
    M[:n, :n] = X
    for k, (a, b) in enumerate(prs):
        W = X @ wedge(a, b, n) + wedge(a, b, n) @ X.T
        for l, (c, d) in enumerate(prs):
            M[n + l, n + k] = W[c, d]
    return M


def group_V_L2(A, n=4, prs=pairs):
    nb = len(prs)
    M = np.zeros((n + nb, n + nb))
    M[:n, :n] = A
    for k, (a, b) in enumerate(prs):
        W = A @ wedge(a, b, n) @ A.T
        for l, (c, d) in enumerate(prs):
            M[n + l, n + k] = W[c, d]
    return M


# the three candidate blocks of the form
etaV = eta.copy()
contr = np.diag([eta[a, a] * eta[b, b] for a, b in pairs])           # <e_ab, e_ab> = eta_aa eta_bb
eps = np.zeros((6, 6))
eps4 = lambda *ix: np.linalg.det(np.eye(4)[list(ix)])               # Levi-Civita symbol
for k, (a, b) in enumerate(pairs):
    for l, (c, d) in enumerate(pairs):
        if len({a, b, c, d}) == 4:
            eps[k, l] = eps4(a, b, c, d)


def form(alpha, a, b):
    G = np.zeros((10, 10))
    G[:4, :4] = alpha * etaV
    G[4:, 4:] = a * contr + b * eps
    return G


# ------------------------------------------------------------------ claim 1: the invariant forms
def inv_forms(gens, extra=()):
    N = gens[0].shape[0]
    iu = [(i, j) for i in range(N) for j in range(i, N)]
    E = []
    for (i, j) in iu:
        B = np.zeros((N, N))
        B[i, j] = B[j, i] = 1
        E.append(B)
    rows = [np.array([(g.T @ B + B @ g).ravel() for B in E]).T for g in gens]
    rows += [np.array([(R.T @ B @ R - B).ravel() for B in E]).T for R in extra]
    ns = null_space(np.vstack(rows), 1e-8)
    out = []
    for k in range(ns.shape[1]):
        B = np.zeros((N, N))
        for c, (i, j) in zip(ns[:, k], iu):
            B[i, j] = B[j, i] = c
        out.append(B)
    return out


rhoG = [rho_V_L2(X) for X in GEN]
P4, T4, PT4, X1 = np.diag([1., -1, -1, -1]), np.diag([-1., 1, 1, 1]), -np.eye(4), np.diag([1., -1, 1, 1])
F = inv_forms(rhoG)
Fp = inv_forms(rhoG, extra=[group_V_L2(P4)])
span3 = np.array([form(1, 0, 0).ravel(), form(0, 1, 0).ravel(), form(0, 0, 1).ravel()]).T
proj = lambda B: np.linalg.lstsq(span3, B.ravel(), rcond=None)
ok1 = len(F) == 3 and all(np.allclose(span3 @ proj(B)[0], B.ravel()) for B in F)
ok1p = len(Fp) == 2 and all(abs(proj(B)[0][2]) < 1e-8 and np.allclose(span3 @ proj(B)[0], B.ravel()) for B in Fp)
check('1   SO+(1,3)-invariant symmetric forms on V + Lambda^2: 3-dim, exactly span{alpha eta, a <,>, b eps}', ok1)
check('1   O(1,3)-invariant (also P): 2-dim, b = 0', ok1p)


# ------------------------------------------------------------------ claim 2: signatures over a grid
def sig(G, tol=1e-9):
    w = np.linalg.eigvalsh(G)
    return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())


grid_alpha = [1.0, -1.0, 0.37, -2.5]
grid_a = [1.0, -1.0, 0.5, -2.0, 0.0]
grid_b = [0.0, 0.3, -0.7, 1.5, -4.0, 1.0]
sigs = {}
for al, a, b in itertools.product(grid_alpha, grid_a, grid_b):
    G = form(al, a, b)
    p, q, z = sig(G)
    if z == 0:
        sigs[(al, a, b)] = (p, q)
print('grid: %d nondegenerate forms; signatures found: %s' % (len(sigs), sorted(set(sigs.values()))))
check('2   every nondegenerate form on the grid (b != 0 and the pure eps form a = 0 included) is (6,4) or (4,6)',
      set(sigs.values()) <= {(6, 4), (4, 6)} and len(sigs) > 0)
check('2   Lambda^2 alone: every nonzero a<,> + b eps has signature (3,3)',
      all(sig(a * contr + b * eps)[:2] == (3, 3) for a in grid_a for b in grid_b if (a, b) != (0.0, 0.0)))

# ------------------------------------------------------------------ claim 3: parity, block determinants
reflections = {'P': P4, 'T': T4, 'PT': PT4, 'x1': X1}


def blockdets(G, R):
    """As parity.py: determinants of R on the positive and negative eigenspaces of G (6-block, 4-block), with a check
    that R preserves them (mixing norm)."""
    if sig(G)[:2] == (4, 6):
        G = -G                                     # put the 6-block on the positive side
    w, U = np.linalg.eigh(G)
    Pp, Pn = U[:, w > 0], U[:, w < 0]
    mix = max(np.abs(Pn.T @ R @ Pp).max(), np.abs(Pp.T @ R @ Pn).max())
    return round(np.linalg.det(Pp.T @ R @ Pp)), round(np.linalg.det(Pn.T @ R @ Pn)), mix


cases = {'A spatial+rotations positive': (-1.0, 1.0), 'B time+rotations positive': (1.0, 1.0),
         'C spatial+boosts positive': (-1.0, -1.0), 'D time+boosts positive': (1.0, -1.0)}
claimed = {'A spatial+rotations positive': {'P': (-1, -1), 'T': (1, 1)},
           'B time+rotations positive': {'P': (1, 1), 'T': (-1, -1)},
           'C spatial+boosts positive': {'P': (1, 1), 'T': (-1, -1)},
           'D time+boosts positive': {'P': (-1, -1), 'T': (1, 1)}}
res3 = {}
for nm, (al, a) in cases.items():
    G = form(al, a, 0.0)
    line = []
    for rn, A in reflections.items():
        R = group_V_L2(A)
        iso = np.allclose(R.T @ G @ R, G)
        d6, d4, mix = blockdets(G, R)
        res3[(nm, rn)] = (iso, d6, d4, mix)
        line.append('%s:(%+d,%+d)' % (rn, d6, d4))
    print('  b = 0, %-30s signature %s   %s' % (nm, sig(G)[:2], '  '.join(line)))
ok3a = all(res3[(nm, rn)][0] and res3[(nm, rn)][3] < 1e-9 for nm in cases for rn in reflections)
check('3a  b = 0: P, T, PT, x1 are isometries and preserve the eigenspace split (all four cases)', ok3a)
check('3b  b = 0: the claimed (det6, det4) of P and T in cases A-D', all(res3[(nm, rn)][1:3] == claimed[nm][rn]
                                                                         for nm in cases for rn in ('P', 'T')))
check('3c  b = 0: no case gives (+1,-1) for P or T; every reflection has det6*det4 = +1',
      all(res3[(nm, rn)][1] * res3[(nm, rn)][2] == 1 for nm in cases for rn in ('P', 'T', 'x1')))
check('3d  A = -D and B = -C as forms: the four sign choices are two classes up to overall sign',
      np.allclose(form(*cases['A spatial+rotations positive'], 0), -form(*cases['D time+boosts positive'], 0))
      and np.allclose(form(*cases['B time+rotations positive'], 0), -form(*cases['C spatial+boosts positive'], 0)))
# b != 0
iso_bad = []
pt_dets = set()
for (al, a, b), s in sigs.items():
    if b == 0.0:
        continue
    G = form(al, a, b)
    for rn in ('P', 'T', 'x1'):
        R = group_V_L2(reflections[rn])
        if np.allclose(R.T @ G @ R, G):
            iso_bad.append((al, a, b, rn))
    R = group_V_L2(PT4)
    if np.allclose(R.T @ G @ R, G):
        d6, d4, mix = blockdets(G, R)
        pt_dets.add((d6, d4, mix < 1e-9))
check('3e  b != 0: P, T and every single reflection fail to be isometries (the eps term is parity-odd)', not iso_bad)
check('3f  b != 0: PT is an isometry, preserves the split, and is (-1,-1) (D-type) for every grid form',
      pt_dets == {(-1, -1, True)})
# determinant on the module
dets = {rn: round(np.linalg.det(group_V_L2(A))) for rn, A in reflections.items()}
check('3g  det of every reflection on V + Lambda^2 is +1 ((det A)(det A)^3 = (det A)^4)', all(v == 1 for v in dets.values()))

# ------------------------------------------------------------------ explicit Clifford check (as referee_checks D)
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
Gam = [eg[i] if i < 6 else 1j * eg[i] for i in range(10)]
chi_p = 1j * Gam[0] @ Gam[1] @ Gam[2] @ Gam[3] @ Gam[4] @ Gam[5]
chi_m = Gam[6] @ Gam[7] @ Gam[8] @ Gam[9]
gF = chi_p @ chi_m
gb = [kron(s1, s0)] + [kron(1j * s2, sk) for sk in (s1, s2, s3)]
g5 = 1j * gb[0] @ gb[1] @ gb[2] @ gb[3]
gtot = np.kron(g5, gF)


def total_chirality(G, A):
    """Adapted orthonormal basis (6-block first); R diagonal +-1 there; Pin lifts; sign of Lift gtot Lift^-1."""
    if sig(G)[:2] == (4, 6):
        G = -G
    w, U = np.linalg.eigh(G)
    order = np.argsort(-w)
    U = U[:, order]
    R = group_V_L2(A)
    Rb = U.T @ R @ U                               # R in the eigenbasis (orthogonal U)
    if not np.allclose(Rb, np.diag(np.diag(Rb)), atol=1e-9):
        # diagonalise R inside each block (it commutes with the split)
        out = []
        for blk in (slice(0, 6), slice(6, 10)):
            ww, VV = np.linalg.eigh((Rb[blk, blk] + Rb[blk, blk].T) / 2)
            out.append(ww)
        dvec = np.concatenate(out)
    else:
        dvec = np.diag(Rb)
    S = np.eye(32, dtype=complex)
    for k in range(10):
        if dvec[k] < 0:
            S = S @ Gam[k]
    Sb = np.eye(4, dtype=complex)
    for k in range(4):
        if A[k, k] < 0:
            Sb = Sb @ gb[k]
    Lt = np.kron(Sb, S)
    c = Lt @ gtot @ np.linalg.inv(Lt)
    return +1 if np.allclose(c, gtot) else (-1 if np.allclose(c, -gtot) else 0)


okc = True
for nm, (al, a) in cases.items():
    G = form(al, a, 0.0)
    tc = {rn: total_chirality(G, reflections[rn]) for rn in ('P', 'T', 'PT', 'x1')}
    print('  total chirality, %-30s %s' % (nm, '  '.join('%s:%s' % (k, 'kept' if v > 0 else 'REVERSED')
                                                          for k, v in tc.items())))
    okc &= tc['P'] == -1 and tc['T'] == -1 and tc['x1'] == -1 and tc['PT'] == 1
for (al, a, b) in [(1.0, 0.5, 1.5), (-1.0, -2.0, 0.3), (0.37, 0.0, 1.0)]:
    G = form(al, a, b)
    okc &= total_chirality(G, PT4) == 1
check('3h  explicit Pin lifts: in all four cases P, T and x1 REVERSE the total chirality (not compatible with one '
      'chiral family); PT keeps it, also for b != 0', okc)

# ------------------------------------------------------------------ claim 2, last part: n = 5
eta5 = np.diag([1., -1, -1, -1, -1])
pairs5 = list(itertools.combinations(range(5), 2))
gens5 = [rho_V_L2(Xab(a, b, eta5), 5, pairs5) for a, b in pairs5]
F5 = inv_forms(gens5)
rng = np.random.default_rng(5)
s5 = set()
for _ in range(3000):
    B = sum(rng.normal() * f for f in F5)
    p, q, z = sig(B, 1e-7)
    if z == 0:
        s5.add((p, q))
print('n = 5: invariant forms on V + Lambda^2 (N = 15): %d-dim; signatures %s' % (len(F5), sorted(s5, reverse=True)))
check('2n  n = 5: (n(n-1)/2, n) = (10,5) occurs, but so do (7,8), (8,7), (5,10): "the same count" holds only for '
      'the so(1,n)-matched signs (and N = 15 is odd: no chiral family for any form)',
      s5 == {(10, 5), (8, 7), (7, 8), (5, 10)} and len(F5) == 2)

print()
print('SUMMARY: %d PASS, %d FAIL' % (sum(1 for _, c in OUT if c), sum(1 for _, c in OUT if not c)))
