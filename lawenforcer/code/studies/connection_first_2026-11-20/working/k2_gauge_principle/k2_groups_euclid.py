"""K2 script 2 (Scoping CF2, 20 Nov 2026): Lambda^2 (x) g and T* (x) g for enlarged groups, Euclidean real slice.
Run: py -3.11 k2_groups_euclid.py     (writes out_k2_groups_euclid.txt)

DEFINITIONS. Euclidean R^4, Sigma^i the real self-dual two-forms (the record's gf_urbantke.py). W = Lambda^2 (x) g,
real. Background B0 = Sigma^i (x) T_i, T_i the gravitational su(2) in g. Stabiliser of B0:
SU(2)_D (self-dual rotations of the forms together with ad T) x SU(2)_N (anti-self-dual rotations) x H, H the
centraliser of T in g. Form Q = (wedge pairing) (x) kappa, kappa the invariant form of g (sign +1 on compact
generators, -1 on non-compact ones, times a weight per simple factor where stated). Blocks = joint eigenspaces of the
Casimirs of SU(2)_D, SU(2)_N and of the simple factors of H. Internal gauge orbit = { [X, B0] : X in g }.
Diffeo symbols = k ^ iota_xi Sigma^i (x) T_i. Metric variations = dSigma(h)^i (x) T_i.
Groups: su(2); so(13) with so(3) on three vector coordinates (the record's embedding, centraliser so(10)), also
refined by so(6)+so(4) in so(10); so(7)+so(6) with so(3) in so(7); su(3) with the block su(2) (centraliser u(1));
so(7)+so(9) with the diagonal so(3) (centraliser so(4)+so(6)), with kappa weights (+,+) and (+,-); the real form
so(9,4) with so(3) on three positive coordinates (centraliser so(6,4)).

EXPECTED OUTCOME (written before the first run, from the characters
  Lambda^2 (x) (V_j (x) R_j) = [ (j+1) + (j) + (j-1) ; 0 ] (x) R_j  +  [ j ; 1 ] (x) R_j ):
 X1  su(2): blocks (2;0) 5, (1;0) 3, (0;0) 1, (1;1) 9; Q signs + + + - ; total (9,9); orbit = the (1;0) block;
     complement of the orbit (6,9); metric variations = (0;0)+(1;1), signature (1,9).
 X2  so(13): H-singlet blocks as in X1; adjoint blocks (1;0) (x) 45 [+] and (0;1) (x) 45 [-]; vector blocks
     (2;0),(1;0),(0;0) (x) 10 [+] and (1;1) (x) 10 [-]. The orbit is (1;0) (x) (1 + 10). The only 10-dimensional
     H-vector block is (0;0) (x) 10, a Lorentz scalar, signature (10,0). Metric variations: H-singlet, (1,9).
     Under so(6)+so(4): (0;0) (x) [(6,1) + (1,4)], signature (6,0) + (4,0). No (6,4).
 X3  so(7)+so(6): charged blocks only in (1,2,2); scalar block (0;0) (x) (2,2), 4 dims, (4,0). No sextet.
 X4  su(3): charged blocks of spin 3/2, 1/2 (the orbit) and (1/2;1), 8 + 4 + 12 real dims, signs + + -.
 X5  so(7)+so(9) diagonal: centraliser 21 = so(4)+so(6) exactly; scalar blocks (0;0) (x) (2,2) and (0;0) (x) 6;
     with weights (+,+) signature (10,0); with (+,-) signature (4,6) or (6,4): a (6,4) block with H acting as
     SO(6) x SO(4) on its vector, bought by an indefinite kappa (one Yang-Mills factor with the opposite sign).
 X6  so(9,4): scalar block (0;0) (x) 10 of so(6,4) with signature (6,4), H non-compact.
 X7  T* (x) g: no 10-dimensional H-vector block; the 10 appears only as (1/2;1/2) (x) 10 and (3/2;1/2) (x) 10.
 X8  diffeo symbols and metric variations have zero component in every H-charged block (all groups).
"""
import itertools, os
import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
out = open(os.path.join(here, "out_k2_groups_euclid.txt"), "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.write(s + "\n")
rng = np.random.default_rng(2026112002)

def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s
eps4 = np.zeros((4, 4, 4, 4)); eps3 = np.zeros((3, 3, 3))
for p in itertools.permutations(range(4)): eps4[p] = perm_sign(p)
for p in itertools.permutations(range(3)): eps3[p] = perm_sign(p)
pairs = [(m, n) for m in range(4) for n in range(m + 1, 4)]
def sd(sign):
    S = np.zeros((3, 4, 4))
    for i in range(3):
        S[i, 0, i + 1] = sign; S[i, i + 1, 0] = -sign
        for j in range(3):
            for k in range(3):
                S[i, j + 1, k + 1] += eps3[i, j, k]
    return S
Sig = sd(1.0); Sbar = sd(-1.0)
v6 = lambda B: np.array([B[m, n] for (m, n) in pairs])
E6 = np.zeros((6, 6))
for p_, (m, n) in enumerate(pairs):
    for r_, (a, b) in enumerate(pairs):
        E6[p_, r_] = 4 * eps4[m, n, a, b]            # eps^{abcd} B_ab B'_cd with both orderings
so4 = []
for (a, b) in pairs:
    A = np.zeros((4, 4)); A[a, b] = 1; A[b, a] = -1; so4.append(A)
def act6(L):
    M = np.zeros((6, 6))
    for p_, (m, n) in enumerate(pairs):
        E = np.zeros((4, 4)); E[m, n] = 1; E[n, m] = -1
        M[:, p_] = v6(L @ E + E @ L.T)
    return M
G6 = [act6(A) for A in so4]
def solve_gen(Sa, Sz):
    """coefficients x_i (over the six so(4) generators) with X_i Sa^j = eps_ijk Sa^k and X_i Sz^j = 0"""
    xs = []
    for i in range(3):
        rows = []; rhs = []
        for j in range(3):
            rows.append(np.array([g @ v6(Sa[j]) for g in G6]).T); rhs.append(sum(eps3[i, j, k] * v6(Sa[k]) for k in range(3)))
            rows.append(np.array([g @ v6(Sz[j]) for g in G6]).T); rhs.append(np.zeros(6))
        A = np.vstack(rows); y = np.concatenate(rhs)
        x, *_ = np.linalg.lstsq(A, y, rcond=None)
        assert np.abs(A @ x - y).max() < 1e-12
        xs.append(x)
    return xs
xS = solve_gen(Sig, Sbar); xN = solve_gen(Sbar, Sig)
S6 = [sum(x[p_] * G6[p_] for p_ in range(6)) for x in xS]; N6 = [sum(x[p_] * G6[p_] for p_ in range(6)) for x in xN]
S4 = [sum(x[p_] * so4[p_] for p_ in range(6)) for x in xS]; N4 = [sum(x[p_] * so4[p_] for p_ in range(6)) for x in xN]

def sig(G, tol=1e-8):
    if G.shape[0] == 0: return (0, 0, 0)
    ev = np.linalg.eigvalsh((G + G.T) / 2); sc = max(1.0, abs(ev).max())
    return int((ev > tol * sc).sum()), int((ev < -tol * sc).sum()), int((abs(ev) <= tol * sc).sum())
jof = lambda c: (-1 + np.sqrt(1 + 4 * abs(c))) / 2

def E(n, a, b, s=-1.0):
    X = np.zeros((n, n)); X[a, b] = 1; X[b, a] = s; return X
def so_basis(n, groups, signs=None):
    """generators of the sum of so(p,q) blocks on the coordinate groups; signs = metric signs of the coordinates"""
    signs = signs or [1] * n
    B = []; fac = []
    for f, gco in enumerate(groups):
        for a, b in itertools.combinations(gco, 2):
            B.append(E(n, a, b, -1.0 if signs[a] == signs[b] else 1.0)); fac.append(f)
    return B, fac
def so3_at(n, c):
    return [sum(-eps3[i, j, k] * np.eye(n)[:, [c[j]]] @ np.eye(n)[[c[k]], :] for j in range(3) for k in range(3)) for i in range(3)]
def sub(n, coords, signs=None):
    return so_basis(n, [coords], signs)[0]

def analyse(name, basis, T, Hfac, weights=None, fac=None):
    P("\n" + "=" * 110); P(name)
    n = len(basis)
    nrm = np.array([np.real(np.trace(X.conj().T @ X)) for X in basis])
    coords = lambda X: np.array([np.real(np.trace(Xa.conj().T @ X)) for Xa in basis]) / nrm
    ad = lambda X: np.array([coords(X @ Xa - Xa @ X) for Xa in basis]).T
    kap = np.array([-np.real(np.trace(X @ X)) for X in basis]) / nrm
    if weights is not None:
        kap = kap * np.array([weights[f] for f in fac])
    adT = [ad(t) for t in T]
    worst = max(np.abs(adT[i] @ adT[j] - adT[j] @ adT[i] - sum(eps3[i, j, k] * adT[k] for k in range(3))).max() for i in range(3) for j in range(3))
    cen = n - np.linalg.matrix_rank(np.vstack(adT), tol=1e-9)
    P("dim g = %d ; kappa signs (+,-) = (%d,%d) ; [T_i,T_j] = eps T_k: %.1e ; centraliser of T: dim %d"
      % (n, (kap > 0).sum(), (kap < 0).sum(), worst, cen))
    Hcas = {}
    for hname, gens in Hfac.items():
        C = np.zeros((n, n))
        for X in gens:
            a = ad(X); s = -np.real(np.trace(X @ X)) / np.real(np.trace(X.conj().T @ X))
            assert max(np.abs(a @ t - t @ a).max() for t in adT) < 1e-9
            C -= s * a @ a
        Hcas[hname] = C
    # decomposition of g
    CT = -sum(a @ a for a in adT)
    def blocks(ops, dim):
        r = rng.uniform(0.5, 1.5, size=len(ops))
        w, V = np.linalg.eigh(sum(c * o for c, o in zip(r, ops)))
        keys = {}
        for I in range(dim):
            key = tuple(round(float(V[:, I] @ o @ V[:, I]), 3) + 0.0 for o in ops)
            keys.setdefault(key, []).append(I)
        return V, keys
    V, keys = blocks([CT] + list(Hcas.values()), n)
    P("g under su(2)_grav x H: (spin j ; Casimirs %s) dim, kappa signature" % list(Hcas.keys()))
    for key, idx in sorted(keys.items()):
        Vb = V[:, idx]
        P("   j = %.1f ; %s  dim %3d  = (2j+1) x %-4g kappa %s" % (jof(key[0]), key[1:], len(idx), len(idx) / (2 * jof(key[0]) + 1), sig(Vb.T @ np.diag(kap) @ Vb)[:2]))
    for label, F6, Sg, Ng, Eform in (("Lambda^2 (x) g", 6, S6, N6, E6), ("T* (x) g", 4, S4, N4, np.eye(4))):
        dim = F6 * n
        Dg = [np.kron(Sg[i], np.eye(n)) + np.kron(np.eye(F6), adT[i]) for i in range(3)]
        CD = -sum(d @ d for d in Dg); CN = np.kron(-sum(x @ x for x in Ng), np.eye(n))
        ops = [CD, CN] + [np.kron(np.eye(F6), C) for C in Hcas.values()]
        asym = max(np.abs(o - o.T).max() for o in ops); comm = max(np.abs(ops[a] @ ops[b] - ops[b] @ ops[a]).max() for a in range(len(ops)) for b in range(a))
        Q = np.kron(Eform, np.diag(kap))
        V, keys = blocks(ops, dim)
        P("\n%s, dim %d ; form = %s (x) kappa, signature %s ; Casimirs symmetric %.1e, commuting %.1e"
          % (label, dim, "wedge" if F6 == 6 else "delta", sig(Q)[:2], asym, comm))
        if F6 == 6:
            B0 = sum(np.kron(v6(Sig[i]), coords(T[i])) for i in range(3))
            P("   D_i B0 = 0: %.1e" % max(np.abs(d @ B0).max() for d in Dg))
            Orb = np.array([np.kron(np.eye(6), ad(X)) @ B0 for X in basis]).T
            ks = rng.normal(size=(4, 4)); xs = rng.normal(size=(4, 4))
            dif = []
            for kk in ks:
                for xi in xs:
                    a = np.einsum('r,irn->in', xi, Sig)
                    dif.append(sum(np.kron(v6(np.outer(kk, a[i]) - np.outer(a[i], kk)), coords(T[i])) for i in range(3)))
            Dif = np.array(dif).T
            met = []
            for m in range(4):
                for n_ in range(m, 4):
                    h = np.zeros((4, 4)); h[m, n_] = 1; h[n_, m] = 1
                    dSg = 0.5 * (np.einsum('mc,icn->imn', h, Sig) + np.einsum('nc,imc->imn', h, Sig))
                    met.append(sum(np.kron(v6(dSg[i]), coords(T[i])) for i in range(3)))
            Met = np.array(met).T
            rk = lambda M: int(np.linalg.matrix_rank(M, tol=1e-8)) if M.size else 0
            P("   rank of the internal gauge orbit: %d ; of diffeo symbols (16 samples): %d ; of metric variations: %d ; Q on metric variations: %s"
              % (rk(Orb), rk(Dif), rk(Met), sig(Met.T @ Q @ Met)[:2]))
            U, s, Vh = np.linalg.svd(Orb.T @ Q); r_ = int((s > 1e-9 * s[0]).sum()); Comp = Vh[r_:].T
            P("   Q on the orbit: %s ; Q-orthogonal complement of the orbit: dim %d, signature %s" % (sig(sp_orth(Orb).T @ Q @ sp_orth(Orb)), Comp.shape[1], sig(Comp.T @ Q @ Comp)))
            P("   blocks: (j_D ; j_N ; H Casimirs %s) dim = spin dims x m | Q signature | orbit rank, diffeo rank, metric rank in the block" % list(Hcas.keys()))
        else:
            P("   blocks: (j_D ; j_N ; H Casimirs %s) dim = spin dims x m | form signature" % list(Hcas.keys()))
        for key, idx in sorted(keys.items()):
            Vb = V[:, idx]; jd, jn = jof(key[0]), jof(key[1]); sd_ = (2 * jd + 1) * (2 * jn + 1)
            line = "   (%.1f ; %.1f ; %s) dim %4d = %2g x %-5g | %s" % (jd, jn, key[2:], len(idx), sd_, len(idx) / sd_, sig(Vb.T @ Q @ Vb)[:2])
            if F6 == 6:
                line += " | %d, %d, %d" % (rk(Vb.T @ Orb), rk(Vb.T @ Dif), rk(Vb.T @ Met))
            P(line)

def sp_orth(M):
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    return U[:, s > 1e-9 * s[0]]

# ---------------------------------------------------------------- groups
B, f = so_basis(3, [range(3)])
analyse("A. g = su(2) = so(3)", B, so3_at(3, [0, 1, 2]), {})

B, f = so_basis(13, [range(13)])
analyse("B. g = so(13), so(3) on coordinates 0-2 (the record's embedding); H = so(10)", B, so3_at(13, [0, 1, 2]), {"so10": sub(13, range(3, 13))})
analyse("B'. the same, blocks refined by so(6) [coords 3-8] and so(4) [coords 9-12] inside so(10)", B, so3_at(13, [0, 1, 2]),
        {"so10": sub(13, range(3, 13)), "so6": sub(13, range(3, 9)), "so4": sub(13, range(9, 13))})

B, f = so_basis(13, [range(7), range(7, 13)])
analyse("C. g = so(7)+so(6), so(3) on coordinates 0-2 of so(7); H = so(4)+so(6) (Pati-Salam)", B, so3_at(13, [0, 1, 2]),
        {"so4": sub(13, range(3, 7)), "so6": sub(13, range(7, 13))})

lam = np.zeros((8, 3, 3), dtype=complex)
lam[0][0, 1] = lam[0][1, 0] = 1; lam[1][0, 1] = -1j; lam[1][1, 0] = 1j; lam[2][0, 0] = 1; lam[2][1, 1] = -1
lam[3][0, 2] = lam[3][2, 0] = 1; lam[4][0, 2] = -1j; lam[4][2, 0] = 1j
lam[5][1, 2] = lam[5][2, 1] = 1; lam[6][1, 2] = -1j; lam[6][2, 1] = 1j
lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
B = [-1j * l / np.sqrt(2) for l in lam]
analyse("E. g = su(3), block su(2) (Torres-Gomez-Krasnov's example); H = u(1)", B, [-1j * lam[i] / 2 for i in range(3)], {"u1": [B[7]]})

B, f = so_basis(16, [range(7), range(7, 16)])
Td = [a + b for a, b in zip(so3_at(16, [0, 1, 2]), so3_at(16, [7, 8, 9]))]
Hd = {"so4": sub(16, range(3, 7)), "so6": sub(16, range(10, 16))}
analyse("D+. g = so(7)+so(9), diagonal so(3) (coords 0-2 and 7-9); H = so(4)+so(6); kappa weights (+1,+1)", B, Td, Hd, weights=[1, 1], fac=f)
analyse("D-. the same with kappa weights (+1,-1)", B, Td, Hd, weights=[1, -1], fac=f)

sg = [1] * 9 + [-1] * 4
B, f = so_basis(13, [range(13)], sg)
analyse("F. real form g = so(9,4), so(3) on positive coordinates 0-2; H = so(6,4) [coords 3-8 positive, 9-12 negative]", B, so3_at(13, [0, 1, 2]),
        {"so(6,4)": sub(13, range(3, 13), sg), "so6": sub(13, range(3, 9), sg), "so4": sub(13, range(9, 13), sg)})
out.close()
