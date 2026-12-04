"""Scoping CFF, finite checks (20 Nov 2026).  Run: py -3.11 cff_checks.py > cff_checks_output.txt
Euclidean signature, real self-dual 't Hooft two-forms (conventions of gf_urbantke.py).  Linear algebra only.

OBJECTS
 Gauge algebra g with anti-Hermitian generators T_I on V (orthonormal for -tr), two-form B^I, Grassmann fields:
 lambda in V (zero-form), rho in V* (one-form).  Candidate action (CDJM form, as quoted in 1212.5246 eq. 62):
     kinetic   K = eps^{mu nu sig tau} B^I_{mu nu} rho_sig T_I d_tau lambda
     constraint (literal, su(2) only)   (1 - P_half)(B^i ^ rho) = 0     [ = B^(AB ^ rho^C) = 0 ]
     constraint (X form, any g)   Pi_X(Y) + (3/4)(tr X/3) Y = 0,  Y^I = B^I ^ rho,
                                  (Pi_X Y)^J = X^{JK} sum_I Y^I T_I T_K,  X^{IJ} = eps B^I B^J
   The X form is G-covariant, cubic in B, and equals the literal constraint at the vacuum B = Sigma^i t_i.
 N(B) = kernel of the constraint in the space of rho; K_N(k) = kinetic symbol restricted to N.

EXPECTATIONS (written before the first run)
 A1 so(13) spinor 64: so(3) Casimir -3/4 on all of it; so(10) chirality splits 32+32; u = g1 g2 g3 g4 commutes
    with so(3) and anticommutes with the chirality: (2,16)+(2,16bar), family + mirror.
 A2 so(7) spinor 8: same with so(4) chirality: (2;2,1)+(2;1,2); swap element exists.
 A3 cubic SU(4) anomaly (charge diag(1,1,1,-3)): 16 -> 0 ; (4,2,1)+(4,1,2) -> nonzero.
 B1 su(2), vacuum: literal and X constraints both have nullity 2; K_N singular values equal (Weyl symbol).
 B2 su(2), B = Sigma(e) for a random tetrad: nullity 2; |det K_N(k)| / g^{-1}(k,k) constant over k.
 B3 su(2), B^i = b^i_j Sigma^j, b generic: literal nullity 0 (fermion frozen out).  X nullity: no expectation.
 B4 su(2), first-order solvability of the literal constraint around the vacuum: obstruction dimension 0 for
    metric-type delta B, > 0 for non-simple delta B (b symmetric traceless).
 B5 so(7), V = 8, vacuum in so(3): X nullity 8; K_N singular values equal (Weyl (x) 1_4).
 B6 so(7): g (x) V* = 8 + 48 + 112 under G; no G-submodule U with U cap (su(2) (x) V*) = spin-1/2 part: so no
    constraint LINEAR in B^rho and G-covariant reduces to CDJM at the vacuum.  (Expectation, not sure.)
 B7 so(7): nullity and first-order obstruction for delta B of types: metric; so(4) directions (Yang-Mills type),
    self-dual and anti-self-dual; (3,4) directions.  Expect: metric 0; others: no firm expectation, guess > 0.
 B8 covariance: kinetic term invariant and constraint norm invariant under a random element of Spin(7).
"""
import itertools
import numpy as np
from functools import reduce
rng = np.random.default_rng(20261120)
TOL = 1e-8
nchk = [0, 0]


def check(name, ok):
    nchk[0] += 1; nchk[1] += bool(ok)
    print("   [%s] %s" % ("OK" if ok else "MISMATCH", name))


def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s


eps4 = np.zeros((4, 4, 4, 4)); eps3 = np.zeros((3, 3, 3))
for p in itertools.permutations(range(4)):
    eps4[p] = perm_sign(p)
for p in itertools.permutations(range(3)):
    eps3[p] = perm_sign(p)
Sig = np.zeros((3, 4, 4)); Asd = np.zeros((3, 4, 4))
for i in range(3):
    Sig[i, 0, i + 1] = 1; Sig[i, i + 1, 0] = -1
    Asd[i, 0, i + 1] = -1; Asd[i, i + 1, 0] = 1
    for j in range(3):
        for k in range(3):
            Sig[i, j + 1, k + 1] += eps3[i, j, k]; Asd[i, j + 1, k + 1] += eps3[i, j, k]

s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]]); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1.0, -1.0])


def kron(*a):
    return reduce(np.kron, a)


def gammas(n):
    """n odd or even: first n generators of a Clifford algebra, dimension 2^floor(n/2) (n odd) """
    m = n // 2
    g = []
    for j in range(m):
        pre = [s3] * j; post = [s0] * (m - j - 1)
        g.append(kron(*(pre + [s1] + post))); g.append(kron(*(pre + [s2] + post)))
    if n % 2:
        g.append(kron(*([s3] * m)))
    return g[:n]


def so_gens(g):
    n = len(g); T = {};
    for a in range(n):
        for b in range(a + 1, n):
            T[(a, b)] = 0.5 * g[a] @ g[b]
    return T


def rank(M, tol=TOL):
    if M.size == 0:
        return 0
    sv = np.linalg.svd(M, compute_uv=False)
    return int((sv > tol * max(sv[0], 1e-300)).sum())


def nullspace(M, tol=TOL):
    u, s, vh = np.linalg.svd(M)
    r = int((s > tol * s[0]).sum())
    return vh[r:].conj().T


# ---------------------------------------------------------------- A: representation theory
print("A1  so(13) spinor")
g13 = gammas(13); T13 = so_gens(g13)
cas3 = sum(T13[p] @ T13[p] for p in [(0, 1), (0, 2), (1, 2)])
check("so(3) Casimir = -3/4 on the 64 (all doublets)", np.allclose(cas3, -0.75 * np.eye(64)))
G10 = reduce(np.matmul, g13[3:13])
ev = np.linalg.eigvals(G10)
print("    so(10) chirality eigenvalues:", sorted(set(np.round(ev, 6))), " multiplicities",
      [int(np.isclose(ev, v).sum()) for v in sorted(set(np.round(ev, 6)))])
comm = all(np.allclose(G10 @ T13[p], T13[p] @ G10) for p in T13 if (p[1] <= 2 or p[0] >= 3))
check("chirality commutes with so(3)+so(10), splits 32+32", comm and int(np.isclose(ev, ev[0]).sum()) == 32)
u = g13[0] @ g13[1] @ g13[2] @ g13[3]
check("u = g1g2g3g4 commutes with so(3), anticommutes with chirality (family <-> mirror)",
      all(np.allclose(u @ T13[p], T13[p] @ u) for p in [(0, 1), (0, 2), (1, 2)]) and np.allclose(u @ G10, -G10 @ u))

print("A2  so(7) spinor")
g7 = gammas(7); T7 = so_gens(g7)
cas3 = sum(T7[p] @ T7[p] for p in [(0, 1), (0, 2), (1, 2)])
check("so(3) Casimir = -3/4 on the 8", np.allclose(cas3, -0.75 * np.eye(8)))
G4 = reduce(np.matmul, g7[3:7]); ev = np.linalg.eigvals(G4)
u7 = g7[0] @ g7[1] @ g7[2] @ g7[3]
check("so(4) chirality splits 4+4; swap element commutes with so(3)",
      int(np.isclose(ev, ev[0]).sum()) == 4 and np.allclose(u7 @ G4, -G4 @ u7)
      and all(np.allclose(u7 @ T7[p], T7[p] @ u7) for p in [(0, 1), (0, 2), (1, 2)]))
print("A3  cubic SU(4) anomaly, Q = diag(1,1,1,-3)")
q3 = 3 * 1 + (-27)
a16 = 2 * q3 + 2 * (-q3); a84 = 2 * q3 + 2 * q3
print("    16 = (4,2,1)+(4bar,1,2):", a16, "   (8,4) -> (4,2,1)+(4,1,2):", a84)
check("16 anomaly-free, (8,4) anomalous", a16 == 0 and a84 != 0)


# ---------------------------------------------------------------- B: the candidate coupling
class Model:
    def __init__(self, Tlist, su2_idx):
        self.T = [np.array(t, dtype=complex) for t in Tlist]
        self.ng = len(self.T); self.dV = self.T[0].shape[0]
        self.norm = np.array([np.trace(t @ t).real for t in self.T])
        self.su2 = su2_idx

    def vacuum(self):
        B = np.zeros((self.ng, 4, 4))
        for a, I in enumerate(self.su2):
            B[I] = Sig[a]
        return B

    def X(self, B):
        return np.einsum('mnst,imn,jst->ij', eps4, B, B)

    def Yop(self, B):
        """linear map rho[sig,a] -> Y[I,tau,a] = eps^{mu nu sig tau} B^I_{mu nu} rho_sig,a"""
        W = np.einsum('mnst,imn->ist', eps4, B)          # [I, sig, tau]
        return W

    def constraint(self, B, literal=False):
        """matrix of rho (4*dV) -> constraint (ng*4*dV)"""
        W = self.Yop(B); ng, dV = self.ng, self.dV
        # Y[I,tau,a] = W[I,sig,tau] rho[sig,a]
        if literal:
            # C^J = Y^J + (4/3) (sum_i Y^i t_i) t_J ,  rows:  (Y^i t_i)_b = Y^i_a (t_i)_ab
            A = np.einsum('ist,iab,jbc->jtsac', W, np.array(self.T), np.array(self.T))  # [J,tau,sig,a,c]
            C = np.einsum('jst,ac->jtsac', W, np.eye(dV)) + (4.0 / 3.0) * A
        else:
            Xm = self.X(B); c = np.trace(Xm) / 3.0
            TT = np.array(self.T)
            A = np.einsum('jk,ist,iab,kbc->jtsac', Xm, W, TT, TT)
            C = A + 0.75 * c * np.einsum('jst,ac->jtsac', W, np.eye(dV))
        # output index (J,tau,c), input (sig,a)
        return C.transpose(0, 1, 4, 2, 3).reshape(ng * 4 * dV, 4 * dV)

    def kinetic(self, B, k):
        """M[(sig,a), b] = eps^{mu nu sig tau} B^I_{mu nu} (T_I)_ab k_tau"""
        W = self.Yop(B)
        M = np.einsum('ist,iab,t->sab', W, np.array(self.T), k)
        return M.reshape(4 * self.dV, self.dV)

    def report(self, B, label, literal=False, cone=None):
        C = self.constraint(B, literal)
        N = nullspace(C)
        out = "    %-46s nullity %2d" % (label, N.shape[1])
        res = {'null': N.shape[1]}
        if N.shape[1] > 0:
            rk = []; ratios = []
            for _ in range(4):
                k = rng.normal(size=4)
                KN = N.T @ self.kinetic(B, k)
                sv = np.linalg.svd(KN, compute_uv=False)
                rk.append(int((sv > 1e-8 * sv[0]).sum()))
                if cone is not None and KN.shape[0] == KN.shape[1]:
                    ratios.append(abs(np.linalg.det(KN)) / (k @ cone @ k) ** (KN.shape[0] / 2))
                else:
                    ratios.append(sv.min() / sv.max())
            res['rankK'] = rk; res['ratios'] = ratios
            out += "  rank K_N %s  %s %s" % (rk, "det/cone^(n/2):" if cone is not None else "svmin/svmax:",
                                             np.round(ratios, 6))
        print(out)
        return res

    def obstruction(self, B0, dB, literal=False):
        """first order: C(B0) drho = -dC rho0 for rho0 in N0; obstruction = rank([C0, dC N0]) - rank(C0)"""
        C0 = self.constraint(B0, literal); N0 = nullspace(C0)
        e = 1e-4
        dC = (self.constraint(B0 + e * dB, literal) - self.constraint(B0 - e * dB, literal)) / (2 * e)
        r0 = rank(C0, 1e-7)
        return rank(np.hstack([C0, dC @ N0]), 1e-7) - r0


def metric_dB(e):
    """Sigma^i(e) = Sig^i_ab e^a_mu e^b_nu"""
    return np.einsum('iab,am,bn->imn', Sig, e, e)


print("\nB1-B4  su(2), V = doublet")
t = [-0.5j * s1, -0.5j * s2, -0.5j * s3]
m2 = Model(t, [0, 1, 2]); B0 = m2.vacuum()
for lit in (True, False):
    r = m2.report(B0, "vacuum, %s constraint" % ("literal" if lit else "X"), lit)
    check("B1 nullity 2 and Weyl symbol (%s)" % ("literal" if lit else "X"),
          r['null'] == 2 and np.allclose(r['ratios'], 1, atol=1e-6))
e = np.eye(4) + 0.4 * rng.normal(size=(4, 4)); ginv = np.linalg.inv(e.T @ e)
Bm = metric_dB(e)
for lit in (True, False):
    r = m2.report(Bm, "B = Sigma(e), %s" % ("literal" if lit else "X"), lit, cone=ginv)
    check("B2 nullity 2, cone = metric cone (%s)" % ("literal" if lit else "X"),
          r['null'] == 2 and np.ptp(r['ratios']) < 1e-6 * np.mean(r['ratios']))
b = np.eye(3) + 0.4 * rng.normal(size=(3, 3))
Bns = np.einsum('ij,jmn->imn', b, Sig)
r = m2.report(Bns, "B = b Sigma (non-simple), literal", True); check("B3 literal nullity 0", r['null'] == 0)
r3x = m2.report(Bns, "B = b Sigma (non-simple), X", False, cone=np.eye(4))
bs = b + b.T; bs -= np.trace(bs) / 3 * np.eye(3)
Bns2 = np.einsum('ij,jmn->imn', np.eye(3) + 0.3 * bs, Sig)
m2.report(Bns2, "B = (1 + sym traceless) Sigma, literal", True)
m2.report(Bns2, "B = (1 + sym traceless) Sigma, X", False, cone=np.eye(4))
h = rng.normal(size=(4, 4))
dBmet = np.einsum('iab,am,bn->imn', Sig, h, np.eye(4)) + np.einsum('iab,am,bn->imn', Sig, np.eye(4), h)
dBns = np.einsum('ij,jmn->imn', bs, Sig)
for lit in (True, False):
    o1 = m2.obstruction(B0, dBmet, lit); o2 = m2.obstruction(B0, dBns, lit)
    print("    first-order obstruction (%s): metric-type %d ; non-simple (sym traceless b) %d"
          % ("literal" if lit else "X", o1, o2))
    if lit:
        check("B4 metric 0, non-simple > 0 (literal)", o1 == 0 and o2 > 0)

print("\nB5-B8  so(7), V = 8, su(2)_grav = so(3) on axes 1-3, H = so(4) on axes 4-7")
keys = sorted(T7.keys()); Tl = [T7[p] for p in keys]
su2 = [keys.index((1, 2)), keys.index((0, 2)), keys.index((0, 1))]
# orientation: t_1 = T_23, t_2 = -T_13 = T_31, t_3 = T_12
Tl[keys.index((0, 2))] = -Tl[keys.index((0, 2))]
m7 = Model(Tl, su2); B0 = m7.vacuum()
tt = [m7.T[i] for i in su2]
check("su(2) triple closes: [t1,t2] = +-t3", np.allclose(tt[0] @ tt[1] - tt[1] @ tt[0], tt[2])
      or np.allclose(tt[0] @ tt[1] - tt[1] @ tt[0], -tt[2]))
print("    (sign of the su(2) orientation relative to the self-dual two-forms does not matter for B5: both run)")
r = m7.report(B0, "vacuum, X constraint", False)
check("B5 nullity 8 and Weyl (x) 1_4 symbol", r['null'] == 8 and np.allclose(r['ratios'], 1, atol=1e-6))

# B6: G-decomposition of g (x) V*
ng, dV = m7.ng, m7.dV
TT = np.array(m7.T)
ad = np.zeros((ng, ng, ng))
for K in range(ng):
    for I in range(ng):
        cm = TT[K] @ TT[I] - TT[I] @ TT[K]
        for J in range(ng):
            ad[K, J, I] = (np.trace(TT[J] @ cm) / m7.norm[J]).real
Cas = np.zeros((ng * dV, ng * dV), dtype=complex)
for K in range(ng):
    D = np.kron(ad[K], np.eye(dV)) + np.kron(np.eye(ng), -TT[K].T)
    Cas += D @ D
w, vec = np.linalg.eigh((Cas + Cas.conj().T) / 2)
vals = sorted(set(np.round(w, 5)))
dims = [int(np.isclose(w, v, atol=1e-4).sum()) for v in vals]
print("    B6 Casimir eigenvalues on g (x) V*:", vals, " dims", dims)
check("g (x) V* = 8 + 48 + 112 (multiplicity-free by dimensions)", sorted(dims) == [8, 48, 112])
# S_half: sum_i e_i (x) (chi t_i) as row vectors in V*: component I=i: chi t_i ; S_3half: complement in su2 (x) V*
S = np.zeros((ng * dV, 3 * dV), dtype=complex)
for a, I in enumerate(su2):
    for c in range(dV):
        S[I * dV + c, a * dV + c] = 1
Sh = np.zeros((ng * dV, dV), dtype=complex)
for c in range(dV):
    chi = np.zeros(dV); chi[c] = 1
    for I in su2:
        Sh[I * dV:(I + 1) * dV, c] = chi @ TT[I]
P = [vec[:, np.isclose(w, v, atol=1e-4)] for v in vals]
for v, d, Pe in zip(vals, dims, P):
    print("      component dim %3d: rank of projection of S_half %d, of S = su(2)(x)V* %d"
          % (d, rank(Pe.conj().T @ Sh, 1e-7), rank(Pe.conj().T @ S, 1e-7)))
best = None
for mask in itertools.product([0, 1], repeat=len(P)):
    if not any(mask):
        continue
    U = np.hstack([Pe for Pe, mk in zip(P, mask) if mk])
    contains = rank(np.hstack([U, Sh]), 1e-7) == U.shape[1]
    inter = U.shape[1] + S.shape[1] - rank(np.hstack([U, S]), 1e-7)
    print("      U = sum of dims %s: contains S_half %s ; dim(U cap S) = %d"
          % ([d for d, mk in zip(dims, mask) if mk], contains, inter))
    if contains and inter == dV:
        best = mask
check("B6 no G-submodule U with U cap S = S_half (no linear G-covariant constraint)", best is None)

# B7 perturbations
hset = [keys.index(p) for p in keys if p[0] >= 3]
mset = [keys.index(p) for p in keys if p[0] <= 2 and p[1] >= 3]


def pert(idx, kind):
    dB = np.zeros((ng, 4, 4))
    for I in idx:
        if kind == 'sd':
            dB[I] = np.einsum('i,imn->mn', rng.normal(size=3), Sig)
        elif kind == 'asd':
            dB[I] = np.einsum('i,imn->mn', rng.normal(size=3), Asd)
        else:
            a = rng.normal(size=(4, 4)); dB[I] = a - a.T
    return dB


dBmet7 = np.zeros((ng, 4, 4))
for a, I in enumerate(su2):
    dBmet7[I] = dBmet[a]
dBns7 = np.zeros((ng, 4, 4))
for a, I in enumerate(su2):
    dBns7[I] = dBns[a]
e7 = np.eye(4) + 0.3 * rng.normal(size=(4, 4))
Bm7 = np.zeros((ng, 4, 4))
for a, I in enumerate(su2):
    Bm7[I] = metric_dB(e7)[a]
r = m7.report(Bm7, "B = Sigma(e) in su(2), X", False, cone=np.linalg.inv(e7.T @ e7))
check("B7 metric background: nullity 8, metric cone", r['null'] == 8 and np.ptp(r['ratios']) < 1e-5 * np.mean(r['ratios']))
tests = [("metric-type", dBmet7), ("su(2) non-simple", dBns7),
         ("so(4) [YM] self-dual", pert(hset, 'sd')), ("so(4) [YM] anti-self-dual", pert(hset, 'asd')),
         ("(3,4) self-dual", pert(mset, 'sd')), ("(3,4) anti-self-dual", pert(mset, 'asd'))]
obs = {}
for name, dB in tests:
    o = m7.obstruction(B0, dB, False); obs[name] = o
    r = m7.report(B0 + 0.3 * dB / np.abs(dB).max(), "B0 + 0.3 x " + name, False)
    print("        first-order obstruction dimension: %d" % o)
check("B7 metric-type unobstructed", obs["metric-type"] == 0)
print("    B7 summary (obstruction dims):", obs)

# B8 covariance
import scipy.linalg as sla
theta = rng.normal(size=ng)
gV = sla.expm(sum(th * Ti for th, Ti in zip(theta, m7.T)))
Ad = np.zeros((ng, ng))
for J in range(ng):
    for I in range(ng):
        Ad[J, I] = (np.trace(TT[J] @ gV @ TT[I] @ np.linalg.inv(gV)) / m7.norm[J]).real
check("Ad orthogonal", np.allclose(Ad @ Ad.T, np.eye(ng), atol=1e-9))
Bg = B0 + 0.3 * rng.normal(size=(ng, 4, 4)); Bg = Bg - Bg.transpose(0, 2, 1)
rho = rng.normal(size=(4, dV)) + 1j * rng.normal(size=(4, dV)); lam = rng.normal(size=dV) + 1j * rng.normal(size=dV)
k = rng.normal(size=4)
Bp = np.einsum('ji,imn->jmn', Ad, Bg); rhop = rho @ np.linalg.inv(gV); lamp = gV @ lam
K1 = rho.reshape(-1) @ m7.kinetic(Bg, k) @ lam; K2 = rhop.reshape(-1) @ m7.kinetic(Bp, k) @ lamp
c1 = np.linalg.norm(m7.constraint(Bg) @ rho.reshape(-1)); c2 = np.linalg.norm(m7.constraint(Bp) @ rhop.reshape(-1))
print("    B8 kinetic: %.10f%+.10fi vs %.10f%+.10fi ; constraint norms %.10f vs %.10f" % (K1.real, K1.imag, K2.real, K2.imag, c1, c2))
check("B8 kinetic vertex and X constraint are Spin(7)-covariant at generic B", abs(K1 - K2) < 1e-8 * abs(K1) and abs(c1 - c2) < 1e-8 * c1)

print("\nSUMMARY: %d checks, %d OK, %d MISMATCH" % (nchk[0], nchk[1], nchk[0] - nchk[1]))
