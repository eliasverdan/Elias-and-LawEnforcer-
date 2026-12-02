# app_check.py  (18 Nov 2026)
# Verification script for the appendix "Computations behind Section 4" of S8.
# Run:  py -3.11 app_check.py > app_check_output.txt
#
# Exact arithmetic (sympy rationals / sympy polynomial algebra) is used for every
# statement that is exact.  Floating point is used only where stated: the
# signatures of the 400 random forms per module and the gauge planes built for them.
#
# Conventions.  V = R^4 with the form eta of signature (1,3) (V is the space of
# covectors, eta = g^{-1}).  All modules are written in the light-cone basis
# (k, l, e1, e2) of V:  <k,l> = 1, <e1,e1> = <e2,e2> = -1, all other products 0.
# The fixed null covector is k.  H = K3 (boost, H k = k), J = J3 (rotation),
# N1 = K1 - J2, N2 = K2 + J1 (null rotations).  A symmetric tensor h in Sym^2 V
# is a symmetric 4x4 matrix; tr(g^{-1} h) = tr(eta h), i_k h = h eta k,
# h(k,k) = k^T eta h eta k, k (.) xi = k xi^T + xi k^T, and the tensor g is eta^{-1}.

import itertools, math, random, sys, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from sympy import Matrix, Rational, QQ
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.sdm import SDM

T0 = time.time()
NPASS = 0
FAILS = []


def chk(name, cond, extra=""):
    global NPASS
    ok = bool(cond)
    if ok:
        NPASS += 1
    else:
        FAILS.append(name)
    print("  [%s] %s %s" % ("PASS" if ok else "FAIL", name, extra))
    return ok


def comm(a, b):
    return a * b - b * a


def is_zero(M):
    return all(sp.expand(x) == 0 for x in M)


# ----------------------------------------------------------------------------
# 0. Generators
# ----------------------------------------------------------------------------
print("=== 0. Generators, in the light-cone basis (k, l, e1, e2)")


def std_gens():
    Js, Ks = [], []
    for i in (1, 2, 3):
        m = sp.zeros(4, 4)
        for j in (1, 2, 3):
            for k in (1, 2, 3):
                m[j, k] = -sp.LeviCivita(i, j, k)
        Js.append(m)
    for i in (1, 2, 3):
        m = sp.zeros(4, 4)
        m[0, i] = 1
        m[i, 0] = 1
        Ks.append(m)
    return Js + Ks  # order J1 J2 J3 K1 K2 K3


def check_brackets(G):
    J, K = G[:3], G[3:]
    ok = True
    for i in range(3):
        for j in range(3):
            rJ = sp.zeros(*G[0].shape)
            rK = sp.zeros(*G[0].shape)
            for k in range(3):
                e = sp.LeviCivita(i, j, k)
                rJ += e * J[k]
                rK += e * K[k]
            ok = ok and is_zero(comm(J[i], J[j]) - rJ)
            ok = ok and is_zero(comm(J[i], K[j]) - rK)
            ok = ok and is_zero(comm(K[i], K[j]) + rJ)
    return ok


eta_std = sp.diag(1, -1, -1, -1)
Pm = Matrix([[1, Rational(1, 2), 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, Rational(-1, 2), 0, 0]])
ETA = Pm.T * eta_std * Pm
GV = [Pm.inv() * X * Pm for X in std_gens()]
chk("eta in the light-cone basis is [[0,1],[1,0]] + (-1,-1)",
    ETA == Matrix([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]]))
chk("generators on V preserve eta", all(is_zero(X.T * ETA + ETA * X) for X in GV))
K0 = Matrix([1, 0, 0, 0])  # the null covector k
iH, iJ = 5, 2


def stab_ops(G):
    """H, J, N1, N2 from a list of six generators."""
    return G[5], G[2], G[3] - G[1], G[4] + G[0]


Hv, Jv, N1v, N2v = stab_ops(GV)
chk("H k = k, J k = 0, N1 k = N2 k = 0",
    Hv * K0 == K0 and is_zero(Jv * K0) and is_zero(N1v * K0) and is_zero(N2v * K0))
chk("[H,N1] = N1, [H,N2] = N2, [J,N1] = N2, [J,N2] = -N1",
    is_zero(comm(Hv, N1v) - N1v) and is_zero(comm(Hv, N2v) - N2v)
    and is_zero(comm(Jv, N1v) - N2v) and is_zero(comm(Jv, N2v) + N1v))
# dimension of the stabiliser of the ray R_{>0} k
rows = []
for X in GV:
    w = X * K0
    rows.append([w[1], w[2], w[3]])  # components of X k outside R k
chk("stabiliser of the ray of k has dimension 4", 6 - Matrix(rows).T.rank() == 4)


def monos(n):
    return sorted([a for a in itertools.product(range(n + 1), repeat=4) if sum(a) == n], reverse=True)


def sym_gens(n, G4):
    """Sym^n V as polynomials of degree n in x_k, x_l, x_1, x_2 (derivation action)."""
    ms = monos(n)
    pos = {m: i for i, m in enumerate(ms)}
    out = []
    for X in G4:
        M = sp.zeros(len(ms), len(ms))
        for m in ms:
            c = pos[m]
            for mu in range(4):
                if m[mu] == 0:
                    continue
                for nu in range(4):
                    if X[nu, mu] == 0:
                        continue
                    t = list(m)
                    t[mu] -= 1
                    t[nu] += 1
                    M[pos[tuple(t)], c] += m[mu] * X[nu, mu]
        out.append(M)
    return out


def kpow(n, kvec):
    """coordinates of k^n = (sum k_mu x_mu)^n in the monomial basis"""
    out = []
    for m in monos(n):
        c = math.factorial(n)
        v = sp.Integer(1)
        for mu in range(4):
            c //= math.factorial(m[mu])
            v *= kvec[mu] ** m[mu]
        out.append(c * v)
    return Matrix(out)


# Sym^2 V as symmetric matrices, in the monomial basis
M2 = monos(2)


def s2_basis_matrix(m):
    idx = [mu for mu in range(4) for _ in range(m[mu])]
    a, b = idx
    E = sp.zeros(4, 4)
    if a == b:
        E[a, a] = 1
    else:
        E[a, b] = Rational(1, 2)
        E[b, a] = Rational(1, 2)
    return E


S2B = [s2_basis_matrix(m) for m in M2]


def s2_vec(h):
    out = []
    for m in M2:
        idx = [mu for mu in range(4) for _ in range(m[mu])]
        a, b = idx
        out.append(h[a, a] if a == b else 2 * h[a, b])
    return Matrix(out)


def s2_map(f):
    """10x10 matrix of a linear map f on symmetric 4x4 matrices"""
    return Matrix.hstack(*[s2_vec(f(E)) for E in S2B])


GS2 = sym_gens(2, GV)
chk("Sym^2 V: polynomial model agrees with h -> X h + h X^T",
    all(is_zero(GS2[i] - s2_map(lambda h, X=GV[i]: X * h + h * X.T)) for i in range(6)))

# Lambda^2 V, basis e_mu ^ e_nu (mu < nu): k^l, k^e1, k^e2, l^e1, l^e2, e1^e2
PAIRS = [(a, b) for a in range(4) for b in range(a + 1, 4)]


def l2_basis_matrix(p):
    E = sp.zeros(4, 4)
    E[p[0], p[1]] = 1
    E[p[1], p[0]] = -1
    return E


L2B = [l2_basis_matrix(p) for p in PAIRS]


def l2_vec(a):
    return Matrix([a[p[0], p[1]] for p in PAIRS])


GL2 = [Matrix.hstack(*[l2_vec(X * E + E * X.T) for E in L2B]) for X in GV]

# complex modules Sym^n C^2, realified
I = sp.I
SIG = [Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), Matrix([[1, 0], [0, -1]])]
GC2 = [-I * s / 2 for s in SIG] + [s / 2 for s in SIG]


def csym(n, A):
    p, q, r, t = A[0, 0], A[0, 1], A[1, 0], A[1, 1]
    M = sp.zeros(n + 1, n + 1)
    for a in range(n + 1):
        M[a, a] = (n - a) * p + a * t
        if a + 1 <= n:
            M[a + 1, a] = (n - a) * r
        if a - 1 >= 0:
            M[a - 1, a] = a * q
    return M


def realify(Z):
    A = Z.applyfunc(sp.re)
    B = Z.applyfunc(sp.im)
    return Matrix.vstack(Matrix.hstack(A, -B), Matrix.hstack(B, A))


def cmod(n):
    return [realify(csym(n, A)) for A in GC2]


# Y: traceless part of Sym^2 V
tr_fun = Matrix([[(ETA * E).trace() for E in S2B]])
ycols = []
for i in range(10):
    if tr_fun[i] == 0:
        e = sp.zeros(10, 1)
        e[i] = 1
        ycols.append(e)
i_kl, i_11, i_22 = M2.index((1, 1, 0, 0)), M2.index((0, 0, 2, 0)), M2.index((0, 0, 0, 2))
e = sp.zeros(10, 1); e[i_kl] = 1; e[i_11] = 1; ycols.append(e)
e = sp.zeros(10, 1); e[i_11] = 1; e[i_22] = -1; ycols.append(e)
YB = Matrix.hstack(*ycols)
YBp = (YB.T * YB).inv() * YB.T
GY = [YBp * X * YB for X in GS2]
chk("Y = traceless part of Sym^2 V is invariant (dim 9)",
    YB.rank() == 9 and is_zero(tr_fun * YB) and all(is_zero(GS2[i] * YB - YB * GY[i]) for i in range(6)))

IRR = {
    '1': [sp.zeros(1, 1) for _ in range(6)],
    'V': GV,
    'M': cmod(1),
    'L2': GL2,
    'S3': cmod(3),
    'Y': GY,
    'S2': GS2,     # Sym^2 V = Y + 1, used as one block
    'W': cmod(4),
}
for nm in ['1', 'V', 'M', 'L2', 'S3', 'Y', 'S2', 'W']:
    G = IRR[nm]
    Hd = G[iH]
    chk("so(1,3) brackets on %-2s (dim %2d), H diagonal" % (nm, G[0].rows),
        check_brackets(G) and Hd == sp.diag(*[Hd[i, i] for i in range(Hd.rows)]))

# ----------------------------------------------------------------------------
# exact solver for intertwiners Hom_L(A, U)
# ----------------------------------------------------------------------------


class Mod:
    def __init__(self, gens=None, dim=None, sparse=None):
        if gens is not None:
            self.dim = gens[0].rows
            self.sp = []
            for g in gens:
                d = {}
                for i in range(g.rows):
                    for j in range(g.cols):
                        v = g[i, j]
                        if v != 0:
                            d[(i, j)] = Fr(int(v.p), int(v.q))
                self.sp.append(d)
        else:
            self.dim = dim
            self.sp = sparse
        h = self.sp[iH]
        assert all(i == j for (i, j) in h), "H not diagonal"
        self.w = [h.get((i, i), Fr(0)) for i in range(self.dim)]


def tensor(A, B):
    out = []
    for g in range(6):
        d = {}
        for (i, j), v in A.sp[g].items():
            for t in range(B.dim):
                key = (i * B.dim + t, j * B.dim + t)
                d[key] = d.get(key, Fr(0)) + v
        for (i, j), v in B.sp[g].items():
            for t in range(A.dim):
                key = (t * B.dim + i, t * B.dim + j)
                d[key] = d.get(key, Fr(0)) + v
        out.append({k_: v for k_, v in d.items() if v != 0})
    return Mod(dim=A.dim * B.dim, sparse=out)


def hom_space(A, U):
    """Basis of {Phi: U_X Phi = Phi A_X for all X}, as dicts {(r,c): Fraction}.
    H is diagonal on both, so Phi[r,c] = 0 unless the weights agree; the other
    five generators are imposed by exact row reduction."""
    unk = {}
    for r in range(U.dim):
        for c in range(A.dim):
            if U.w[r] == A.w[c]:
                unk[(r, c)] = len(unk)
    if not unk:
        return []
    eqs = {}
    ne = 0
    for g in range(6):
        if g == iH:
            continue
        urow = {}
        for (r, r2), v in U.sp[g].items():
            urow.setdefault(r, []).append((r2, v))
        acol = {}
        for (c2, c), v in A.sp[g].items():
            acol.setdefault(c, []).append((c2, v))
        for r in range(U.dim):
            for c in range(A.dim):
                row = {}
                for (r2, v) in urow.get(r, []):
                    j = unk.get((r2, c))
                    if j is not None:
                        row[j] = row.get(j, Fr(0)) + v
                for (c2, v) in acol.get(c, []):
                    j = unk.get((r, c2))
                    if j is not None:
                        row[j] = row.get(j, Fr(0)) - v
                row = {j: QQ(v.numerator, v.denominator) for j, v in row.items() if v != 0}
                if row:
                    eqs[ne] = row
                    ne += 1
    inv = {j: rc for rc, j in unk.items()}
    if ne == 0:
        return [{inv[j]: Fr(1)} for j in range(len(unk))]
    dm = DomainMatrix.from_rep(SDM(eqs, (ne, len(unk)), QQ))
    ns = dm.nullspace().rep.to_sdm()
    out = []
    for i in sorted(ns.keys()):
        out.append({inv[j]: Fr(int(v.numerator), int(v.denominator)) for j, v in ns[i].items()})
    return out


def check_intertwiner(phi, A, U):
    for g in range(6):
        res = {}
        for (r, r2), v in U.sp[g].items():
            for (rr, c), x in phi.items():
                if rr == r2:
                    res[(r, c)] = res.get((r, c), Fr(0)) + v * x
        for (c2, c), v in A.sp[g].items():
            for (r, cc), x in phi.items():
                if cc == c2:
                    res[(r, c)] = res.get((r, c), Fr(0)) - v * x
        if any(v != 0 for v in res.values()):
            return False
    return True


MODS = {nm: Mod(gens=IRR[nm]) for nm in IRR}
SYM = {n: Mod(gens=sym_gens(n, GV)) for n in range(1, 6)}

# ----------------------------------------------------------------------------
# A. Proposition wn:prop:U
# ----------------------------------------------------------------------------
print("\n=== A. Feynman structures on Sym^2 V (Proposition wn:prop:U)")
ks = sp.symbols('k0:4')
kv = Matrix(ks)
s = sp.expand((kv.T * ETA * kv)[0])
GT = ETA.inv()  # the tensor g
TRH = lambda h: (ETA * h).trace()
HKK = lambda h: (kv.T * ETA * h * ETA * kv)[0]


def odot(a, b):
    return a * b.T + b * a.T


A = {
    1: s2_map(lambda h: s * h),
    2: s2_map(lambda h: s * TRH(h) * GT),
    3: s2_map(lambda h: odot(kv, h * ETA * kv)),
    4: s2_map(lambda h: TRH(h) * kv * kv.T),
    5: s2_map(lambda h: HKK(h) * GT),
}
XX = s2_map(lambda h: HKK(h) * kv * kv.T)
A = {i: A[i].applyfunc(sp.expand) for i in A}
XX = XX.applyfunc(sp.expand)

# A.1 covariance and spanning
ok = True
for i in A:
    for g in range(6):
        w = GV[g] * kv
        dA = sp.zeros(10, 10)
        for mu in range(4):
            dA += w[mu] * A[i].diff(ks[mu])
        ok = ok and is_zero(dA - comm(GS2[g], A[i]))
chk("A1..A5 are Lorentz covariant: dA(k)[Xk] = [rho(X), A(k)]", ok)
t0 = time.time()
covS2 = hom_space(tensor(SYM[2], MODS['S2']), MODS['S2'])
chk("dim Hom_L(Sym^2 V (x) Sym^2 V, Sym^2 V) = 5 (exact row reduction)", len(covS2) == 5,
    "(%d; %.1f s)" % (len(covS2), time.time() - t0))
pt = {ks[0]: 2, ks[1]: 3, ks[2]: 5, ks[3]: 7}
flat = Matrix.vstack(*[A[i].subs(pt).reshape(1, 100) for i in A])
chk("A1..A5 are linearly independent (rank 5 at k=(2,3,5,7)), so they span the space", flat.rank() == 5)
flat6 = Matrix.vstack(*[(s.subs(pt) * A[i].subs(pt)).reshape(1, 100) for i in A] + [XX.subs(pt).reshape(1, 100)])
chk("s*A1..s*A5 and X are independent at a generic k (rank 6)", flat6.rank() == 6)

# A.2 multiplication table: A_i A_j = s * sum_m T[i,j][m] A_m + x[i,j] X
TAB = {}
for j in range(1, 6):
    TAB[(1, j)] = ({j: 1}, 0)
    TAB[(j, 1)] = ({j: 1}, 0)
TAB[(2, 2)] = ({2: 4}, 0); TAB[(2, 3)] = ({5: 2}, 0); TAB[(2, 4)] = ({2: 1}, 0); TAB[(2, 5)] = ({5: 4}, 0)
TAB[(3, 2)] = ({4: 2}, 0); TAB[(3, 3)] = ({3: 1}, 2); TAB[(3, 4)] = ({4: 2}, 0); TAB[(3, 5)] = ({}, 2)
TAB[(4, 2)] = ({4: 4}, 0); TAB[(4, 3)] = ({}, 2); TAB[(4, 4)] = ({4: 1}, 0); TAB[(4, 5)] = ({}, 4)
TAB[(5, 2)] = ({2: 1}, 0); TAB[(5, 3)] = ({5: 2}, 0); TAB[(5, 4)] = ({2: 1}, 0); TAB[(5, 5)] = ({5: 1}, 0)
ok = True
for (i, j), (lin, x) in TAB.items():
    rhs = x * XX
    for m, c in lin.items():
        rhs += c * s * A[m]
    ok = ok and is_zero(A[i] * A[j] - rhs)
chk("multiplication table of A1..A5 (25 products, exact)", ok)
print("  table (row i, column j; entry = A_i A_j, with s = <k,k>, X = h(k,k) k(x)k):")
for i in range(1, 6):
    line = []
    for j in range(1, 6):
        lin, x = TAB[(i, j)]
        t = " + ".join(["%ss A%d" % ("" if c == 1 else str(c), m) for m, c in lin.items()] + (["%dX" % x] if x else []))
        line.append(t)
    print("    A%d: " % i + " | ".join("%-10s" % t for t in line))

# A.3 the equations Pi^2 = s Pi
c1, c2, c3, c4, c5 = cs = sp.symbols('c1:6')
cd = dict(zip(range(1, 6), cs))
E = {m: -cd[m] for m in range(1, 6)}
EX = sp.Integer(0)
for (i, j), (lin, x) in TAB.items():
    for m, c in lin.items():
        E[m] += cd[i] * cd[j] * c
    EX += cd[i] * cd[j] * x
E = {m: sp.expand(E[m]) for m in E}
EX = sp.expand(EX)
hand = {
    1: c1**2 - c1,
    2: 2*c1*c2 + 4*c2**2 + c2*c4 + c2*c5 + c4*c5 - c2,
    3: 2*c1*c3 + c3**2 - c3,
    4: 2*c1*c4 + 2*c2*c3 + 2*c3*c4 + 4*c2*c4 + c4**2 - c4,
    5: 2*c1*c5 + 2*c2*c3 + 4*c2*c5 + 2*c3*c5 + c5**2 - c5,
}
handX = 2*c3**2 + 2*c3*c5 + 2*c3*c4 + 4*c4*c5
chk("Pi^2 = s Pi is the six polynomial equations (e1..e5, eX) of the appendix",
    all(sp.expand(E[m] - hand[m]) == 0 for m in E) and sp.expand(EX - handX) == 0)
# direct check that the equations are equivalent to Pi^2 - s Pi = 0 as a matrix identity
Pi_gen = sum((cd[m] * A[m] for m in A), sp.zeros(10, 10))
R = (Pi_gen * Pi_gen - s * Pi_gen).applyfunc(sp.expand)
R2 = (sum((E[m] * s * A[m] for m in A), sp.zeros(10, 10)) + EX * XX).applyfunc(sp.expand)
chk("Pi^2 - s Pi = sum_m e_m s A_m + e_X X (matrix identity, symbolic k and c)", is_zero(R - R2))
trace_c = sp.expand(sp.cancel(sp.expand(Pi_gen.trace()) / s))
chk("tr Pi = (10 c1 + 4 c2 + 5 c3 + c4 + c5) s", sp.expand(trace_c - (10*c1 + 4*c2 + 5*c3 + c4 + c5)) == 0)

# blocks under the stabiliser of a non-null k
gvec = s2_vec(GT)
kkvec = s2_vec(kv * kv.T)
lhs1 = (Pi_gen * gvec).applyfunc(sp.expand)
rhs1 = (s * (c1 + 4*c2 + c5) * gvec + (2*c3 + 4*c4) * kkvec).applyfunc(sp.expand)
lhs2 = (Pi_gen * kkvec).applyfunc(sp.expand)
rhs2 = (s**2 * (c2 + c5) * gvec + s * (c1 + 2*c3 + c4) * kkvec).applyfunc(sp.expand)
chk("spin-zero block: Pi g = s(c1+4c2+c5) g + (2c3+4c4) kk,  Pi kk = s^2(c2+c5) g + s(c1+2c3+c4) kk",
    is_zero(lhs1 - rhs1) and is_zero(lhs2 - rhs2))
zs = sp.symbols('z0:4')
zv = Matrix(zs)
xi = s * zv - (kv.T * ETA * zv)[0] * kv  # <k,xi> = 0
h1 = s2_vec(odot(kv, xi))
chk("spin-one block: Pi (k(.)xi) = s (c1+c3) k(.)xi for <k,xi> = 0",
    is_zero((Pi_gen * h1 - s * (c1 + c3) * h1).applyfunc(sp.expand)))
ktl = {ks[0]: 1, ks[1]: 1, ks[2]: 0, ks[3]: 0}   # time-like k = k0 + l, s = 2
mm = Matrix([1, -1, 0, 0]); e1 = Matrix([0, 0, 1, 0]); e2 = Matrix([0, 0, 0, 1])
TTs = [e1 * e1.T - e2 * e2.T, odot(e1, e2), odot(mm, e1), odot(mm, e2), mm * mm.T - e1 * e1.T - e2 * e2.T]
ok = True
for h in TTs:
    hv = s2_vec(h)
    ok = ok and is_zero((Pi_gen.subs(ktl) * hv - 2 * c1 * hv).applyfunc(sp.expand))
chk("spin-two block: Pi h = s c1 h on the five transverse traceless h (at k = k0 + l)", ok)

# A.4 solution set of generic rank four
eqs_all = [E[m] for m in range(1, 6)] + [EX]
I4 = eqs_all + [trace_c - 4]
Ifam = [c1, c3 - 1, 2*c2 - c4*c5, (2*c4 + 1) * (2*c5 + 1) + 1]
G4 = sp.groebner(I4, *cs, order='lex')
Gf = sp.groebner(Ifam, *cs, order='lex')
in_fam = all(Gf.reduce(sp.expand(p))[1] == 0 for p in I4)
in_I4 = all(G4.reduce(sp.expand(p))[1] == 0 for p in Ifam)
chk("rank-4 ideal (Pi^2 = s Pi, tr Pi = 4 s) is contained in the ideal of the family", in_fam)
chk("the family ideal {c1, c3-1, 2c2-c4c5, (2c4+1)(2c5+1)+1} is contained in the rank-4 ideal "
    "(so the two solution sets coincide, with no other branch)", in_I4)
print("  Groebner basis of the rank-4 ideal (lex):", [sp.factor(p) for p in G4.exprs])
ranks_possible = []
for r in range(0, 11):
    Gr = sp.groebner(eqs_all + [trace_c - r], *cs, order='lex')
    if Gr.exprs != [1]:
        ranks_possible.append(r)
print("  generic ranks r for which Pi^2 = s Pi, tr Pi = r s has complex solutions:", ranks_possible)
chk("polynomial solutions of Pi^2 = s Pi exist only for generic rank 0, 1, 4, 6, 9, 10", ranks_possible == [0, 1, 4, 6, 9, 10])
chk("rank 6 contains s - Pi_dD, rank 1 contains the trace projector A2/4, rank 9 its complement",
    all(all(sp.expand(p.subs(dict(zip(cs, v)))) == 0 for p in eqs_all)
        for v in [(1, 0, -1, 1, 0), (0, Rational(1, 4), 0, 0, 0), (1, Rational(-1, 4), 0, 0, 0)]))
# the adjoint identity used for the rank: G_{-1/2}(h, k(.)xi) = 2 <i_k h - tr(h) k/2, xi>
hs = sp.symbols('h0:10')
hgen = sum((hs[i] * S2B[i] for i in range(10)), sp.zeros(4, 4))
Gm12_ = lambda h1_, h2_: (ETA * h1_ * ETA * h2_).trace() - Rational(1, 2) * TRH(h1_) * TRH(h2_)
xsym = Matrix(sp.symbols('y0:4'))
lhs_adj = Gm12_(hgen, odot(kv, xsym))
rhs_adj = 2 * ((hgen * ETA * kv - TRH(hgen) * kv / 2).T * ETA * xsym)[0]
chk("G_{-1/2}(h, k(.)xi) = 2 <i_k h - tr(h) k/2, xi> (symbolic h, k, xi)", sp.expand(lhs_adj - rhs_adj) == 0)

beta = sp.symbols('beta', nonzero=True)
cbeta = {c1: 0, c2: -(beta**2 - 1) / (8 * beta), c3: 1, c4: -(1 + beta) / (2 * beta), c5: (beta - 1) / 2}
chk("c(beta) solves the family equations, with 2 c5 + 1 = beta and 2 c4 + 1 = -1/beta",
    all(sp.simplify(p.subs(cbeta)) == 0 for p in Ifam + eqs_all)
    and sp.simplify(2 * cbeta[c5] + 1 - beta) == 0 and sp.simplify(2 * cbeta[c4] + 1 + 1 / beta) == 0)


def Ebeta(b):
    return s2_map(lambda h: h + (b - 1) * Rational(1, 4) * TRH(h) * GT)


Eb = Ebeta(beta)
chk("E_beta^{-1} = E_{1/beta}", is_zero((Eb * Ebeta(1 / beta) - sp.eye(10)).applyfunc(sp.simplify)))
Pi_dD = A[3] - A[4]
chk("Pi_dD = A3 - A4 equals h -> k (.) (i_k h - tr(h) k / 2)",
    is_zero(Pi_dD - s2_map(lambda h: odot(kv, h * ETA * kv - TRH(h) * kv / 2)).applyfunc(sp.expand)))
Pi_beta = sum((cbeta[cd[m]] * A[m] for m in A), sp.zeros(10, 10))
chk("E_beta Pi_dD E_beta^{-1} = sum_m c_m(beta) A_m (symbolic k and beta)",
    is_zero((Eb * Pi_dD * Ebeta(1 / beta) - Pi_beta).applyfunc(sp.simplify)))

# A.5 rank at null k and image
knull = dict(zip(ks, K0))
PdD0 = Pi_dD.subs(knull)
NK = Matrix.hstack(*[s2_vec(odot(K0, v)) for v in (Matrix([1, 0, 0, 0]), Matrix([0, 1, 0, 0]), e1, e2)])
chk("rank Pi_dD(k) = 4 at the null k, image = k (.) V", PdD0.rank() == 4 and Matrix.hstack(PdD0, NK).rank() == 4)
ok = True
for kq in [(1, 0, 0, 0), (0, 1, 0, 0), (1, 1, 0, 0), (1, -1, 0, 0), (2, 3, 5, 7), (1, 2, 2, 0), (0, 0, 1, 0), (3, -1, 2, 5)]:
    ok = ok and Pi_dD.subs(dict(zip(ks, kq))).rank() == 4
chk("rank Pi_dD(k) = 4 at eight rational k (null, time-like and space-like)", ok)
ok = True
for bq in [Rational(2), Rational(-1), Rational(1, 3), Rational(-5, 2)]:
    P0 = Pi_beta.subs(beta, bq).subs(knull)
    img = Ebeta(bq) * NK
    ok = ok and P0.rank() == 4 and Matrix.hstack(P0, img).rank() == 4
chk("rank Pi_beta(k) = 4 at null k, image = E_beta(k (.) V), for beta = 2, -1, 1/3, -5/2", ok)
xs = sp.symbols('x0:4')
xv = Matrix(xs)
chk("E_beta(k (.) xi) = k (.) xi + (beta-1)/2 <k,xi> g",
    is_zero((Eb * s2_vec(odot(kv, xv)) - s2_vec(odot(kv, xv) + (beta - 1) / 2 * (kv.T * ETA * xv)[0] * GT)).applyfunc(sp.simplify)))

# A.6 symmetry of B Pi
a_, b_ = sp.symbols('a b')
Ga = Matrix(10, 10, lambda i, j: (ETA * S2B[i] * ETA * S2B[j]).trace())
Gb = Matrix(10, 10, lambda i, j: TRH(S2B[i]) * TRH(S2B[j]))
Bab = a_ * Ga + b_ * Gb
chk("a Ga + b Gb is invariant; det is a nonzero multiple of a^9 (a + 4b)",
    all(is_zero(X.T * Bab + Bab * X) for X in GS2)
    and sp.simplify(sp.factor(Bab.det()) / (a_**9 * (a_ + 4 * b_))).is_number)
# the antisymmetric bilinear form  tr(h) h'(k,k) - tr(h') h(k,k)
trv = Matrix([[TRH(E_) for E_ in S2B]])
hkkv = Matrix([[HKK(E_) for E_ in S2B]])
Mas = (trv.T * hkkv - hkkv.T * trv).applyfunc(sp.expand)
BP = (Bab * Pi_gen)
AS = (BP - BP.T).applyfunc(sp.expand)
coef = 2 * b_ * c3 - a_ * c4 + (a_ + 4 * b_) * c5
chk("B Pi - (B Pi)^T = (2 b c3 - a c4 + (a+4b) c5) (tr h h'(k,k) - tr h' h(k,k)) for all c",
    is_zero(AS - (coef * Mas).applyfunc(sp.expand)) and not is_zero(Mas))
cond = sp.factor(sp.simplify(coef.subs(cbeta)))
chk("on the family the coefficient is (a (1+beta^2) + 4 b beta^2) / (2 beta)",
    sp.simplify(cond - (a_ * (1 + beta**2) + 4 * b_ * beta**2) / (2 * beta)) == 0)
bsol = -a_ * (1 + beta**2) / (4 * beta**2)
Gm12 = Ga - Rational(1, 2) * Gb
chk("with b = -a (1+beta^2)/(4 beta^2):  B(E_beta . , E_beta .) = a G_{-1/2}",
    is_zero((Eb.T * Bab.subs(b_, bsol) * Eb - a_ * Gm12).applyfunc(sp.simplify)))
lam = sp.symbols('lambda')
chk("pull-back of a G_lambda by E_beta is a G_{-1/2} iff beta^2 (1 + 4 lambda) = -1",
    sp.simplify((Eb.T * (Ga + lam * Gb) * Eb - Gm12 - Rational(1, 4) * (beta**2 * (1 + 4 * lam) + 1) * Gb)).is_zero_matrix)
chk("at beta = 1 and beta = -1 the condition is b = -a/2 (two structures on G_{-1/2})",
    sp.simplify(bsol.subs(beta, 1) + a_ / 2) == 0 and sp.simplify(bsol.subs(beta, -1) + a_ / 2) == 0)
Pm1 = Pi_beta.subs(beta, -1)
chk("Pi_{-1} h = k (.) i_k h - h(k,k) g, and G_{-1/2} Pi_{-1} is symmetric",
    is_zero((Pm1 - (A[3] - A[5])).applyfunc(sp.expand)) and is_zero((Gm12 * Pm1 - (Gm12 * Pm1).T).applyfunc(sp.expand)))

# ----------------------------------------------------------------------------
# B. The eleven modules
# ----------------------------------------------------------------------------
print("\n=== B. The eleven ten-dimensional modules (Theorem wn:thm:six)")
irr_dims = [('1', 1), ('V', 4), ('M', 4), ('L2', 6), ('S3', 8), ('Y', 9), ('W', 10)]


def multisets(total, start=0):
    if total == 0:
        yield []
        return
    for i in range(start, len(irr_dims)):
        nm, d = irr_dims[i]
        if d <= total:
            for rest in multisets(total - d, i):
                yield [nm] + rest


allm = [m for m in multisets(10) if set(m) != {'1'}]
chk("number of ten-dimensional modules other than 10 x 1 is eleven", len(allm) == 11, str(len(allm)))
for m in allm:
    print("    ", "+".join(m))

MODULES = [
    ('W', ['W']),
    ('Y+1', ['S2']),
    ('S3+2.1', ['S3', '1', '1']),
    ('L2+V', ['L2', 'V']),
    ('L2+M', ['L2', 'M']),
    ('L2+4.1', ['L2', '1', '1', '1', '1']),
    ('V+V+2.1', ['V', 'V', '1', '1']),
    ('V+M+2.1', ['V', 'M', '1', '1']),
    ('V+6.1', ['V'] + ['1'] * 6),
    ('M+M+2.1', ['M', 'M', '1', '1']),
    ('M+6.1', ['M'] + ['1'] * 6),
]
chk("the list MODULES is the enumerated list",
    sorted(sorted(s_) for s_ in allm) == sorted(sorted(['Y', '1'] if x == ['S2'] else x) for _, x in MODULES))

# invariant pairings between summands
eps4 = lambda a, b, c, d: sp.LeviCivita(a, b, c, d)
L2met = Matrix(6, 6, lambda i, j: -Rational(1, 2) * (ETA * L2B[i] * ETA * L2B[j]).trace())
L2hod = Matrix(6, 6, lambda i, j: eps4(PAIRS[i][0], PAIRS[i][1], PAIRS[j][0], PAIRS[j][1]))
bW = sp.zeros(5, 5)
for a in range(5):
    bW[a, 4 - a] = Rational((-1) ** a, math.comb(4, a))
chk("complex form b on Sym^4 C^2 is invariant and symmetric",
    bW.T == bW and all(is_zero(csym(4, A_).T * bW + bW * csym(4, A_)) for A_ in GC2))
Z5 = sp.zeros(5, 5)
W_re = Matrix.vstack(Matrix.hstack(bW, Z5), Matrix.hstack(Z5, -bW))
W_im = Matrix.vstack(Matrix.hstack(Z5, bW), Matrix.hstack(bW, Z5))
epsC = Matrix([[0, 1], [-1, 0]])
Z2 = sp.zeros(2, 2)
M_re = Matrix.vstack(Matrix.hstack(epsC, Z2), Matrix.hstack(Z2, -epsC))
M_im = Matrix.vstack(Matrix.hstack(Z2, epsC), Matrix.hstack(epsC, Z2))
PAIR = {
    '1': [Matrix([[1]])],
    'V': [ETA],
    'L2': [L2met, L2hod],
    'S2': [Ga, Gb],
    'W': [W_re, W_im],
    'M': [M_re, M_im],     # antisymmetric: used only between two different copies
    'S3': [],              # antisymmetric pairings only; S3 never occurs twice
}
for nm, lst in PAIR.items():
    for P_ in lst:
        assert all(is_zero(X.T * P_ + P_ * X) for X in IRR[nm]), nm
chk("the listed pairings on 1, V, L2, Sym^2 V, W, M are invariant", True)
chk("pairings on M are antisymmetric; on the others symmetric",
    all(P_.T == -P_ for P_ in PAIR['M']) and all(P_.T == P_ for nm in ['1', 'V', 'L2', 'S2', 'W'] for P_ in PAIR[nm]))


def build(summands):
    gens = [sp.diag(*[IRR[t][g] for t in summands]) for g in range(6)]
    offs = [0]
    for t in summands:
        offs.append(offs[-1] + IRR[t][0].rows)
    params = []   # (key, matrix)
    n = offs[-1]
    for i, ti in enumerate(summands):
        for j in range(i, len(summands)):
            tj = summands[j]
            if ti != tj:
                continue
            for bidx, P_ in enumerate(PAIR[ti]):
                if i == j and P_.T != P_:
                    continue
                Mx = sp.zeros(n, n)
                Mx[offs[i]:offs[i + 1], offs[j]:offs[j + 1]] = P_
                if i != j:
                    Mx[offs[j]:offs[j + 1], offs[i]:offs[i + 1]] = P_.T
                params.append(((i, j, bidx), Mx))
    return gens, offs, params


def inv_sym_forms(gens):
    n = gens[0].rows
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    pos = {p: q for q, p in enumerate(idx)}
    rows = []
    for X in gens:
        # (X^T B + B X)[i,j] = sum_m X[m,i] B[m,j] + B[i,m] X[m,j]
        for i in range(n):
            for j in range(i, n):
                row = {}
                for m in range(n):
                    if X[m, i] != 0:
                        key = pos[(min(m, j), max(m, j))]
                        row[key] = row.get(key, 0) + X[m, i]
                    if X[m, j] != 0:
                        key = pos[(min(i, m), max(i, m))]
                        row[key] = row.get(key, 0) + X[m, j]
                row = {k_: QQ(int(v.p), int(v.q)) for k_, v in row.items() if v != 0}
                if row:
                    rows.append(row)
    dm = DomainMatrix.from_rep(SDM(dict(enumerate(rows)), (len(rows), len(idx)), QQ))
    return dm.nullspace().shape[0]


def sig(Mx, tol=1e-9):
    ev = np.linalg.eigvalsh(np.array(Mx, dtype=float))
    sc = max(1.0, np.max(np.abs(ev)))
    return (int(np.sum(ev > tol * sc)), int(np.sum(ev < -tol * sc)))


def fl(Mx):
    return np.array(Mx.tolist(), dtype=float)


EXPECT_NFORMS = {'W': 2, 'Y+1': 2, 'S3+2.1': 3, 'L2+V': 3, 'L2+M': 2, 'L2+4.1': 12, 'V+V+2.1': 6,
                 'V+M+2.1': 4, 'V+6.1': 22, 'M+M+2.1': 5, 'M+6.1': 21}
DATA = {}
for name, summ in MODULES:
    gens, offs, params = build(summ)
    n_exact = inv_sym_forms(gens)
    flatp = Matrix.vstack(*[P_.reshape(1, 100) for _, P_ in params])
    ok = (len(params) == n_exact == EXPECT_NFORMS[name]) and flatp.rank() == len(params) \
        and all(is_zero(X.T * P_ + P_ * X) for _, P_ in params for X in gens)
    Hm, Jm, N1m, N2m = stab_ops(gens)
    w = [Hm[i, i] for i in range(10)]
    wd = {}
    for x in w:
        wd[x] = wd.get(x, 0) + 1
    bound = sum(min(wd[a], wd.get(a + 2, 0)) for a in wd)
    idx0 = [i for i in range(10) if w[i] == 0]
    J0 = Jm.extract(idx0, idx0)
    sectors = {}
    tot = 0
    for m in [0, Rational(1, 2), 1, Rational(3, 2), 2]:
        ns = (J0 * J0 + m**2 * sp.eye(len(idx0))).nullspace() if idx0 else []
        if ns:
            cols = []
            for v in ns:
                c = sp.zeros(10, 1)
                for a_i, i in enumerate(idx0):
                    c[i] = v[a_i]
                cols.append(c)
            sectors[m] = Matrix.hstack(*cols)
            tot += len(ns)
    assert tot == len(idx0)
    # nondegenerate form exists?
    spin_rows = []
    for i, t in enumerate(summ):
        if t in ('M', 'S3'):
            spin_rows += list(range(offs[i], offs[i + 1]))
    random.seed(11)
    Brand = sum((random.randint(-9, 9) * P_ for _, P_ in params), sp.zeros(10, 10))
    nondeg = Brand.det() != 0
    always_deg = any(all(is_zero(P_[r, :]) for _, P_ in params) for r in spin_rows) if spin_rows else False
    DATA[name] = dict(summ=summ, gens=gens, offs=offs, params=params, w=w, wd=wd, bound=bound, idx0=idx0,
                      sectors=sectors, nondeg=nondeg, ops=(Hm, Jm, N1m, N2m))
    print("  %-8s forms %2d  weights %s  T0 dim %d, helicity sectors %s  %s" % (
        name, n_exact, {str(a): wd[a] for a in sorted(wd)}, len(idx0),
        {str(m): sectors[m].cols for m in sectors},
        "nondegenerate form exists" if nondeg else "every form degenerate (row of a spinor summand vanishes: %s)" % always_deg))
    chk("%s: explicit forms span all invariant symmetric forms (%d)" % (name, n_exact), ok)
    if not nondeg:
        chk("%s: no nondegenerate invariant symmetric form" % name, always_deg)
chk("exactly four modules carry no nondegenerate form: S3+2.1, L2+M, V+M+2.1, M+6.1",
    sorted(n_ for n_ in DATA if not DATA[n_]['nondeg']) == sorted(['S3+2.1', 'L2+M', 'V+M+2.1', 'M+6.1']))

# symbolic Gram matrices on the weight-zero sectors of W, Y+1, L2
p_, q_, v_ = sp.symbols('p q v')
print("  symbolic Gram matrices on weight-zero helicity sectors:")
d = DATA['W']
Bw = p_ * d['params'][0][1] + q_ * d['params'][1][1]
Gw = (d['sectors'][0].T * Bw * d['sectors'][0]).applyfunc(sp.expand)
print("    W, helicity 0, form p Re b + q Im b:", Gw.tolist(), " det =", sp.factor(Gw.det()))
chk("W: T_0 is one helicity-0 plane and det Gram = -(p^2+q^2)/36 < 0, signature (1,1) for every form",
    list(d['sectors'].keys()) == [0] and Gw.shape == (2, 2) and sp.simplify(Gw.det() + (p_**2 + q_**2) / 36) == 0)
d = DATA['Y+1']
u_ = s2_vec(odot(K0, Matrix([0, 1, 0, 0])))            # k (.) l
w_ = s2_vec(e1 * e1.T + e2 * e2.T)
t1 = s2_vec(e1 * e1.T - e2 * e2.T)
t2 = s2_vec(odot(e1, e2))
chk("Y+1: helicity-2 sector = span(e1e1 - e2e2, e1(.)e2); helicity-0 sector = span(k(.)l, e1e1 + e2e2)",
    Matrix.hstack(d['sectors'][2], t1, t2).rank() == 2 and Matrix.hstack(d['sectors'][0], u_, w_).rank() == 2
    and Matrix.hstack(t1, t2).rank() == 2 and Matrix.hstack(u_, w_).rank() == 2)
G2 = (Matrix.hstack(t1, t2).T * Bab * Matrix.hstack(t1, t2)).applyfunc(sp.expand)
G0 = (Matrix.hstack(u_, w_).T * Bab * Matrix.hstack(u_, w_)).applyfunc(sp.expand)
print("    Y+1, helicity 2, form a tr(hh') + b tr h tr h':", G2.tolist())
print("    Y+1, helicity 0 on (k(.)l, e1e1+e2e2):", G0.tolist(), " det =", sp.factor(G0.det()))
chk("Y+1: Gram on helicity 2 is 2a*1, positive iff a > 0; helicity 0: [[2a+4b,-4b],[-4b,2a+4b]], det 4a(a+4b)",
    G2 == sp.diag(2 * a_, 2 * a_) and G0 == Matrix([[2 * a_ + 4 * b_, -4 * b_], [-4 * b_, 2 * a_ + 4 * b_]])
    and sp.expand(G0.det() - 4 * a_ * (a_ + 4 * b_)) == 0)
d = DATA['L2+V']
kl_ = sp.zeros(6, 1); kl_[PAIRS.index((0, 1))] = 1
ee_ = sp.zeros(6, 1); ee_[PAIRS.index((2, 3))] = 1
BL = p_ * L2met + q_ * L2hod
GL0 = (Matrix.hstack(kl_, ee_).T * BL * Matrix.hstack(kl_, ee_)).applyfunc(sp.expand)
print("    L2, helicity 0 on (k^l, e1^e2), form p <,> + q Hodge:", GL0.tolist(), " det =", sp.factor(GL0.det()))
chk("L2: weight-zero part = span(k^l, e1^e2), helicity 0, Gram [[-p,q],[q,p]], det -(p^2+q^2): signature (1,1)",
    GL0 == Matrix([[-p_, q_], [q_, p_]])
    and Matrix.hstack(d['sectors'][0][0:6, :], kl_, ee_).rank() == 2)
chk("V: weight-zero part = span(e1, e2), helicity 1, Gram of v*eta is -v*1",
    (Matrix.hstack(e1, e2).T * ETA * Matrix.hstack(e1, e2)) == -sp.eye(2)
    and Matrix.hstack(d['sectors'][1][6:10, :], e1, e2).rank() == 2)

# --- random forms: criterion vs the table conditions, and constructed gauge planes
print("  random forms (floating point; 400 nondegenerate forms per module):")


def scal_block(Bn, d):
    idx = [d['offs'][i] for i, t in enumerate(d['summ']) if t == '1']
    return Bn[np.ix_(idx, idx)]


def v_coeffs(Bn, d):
    vi = [d['offs'][i] for i, t in enumerate(d['summ']) if t == 'V']
    return np.array([[Bn[a, b + 1] for b in vi] for a in vi])   # B(k_i, l_j) = S_ij


def predict(name, Bn, vals, d):
    """(sector signatures, pass) predicted from the parameters of the form (Table of the appendix)"""
    if name == 'W':
        return {0: (1, 1)}, False
    if name == 'Y+1':
        a, b = vals[(0, 0, 0)], vals[(0, 0, 1)]
        s2_ = (2, 0) if a > 0 else (0, 2)
        s0_ = (1, 1) if a * (a + 4 * b) < 0 else s2_
        return {2: s2_, 0: s0_}, (a > 0 and a + 4 * b < 0)
    if name == 'L2+V':
        v = vals[(1, 1, 0)]
        return {0: (1, 1), 1: ((2, 0) if v < 0 else (0, 2))}, v < 0
    if name == 'L2+4.1':
        ps, ns = sig(scal_block(Bn, d))
        return {0: (1 + ps, 1 + ns)}, (ps, ns) == (3, 1)
    if name == 'V+V+2.1':
        ps, ns = sig(v_coeffs(Bn, d))
        sc = sig(scal_block(Bn, d))
        return {1: (2 * ns, 2 * ps), 0: sc}, ((ps, ns) == (1, 1) and sc == (2, 0))
    if name == 'V+6.1':
        v = vals[(0, 0, 0)]
        sc = sig(scal_block(Bn, d))
        return {1: ((2, 0) if v < 0 else (0, 2)), 0: sc}, (v < 0 and sc == (3, 3))
    if name == 'M+M+2.1':
        sc = sig(scal_block(Bn, d))
        return {0: sc}, sc == (2, 0)
    raise ValueError(name)


def criterion(sigs):
    special = [m for m, (p, q) in sigs.items() if p == q + 2]
    split = [m for m, (p, q) in sigs.items() if p == q]
    return len(special) == 1 and len(special) + len(split) == len(sigs)


def null_J_subspace(Bn, basis, Jn, m):
    """maximal J-invariant B-null subspace of a helicity sector (columns), floating point"""
    G = basis.T @ Bn @ basis
    if m == 0:
        ev, U = np.linalg.eigh(G)
        pos = [i for i in range(len(ev)) if ev[i] > 0]
        neg = [i for i in range(len(ev)) if ev[i] < 0]
        vecs = [basis @ (U[:, pos[i]] / np.sqrt(ev[pos[i]]) + U[:, neg[i]] / np.sqrt(-ev[neg[i]]))
                for i in range(min(len(pos), len(neg)))]
        return vecs
    Js = np.linalg.lstsq(basis, Jn @ basis, rcond=None)[0]
    lamv, Wv = np.linalg.eig(Js)
    Wp = Wv[:, np.abs(lamv - 1j * float(m)) < 1e-8]
    Wp, _ = np.linalg.qr(Wp)
    Hc = Wp.conj().T @ G @ Wp
    ev, U = np.linalg.eigh(Hc)
    pos = [i for i in range(len(ev)) if ev[i] > 0]
    neg = [i for i in range(len(ev)) if ev[i] < 0]
    vecs = []
    for i in range(min(len(pos), len(neg))):
        z = Wp @ (U[:, pos[i]] / np.sqrt(ev[pos[i]]) + U[:, neg[i]] / np.sqrt(-ev[neg[i]]))
        vecs += [basis @ z.real, basis @ z.imag]
    return vecs


def check_plane_numeric(Bn, P, ops):
    """returns (dim, invariance error, nullness error, quotient signature, signature of B)"""
    r = np.linalg.matrix_rank(P, tol=1e-8)
    Q, _ = np.linalg.qr(P)
    inv_err = max(np.linalg.norm(X @ Q - Q @ (Q.T @ X @ Q)) for X in ops)
    null_err = np.linalg.norm(Q.T @ Bn @ Q)
    # P^perp
    _, sv, Vt = np.linalg.svd(Q.T @ Bn)
    perp = Vt[np.sum(sv > 1e-9):].T
    Gq = perp.T @ Bn @ perp
    ev = np.linalg.eigvalsh(Gq)
    qs = (int(np.sum(ev > 1e-7)), int(np.sum(ev < -1e-7)))
    return r, inv_err, null_err, qs, sig(Bn)


random.seed(20261118)
for name, summ in MODULES:
    d = DATA[name]
    if not d['nondeg']:
        continue
    Pn = [(key, fl(Mx)) for key, Mx in d['params']]
    opsn = [fl(X) for X in d['ops']]
    secn = {m: fl(d['sectors'][m]) for m in d['sectors']}
    pos_idx = [i for i in range(10) if d['w'][i] > 0]
    Tpos = np.eye(10)[:, pos_idx]
    n_used = n_pass = 0
    mism_sig = mism_pass = bad_plane = 0
    worst = [0.0, 0.0]
    seen = set()
    while n_used < 400:
        vals = {key: float(random.randint(-6, 6)) for key, _ in Pn}
        Bn = sum(vals[key] * Mx for key, Mx in Pn)
        if abs(np.linalg.det(Bn)) < 1e-6:
            continue
        n_used += 1
        sigs = {m: sig(secn[m].T @ Bn @ secn[m]) for m in secn}
        psig, ppass = predict(name, Bn, vals, d)
        if {float(m): v for m, v in sigs.items()} != {float(m): v for m, v in psig.items()}:
            mism_sig += 1
        cpass = criterion(sigs)
        if cpass != ppass:
            mism_pass += 1
        seen.add(tuple(sorted((float(m), v) for m, v in sigs.items())))
        if cpass:
            n_pass += 1
            vecs = []
            for m in secn:
                vecs += null_J_subspace(Bn, secn[m], opsn[1], m)
            P = np.hstack([Tpos] + [v.reshape(10, 1) for v in vecs])
            r, ie, ne_, qs, bs = check_plane_numeric(Bn, P, opsn)
            worst[0] = max(worst[0], ie)
            worst[1] = max(worst[1], ne_)
            if not (r == 4 and P.shape[1] == 4 and ie < 1e-8 and ne_ < 1e-8 and qs == (2, 0) and bs == (6, 4)):
                bad_plane += 1
    print("    %-8s criterion met by %3d/400; sector signatures seen %s" % (name, n_pass, sorted(seen)))
    chk("%s: sector signatures of 400 random forms agree with the table formulas" % name, mism_sig == 0)
    chk("%s: verdict of the criterion agrees with the table condition on all 400" % name, mism_pass == 0)
    if n_pass:
        chk("%s: P = T_{>0} + P_0 built for all %d passing forms: dim 4, p-invariant, null, quotient (2,0), B (6,4)"
            % (name, n_pass), bad_plane == 0, "(max errors: invariance %.1e, nullness %.1e)" % tuple(worst))
    else:
        chk("%s: no form passes" % name, name == 'W')

# --- explicit families (exact)
print("  explicit gauge families (exact):")


def check_family(name, B, P, modes=None):
    d = DATA[name]
    ok = P.rank() == 4 and P.cols == 4
    for X in d['ops']:
        ok = ok and Matrix.hstack(P, X * P).rank() == 4
    ok = ok and is_zero(P.T * B * P)
    perp = Matrix.hstack(*(P.T * B).nullspace())
    ok = ok and perp.cols == 6 and Matrix.hstack(perp, P).rank() == 6
    Gq = perp.T * B * perp
    ok = ok and Gq.rank() == 2 and sig(Gq) == (2, 0) and sig(B) == (6, 4)
    ok = ok and all(is_zero(X.T * B + B * X) for X in d['gens'])
    # contains T_{>0}
    pos_idx = [i for i in range(10) if d['w'][i] > 0]
    Tpos = sp.eye(10)[:, pos_idx]
    ok = ok and Matrix.hstack(P, Tpos).rank() == 4
    # the listed physical modes span P^perp / P and B is positive definite on them
    Mo = Matrix.hstack(*modes)
    Gm = Mo.T * B * Mo
    ok = ok and Mo.cols == 2 and is_zero(P.T * B * Mo) and Matrix.hstack(P, Mo).rank() == 6
    ok = ok and Gm[0, 0] > 0 and Gm.det() > 0
    return ok


def unit(n, i):
    e = sp.zeros(n, 1)
    e[i] = 1
    return e


def embed(name, i, v):
    d = DATA[name]
    c = sp.zeros(10, 1)
    for a in range(v.rows):
        c[d['offs'][i] + a] = v[a]
    return c


def Tpos_of(name):
    d = DATA[name]
    return sp.eye(10)[:, [i for i in range(10) if d['w'][i] > 0]]


# Y+1: B = G_lambda, lambda = -(1+beta^2)/(4 beta^2), P_0 = R (k(.)l + (beta-1)/2 g)
ok = True
for bq in [Rational(1), Rational(-1), Rational(2), Rational(-2), Rational(1, 3)]:
    lamq = -(1 + bq**2) / (4 * bq**2)
    Bq = Ga + lamq * Gb
    p0 = u_ + (bq - 1) / 2 * gvec
    P = Matrix.hstack(Tpos_of('Y+1'), p0)
    ok = ok and check_family('Y+1', Bq, P, [t1, t2])
    ok = ok and Matrix.hstack(P, Ebeta(bq) * NK).rank() == 4
chk("Y+1: B = G_lambda, 1+4 lambda = -1/beta^2, P_k = T_{>0} + R(k(.)l + (beta-1)/2 g) = E_beta(k(.)V), "
    "for beta = 1, -1, 2, -2, 1/3", ok)
chk("Y+1: T_{>0} = span(k k, k(.)e1, k(.)e2)",
    Matrix.hstack(Tpos_of('Y+1'), s2_vec(K0 * K0.T), s2_vec(odot(K0, e1)), s2_vec(odot(K0, e2))).rank() == 3)
p0s = u_ + (beta - 1) / 2 * gvec
chk("Y+1: k(.)l + (beta-1)/2 g is null for G_lambda with 1+4 lambda = -1/beta^2 (symbolic beta)",
    sp.simplify((p0s.T * (Ga - (1 + beta**2) / (4 * beta**2) * Gb) * p0s)[0]) == 0)
chk("Y+1 at lambda = -1/2: the two null lines of the helicity-0 plane are k(.)l and e1e1+e2e2 = E_{-1}(k(.)l)",
    (u_.T * Gm12 * u_)[0] == 0 and (w_.T * Gm12 * w_)[0] == 0 and is_zero(Ebeta(-1) * u_ - w_))

# L2+V: B = <,> on L2, -eta on V; P_0 = R(k^l + e1^e2)
d = DATA['L2+V']
B = sp.diag(L2met, -ETA)
P = Matrix.hstack(Tpos_of('L2+V'), embed('L2+V', 0, kl_ + ee_))
chk("L2+V: B = <,> + (-eta), P_0 = R(k^l + e1^e2): valid family; T_{>0} = span(k^e1, k^e2, k)",
    check_family('L2+V', B, P, [embed('L2+V', 1, e1), embed('L2+V', 1, e2)])
    and Matrix.hstack(Tpos_of('L2+V'), embed('L2+V', 0, unit(6, 1)), embed('L2+V', 0, unit(6, 2)),
                      embed('L2+V', 1, unit(4, 0))).rank() == 3)
# L2+4.1
B = sp.diag(L2met, 1, 1, 1, -1)
P = Matrix.hstack(Tpos_of('L2+4.1'), embed('L2+4.1', 0, kl_ + ee_), unit(10, 8) + unit(10, 9))
chk("L2+4.1: B = <,> + diag(1,1,1,-1), P_0 = R(k^l + e1^e2) + R(s3 + s4): valid family", check_family('L2+4.1', B, P, [unit(10, 6), unit(10, 7)]))
# V+V+2.1
Z4 = sp.zeros(4, 4)
B = sp.diag(Matrix.vstack(Matrix.hstack(Z4, ETA), Matrix.hstack(ETA, Z4)), 1, 1)
P = Matrix.hstack(Tpos_of('V+V+2.1'), embed('V+V+2.1', 0, e1), embed('V+V+2.1', 0, e2))
chk("V+V+2.1: B = eta between the two copies + diag(1,1), P_0 = (span(e1,e2), 0): valid family", check_family('V+V+2.1', B, P, [unit(10, 8), unit(10, 9)]))
# V+6.1
B = sp.diag(-ETA, 1, 1, 1, -1, -1, -1)
P = Matrix.hstack(Tpos_of('V+6.1'), unit(10, 4) + unit(10, 7), unit(10, 5) + unit(10, 8), unit(10, 6) + unit(10, 9))
chk("V+6.1: B = -eta + diag(1,1,1,-1,-1,-1), P_0 = span(s1+s4, s2+s5, s3+s6): valid family", check_family('V+6.1', B, P, [embed('V+6.1', 0, e1), embed('V+6.1', 0, e2)]))
# M+M+2.1
Z4 = sp.zeros(4, 4)
B = sp.diag(Matrix.vstack(Matrix.hstack(Z4, M_re), Matrix.hstack(-M_re, Z4)), 1, 1)
P = Tpos_of('M+M+2.1')
chk("M+M+2.1: B = Re(eps) between the two copies + diag(1,1), P_k = T_{1/2}, P_0 = 0: valid family", check_family('M+M+2.1', B, P, [unit(10, 8), unit(10, 9)]))

# ----------------------------------------------------------------------------
# C. Bounds of Lemma wn:lem:R2 and covariant polynomials of degree two
# ----------------------------------------------------------------------------
print("\n=== C. Bound of Lemma wn:lem:R2 and covariant polynomials of degree two")
BLOCK = {}
types_needed = ['1', 'V', 'M', 'L2', 'S3', 'S2', 'W']
t0 = time.time()
for ti in types_needed:
    Ai = tensor(SYM[2], MODS[ti])
    for tj in types_needed:
        sol = hom_space(Ai, MODS[tj])
        assert all(check_intertwiner(phi, Ai, MODS[tj]) for phi in sol)
        BLOCK[(tj, ti)] = sol
print("  dim Hom_L(Sym^2 V (x) U, U') (rows U', columns U; exact; %.0f s):" % (time.time() - t0))
print("        " + " ".join("%4s" % t for t in types_needed))
for tj in types_needed:
    print("   %4s " % tj + " ".join("%4d" % len(BLOCK[(tj, ti)]) for ti in types_needed))
KK0 = kpow(2, K0)                    # k k for the null k: the monomial x_k^2
kgen = Matrix([2, 3, 5, 7])
KKg = kpow(2, kgen)


def eval_block(phi, kk, dU, dA):
    """the dU x dA matrix Pi(k)[r, i] = sum_A kk[A] phi[r, A*dA + i]"""
    Mx = sp.zeros(dU, dA)
    for (r, c), v in phi.items():
        A_, i = divmod(c, dA)
        if kk[A_] != 0:
            Mx[r, i] += Rational(v.numerator, v.denominator) * kk[A_]
    return Mx


EXPECT_BOUND = {'W': 6, 'Y+1': 4, 'S3+2.1': 4, 'L2+V': 3, 'L2+M': 2, 'L2+4.1': 2, 'V+V+2.1': 2,
                'V+M+2.1': 1, 'V+6.1': 1, 'M+M+2.1': 0, 'M+6.1': 0}
random.seed(5)
print("  module    weights (weight: dim)                         bound  dim(cov. polys)  max rank at null k  rank at generic k")
for name, summ in MODULES:
    d = DATA[name]
    basis0, basisg = [], []
    for i, ti in enumerate(summ):
        for j, tj in enumerate(summ):
            for phi in BLOCK[(tj, ti)]:
                for kk, lst in ((KK0, basis0), (KKg, basisg)):
                    Mx = sp.zeros(10, 10)
                    blk = eval_block(phi, kk, IRR[tj][0].rows, IRR[ti][0].rows)
                    Mx[d['offs'][j]:d['offs'][j + 1], d['offs'][i]:d['offs'][i + 1]] = blk
                    lst.append(Mx)
    ncov = len(basis0)
    r0 = rg = 0
    for trial in range(4):
        cf = [random.randint(-9, 9) for _ in range(ncov)]
        r0 = max(r0, sum((c * Mx for c, Mx in zip(cf, basis0)), sp.zeros(10, 10)).rank())
        rg = max(rg, sum((c * Mx for c, Mx in zip(cf, basisg)), sp.zeros(10, 10)).rank())
    allzero = all(is_zero(Mx) for Mx in basis0)
    d['ncov'], d['r0'] = ncov, r0
    print("  %-8s  %-45s  %3d   %6d            %3d %s        %3d" % (
        name, ", ".join("%s: %d" % (a, d['wd'][a]) for a in sorted(d['wd'])), d['bound'], ncov, r0,
        "(all vanish)" if allzero else "            ", rg))
    chk("%s: bound = %d as in the paper; max rank at null k (%d) <= bound" % (name, d['bound'], r0),
        d['bound'] == EXPECT_BOUND[name] and r0 <= d['bound'])
    if name in ('W', 'S3+2.1', 'M+M+2.1', 'M+6.1'):
        chk("%s: every covariant polynomial of degree two vanishes at null k (exact, all %d basis elements)"
            % (name, ncov), allzero)
chk("Hom_L(Y (x) W, W) = 0 and Hom_L(Y (x) S3, S3 + 1) = 0, Hom_L(Y (x) 1, S3) = 0: block dimensions "
    "W->W = 2 (= <k,k> times End_L W), S3->S3 = 2, S3->1 = 0, 1->S3 = 0, 1->1 = 1",
    len(BLOCK[('W', 'W')]) == 2 and len(BLOCK[('S3', 'S3')]) == 2 and len(BLOCK[('1', 'S3')]) == 0
    and len(BLOCK[('S3', '1')]) == 0 and len(BLOCK[('1', '1')]) == 1)
chk("dimension of covariant polynomials on Y+1 is 5 (agrees with part A)", DATA['Y+1']['ncov'] == 5)

# ----------------------------------------------------------------------------
# D. Lemma wn:lem:reach
# ----------------------------------------------------------------------------
print("\n=== D. Reach of the diffeomorphisms: Hom_L(V (x) Sym^{j+1} V, U) at null k")
types_D = ['1', 'V', 'M', 'L2', 'S3', 'Y', 'W']
RES = {}
IMG = {}
for j in range(0, 5):
    t0 = time.time()
    n = j + 1
    Aj = tensor(MODS['V'], SYM[n])
    dS = SYM[n].dim
    for U in types_D:
        sol = hom_space(Aj, MODS[U])
        assert all(check_intertwiner(phi, Aj, MODS[U]) for phi in sol)
        cols = []
        for phi in sol:
            for mu in range(4):
                c = sp.zeros(MODS[U].dim, 1)
                for (r, cc), v in phi.items():
                    if cc == mu * dS + 0:          # xi = e_mu, k^{j+1} = monomial x_k^{j+1} (index 0)
                        c[r] += Rational(v.numerator, v.denominator)
                cols.append(c)
        img = Matrix.hstack(*cols) if cols else sp.zeros(MODS[U].dim, 0)
        RES[(j, U)] = (len(sol), img.rank() if cols else 0)
        IMG[(j, U)] = img
    print("  j=%d (%.0f s): " % (j, time.time() - t0) + "  ".join("%s:(%d,%d)" % (U, RES[(j, U)][0], RES[(j, U)][1]) for U in types_D))
print("  entries are (dim of the intertwiner space, dim of the span of phi(xi (x) k^{j+1}) over all phi, xi) at the null k")
# j = 0 restricted to maps that vanish on Lambda^2 V (factor through Sym^2 V)
solS = {}
for U in types_D:
    sol = hom_space(SYM[2], MODS[U])
    cols = []
    for phi in sol:
        for mu in range(4):
            hv = s2_vec(odot(K0, unit(4, mu)))
            c = sp.zeros(MODS[U].dim, 1)
            for (r, cc), v in phi.items():
                c[r] += Rational(v.numerator, v.denominator) * hv[cc]
            cols.append(c)
    img = Matrix.hstack(*cols) if cols else sp.zeros(MODS[U].dim, 0)
    solS[U] = (len(sol), img.rank() if cols else 0, img)
print("  j=0, maps through Sym^2 V only: " + "  ".join("%s:(%d,%d)" % (U, solS[U][0], solS[U][1]) for U in types_D))
EXPECT_D = {
    0: {'1': (1, 1), 'V': (0, 0), 'M': (0, 0), 'L2': (2, 4), 'S3': (0, 0), 'Y': (1, 4), 'W': (0, 0)},
    1: {'1': (0, 0), 'V': (2, 1), 'M': (0, 0), 'L2': (0, 0), 'S3': (0, 0), 'Y': (0, 0), 'W': (0, 0)},
    2: {'1': (1, 0), 'V': (0, 0), 'M': (0, 0), 'L2': (2, 0), 'S3': (0, 0), 'Y': (2, 1), 'W': (0, 0)},
    3: {'1': (0, 0), 'V': (2, 0), 'M': (0, 0), 'L2': (0, 0), 'S3': (0, 0), 'Y': (0, 0), 'W': (0, 0)},
    4: {'1': (1, 0), 'V': (0, 0), 'M': (0, 0), 'L2': (2, 0), 'S3': (0, 0), 'Y': (2, 0), 'W': (0, 0)},
}
chk("table of (dim Hom, dim of image span) for j <= 4 is as in the appendix",
    all(RES[(j, U)] == EXPECT_D[j][U] for j in range(5) for U in types_D))
chk("through Sym^2 V at j=0: only 1 (1,1) and Y (1,4) are reached",
    {U: solS[U][:2] for U in types_D} == {'1': (1, 1), 'V': (0, 0), 'M': (0, 0), 'L2': (0, 0), 'S3': (0, 0),
                                           'Y': (1, 4), 'W': (0, 0)})
chk("M, S3 and W are never reached for j <= 4; L2 only at j = 0 through Lambda^2 V",
    all(RES[(j, U)][1] == 0 for j in range(5) for U in ('M', 'S3', 'W'))
    and all(RES[(j, 'L2')][1] == 0 for j in range(1, 5)))
chk("nothing is reached at j = 3, 4", all(RES[(j, U)][1] == 0 for j in (3, 4) for U in types_D))
chk("V at j=1: the image is the line R k", Matrix.hstack(IMG[(1, 'V')], K0).rank() == 1)
chk("Y at j=2: the image (dim 1) lies in the j=0 image (dim 4)",
    Matrix.hstack(IMG[(0, 'Y')], IMG[(2, 'Y')]).rank() == 4)
# the j=0 image in Y is the traceless part of k (.) V, and the j=2 image is the line of k k
proj = YBp * (sp.eye(10) - Rational(1, 4) * gvec * tr_fun)     # coordinates in Y of the traceless part
chk("Y at j=0: image = traceless part of k (.) V; at j=2: image = R k(x)k",
    Matrix.hstack(solS['Y'][2], proj * NK).rank() == 4 and (proj * NK).rank() == 4
    and Matrix.hstack(IMG[(2, 'Y')], YBp * s2_vec(K0 * K0.T)).rank() == 1)

print("\n=== Summary")
print("PASS: %d   FAIL: %d  %s" % (NPASS, len(FAILS), FAILS))
print("total time %.0f s" % (time.time() - T0))
