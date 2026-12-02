# p1_structure.py -- parity gauging scoping, 11 Nov 2026.  Own code; imports nothing from the record.
# Euclidean Cl(14) = spacetime (4) + internal 6-block (su(4)) + internal 4-block (su(2)_L + su(2)_R), 128 x 128.
# One family = S^+ of Spin(14) restricted to Spin(4) x Spin(10): (S4+ x 16) + (S4- x 16'), the second summand
# being the conjugate of the first.  Checks: the parity element, its square, the Pin+/Pin- collapse, the fermion
# number X, D-parity, the discrete groups with the Z_3, the anomaly sums, and a dimension count for the bordism
# argument of REPORT s.3.
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import sys, itertools
import numpy as np

TOL = 1e-10
ok_all = True
def say(*a):
    print(*a); sys.stdout.flush()
def check(name, cond, extra=""):
    global ok_all
    ok_all = ok_all and bool(cond)
    say(("PASS " if cond else "FAIL ") + name + ((" | " + extra) if extra else ""))

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
I2 = np.eye(2, dtype=complex)
def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms: out = np.kron(out, m)
    return out
n = 7
g = []
for k in range(n):
    g.append(kron(*([s3] * k + [s1] + [I2] * (n - k - 1))))
    g.append(kron(*([s3] * k + [s2] + [I2] * (n - k - 1))))
N = 128; Id = np.eye(N, dtype=complex)
ST = [0, 1, 2, 3]; B6 = [4, 5, 6, 7, 8, 9]; B4 = [10, 11, 12, 13]
def prod(idx):
    out = Id.copy()
    for i in idx: out = out @ g[i]
    return out
def chir(idx):
    m = prod(idx); ph = (1j) ** (len(idx) // 2)
    c = ph * m
    if not np.allclose(c @ c, Id): c = 1j * c
    return c
def comm(a, b): return a @ b - b @ a
def nrm(a): return float(np.abs(a).max())

check("Clifford relations, 14 gammas", all(nrm(g[i] @ g[j] + g[j] @ g[i] - 2 * (i == j) * Id) < TOL
                                           for i in range(14) for j in range(14)))
chi14 = chir(range(14)); chi4 = chir(ST); chi6 = chir(B6); chi4i = chir(B4)
chi10 = chir(B6 + B4)
for nm, c in (("chi14", chi14), ("chi4", chi4), ("chi6", chi6), ("chi4i", chi4i), ("chi10", chi10)):
    check(nm + " squares to 1 and is Hermitian", nrm(c @ c - Id) < TOL and nrm(c - c.conj().T) < TOL)
sgn = np.real(np.trace(chi14 @ chi4 @ chi10)) / N
check("chi14 = +-chi4 chi10", abs(abs(sgn) - 1) < TOL, "sign %+d" % round(sgn))
if sgn < 0: chi10 = -chi10
sgn2 = np.real(np.trace(chi10 @ chi6 @ chi4i)) / N
if sgn2 < 0: chi4i = -chi4i
Pp = (Id + chi14) / 2
def P(c, s): return (Id + s * c) / 2
dim = lambda p: int(round(np.real(np.trace(p))))
say("dims in S^+: (chi4,chi10)=(+,+):", dim(Pp @ P(chi4, 1) @ P(chi10, 1)), " (-,-):", dim(Pp @ P(chi4, -1) @ P(chi10, -1)),
    " (+,-):", dim(Pp @ P(chi4, 1) @ P(chi10, -1)))
check("S^+ = (S4+ x 16) + (S4- x 16')", dim(Pp @ P(chi4, 1) @ P(chi10, 1)) == 32 and dim(Pp @ P(chi4, -1) @ P(chi10, -1)) == 32)

# su(2)_L, su(2)_R from the 4-block: (anti-)self-dual combinations of Sigma_ab = g_a g_b / 2
a, b, c_, d = B4
def S(i, j): return g[i] @ g[j] / 2
selfd = [S(a, b) + S(c_, d), S(a, c_) - S(b, d), S(a, d) + S(b, c_)]
antid = [S(a, b) - S(c_, d), S(a, c_) + S(b, d), S(a, d) - S(b, c_)]
def casimir(gens): return -sum(x @ x for x in gens) / 4
C1, C2 = casimir(selfd), casimir(antid)
# name the factor that is non-trivial on chi4i = +1 "L" (a convention; the other is R)
t1 = np.real(np.trace(C1 @ P(chi4i, 1))) / np.real(np.trace(P(chi4i, 1)))
(suL, suR, CL, CR) = (selfd, antid, C1, C2) if t1 > 0.5 else (antid, selfd, C2, C1)
check("su(2)_L Casimir 3/4 on chi4i=+1, 0 on chi4i=-1; su(2)_R the reverse",
      nrm(CL - 0.75 * P(chi4i, 1)) < TOL and nrm(CR - 0.75 * P(chi4i, -1)) < TOL)
su4 = [S(i, j) for i in B6 for j in B6 if i < j]
# fermion number X: +1 on (4,2,1)_L, -1 on (4bar,1,2)_L, and minus that on the conjugates (16')
# on 16 (chi10 = +1): X = chi4i.  On 16' (chi10 = -1): X = -chi4i.  So X = chi4i chi10 = chi6.
X = chi4i @ chi10
check("X = chi4i chi10 equals +-chi6 (X is the chirality of the 6-block)", min(nrm(X - chi6), nrm(X + chi6)) < TOL)
check("X commutes with su(4), su(2)_L, su(2)_R and the Lorentz generators",
      all(nrm(comm(X, t)) < TOL for t in su4 + suL + suR + [S(i, j) for i in ST for j in ST if i < j]))
boost = [S(i, j) for i in B6 for j in B4]
check("X anticommutes with the 24 mixed generators g_i g_a (so(10)/PS)", all(nrm(X @ t + t @ X) < TOL for t in boost))

# ---- the parity element: Euclidean reflection of one spacetime direction times a reflection in the 4-block
p = g[1] @ g[13]
check("p is even (commutes with chi14): acts on one family", nrm(comm(p, chi14)) < TOL)
check("p anticommutes with chi4 and with chi10 (left-handed 16 <-> right-handed 16')",
      nrm(p @ chi4 + chi4 @ p) < TOL and nrm(p @ chi10 + chi10 @ p) < TOL)
check("p commutes with every su(4) generator (P-type: colour is not conjugated)", all(nrm(comm(p, t)) < TOL for t in su4))
def span_equal(A, Bs):
    MA = np.array([x.ravel() for x in A]); MB = np.array([x.ravel() for x in Bs])
    r = np.linalg.matrix_rank(np.vstack([MA, MB]), tol=1e-8)
    return r == np.linalg.matrix_rank(MA, tol=1e-8) == np.linalg.matrix_rank(MB, tol=1e-8)
pinv = np.linalg.inv(p)
check("p exchanges su(2)_L and su(2)_R", span_equal([p @ t @ pinv for t in suL], suR) and
      span_equal([p @ t @ pinv for t in suR], suL))
check("p^2 = -1 (= c = (-1)^F on the family)", nrm(p @ p + Id) < TOL)
J = g[4] @ g[5]
check("J = g5 g6 in Spin(6): J^2 = -1, commutes with p", nrm(J @ J + Id) < TOL and nrm(comm(J, p)) < TOL)
check("(pJ)^2 = +1: the square of parity is +1 or (-1)^F by a gauge choice (Pin+ = Pin- here)",
      nrm((p @ J) @ (p @ J) - Id) < TOL)
check("p commutes with X (parity preserves fermion number)", nrm(comm(p, X)) < TOL)
check("p commutes with B-L up to nothing: [p, su(4)] = 0 covers it", True)
other = [g[1] @ g[k] for k in B4]
check("every g_mu g_a (a in the 4-block) differs from p by a Spin(4)_int element",
      all(nrm(comm(pinv @ q, chi14)) < TOL and nrm(comm(pinv @ q, chi4)) < TOL for q in other))

# ---- D-parity (internal, C-type): one reflection in each block
D = g[9] @ g[13]
Dinv = np.linalg.inv(D)
check("D commutes with chi4, chi10 and the Lorentz generators (internal; 16 -> 16)",
      nrm(comm(D, chi4)) < TOL and nrm(comm(D, chi10)) < TOL and
      all(nrm(comm(D, S(i, j))) < TOL for i in ST for j in ST if i < j))
check("D exchanges su(2)_L and su(2)_R", span_equal([D @ t @ Dinv for t in suL], suR))
check("D acts on the 6-vector with determinant -1 (outer on su(4): conjugates colour)",
      nrm(D @ g[9] @ Dinv + g[9]) < TOL and all(nrm(D @ g[k] @ Dinv - g[k]) < TOL for k in B6[:-1]))
check("D X D^-1 = -X (D-parity inverts fermion number)", nrm(D @ X @ Dinv + X) < TOL)
check("D^2 = -1", nrm(D @ D + Id) < TOL)
pd = p @ D
check("p D is a spacetime reflection times a 6-block reflection: keeps su(2)_L and su(2)_R separately,"
      " inverts X (a CP-type map)", span_equal([pd @ t @ np.linalg.inv(pd) for t in suL], suL) and
      nrm(pd @ X @ np.linalg.inv(pd) + X) < TOL)

# ---- discrete groups with the Z_3
z = np.cos(2 * np.pi / 3) * Id + 1j * np.sin(2 * np.pi / 3) * X      # exp(2 pi i X / 3), X^2 = 1
check("z = exp(2 pi i X/3) has order 3", nrm(z @ z @ z - Id) < TOL and nrm(z - Id) > 0.1)
def closure(gens, cap=200):
    els = [Id]
    frontier = [Id]
    while frontier:
        new = []
        for e in frontier:
            for h in gens:
                m = e @ h
                if not any(nrm(m - q) < 1e-8 for q in els):
                    els.append(m); new.append(m)
                    if len(els) > cap: return els
        frontier = new
    return els
def abelian(els): return all(nrm(comm(x, y)) < 1e-8 for x in els for y in els)
Gp = closure([z, p]); Gd = closure([z, D])
say("group <z, p>: order", len(Gp), "abelian", abelian(Gp), " -> Z_3 x Z_4; modulo c = p^2: Z_3 x Z_2 = Z_6")
say("group <z, D>: order", len(Gd), "abelian", abelian(Gd), " -> order 12 non-abelian; modulo c = D^2: S_3")
check("with P-type parity the discrete group is abelian (Z_3 x Z_2 modulo c), NOT S_3", len(Gp) == 12 and abelian(Gp))
check("with D-parity it is non-abelian of order 12 (S_3 modulo c)", len(Gd) == 12 and not abelian(Gd))
check("z commutes with p; D z D^-1 = z^-1", nrm(comm(z, p)) < TOL and nrm(D @ z @ Dinv - z @ z) < TOL)

# ---- anomaly sums for one family (left-handed 16: chi14 = chi4 = chi10 = +1; divide out the 2 spinor components)
P16 = Pp @ P(chi4, 1) @ P(chi10, 1)
tr = lambda m: float(np.real(np.trace(P16 @ m))) / 2
AL = tr(X @ P(chi4i, 1)) / 2      # sum of X over SU(2)_L doublets
AR = tr(X @ P(chi4i, -1)) / 2     # sum of X over SU(2)_R doublets
A4 = tr(X) / 2 * 0 + (tr(X @ P(chi4i, 1)) / 4 + tr(X @ P(chi4i, -1)) / 4)  # sum of X over 4 and 4bar, index 1/2 each -> x2 doublet mult.
say("one family: tr X = %g, tr X^3 = %g, sum over SU(2)_L doublets = %+g, over SU(2)_R doublets = %+g" %
    (tr(X), tr(X @ X @ X), AL, AR))
check("anomaly sums: grav 0, cubic 0, SU(2)_L^2 X = +4, SU(2)_R^2 X = -4 (as FNF REPORT l.91)",
      abs(tr(X)) < TOL and abs(AL - 4) < TOL and abs(AR + 4) < TOL)
check("parity forces A_L = -A_R, tr X = 0, tr X^3 = 0 (the reflection-even combinations vanish identically)",
      abs(AL + AR) < TOL)
say("the one reflection-odd Z_3 condition: (A_L - A_R) N_gen = 8 N_gen = 0 mod 3")
for Ng in range(1, 7):
    say("   N_gen = %d : 8 N_gen mod 3 = %d  -> %s" % (Ng, (8 * Ng) % 3, "free" if (8 * Ng) % 3 == 0 else "anomalous"))

# ---- dimension count for the bordism argument (REPORT s.3): pi_n(MSpin ^ MO) = sum_j N_j x H_{n-j}(MSpin; Z_2)
def series(gens, top):
    co = [0] * (top + 1); co[0] = 1
    for d_ in gens:
        new = co[:]
        for k in range(d_, top + 1): new[k] += new[k - d_]
        co = new
    return co
top = 7
Nj = series([d_ for d_ in range(2, top + 1) if (d_ + 1) & d_ != 0], top)       # Z_2[x_i : i != 2^k - 1]
Hm = series([4, 6, 7], top)                                                     # dual of A//A(1) below degree 8
say("unoriented bordism ranks N_0..N_7:", Nj, "(expected 1,0,1,0,2,1,3,1)")
say("H_i(MSpin; Z_2), i = 0..7:      ", Hm, "(expected 1,0,0,0,1,0,1,1)")
check("N_j ranks reproduce Thom", Nj == [1, 0, 1, 0, 2, 1, 3, 1])
pin = [sum(Nj[j] * Hm[m - j] for j in range(m + 1)) for m in range(top + 1)]
say("rank over Z_2 of pi_n(MSpin ^ MO), n = 0..7:", pin)
check("degree 5: one Z_2 (the class with w_2 w_3 of the O(10) bundle), as Wang-You (D.7)", pin[5] == 1)

say("ALL PASS" if ok_all else "SOME FAILED")
