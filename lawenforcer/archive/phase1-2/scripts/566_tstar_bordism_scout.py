#!/usr/bin/env python3
"""Script 566 -- the T* bordism scout (mod-2 bordism arc, stage 1 of 4).

Executes BORDISM_TSTAR_SCOUT_GATE_v94.md (registration frozen before
evaluation; hand scout disclosed there, including the declared DIVERGENCE
from the handoff prompt: this scout expects NO genuine differential in
range d <= 5, and K3 tests exactly that).

K5 guard (gate 523, verbatim): no bordism group may be imported or
asserted.  Here EVERYTHING at the BT* level is exhibited: the 4-periodic
free resolution of Z over Z[T*] is CONSTRUCTED (d1, d2 by Fox calculus;
d3 SOLVED as a Lambda-cyclic generator of ker d2; d4 = the norm) and its
exactness VERIFIED by SNF lattice-equality at every spot including the
periodic seam.  H_*(BT*; Z) and H_*(BT*; Z/2) are then READ OFF the
augmented complexes, the AHSS E^2 page is assembled, and every
differential touching total degree <= 5 is enumerated and classified.
Point coefficients Omega^spin_t(pt) are declared inputs (X6 idiom).

stdlib only.  Exact integer arithmetic throughout.  Deterministic.
"""
from __future__ import annotations

from fractions import Fraction as F
from math import gcd

PASSED = FAILED = ASSERTED = 0


def check(name, cond, detail=""):
    global PASSED, FAILED
    ok = bool(cond)
    PASSED, FAILED = PASSED + ok, FAILED + (not ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", name,
                         (" -- " + detail) if detail else ""))


def assert_note(name, text):
    global ASSERTED
    ASSERTED += 1
    print("[ASSERT] %s -- %s" % (name, text))


# ===================================================================== T1
# The group model: T* as 24 explicit rational quaternions.
print("=" * 72)
print("T1 -- the group model")
print("=" * 72)


def q_mul(p, q):
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return (a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2)


def q_inv(p):
    a, b, c, d = p
    n = a * a + b * b + c * c + d * d
    return (a / n, -b / n, -c / n, -d / n)


ONE = (F(1), F(0), F(0), F(0))
S_GEN = (F(1, 2), F(1, 2), F(1, 2), F(1, 2))
T_GEN = (F(1, 2), F(1, 2), F(1, 2), F(-1, 2))


def closure(gens):
    els = {ONE}
    frontier = [ONE]
    while frontier:
        nxt = []
        for x in frontier:
            for g in gens:
                y = q_mul(x, g)
                if y not in els:
                    els.add(y)
                    nxt.append(y)
        frontier = nxt
    return els


Tset = closure([S_GEN, T_GEN])
Tlist = sorted(Tset)
IDX = {g: i for i, g in enumerate(Tlist)}
N_G = len(Tlist)
check("T1a |<s,t>| = 24 (closure of s = (1+i+j+k)/2, t = (1+i+j-k)/2)",
      N_G == 24)


def q_pow(p, k):
    r = ONE
    for _ in range(k):
        r = q_mul(r, p)
    return r


MINUS1 = (F(-1), F(0), F(0), F(0))
ST = q_mul(S_GEN, T_GEN)
check("T1b s^3 = t^3 = (st)^2 = -1 in the model (the <2,3,3> relations)",
      q_pow(S_GEN, 3) == MINUS1 and q_pow(T_GEN, 3) == MINUS1
      and q_mul(ST, ST) == MINUS1, "st = %s" % (ST,))

Q8 = {(F(e), F(0), F(0), F(0)) for e in (1, -1)} \
    | {(F(0), F(e), F(0), F(0)) for e in (1, -1)} \
    | {(F(0), F(0), F(e), F(0)) for e in (1, -1)} \
    | {(F(0), F(0), F(0), F(e)) for e in (1, -1)}
comms = set()
for g in Tlist:
    for h in Tlist:
        comms.add(q_mul(q_mul(g, h), q_mul(q_inv(g), q_inv(h))))
comm_sub = closure(list(comms))
check("T1c the commutator subgroup [T*,T*] = Q8 (closure of all "
      "commutators; 8 elements; the three imaginary axes and +-1)",
      comm_sub == Q8 and Q8 <= Tset)
check("T1d Ab(T*) = Z/3 (quotient order 24/8 = 3, prime => cyclic)",
      len(Tset) // len(comm_sub) == 3)

# deck-coset label (T*/Q8 = Z/3), as in sc.221 PART B
W_Q = q_mul(S_GEN, S_GEN)      # s^2, an order-3 element


def coset_label(g):
    if g in Q8:
        return 0
    if q_mul(q_inv(W_Q), g) in Q8:
        return 1
    return 2


LBL = {g: coset_label(g) for g in Tlist}
hom_ok = all(LBL[q_mul(g, h)] == (LBL[g] + LBL[h]) % 3
             for g in Tlist for h in Tlist)
sizes = [sum(1 for g in Tlist if LBL[g] == c) for c in (0, 1, 2)]
check("T1e the coset label T* -> Z/3 is a homomorphism with fibres 8/8/8 "
      "(Q8 normal; the 221 PART B structure reproduced)",
      hom_ok and sizes == [8, 8, 8])

# ===================================================================== SNF
# Exact integer Smith normal form with transform tracking:
#   S = Uinv * A * V,  Ufwd = Uinv^{-1}  (all unimodular, exact).


def snf_full(Ain):
    A = [row[:] for row in Ain]
    m = len(A)
    n = len(A[0]) if m else 0
    Uinv = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    Ufwd = [[1 if i == j else 0 for j in range(m)] for i in range(m)]
    V = [[1 if i == j else 0 for j in range(n)] for i in range(n)]

    def row_add(dst, src, q):          # row dst += q * row src
        A[dst] = [a + q * b for a, b in zip(A[dst], A[src])]
        Uinv[dst] = [a + q * b for a, b in zip(Uinv[dst], Uinv[src])]
        for r in range(m):             # Ufwd: col src -= q * col dst
            Ufwd[r][src] -= q * Ufwd[r][dst]

    def row_swap(i, j):
        A[i], A[j] = A[j], A[i]
        Uinv[i], Uinv[j] = Uinv[j], Uinv[i]
        for r in range(m):
            Ufwd[r][i], Ufwd[r][j] = Ufwd[r][j], Ufwd[r][i]

    def row_neg(i):
        A[i] = [-a for a in A[i]]
        Uinv[i] = [-a for a in Uinv[i]]
        for r in range(m):
            Ufwd[r][i] = -Ufwd[r][i]

    def col_add(dst, src, q):          # col dst += q * col src
        for r in range(m):
            A[r][dst] += q * A[r][src]
        for r in range(n):
            V[r][dst] += q * V[r][src]

    def col_swap(i, j):
        for r in range(m):
            A[r][i], A[r][j] = A[r][j], A[r][i]
        for r in range(n):
            V[r][i], V[r][j] = V[r][j], V[r][i]

    r = 0
    while r < min(m, n):
        piv = None
        best = None
        for i in range(r, m):
            for j in range(r, n):
                if A[i][j] != 0 and (best is None or abs(A[i][j]) < best):
                    best, piv = abs(A[i][j]), (i, j)
        if piv is None:
            break
        pi, pj = piv
        if pi != r:
            row_swap(r, pi)
        if pj != r:
            col_swap(r, pj)
        if A[r][r] < 0:
            row_neg(r)
        dirty = False
        for i in range(r + 1, m):
            if A[i][r] != 0:
                q = A[i][r] // A[r][r]
                row_add(i, r, -q)
                if A[i][r] != 0:
                    dirty = True
        for j in range(r + 1, n):
            if A[r][j] != 0:
                q = A[r][j] // A[r][r]
                col_add(j, r, -q)
                if A[r][j] != 0:
                    dirty = True
        if dirty or any(A[i][r] for i in range(r + 1, m)) \
                or any(A[r][j] for j in range(r + 1, n)):
            continue
        r += 1
    diag = [A[i][i] for i in range(min(m, n)) if A[i][i] != 0]
    return A, Uinv, Ufwd, V, len(diag), diag


def mat_mul(A, B):
    if not A or not B:
        return []
    n, k, m = len(A), len(B), len(B[0])
    Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) for col in Bt]
            for row in A]


def mat_vec(A, v):
    return [sum(a * b for a, b in zip(row, v)) for row in A]


def kernel_basis(A):
    """Integer basis (list of columns) of ker(A) for A acting on columns."""
    S, Uinv, Ufwd, V, rank, diag = snf_full(A)
    n = len(A[0]) if A else 0
    return [[V[r][j] for r in range(n)] for j in range(rank, n)], rank


class Fact:
    """Cached SNF factorization for integer solving A x = b."""

    def __init__(self, cols):
        # cols: list of columns (each a list); matrix n x k
        self.n = len(cols[0]) if cols else 0
        self.k = len(cols)
        A = [[cols[j][i] for j in range(self.k)] for i in range(self.n)]
        self.S, self.Uinv, self.Ufwd, self.V, self.rank, self.diag = \
            snf_full(A)

    def solve(self, b):
        """x with A x = b over Z, or None."""
        y = mat_vec(self.Uinv, b)
        w = [0] * self.k
        for i in range(self.n):
            d = self.S[i][i] if i < min(self.n, self.k) else 0
            if i < self.rank:
                if y[i] % d != 0:
                    return None
                w[i] = y[i] // d
            else:
                if y[i] != 0:
                    return None
        return mat_vec(self.V, w)


def lattice_equal(basis_fact, gen_cols):
    """im(gen_cols) == lattice with BASIS basis_fact?  (gens assumed to lie
    in the lattice; verified by integral solvability.)"""
    X = []
    for col in gen_cols:
        x = basis_fact.solve(col)
        if x is None:
            return False, "a generator is NOT in the lattice"
        X.append(x)
    Xm = [[X[j][i] for j in range(len(X))] for i in range(basis_fact.k)]
    _, _, _, _, rank, diag = snf_full(Xm)
    if rank != basis_fact.k:
        return False, "rank %d < %d" % (rank, basis_fact.k)
    if any(abs(d) != 1 for d in diag):
        return False, "index > 1 (divisors %s)" % diag
    return True, ""


# ===================================================================== T2
# The resolution.
print("\n" + "=" * 72)
print("T2 -- the 4-periodic free resolution, constructed and verified")
print("=" * 72)

GEN = {"s": S_GEN, "t": T_GEN, "S": q_inv(S_GEN), "T": q_inv(T_GEN)}
R1 = "sssTSTS"          # s^3 (st)^-2
R2 = "tttTSTS"          # t^3 (st)^-2


def word_value(w):
    v = ONE
    for ch in w:
        v = q_mul(v, GEN[ch])
    return v


check("T2a both relators evaluate to the identity in the model",
      word_value(R1) == ONE and word_value(R2) == ONE)


def lam_add(a, b, sign=1):
    out = dict(a)
    for g, c in b.items():
        out[g] = out.get(g, 0) + sign * c
        if out[g] == 0:
            del out[g]
    return out


def lam_mul(a, b):
    out = {}
    for g, c in a.items():
        for h, d in b.items():
            gh = q_mul(g, h)
            out[gh] = out.get(gh, 0) + c * d
            if out[gh] == 0:
                del out[gh]
    return out


def fox(word, x):
    """Fox derivative d(word)/d(x) in Lambda; x in {'s','t'}."""
    res = {}
    prefix = ONE
    xinv = x.upper()
    for ch in word:
        g = GEN[ch]
        if ch == x:
            res = lam_add(res, {prefix: 1})
        elif ch == xinv:
            res = lam_add(res, {q_mul(prefix, g): 1}, sign=-1)
        prefix = q_mul(prefix, g)
    return res


# Lambda-matrices for the differentials (right-multiplication convention:
# a map Lambda^m -> Lambda^n is an m x n matrix; x |-> x . M).
D1_LAM = [[{S_GEN: 1, ONE: -1}], [{T_GEN: 1, ONE: -1}]]     # 2 x 1
D2_LAM = [[fox(R1, "s"), fox(R1, "t")],
          [fox(R2, "s"), fox(R2, "t")]]                     # 2 x 2

# Fox fundamental identity: sum_x (dr/dx)(x - 1) = r - 1 = 0 in Lambda
fox_ok = True
for r_i in range(2):
    tot = {}
    for x_j in range(2):
        tot = lam_add(tot, lam_mul(D2_LAM[r_i][x_j], D1_LAM[x_j][0]))
    if tot != {}:
        fox_ok = False
check("T2b the Fox fundamental identity: d2 . d1 = 0 in Lambda "
      "(sum_x (dr/dx)(x-1) = r - 1, and both relators die in the group)",
      fox_ok)


def big_matrix(M_lam, m, n):
    """Integer matrix (24n x 24m) of x |-> x.M on coordinates."""
    B = [[0] * (24 * m) for _ in range(24 * n)]
    for i in range(m):
        for j in range(n):
            lam = M_lam[i][j]
            for g in Tlist:
                gi = IDX[g]
                for u, c in lam.items():
                    h = q_mul(g, u)
                    B[24 * j + IDX[h]][24 * i + gi] += c
    return B


D1 = big_matrix(D1_LAM, 2, 1)          # 24 x 48
D2 = big_matrix(D2_LAM, 2, 2)          # 48 x 48
NORM = {g: 1 for g in Tlist}
D4 = big_matrix([[NORM]], 1, 1)        # 24 x 24 (all ones)

# exactness at F0: im(d1) = ker(eps)
EPS = [[1] * 24]
kerE, rkE = kernel_basis(EPS)
factE = Fact(kerE)
d1cols = [[D1[r][c] for r in range(24)] for c in range(48)]
eqF0, why0 = lattice_equal(factE, d1cols)
check("T2c exactness at F0: im(d1) = ker(eps) (the augmentation ideal, "
      "rank 23)", eqF0 and len(kerE) == 23, why0)

# exactness at F1: im(d2) = ker(D1)
zero_check = all(v == 0 for row in mat_mul(D1, D2) for v in row)
ker1, rk1 = kernel_basis(D1)
fact1 = Fact(ker1)
d2cols = [[D2[r][c] for r in range(48)] for c in range(48)]
eqF1, why1 = lattice_equal(fact1, d2cols)
check("T2d exactness at F1: D1.D2 = 0 and im(d2) = ker(d1) "
      "(rank ker = %d, expect 25)" % len(ker1),
      zero_check and eqF1 and len(ker1) == 25, why1)

# d3: solve for a Lambda-cyclic generator of K = ker(D2)
ker2, rk2 = kernel_basis(D2)
fact2 = Fact(ker2)
check("T2e-0 rank bookkeeping: rank(d2) = 25, ker(d2) rank 23",
      rk2 == 25 and len(ker2) == 23)

# left action of g on Lambda^2 coordinates (block permutation)
PERM = {}
for g in Tlist:
    p = [0] * 48
    for blk in range(2):
        for h in Tlist:
            p[24 * blk + IDX[q_mul(g, h)]] = 0  # placeholder
    PERM[g] = p
# build properly: coordinate (blk, h) of g.x picks up x_(blk, g^{-1} h)


def act(g, vec):
    giv = q_inv(g)
    out = [0] * 48
    for blk in range(2):
        for h in Tlist:
            out[24 * blk + IDX[h]] = vec[24 * blk + IDX[q_mul(giv, h)]]
    return out


# K/IK: the module coinvariants (in K-coordinates)
Mg = {}
ok_int = True
for g in Tlist:
    cols = []
    for j in range(23):
        x = fact2.solve(act(g, ker2[j]))
        if x is None:
            ok_int = False
            x = [0] * 23
        cols.append(x)
    Mg[g] = cols                        # columns of the action matrix
check("T2e-1 K = ker(d2) is Gamma-stable and the action is integral in "
      "the K-basis (24 x 23 solves, all integer)", ok_int)

ik_cols = []
for g in Tlist:
    for x0 in ("s", "t"):
        base = GEN[x0]
        for j in range(23):
            v_gen = Mg[base][j]                       # (x0).e_j in K-coords
            col = [v_gen[r] - (1 if r == j else 0) for r in range(23)]
            gcol = mat_vec([[Mg[g][c][r] for c in range(23)]
                            for r in range(23)], col)
            ik_cols.append(gcol)
IKm = [[c[r] for c in ik_cols] for r in range(23)]
_, _, UfwdIK, _, rkIK, diagIK = snf_full(IKm)
nontriv = [d for d in diagIK if abs(d) != 1]
print("    [info] K/IK invariant factors: rank %d, torsion %s"
      % (23 - rkIK, nontriv))
CAND = []
if rkIK == 23 and len(nontriv) == 1:
    pos = diagIK.index(nontriv[0])
    v_lift_K = [UfwdIK[r][pos] for r in range(23)]
    v_lift = [sum(ker2[j][r] * v_lift_K[j] for j in range(23))
              for r in range(48)]
    CAND.append(("K/IK generator lift", v_lift))
for j in range(23):
    CAND.append(("kernel-basis column %d" % j, ker2[j]))
for a in range(23):
    for b in range(a + 1, 23):
        CAND.append(("column sum %d+%d" % (a, b),
                     [x + y for x, y in zip(ker2[a], ker2[b])]))

d3_vec = None
d3_src = None
for name, v in CAND:
    orbit = [act(g, v) for g in Tlist]
    eq, why = lattice_equal(fact2, orbit)
    if eq:
        d3_vec, d3_src = v, name
        break
check("T2e THE d3 SOLVE: a Lambda-cyclic generator of ker(d2) exists -- "
      "the 24-element orbit spans the full rank-23 kernel lattice "
      "(index 1)", d3_vec is not None,
      "found via: %s; K/IK = Z/%s" % (d3_src, nontriv[0] if nontriv
                                      else "?"))

if d3_vec is None:
    print("K1 FIRED -- no cyclic generator; Exit 3.")
    print("Script 566: %d/%d computed checks passed, %d asserted."
          % (PASSED, PASSED + FAILED, ASSERTED))
    raise SystemExit(1)

D3_LAM = [[{}, {}]]
for blk in range(2):
    lam = {}
    for h in Tlist:
        c = d3_vec[24 * blk + IDX[h]]
        if c:
            lam[h] = c
    D3_LAM[0][blk] = lam
D3 = big_matrix(D3_LAM, 1, 2)          # 48 x 24

aug3 = [sum(D3_LAM[0][blk].values()) for blk in range(2)]
z23 = all(v == 0 for row in mat_mul(D2, D3) for v in row)
z34 = all(v == 0 for row in mat_mul(D3, D4) for v in row)
z45 = all(v == 0 for row in mat_mul(D4, D1) for v in row)
check("T2f all remaining composites vanish: D2.D3 = 0, D3.D4 = 0, "
      "D4.D1 = 0 (periodic seam), and aug(d3) = (0,0)",
      z23 and z34 and z45 and aug3 == [0, 0])

ker3, rk3 = kernel_basis(D3)
fact3 = Fact(ker3)
d4cols = [[D4[r][c] for r in range(24)] for c in range(24)]
eqF3, why3 = lattice_equal(fact3, d4cols)
check("T2g exactness at F3: ker(d3) has rank 1 and equals im(d4) = Z.N "
      "(the norm column)", eqF3 and len(ker3) == 1, why3)

ker4, rk4 = kernel_basis(D4)
fact4 = Fact(ker4)
eqF4, why4 = lattice_equal(fact4, d1cols)
check("T2h exactness at F4 (the seam): ker(d4) = im(d1) -- the SAME d1 "
      "matrix continues the resolution, so the period-4 complex closes "
      "with identical matrices and the infinite resolution is verified",
      eqF4 and len(ker4) == 23, why4)

# ===================================================================== T3
# Homology with Z and Z/2 coefficients from the augmented complexes.
print("\n" + "=" * 72)
print("T3 -- H_*(BT*; Z) and H_*(BT*; Z/2), read off the resolution")
print("=" * 72)


def aug_small(M_lam, m, n):
    """n x m integer matrix of the augmented map Z^m -> Z^n."""
    return [[sum(M_lam[i][j].values()) for i in range(m)]
            for j in range(n)]


A1 = aug_small(D1_LAM, 2, 1)           # 1 x 2  (zero)
A2 = aug_small(D2_LAM, 2, 2)           # 2 x 2  (exponent matrix, transposed)
A3 = aug_small(D3_LAM, 1, 2)           # 2 x 1  (zero)
A4 = aug_small([[NORM]], 1, 1)         # [24]
SMALL = [A1, A2, A3, A4]
DIMS = [1, 2, 2, 1]                    # Z-ranks of C_0..C_3 (period 4)
print("    [info] aug(d1) = %s, aug(d2) = %s, aug(d3) = %s, aug(d4) = %s"
      % (A1, A2, A3, A4))


def small_map(s):
    """The augmented boundary C_s -> C_{s-1} (s >= 1)."""
    return SMALL[(s - 1) % 4]


def dim_C(s):
    return DIMS[s % 4]


def homology_Z(s):
    """(free_rank, sorted tuple of invariant factors > 1) of H_s."""
    if s == 0:
        Aout = [[0] for _ in range(0)]  # zero map out of C_0
        K = [[1 if i == j else 0 for i in range(1)] for j in range(1)]
        K = [[1]]
        kb = [[1]]
    else:
        Aout = small_map(s)
        kb, _ = kernel_basis(Aout)
    if not kb:
        return (0, ())
    factK = Fact(kb)
    Ain = small_map(s + 1)
    incols = [[Ain[r][c] for r in range(len(Ain))]
              for c in range(dim_C(s + 1))]
    X = []
    for col in incols:
        x = factK.solve(col)
        if x is None:
            return None
        X.append(x)
    Xm = [[X[j][i] for j in range(len(X))] for i in range(factK.k)] \
        if X else [[] for _ in range(factK.k)]
    if X:
        _, _, _, _, rank, diag = snf_full(Xm)
    else:
        rank, diag = 0, []
    free = factK.k - rank
    tors = tuple(sorted(abs(d) for d in diag if abs(d) != 1))
    return (free, tors)


HZ = {}
for s in range(0, 10):
    HZ[s] = homology_Z(s)
    print("    [info] H_%d(BT*; Z) = free^%d + %s" % (s, HZ[s][0],
                                                      list(HZ[s][1])))

check("T3a the integral table: H_0 = Z; H_s = Z/3, 0, Z/24, 0 repeating "
      "with period 4 for s = 1..8 (all finite in positive degree)",
      HZ[0] == (1, ()) and
      all(HZ[s] == (0, (3,)) for s in (1, 5)) and
      all(HZ[s] == (0, ()) for s in (2, 4, 6, 8)) and
      all(HZ[s] == (0, (24,)) for s in (3, 7)) and
      HZ[9] == (0, (3,)))
check("T3b THE K2 ANCHOR: H_1 from the resolution = Z/3 = Ab(T*) "
      "computed independently from the group (T1d)",
      HZ[1] == (0, (3,)))
check("T3c H_3 = Z/24 with the 24 arising as aug(N) = |T*| "
      "(ker(aug d3) = Z, im(aug d4) = 24Z)", HZ[3] == (0, (24,))
      and A4[0][0] == 24)


def gf2_rank(M):
    rows = [int("".join("1" if x % 2 else "0" for x in row), 2)
            for row in M if any(x % 2 for x in row)]
    r = 0
    while rows:
        piv = max(rows)
        if piv == 0:
            break
        rows.remove(piv)
        rows = [x ^ piv if (x ^ piv) < x else x for x in rows]
        rows = [x for x in rows if x]
        r += 1
    return r


def homology_F2(s):
    if s == 0:
        rank_out = 0
        dim_ker = 1
    else:
        Aout = small_map(s)
        rank_out = gf2_rank(Aout)
        dim_ker = dim_C(s) - rank_out
    Ain = small_map(s + 1)
    rank_in = gf2_rank(Ain)
    return dim_ker - rank_in


HF2 = {s: homology_F2(s) for s in range(0, 10)}
print("    [info] dim H_s(BT*; Z/2), s = 0..9:",
      [HF2[s] for s in range(10)])
check("T3d the mod-2 table: dim H_s(;Z/2) = 1,0,0,1,1,0,0,1,1,0 for "
      "s = 0..9 -- the Z/2 columns sit at s = 0 and s = 3,4 mod 4",
      [HF2[s] for s in range(10)] == [1, 0, 0, 1, 1, 0, 0, 1, 1, 0])


def uct_dim(s):
    free, tors = HZ[s]
    prev_tors = HZ[s - 1][1] if s >= 1 else ()
    return free + sum(1 for d in tors if d % 2 == 0) \
        + sum(1 for d in prev_tors if d % 2 == 0)


check("T3e UCT cross-check: dim H_s(;Z/2) = dim(H_s x Z/2) + "
      "dim Tor(H_{s-1}, Z/2) for every s <= 9",
      all(HF2[s] == uct_dim(s) for s in range(10)))

# ===================================================================== T4
# The AHSS E^2 page (reduced).
print("\n" + "=" * 72)
print("T4 -- the E^2 page (reduced), total degree <= 6")
print("=" * 72)
OMEGA_PT = {0: "Z", 1: "Z/2", 2: "Z/2", 3: "0", 4: "Z", 5: "0"}
assert_note("T4-0", "Omega^spin_t(pt) = (Z, Z/2, Z/2, 0, Z, 0) for "
                    "t = 0..5 are DECLARED INPUTS (X6/553 idiom: point "
                    "coefficients standard, BGamma answers exhibited); "
                    "the AHSS scaffolding (first-quadrant E^2 = "
                    "H_s(X; Omega_t) converging to Omega_{s+t}(X), "
                    "reduced version splitting off the point) is the "
                    "same standard machinery gate 553 used.")


def entry(s, t):
    """Invariant factors of reduced E^2_{s,t} (tuple; () = 0)."""
    if s <= 0 or t < 0 or t > 5:
        return ()
    om = OMEGA_PT[t]
    if om == "0":
        return ()
    if om == "Z":
        free, tors = HZ[s]
        return tors if free == 0 else tors + ("Z",) * free
    return (2,) * HF2[s]


table = {}
for s in range(1, 9):
    for t in range(0, 6):
        if s + t <= 7:
            e = entry(s, t)
            if e:
                table[(s, t)] = e
print("    [info] non-zero reduced E^2 entries, total degree <= 7:")
for (s, t) in sorted(table):
    print("        (%d,%d): %s   [total %d]" % (s, t, table[(s, t)], s + t))

EXPECT_5 = {(1, 0): (3,), (3, 0): (24,), (3, 1): (2,),
            (5, 0): (3,), (4, 1): (2,), (3, 2): (2,), (1, 4): (3,)}
got_5 = {k: v for k, v in table.items() if k[0] + k[1] <= 5}
check("T4a the census in range (K4): the reduced entries of total degree "
      "<= 5 are EXACTLY the scouted seven: (1,0)=Z/3; (3,0)=Z/24; "
      "(3,1)=Z/2; (5,0)=Z/3, (4,1)=Z/2, (3,2)=Z/2, (1,4)=Z/3",
      got_5 == EXPECT_5, str(got_5))

# ===================================================================== T5
# The differential census.
print("\n" + "=" * 72)
print("T5 -- the differential census (every d_r touching degree <= 5)")
print("=" * 72)


def exponent(e):
    if not e or "Z" in e:
        return 0                        # 0 = infinite/free marker
    x = 1
    for d in e:
        x = x * d // gcd(x, d)
    return x


genuine = []
n_zero_t = n_zero_s = n_coprime = 0
for (s, t) in sorted(k for k in table if k[0] + k[1] <= 5):
    src = table[(s, t)]
    for r in range(2, 8):
        # outgoing d_r: (s,t) -> (s-r, t+r-1)
        ts, tt = s - r, t + r - 1
        if tt <= 5:
            tgt = entry(ts, tt)
            lab = "d%d (%d,%d)->(%d,%d)" % (r, s, t, ts, tt)
            if not tgt:
                n_zero_t += 1
            elif gcd(exponent(src), exponent(tgt)) == 1 \
                    and exponent(src) != 0 and exponent(tgt) != 0:
                n_coprime += 1
                print("    [info] %s: coprime-zero (%s -> %s)"
                      % (lab, src, tgt))
            else:
                genuine.append((lab, src, tgt))
        # incoming d_r: (s+r, t-r+1) -> (s,t)
        ss, st_ = s + r, t - r + 1
        if st_ >= 0 and ss <= 8:
            sr = entry(ss, st_)
            lab = "d%d (%d,%d)->(%d,%d)" % (r, ss, st_, s, t)
            if not sr:
                n_zero_s += 1
            elif gcd(exponent(sr), exponent(src)) == 1 \
                    and exponent(sr) != 0 and exponent(src) != 0:
                n_coprime += 1
                print("    [info] %s: coprime-zero (%s -> %s)"
                      % (lab, sr, src))
            else:
                genuine.append((lab, sr, src))

print("    [info] classified: %d zero-target, %d zero-source, %d "
      "coprime-zero, %d GENUINE" % (n_zero_t, n_zero_s, n_coprime,
                                    len(genuine)))
check("T5a THE COLLAPSE (K3): no genuine differential touches total "
      "degree <= 5 -- every candidate has zero source, zero target, or "
      "coprime torsion (2-groups vs 3-groups); E^inf = E^2 in range",
      not genuine, "; ".join(g[0] for g in genuine))

out_of_range = []
for (s, t) in sorted(table):
    if s + t == 7 and t == 0:
        for r in (2, 3):
            ts, tt = s - r, t + r - 1
            tgt = entry(ts, tt)
            if tgt and gcd(exponent(table[(s, t)]), exponent(tgt)) > 1:
                out_of_range.append("d%d (%d,%d)->(%d,%d): %s -> %s"
                                    % (r, s, t, ts, tt, table[(s, t)],
                                       tgt))
check("T5b the scout's boundary is real: the FIRST genuine candidate "
      "sits outside range -- d3: (7,0) -> (4,2) with Z/24 -> Z/2 "
      "(gcd 2), affecting total degree 6 only",
      any("(7,0)->(4,2)" in x for x in out_of_range),
      "; ".join(out_of_range))

# ===================================================================== T6
# Assembly.
print("\n" + "=" * 72)
print("T6 -- the groups")
print("=" * 72)
by_deg = {}
for (s, t), e in table.items():
    if s + t <= 5:
        by_deg.setdefault(s + t, []).append(((s, t), e))
for d in sorted(by_deg):
    order = 1
    for _, e in by_deg[d]:
        for f in e:
            order *= f
    print("    [info] degree %d: entries %s, E^inf order %d"
          % (d, by_deg[d], order))

check("T6a single-entry degrees are EXTENSION-FREE: "
      "Omega~^spin_1(BT*) = Z/3, Omega~^spin_2 = 0, "
      "Omega~^spin_3 = Z/24, Omega~^spin_4 = Z/2",
      by_deg.get(1) == [((1, 0), (3,))] and 2 not in by_deg
      and by_deg.get(3) == [((3, 0), (24,))]
      and by_deg.get(4) == [((3, 1), (2,))])
ord5 = 1
for _, e in by_deg.get(5, []):
    for f in e:
        ord5 *= f
check("T6b degree 5: ORDER 36, graded pieces Z/3 (5,0) + Z/2 (4,1) + "
      "Z/2 (3,2) + Z/3 (1,4); extensions NOT resolved here (declared: "
      "2-part open, 3-part = stage 2 via the retract + g.565)",
      ord5 == 36 and len(by_deg.get(5, [])) == 4)

# ===================================================================== T7
# The retract (recorded for stage 2).
print("\n" + "=" * 72)
print("T7 -- the Z/3 retract")
print("=" * 72)
w = W_Q                                 # s^2
w2 = q_mul(w, w)
sub = {ONE, w, w2}
check("T7a w = s^2 has order 3, lies outside Q8, <w> meets Q8 trivially, "
      "and its coset label generates Z/3 => the composite "
      "Z/3 -> T* -> T*/Q8 is an ISOMORPHISM",
      q_mul(w, w2) == ONE and w != ONE and w not in Q8
      and sub & Q8 == {ONE} and LBL[w] in (1, 2)
      and {LBL[x] for x in sub} == {0, 1, 2})
assert_note("T7b", "functoriality of Omega~^spin_*(B-): the group "
                   "retraction Z/3 -> T* -> Z/3 = id induces a natural "
                   "SPLITTING Omega~^spin_*(BZ/3) (+) C_* = "
                   "Omega~^spin_*(BT*) -- recorded for stage 2, where "
                   "g.565's Z/9 exhibit rides this splitting into the "
                   "3-part of degree 5.  (Same grade as 553 T2's "
                   "functoriality step.)")

# ===================================================================== exit
print("\n" + "=" * 72)
if FAILED:
    verdict = "EXIT 3 -- MACHINERY (K1/K2/K4)"
elif genuine:
    verdict = "EXIT 2 -- CENSUS STANDS, COLLAPSE FAILS (K3)"
else:
    verdict = "EXIT 1 -- THE SKELETON STANDS"
print("VERDICT: %s" % verdict)
print("  EXHIBITED (nothing imported at the BGamma level): the 4-periodic")
print("    free resolution of Z over Z[T*] (d1/d2 Fox, d3 SOLVED cyclic,")
print("    d4 = norm; exactness SNF-verified at every spot incl. the")
print("    seam); H_*(BT*;Z) = Z/3, 0, Z/24, 0 period 4; H_*(;Z/2) = Z/2")
print("    at s = 0, 3, 4 mod 4 only.")
print("  THE PAGE: reduced degree <= 5 entries: (1,0) Z/3 | (3,0) Z/24 |")
print("    (3,1) Z/2 | (5,0) Z/3, (4,1) Z/2, (3,2) Z/2, (1,4) Z/3; every")
print("    differential in range dies structurally (2-vs-3 coprimality /")
print("    zero groups) => E^inf = E^2 in range.  The handoff's expected")
print("    'genuine dual-Sq^2 work' first appears at d3:(7,0)->(4,2),")
print("    total degree 6 -- outside range, as the disclosed scout said.")
print("  GROUPS: Omega~_1 = Z/3, Omega~_2 = 0, Omega~_3 = Z/24,")
print("    Omega~_4 = Z/2 (NEW vs the Z3 story), Omega~_5 of order 36")
print("    (graded Z/3+Z/2+Z/2+Z/3, extensions declared open).")
print("Script 566: %d/%d computed checks passed, %d asserted."
      % (PASSED, PASSED + FAILED, ASSERTED))
print("=" * 72)
raise SystemExit(0 if FAILED == 0 else 1)
