"""
Gate 380 -- exact-rational cross-check of gate 378 (ledger items C6 and C4).

Gate 378 verified prop:gauge-signature and prop:coset-killing-norms by float
diagonalisation (numpy eigvalsh, 4 checks) and fixed the coset table's mixed
normalisation.  This gate re-derives the same content -- plus the surrounding
claims -- from scratch in EXACT rational arithmetic: fractions.Fraction
throughout, signatures by symmetric congruence, no floating point anywhere,
and no reuse of 268_dewitt_signature_all_bases.py or 378's code.

Beyond 378's four checks, this certificate also pins:
  * the lambda-threshold behaviour of prop:sig, including the exact
    degeneracy at lambda = -1/4 (signature (6,3,1));
  * the g -> -g invariance as an ENTRYWISE identity of the Gram matrix
    (the "quadratic in g^{-1}" argument of the repaired (0,4) row);
  * the conformal direction h = g with G(g,g) = 4(1+4 lambda) exactly, in
    every base signature (why (10,0) is impossible below threshold);
  * the diagonal 4x4 block as I + lambda w w^T with D.w = (1+4 lambda) w;
  * the per-signature off-diagonal sign splits ((3,3), (2,4), (6,0));
  * kernel of the Killing map = o(3,1) by exact rank (10) + explicit
    annihilation of all six rotation/boost generators;
  * the diagonal-sector Killing Gram = 4I - 2J with Gram^2 = 16 I exactly
    (eigenvalues (+4,+4,+4,-4) without numerics);
  * the raw trace-combination norm -16 = 16(1+4 lambda).

RESIDUAL CARRIED FROM 378, FIXED ALONGSIDE THIS GATE: 378 corrected the
TABLE to Gram eigenvalues (+4/-4) and added the normalisation note, but the
PROOF body still read "giving G = -2 < 0, while its three orthogonal
(traceless-diagonal) partners keep G = +2" -- the same mixed-convention
numbers the table fix removed (-2 = 2(1+4 lambda) is a formula, not the norm
of any direction; the traceless-diagonal eigenvalues are +4).  The sentence
now states the raw norm -16 = 16(1+4 lambda), eigenvalue -4, partners +4.
Table, statement and the (6,4) total are untouched.
"""
from fractions import Fraction as Fr
from itertools import combinations

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

# ------------------------------------------------------------------ Sym^2 ---
# Basis order: (0,0),(1,1),(2,2),(3,3),(0,1),(0,2),(0,3),(1,2),(1,3),(2,3).
PAIRS = [(m, m) for m in range(4)] + list(combinations(range(4), 2))

def sym_basis():
    out = []
    for (m, n) in PAIRS:
        h = [[Fr(0)] * 4 for _ in range(4)]
        h[m][n] += 1
        if m != n:
            h[n][m] += 1
        out.append(h)
    return out

def G(g, lam, h, k):
    """DeWitt: g^{ma} g^{nb} h_{mn} k_{ab} + lam tr_g(h) tr_g(k), with g a
    diagonal sign pattern, so g^{-1} = g and tr_g(h) = sum_m g_m h_mm."""
    t1 = sum(g[m] * g[n] * h[m][n] * k[n][m] for m in range(4) for n in range(4))
    return t1 + lam * sum(g[m] * h[m][m] for m in range(4)) \
                    * sum(g[m] * k[m][m] for m in range(4))

def gram(g, lam):
    B = sym_basis()
    return [[G(g, lam, B[i], B[j]) for j in range(10)] for i in range(10)]

# --------------------------- exact signature by symmetric congruence --------
def signature(M):
    M = [row[:] for row in M]
    pos = neg = zero = 0
    while M:
        n = len(M)
        p = next((i for i in range(n) if M[i][i] != 0), None)
        if p is None:
            pq = next(((i, j) for i in range(n) for j in range(i + 1, n)
                       if M[i][j] != 0), None)
            if pq is None:
                zero += n
                break
            i, j = pq                    # hyperbolic pair: e_i -> e_i + e_j
            for k in range(n):
                M[i][k] = M[i][k] + M[j][k]
            for k in range(n):
                M[k][i] = M[k][i] + M[k][j]
            continue
        d = M[p][p]
        if d > 0:
            pos += 1
        else:
            neg += 1
        rest = [i for i in range(n) if i != p]
        M = [[M[i][j] - M[i][p] * M[p][j] / d for j in rest] for i in rest]
    return pos, neg, zero

LAM = Fr(-1, 2)
BASES = {"(1,3)": [1, -1, -1, -1], "(4,0)": [1, 1, 1, 1],
         "(2,2)": [1, 1, -1, -1], "(0,4)": [-1, -1, -1, -1]}

print("=" * 78)
print("Gate 380: exact-rational cross-check of prop:gauge-signature and")
print("          prop:coset-killing-norms (items C6 / C4; cf. gate 378)")
print("=" * 78)

print("\n-- A. the signature table, exact congruence, lambda = -1/2")
EXPECT = {"(1,3)": (6, 4), "(4,0)": (9, 1), "(2,2)": (5, 5), "(0,4)": (9, 1)}
for name, g in BASES.items():
    p, n, z = signature(gram(g, LAM))
    check("A1 base %s -> (%d,%d) nondegenerate, table %s"
          % (name, p, n, EXPECT[name]), (p, n) == EXPECT[name] and z == 0)

for lam in (LAM, Fr(-1, 10)):
    check("A2 g -> -g: Gram entrywise identical (lambda = %s)" % lam,
          gram(BASES["(4,0)"], lam) == gram(BASES["(0,4)"], lam))

for lam, exp, label in ((Fr(-6, 25), (7, 3, 0), "(7,3)"),
                        (Fr(-13, 50), (6, 4, 0), "(6,4)"),
                        (Fr(-1, 4), (6, 3, 1), "(6,3)+1 null")):
    check("A3 prop:sig Lorentzian, lambda = %s -> %s" % (lam, label),
          signature(gram(BASES["(1,3)"], lam)) == exp)

for name, g in BASES.items():
    hg = [[Fr(g[m]) if m == n else Fr(0) for n in range(4)] for m in range(4)]
    check("A4 conformal direction h = g: G = 4(1+4l) exactly, base %s" % name,
          all(G(g, lam, hg, hg) == 4 * (1 + 4 * lam)
              for lam in (LAM, Fr(-1, 3), Fr(1, 5))))

check("A5 Euclidean (4,0) reaches (10,0) only above threshold (lambda = -1/5)",
      signature(gram(BASES["(4,0)"], Fr(-1, 5))) == (10, 0, 0))

for name, g in BASES.items():
    D = [[(1 if m == n else 0) + LAM * g[m] * g[n] for n in range(4)]
         for m in range(4)]
    Dw = [sum(D[m][n] * g[n] for n in range(4)) for m in range(4)]
    check("A6 diagonal block = I + l w w^T: D.w = (1+4l) w and sig (3,1), "
          "base %s" % name,
          Dw == [(1 + 4 * LAM) * g[m] for m in range(4)]
          and signature(D) == (3, 1, 0))

def offdiag_signs(g):
    B = sym_basis()
    return sorted(1 if G(g, LAM, B[i], B[i]) > 0 else -1 for i in range(4, 10))

check("A7 off-diagonal splits: (1,3)->(3,3)",
      offdiag_signs(BASES["(1,3)"]) == [-1, -1, -1, 1, 1, 1])
check("A7 off-diagonal splits: (2,2)->(2,4)  [the corrected row's recipe]",
      offdiag_signs(BASES["(2,2)"]) == [-1, -1, -1, -1, 1, 1])
check("A7 off-diagonal splits: (4,0)->(6,0)",
      offdiag_signs(BASES["(4,0)"]) == [1, 1, 1, 1, 1, 1])

# ============================ B. the Killing sector ==========================
print("\n-- B. gl(4) Killing action at eta, exact norms")

ETA = [1, -1, -1, -1]
GL = BASES["(1,3)"]

def unit(i, j):
    m = [[Fr(0)] * 4 for _ in range(4)]
    m[i][j] = Fr(1)
    return m

def madd(X, Y, s=1):
    return [[X[m][n] + s * Y[m][n] for n in range(4)] for m in range(4)]

def xi(X):
    """xi_{mn} = eta_nn X_nm + eta_mm X_mn  (= X^T eta + eta X, eta diagonal)."""
    return [[ETA[n] * X[n][m] + ETA[m] * X[m][n] for n in range(4)]
            for m in range(4)]

ZERO4 = [[Fr(0)] * 4 for _ in range(4)]

cols = []
for a in range(4):
    for b in range(4):
        v = xi(unit(a, b))
        cols.append([v[m][n] for (m, n) in PAIRS])
mat = [[cols[c][r] for c in range(16)] for r in range(10)]

def rank(M):
    M = [row[:] for row in M]
    r = 0
    for c in range(len(M[0])):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        M[r] = [x / M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                M[i] = [M[i][j] - M[i][c] * M[r][j] for j in range(len(M[0]))]
        r += 1
    return r

RK = rank(mat)
check("B1 Killing map gl(4) -> Sym^2 has exact rank 10 (transitive at eta), "
      "nullity 6", RK == 10 and 16 - RK == 6)

rot = [(a, b) for a in range(1, 4) for b in range(1, 4) if a < b]
kills_rot = all(xi(madd(unit(a, b), unit(b, a), -1)) == ZERO4 for (a, b) in rot)
kills_boo = all(xi(madd(unit(0, i), unit(i, 0), +1)) == ZERO4
                for i in range(1, 4))
check("B2 all six o(3,1) generators (3 rotations, 3 boosts) are "
      "Killing-trivial => kernel = o(3,1) exactly", kills_rot and kills_boo)

S = {(i, j): madd(unit(i, j), unit(j, i), +1) for (i, j) in rot}
A = {i: madd(unit(0, i), unit(i, 0), -1) for i in range(1, 4)}
D = {m: unit(m, m) for m in range(4)}

check("B3 xi_{S_ij} = -2 f_ij and G = +8, all three spatial generators",
      all(xi(S[k])[k[0]][k[1]] == -2 and xi(S[k])[k[1]][k[0]] == -2
          and sum(x != 0 for row in xi(S[k]) for x in row) == 2
          and G(GL, LAM, xi(S[k]), xi(S[k])) == 8 for k in S))

check("B4 xi_{A_0i} = 2 f_0i (the repaired display; old text derived 0) "
      "and G = -8",
      all(xi(A[i])[0][i] == 2 and xi(A[i])[i][0] == 2
          and sum(x != 0 for row in xi(A[i]) for x in row) == 2
          and G(GL, LAM, xi(A[i]), xi(A[i])) == -8 for i in A))

check("B5 xi_{D_mu} = 2 eta_mumu f_mumu",
      all(xi(D[m])[m][m] == 2 * ETA[m]
          and sum(x != 0 for row in xi(D[m]) for x in row) == 1 for m in D))

Mg = [[G(GL, LAM, xi(D[m]), xi(D[n])) for n in range(4)] for m in range(4)]
check("B6 diagonal-sector Killing Gram = 4 delta - 2, all 16 entries",
      all(Mg[m][n] == (4 if m == n else 0) - 2 for m in range(4)
          for n in range(4)))
sq = [[sum(Mg[m][k] * Mg[k][n] for k in range(4)) for n in range(4)]
      for m in range(4)]
check("B6 Gram^2 = 16 I and tr = 8  =>  eigenvalues (+4,+4,+4,-4) exactly",
      all(sq[m][n] == (16 if m == n else 0) for m in range(4)
          for n in range(4)) and sum(Mg[m][m] for m in range(4)) == 8)
check("B6 individual G(xi_D, xi_D) = +2 (per-generator value, disclaimed by "
      "the statement's note) and sector signature (3,1)",
      all(Mg[m][m] == 2 for m in range(4)) and signature(Mg) == (3, 1, 0))

xt = xi([[Fr(1) if m == n else Fr(0) for n in range(4)] for m in range(4)])
raw = G(GL, LAM, xt, xt)
check("B7 trace combination: raw norm = -16 = 16(1+4l); eigenvalue -4; the "
      "old proof prose's '-2' is neither", raw == -16
      and raw == 16 * (1 + 4 * LAM) and raw / 4 == -4
      and -2 not in (raw, raw / 4))
ut = madd(xi(D[1]), xi(D[2]), -1)
check("B7 a traceless-diagonal direction (D_1 - D_2): raw 8, eigenvalue +4 "
      "(not +2)", G(GL, LAM, ut, ut) == 8 and Fr(8, 2) == 4)

ten = [S[k] for k in sorted(S)] + [D[m] for m in range(4)] + \
      [A[i] for i in sorted(A)]
BIG = [[G(GL, LAM, xi(X), xi(Y)) for Y in ten] for X in ten]
check("B8 full 10x10 coset Killing Gram: signature (6,4), nondegenerate",
      signature(BIG) == (6, 4, 0))
check("B8 coset signature == fibre signature (prop:sig / prop:gauge-signature)",
      signature(BIG)[:2] == signature(gram(GL, LAM))[:2])

# ============================ summary ========================================
print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 380: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  Gate 378's verification of C6 and C4 is CONFIRMED in exact arithmetic:
  every signature, norm, eigenvalue and kernel statement reproduces over the
  rationals with no numerical tolerance anywhere.  The additional claims of
  the repaired proofs (threshold behaviour, g -> -g entrywise identity,
  conformal-direction universality, the (3,1) diagonal split) are all exact.
  The one residual 378 left -- the proof body's mixed-convention sentence
  ("G = -2 ... partners keep G = +2") -- is fixed alongside this gate; the
  statement's table, normalisation note and (6,4) total were already correct.
""")
if npass != len(checks):
    raise SystemExit(1)
print("ALL CHECKS PASS")
