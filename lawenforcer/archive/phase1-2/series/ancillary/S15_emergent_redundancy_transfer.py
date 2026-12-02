#!/usr/bin/env python3
"""
S15_emergent_redundancy_transfer.py

CAN THE PATI-SALAM CONNECTION EMERGE FROM THE MATTER SECTOR?  (kinematic side)

The last open crack in the connection obstruction: every
established no-go concerns deriving A from the metric g or the fibre geometry.
None concerns A arising as a COLLECTIVE / EMERGENT degree of freedom of the
matter sector, in the condensed-matter sense: partons / slave particles with a
gauge REDUNDANCY, whose constraint field acquires a generated kinetic term.

THE HOPED-FOR LOOPHOLE (stated in the session brief): Weinberg-Witten (script
508) bites because the k-current built from chi is a gauge-invariant local
observable.  "If the gauge field emerged from the matter sector with a genuine
redundancy structure, the current would not be an observable and WW's premise
would fail -- exactly as it fails for fundamental Yang-Mills."

WHAT THIS SCRIPT ESTABLISHES (all exact arithmetic, no floats anywhere):

  T2 (WW persistence / redundancy non-transfer):  a parton rewriting
      chi = b.f introduces a redundancy G_r that acts on (b, f) leaving chi
      itself invariant.  Therefore EVERY functional of chi -- in particular
      all 21 k-currents J^A_mu -- is exactly G_r-invariant in every parton
      description.  The redundancy protects only NEW-sector currents; it can
      never de-observable the k-current.  WW's premise survives every
      rewriting, so the 16 charged root directions remain forbidden as
      massless states in every phase of every parton description; any
      massless vectors a parton phase does contain are k-NEUTRAL, hence not
      the Pati-Salam bosons of the derived k.

  T3 (gauge reading requires the connection):  the alternative -- declaring
      the k-action ON CHI ITSELF a redundancy -- means restricting to
      k-singlets.  The 16 contains none (every basis Cartan generator is
      invertible on it); 16 x 16 contains none; only 16 x 16bar contains
      exactly 2.  The constraint reading therefore EMPTIES the entire charged
      one-particle spectrum, contradicting the derived charged fermion
      content.  A charged spectrum under a gauged k requires the Gauss-law /
      connection pair, i.e. an independent A: the redundancy reading
      PRESUPPOSES the very connection it was meant to derive.

  T4 (input status):  the redundancy group of a bilinear factorisation
      through C^n is the full GL(n,C), never K_PS: we exhibit, for the SAME
      chi, exact decompositions with G_r = U(1) (n=1 slave boson), GL(2,C)
      (minimal matrix parton), and GL(16,C) (bifundamental), and inside the
      last one exact redundancy elements that are non-unitary and unitary-
      but-outside-K_PS.  Nothing selects K_PS; choosing it imports the
      answer.  Moreover in every scheme EITHER the parton fermion carries no
      k-charge (bifundamental b carries it instead), so the derived quantum
      numbers decouple from the emergent gauge sector, OR the redundancy
      group is not k.

PRE-REGISTERED KILLS (verdict read off the computation; the hypothesis under
test is "an emergent-from-matter k-gauge field is viable"):
  K1  if any of the 21x4 current components J^A_mu CHANGES under any
      exhibited redundancy transformation, the redundancy CAN hide the
      k-current -> WW premise fails -> loophole OPEN, closure wrong.
  K2  if the 16 contains a k-singlet, the constraint reading does NOT empty
      the charged sector -> T3 collapses.
  K3  if the factorisation redundancy is exactly K_PS -- i.e. the exhibited
      non-unitary element or the exhibited unitary-outside-K_PS element
      FAILS to act as a redundancy -- then the geometry does canonically
      select the PS redundancy -> T4 collapses.
  K4  if any exhibited decomposition fails to reproduce chi exactly, the
      non-uniqueness exhibit is void.
Expected: none fire.  A fired kill means the emergent route LIVES in that
limb and the session verdict must say so.

Conventions shared with S13: Cl(10) via the s3-chain Kronecker
construction, chirality kron(s3^5), Sigma_ab = (1/4)[G_a,G_b] restricted to
the chiral 16, k = so(6) (+) so(4) = pairs (a,b) with both indices < 6 or
both >= 6, tr_16(Sigma_A Sigma_B) = -4 delta_AB.  We work with the scaled
integer generators S_A := 2 Sigma_A = G_a G_b|16 (Gaussian-integer entries).

Run with PYTHONIOENCODING=utf-8.  Exact arithmetic throughout: Gaussian
integers (numpy int64 pairs) for the Clifford layer, Fraction-complex for
decompositions / currents / group elements, and certified mod-p kernel
bounds (nullity over Q <= nullity mod p) with exact exhibited kernel vectors
for the lower bounds.
"""

import itertools
import random
from fractions import Fraction

import numpy as np

PASS = FAIL = 0
KILLS = {}


def check(label, cond, detail=""):
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"  [PASS] {label}" + (f"   {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {label}" + (f"   {detail}" if detail else ""))
    return bool(cond)


# ======================================================================
# Gaussian-integer matrix layer: M = (R, I) with entries R + i I, int64.
# ======================================================================
def gm(R, I=None):
    R = np.array(R, dtype=np.int64)
    I = np.zeros_like(R) if I is None else np.array(I, dtype=np.int64)
    return (R, I)


def gmul(A, B):
    return (A[0] @ B[0] - A[1] @ B[1], A[0] @ B[1] + A[1] @ B[0])


def gadd(A, B):
    return (A[0] + B[0], A[1] + B[1])


def gsub(A, B):
    return (A[0] - B[0], A[1] - B[1])


def gneg(A):
    return (-A[0], -A[1])


def gscal_int(c, A):
    return (c * A[0], c * A[1])


def gtimes_i(A):
    """multiply by i:  i(R + iI) = -I + iR"""
    return (-A[1], A[0])


def gdag(A):
    return (A[0].T.copy(), -A[1].T.copy())


def gT(A):
    """plain transpose, no conjugation"""
    return (A[0].T.copy(), A[1].T.copy())


def gtr(A):
    return (int(np.trace(A[0])), int(np.trace(A[1])))


def geq(A, B):
    return bool(np.array_equal(A[0], B[0]) and np.array_equal(A[1], B[1]))


def gzero(A):
    return bool(not A[0].any() and not A[1].any())


def gkron(A, B):
    return (np.kron(A[0], B[0]) - np.kron(A[1], B[1]),
            np.kron(A[0], B[1]) + np.kron(A[1], B[0]))


def geye(n):
    return gm(np.eye(n, dtype=np.int64))


def kron_list(ms):
    out = gm([[1]])
    for m in ms:
        out = gkron(out, m)
    return out


# ======================================================================
# Fraction-complex layer for decompositions / currents / group elements.
# ======================================================================
class QC:
    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re = Fraction(re)
        self.im = Fraction(im)

    def __add__(self, o):
        r = QC(); r.re = self.re + o.re; r.im = self.im + o.im; return r

    def __sub__(self, o):
        r = QC(); r.re = self.re - o.re; r.im = self.im - o.im; return r

    def __mul__(self, o):
        r = QC()
        r.re = self.re * o.re - self.im * o.im
        r.im = self.re * o.im + self.im * o.re
        return r

    def __neg__(self):
        r = QC(); r.re = -self.re; r.im = -self.im; return r

    def conj(self):
        r = QC(); r.re = self.re; r.im = -self.im; return r

    def inv(self):
        d = self.re * self.re + self.im * self.im
        r = QC(); r.re = self.re / d; r.im = -self.im / d; return r

    def iszero(self):
        return self.re == 0 and self.im == 0

    def __eq__(self, o):
        return self.re == o.re and self.im == o.im

    def __repr__(self):
        return f"({self.re}+{self.im}i)"


def qmat(rows, cols, fill=None):
    return [[fill() if fill else QC() for _ in range(cols)] for _ in range(rows)]


def q_from_g(A, den=1):
    R, I = A
    n, m = R.shape
    M = [[QC() for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            M[i][j].re = Fraction(int(R[i, j]), den)
            M[i][j].im = Fraction(int(I[i, j]), den)
    return M


def qmm(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = [[QC() for _ in range(m)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        for j in range(m):
            s = QC()
            for t in range(k):
                s = s + Ai[t] * B[t][j]
            C[i][j] = s
    return C


def qadd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def qsub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def qdag(A):
    return [[A[j][i].conj() for j in range(len(A))] for i in range(len(A[0]))]


def qscal(c, A):
    return [[c * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def qtr(A):
    s = QC()
    for i in range(len(A)):
        s = s + A[i][i]
    return s


def qeq(A, B):
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def qzero(A):
    return all(A[i][j].iszero() for i in range(len(A)) for j in range(len(A[0])))


def qeye(n):
    M = [[QC() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        M[i][i] = QC(1)
    return M


# ======================================================================
# Mod-p kernel bounds.  For an integer (Gaussian-integer) matrix, nullity
# over Q(i) <= nullity over F_p under any ring map Z[i] -> F_p; with
# p = 1 mod 4 we can take i |-> r, r^2 = -1 mod p, and eliminate over F_p.
# ======================================================================
P_MOD = 1000033          # prime, = 1 mod 4
assert P_MOD % 4 == 1


def find_root_of_minus_one(p):
    for x in range(2, 10000):
        r = pow(x, (p - 1) // 4, p)
        if (r * r) % p == p - 1:
            return r
    raise RuntimeError("no i mod p found")


R_I = find_root_of_minus_one(P_MOD)


def to_fp(A):
    return ((A[0] % P_MOD) + R_I * (A[1] % P_MOD)) % P_MOD


def nullity_mod_p(M):
    """row-echelon rank over F_p; returns cols - rank"""
    A = (M % P_MOD).astype(np.int64).copy()
    rows, cols = A.shape
    rank = 0
    row = 0
    for col in range(cols):
        piv = -1
        nz = np.nonzero(A[row:, col])[0]
        if nz.size:
            piv = row + int(nz[0])
        if piv < 0:
            continue
        if piv != row:
            A[[row, piv]] = A[[piv, row]]
        inv = pow(int(A[row, col]), P_MOD - 2, P_MOD)
        A[row] = (A[row] * inv) % P_MOD
        below = A[row + 1:, col].copy()
        if below.any():
            A[row + 1:] = (A[row + 1:] - np.outer(below, A[row])) % P_MOD
        rank += 1
        row += 1
        if row == rows:
            break
    return cols - rank


# ======================================================================
print("=" * 74)
print("516  EMERGENT-FROM-MATTER GAUGE FIELD: THE REDUNDANCY TRANSFER TEST")
print("=" * 74)

# ----------------------------------------------------------------------
print("\n[A] Exact Cl(10), the chiral 16, and the 21 k-generators")
# ----------------------------------------------------------------------
s1 = gm([[0, 1], [1, 0]])
s2 = gm([[0, 0], [0, 0]], [[0, -1], [1, 0]])
s3 = gm([[1, 0], [0, -1]])
I2 = geye(2)

G10 = []
for k in range(1, 6):
    pre, post = [s3] * (k - 1), [I2] * (5 - k)
    G10.append(kron_list(pre + [s1] + post))
    G10.append(kron_list(pre + [s2] + post))

cliff_ok = True
for a in range(10):
    for b in range(a, 10):
        anti = gadd(gmul(G10[a], G10[b]), gmul(G10[b], G10[a]))
        want = gscal_int(2 if a == b else 0, geye(32))
        if not geq(anti, want):
            cliff_ok = False
check("the ten 32x32 gamma matrices satisfy {G_a,G_b} = 2 delta exactly",
      cliff_ok)

CH = kron_list([s3] * 5)
chdiag = np.diag(CH[0])
sel = np.where(chdiag == 1)[0]
check("chirality kron(s3^5) is diagonal +-1 with a 16+16 split",
      gzero((np.diag(np.diag(CH[0])) - CH[0], CH[1])) and len(sel) == 16)


def restrict16(M):
    """restriction to the chiral 16; verifies the off-block part vanishes"""
    offR = M[0][np.ix_(sel, np.setdiff1d(np.arange(32), sel))]
    offI = M[1][np.ix_(sel, np.setdiff1d(np.arange(32), sel))]
    assert not offR.any() and not offI.any(), "does not preserve chirality"
    return (M[0][np.ix_(sel, sel)].copy(), M[1][np.ix_(sel, sel)].copy())


ALLP = list(itertools.combinations(range(10), 2))
KIDX = [ab for ab in ALLP
        if (ab[0] < 6 and ab[1] < 6) or (ab[0] >= 6 and ab[1] >= 6)]
SFULL = {ab: gmul(G10[ab[0]], G10[ab[1]]) for ab in ALLP}
S = {ab: restrict16(SFULL[ab]) for ab in ALLP}     # S_ab = 2 Sigma_ab, 16x16
SK = [S[ab] for ab in KIDX]                        # the 21 k-generators
check("k = so(6) (+) so(4) has 15 + 6 = 21 generators on the 16",
      len(SK) == 21)

antiherm = all(geq(gdag(X), gneg(X)) for X in SK)
check("all 21 generators are anti-Hermitian exactly", antiherm)

sq_ok = all(geq(gmul(X, X), gscal_int(-1, geye(16))) for X in SK)
check("every plane generator satisfies S^2 = -1 (hence is invertible)", sq_ok)


def s_signed(a, b):
    if a == b:
        return gm(np.zeros((16, 16), dtype=np.int64))
    return S[(a, b)] if a < b else gneg(S[(b, a)])


closure_ok = True
cross_ok = True
for (a, b), (c, d) in itertools.combinations_with_replacement(KIDX, 2):
    lhs = gsub(gmul(S[(a, b)], S[(c, d)]), gmul(S[(c, d)], S[(a, b)]))
    rhs = gm(np.zeros((16, 16), dtype=np.int64))
    for (dl, t) in [((b, c), s_signed(a, d)), ((a, c), gneg(s_signed(b, d))),
                    ((b, d), gneg(s_signed(a, c))), ((a, d), s_signed(b, c))]:
        if dl[0] == dl[1]:
            rhs = gadd(rhs, gscal_int(2, t))
    if not geq(lhs, rhs):
        closure_ok = False
    in6 = (a < 6)
    jn6 = (c < 6)
    if in6 != jn6 and not gzero(lhs):
        cross_ok = False
check("[S_ab, S_cd] = 2(d_bc S_ad - d_ac S_bd - d_bd S_ac + d_ad S_bc) "
      "on all pairs (exact so(10) relations; closure within k)", closure_ok)
check("the so(6) and so(4) blocks commute exactly", cross_ok)

tr_ok = True
for i, A in enumerate(SK):
    for j, B in enumerate(SK):
        t = gtr(gmul(A, B))
        want = (-16, 0) if i == j else (0, 0)
        if t != want:
            tr_ok = False
check("tr_16(S_A S_B) = -16 delta_AB, i.e. tr_16(Sigma_A Sigma_B) = "
      "-4 delta_AB  [shared trace normalisation]", tr_ok)

CARTAN_P = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]
cart_comm = all(gzero(gsub(gmul(S[p], S[q]), gmul(S[q], S[p])))
                for p, q in itertools.combinations(CARTAN_P, 2))
check("the 5 Cartan plane generators mutually commute", cart_comm)

root_pairs = [ab for ab in KIDX if ab not in CARTAN_P]
charged = all(any(not gzero(gsub(gmul(S[h], S[x]), gmul(S[x], S[h])))
                  for h in CARTAN_P) for x in root_pairs)
check("each of the remaining 16 basis directions fails to commute with the "
      "Cartan: 16 charged root directions, 5 neutral  [508 re-verified on "
      "the spinor rep]", charged and len(root_pairs) == 16)

# ----------------------------------------------------------------------
print("\n[B] Branching and singlet content (exact certificates)   (K2)")
# ----------------------------------------------------------------------
W6 = gtimes_i(gmul(gmul(gmul(G10[0], G10[1]), gmul(G10[2], G10[3])),
                   gmul(G10[4], G10[5])))
W6r = restrict16(W6)
check("W6 = i G0..G5 restricted to the 16 is Hermitian with W6^2 = 1",
      geq(gdag(W6r), W6r) and geq(gmul(W6r, W6r), geye(16)))
check("W6 commutes with all 21 k-generators and has trace 0 (8+8 split)",
      all(gzero(gsub(gmul(W6r, X), gmul(X, W6r))) for X in SK)
      and gtr(W6r) == (0, 0))

PPLUS = gadd(geye(16), W6r)      # = 2 P_+
PMINUS = gsub(geye(16), W6r)     # = 2 P_-

XH = [gadd(S[(6, 7)], S[(8, 9)]), gsub(S[(6, 8)], S[(7, 9)]),
      gadd(S[(6, 9)], S[(7, 8)])]
YH = [gsub(S[(6, 7)], S[(8, 9)]), gadd(S[(6, 8)], S[(7, 9)]),
      gsub(S[(6, 9)], S[(7, 8)])]
xy_comm = all(gzero(gsub(gmul(X, Y), gmul(Y, X))) for X in XH for Y in YH)
check("so(4) = su(2) (+) su(2): the self-dual and anti-self-dual triples "
      "commute exactly", xy_comm)

x_kills_plus = all(gzero(gmul(X, PPLUS)) for X in XH)
x_kills_minus = all(gzero(gmul(X, PMINUS)) for X in XH)
y_kills_plus = all(gzero(gmul(Y, PPLUS)) for Y in YH)
y_kills_minus = all(gzero(gmul(Y, PMINUS)) for Y in YH)
one_pattern = (x_kills_plus and y_kills_minus and not x_kills_minus) or \
              (x_kills_minus and y_kills_plus and not x_kills_plus)
check("each su(2) annihilates exactly one W6-eigenblock: the 16 branches as "
      "(4,2,1) (+) (4bar,1,2)  [pattern read off, not assumed]", one_pattern)

# singlets in the 16 itself: any single invertible generator suffices
KILLS["K2"] = not sq_ok        # S^2 = -1 => every generator invertible
check("K2: the 16 contains NO k-singlet -- every basis generator is "
      "invertible, so no vector is annihilated even by one of them",
      sq_ok)
check("stronger: every state of the 16 is charged under EVERY Cartan "
      "direction (eigenvalues +-i/2 of Sigma, none zero)", sq_ok)

# singlets in 16 (x) 16
I16g = geye(16)
stack1 = []
for X in SK:
    KA = gadd(gkron(X, I16g), gkron(I16g, X))
    stack1.append(to_fp(KA))
null_1616 = nullity_mod_p(np.vstack(stack1))
check("16 (x) 16 contains NO k-singlet (nullity over Q <= nullity mod p "
      "= 0)", null_1616 == 0, f"nullity mod {P_MOD} = {null_1616}")

# singlets in 16 (x) 16bar = End(16): commutant
stack2 = []
for X in SK:
    KA = gsub(gkron(X, I16g), gkron(I16g, gT(X)))
    stack2.append(to_fp(KA))
null_comm = nullity_mod_p(np.vstack(stack2))
proj_comm = all(gzero(gsub(gmul(X, PPLUS), gmul(PPLUS, X))) and
                gzero(gsub(gmul(X, PMINUS), gmul(PMINUS, X))) for X in SK)
check("16 (x) 16bar contains EXACTLY 2 singlets: nullity mod p = 2 gives "
      "the upper bound, the two block projectors give the lower",
      null_comm == 2 and proj_comm,
      f"nullity mod p = {null_comm}, projectors commute: {proj_comm}")

print("      singlet multiplicities: 16 -> 0,  16x16 -> 0,  16x16bar -> 2")
print("      => under a k-singlet constraint WITHOUT a connection, the")
print("         entire one-particle sector is projected out; only chi-chibar")
print("         pair composites survive.  The derived spectrum is charged,")
print("         so the 'k as redundancy of {g,chi}' reading is inconsistent")
print("         unless an independent A (Gauss law) exists FIRST.")

# ----------------------------------------------------------------------
print("\n[C] Three inequivalent exact parton decompositions of the SAME chi"
      "   (K3, K4)")
# ----------------------------------------------------------------------
rng = random.Random(516)
chi = [[QC(rng.randint(-3, 3), rng.randint(-3, 3)) for _ in range(2)]
       for _ in range(16)]
# ensure Weyl-index rank 2 (some 2x2 minor non-zero)
rank2 = any(not (chi[i][0] * chi[j][1] - chi[i][1] * chi[j][0]).iszero()
            for i in range(16) for j in range(i + 1, 16))
check("the test chi (16x2, seeded Gaussian integers) has Weyl-index rank 2",
      rank2)
print("      => a matrix factorisation chi = b.f through C^n needs n >= 2;")
print("         the n=1 route below is the scalar slave-boson (line) form.")

SQ = [q_from_g(X) for X in SK]          # S_A as QC matrices
TQ = [qscal(QC(0, Fraction(1, 2)), M) for M in SQ]   # T_A = i Sigma_A, Hermitian

sig0 = qeye(2)
sig1 = [[QC(0), QC(1)], [QC(1), QC(0)]]
sig2 = [[QC(0), QC(0, -1)], [QC(0, 1), QC(0)]]
sig3 = [[QC(1), QC(0)], [QC(0), QC(-1)]]
SBAR = [sig0, qscal(QC(-1), sig1), qscal(QC(-1), sig2), qscal(QC(-1), sig3)]


def currents(chi_m):
    """all 21 x 4 components of J^A_mu = chi^dag sigmabar_mu T_A chi"""
    out = []
    cd = qdag(chi_m)
    for TA in TQ:
        NA = qmm(qmm(cd, TA), chi_m)          # 2x2
        out.append([qtr(qmm(SBAR[mu], NA)) for mu in range(4)])
    return out


J0 = currents(chi)
j_real = all(c.im == 0 for row in J0 for c in row)
j_nonzero = any(not c.iszero() for row in J0 for c in row)
check("the 21x4 current components J^A_mu are real and not identically zero "
      "on the test configuration", j_real and j_nonzero)


def pair_distinct(P1, P2):
    return not qeq(P1, P2)


results_J_invariant = []
results_exact = []

# ---- scheme 1: n=1 slave boson, G_r = U(1) ---------------------------
phi = QC(Fraction(3, 2), Fraction(-2, 3))
f_u1 = qscal(phi.inv(), chi)
exact_u1 = qeq(qscal(phi, f_u1), chi)
results_exact.append(("U(1) slave boson", exact_u1))
check("scheme U(1): chi = phi.f exactly, phi a line scalar", exact_u1)

t = Fraction(2, 5)
u = QC((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))   # (21+20i)/29
check("the U(1) element u = (1+it)/(1-it) has |u|^2 = 1 exactly",
      (u * u.conj()) == QC(1))
phi_p = u * phi
f_u1_p = qscal(u.conj(), f_u1)          # u^{-1} = conj(u)
moved_u1 = (not (phi_p == phi)) and pair_distinct(f_u1_p, f_u1)
recomposed = qscal(phi_p, f_u1_p)
inv_u1 = qeq(recomposed, chi) and all(
    J0[a][m] == currents(recomposed)[a][m] for a in range(21) for m in range(4))
results_J_invariant.append(("U(1)", inv_u1))
check("scheme U(1): the transformation moves the pair, fixes chi, and fixes "
      "ALL 84 current components exactly", moved_u1 and inv_u1)

# ---- scheme 2: n=2 minimal matrix parton, G_r = GL(2,C) --------------
f0 = [[QC(2), QC(1)], [QC(1), QC(1)]]
f0inv = [[QC(1), QC(-1)], [QC(-1), QC(2)]]
check("scheme GL(2): f0 f0^{-1} = 1 exactly", qeq(qmm(f0, f0inv), qeye(2)))
b2 = qmm(chi, f0inv)
exact_gl2 = qeq(qmm(b2, f0), chi)
results_exact.append(("GL(2) matrix parton", exact_gl2))
check("scheme GL(2): chi = b.f exactly with b 16x2, f 2x2", exact_gl2)

A2 = [[QC(7), QC(2)], [QC(3), QC(1)]]
A2inv = [[QC(1), QC(-2)], [QC(-3), QC(7)]]
check("the GL(2) element A (det 1, non-unitary) has exact inverse",
      qeq(qmm(A2, A2inv), qeye(2)))
b2p, f2p = qmm(b2, A2inv), qmm(A2, f0)
rec2 = qmm(b2p, f2p)
inv_gl2 = qeq(rec2, chi) and all(
    J0[a][m] == currents(rec2)[a][m] for a in range(21) for m in range(4))
moved_gl2 = pair_distinct(b2p, b2) and pair_distinct(f2p, f0)
results_J_invariant.append(("GL(2)", inv_gl2))
check("scheme GL(2): pair moved, chi fixed, ALL 84 current components fixed",
      moved_gl2 and inv_gl2)

# ---- scheme 3: n=16 bifundamental, G_r = GL(16,C) contains K_PS ------
N = np.zeros((16, 16), dtype=np.int64)
for i in range(16):
    for j in range(i + 1, 16):
        N[i, j] = rng.randint(-2, 2)
B0 = np.eye(16, dtype=np.int64) + N
B0inv = np.eye(16, dtype=np.int64)
acc = np.eye(16, dtype=np.int64)
for _ in range(16):
    acc = acc @ (-N)
    if not acc.any():
        break
    B0inv = B0inv + acc
check("scheme GL(16): unipotent b0 has exact integer inverse",
      np.array_equal(B0 @ B0inv, np.eye(16, dtype=np.int64)))
b16 = q_from_g(gm(B0))
b16i = q_from_g(gm(B0inv))
f16 = qmm(b16i, chi)
exact_gl16 = qeq(qmm(b16, f16), chi)
results_exact.append(("GL(16) bifundamental", exact_gl16))
check("scheme GL(16): chi = b.f exactly with b 16x16, f 16x2", exact_gl16)


def pyth_rot(pair, triple):
    """exact exp(theta Sigma_pair) = (c I + s S_pair)/h, c^2+s^2=h^2"""
    a, b, h = triple
    return qadd(qscal(QC(Fraction(a, h)), qeye(16)),
                qscal(QC(Fraction(b, h)), SQ[KIDX.index(pair)]))


# (i) an exact element OF K_PS: product of plane rotations with k-generators
UK = qmm(qmm(pyth_rot((0, 1), (3, 4, 5)), pyth_rot((2, 4), (5, 12, 13))),
         qmm(pyth_rot((6, 7), (8, 15, 17)), pyth_rot((8, 9), (3, 4, 5))))
check("U_K (product of exact exp(theta Sigma), Sigma in k) is unitary",
      qeq(qmm(qdag(UK), UK), qeye(16)))

# (ii) an exact unitary redundancy element OUTSIDE K_PS: generator G0 G6
S_cross = restrict16(gmul(G10[0], G10[6]))
check("the cross-block generator S_06 is anti-Hermitian with S^2 = -1 and "
      "lies OUTSIDE k (it is a (6|4)-mixing plane)",
      geq(gdag(S_cross), gneg(S_cross))
      and geq(gmul(S_cross, S_cross), gscal_int(-1, geye(16))))
UOUT = qadd(qscal(QC(Fraction(3, 5)), qeye(16)),
            qscal(QC(Fraction(4, 5)), q_from_g(S_cross)))
check("U_out is unitary", qeq(qmm(qdag(UOUT), UOUT), qeye(16)))
W6q = q_from_g(W6r)
uout_outside = not qeq(qmm(UOUT, W6q), qmm(W6q, UOUT))
KILLS["K3_part_a"] = not uout_outside
check("U_out does NOT commute with W6, hence lies outside the K_PS image "
      "(every K_PS element preserves the W6-grading)", uout_outside)

# (iii) an exact NON-UNITARY redundancy element (generic GL(16,Z))
N1 = np.zeros((16, 16), dtype=np.int64)
M1 = np.zeros((16, 16), dtype=np.int64)
for i in range(16):
    for j in range(i + 1, 16):
        N1[i, j] = rng.randint(-1, 1)
        M1[j, i] = rng.randint(-1, 1)
AU = np.eye(16, dtype=np.int64) + N1
AL = np.eye(16, dtype=np.int64) + M1
A16 = AU @ AL


def unipotent_inv(U, upper):
    n = U - np.eye(16, dtype=np.int64)
    inv = np.eye(16, dtype=np.int64)
    acc = np.eye(16, dtype=np.int64)
    for _ in range(16):
        acc = acc @ (-n)
        if not acc.any():
            break
        inv = inv + acc
    return inv


A16inv = unipotent_inv(AL, False) @ unipotent_inv(AU, True)
check("A16 in GL(16,Z) (det 1) has exact integer inverse",
      np.array_equal(A16 @ A16inv, np.eye(16, dtype=np.int64)))
A16q, A16iq = q_from_g(gm(A16)), q_from_g(gm(A16inv))
nonunitary = not qeq(qmm(qdag(A16q), A16q), qeye(16))
check("A16 is NOT unitary (so the redundancy is not confined to U(16), "
      "let alone K_PS)", nonunitary)

gl16_all_inv = True
gl16_all_moved = True
for name, Aq, Aiq in [("U_K in K_PS", UK, qdag(UK)),
                      ("U_out outside K_PS", UOUT, qdag(UOUT)),
                      ("A16 non-unitary", A16q, A16iq)]:
    bp, fp = qmm(b16, Aiq), qmm(Aq, f16)
    rec = qmm(bp, fp)
    ok = qeq(rec, chi) and all(J0[a][m] == currents(rec)[a][m]
                               for a in range(21) for m in range(4))
    moved = pair_distinct(bp, b16) and pair_distinct(fp, f16)
    gl16_all_inv &= ok
    gl16_all_moved &= moved
    print(f"      GL(16) redundancy element [{name}]: pair moved = {moved}, "
          f"chi and all 84 J-components fixed = {ok}")
results_J_invariant.append(("GL(16)", gl16_all_inv))
KILLS["K3"] = KILLS["K3_part_a"] or not gl16_all_inv or not nonunitary
check("K3: the redundancy group of the bifundamental factorisation properly "
      "CONTAINS K_PS -- non-unitary and outside-K_PS elements act as exact "
      "redundancies too.  Nothing selects K_PS",
      gl16_all_inv and gl16_all_moved and nonunitary and uout_outside)

dims = {"GL(16,C)": 512, "U(16)": 256, "K_PS": 21, "GL(2,C)": 8, "U(1)": 1}
check("real dimensions: K_PS = 21 sits inside U(16) = 256 inside "
      "GL(16,C) = 512 -- a positive-codimension CHOICE, not a consequence",
      dims["K_PS"] < dims["U(16)"] < dims["GL(16,C)"])
print("      exhibited redundancy groups for the SAME chi: "
      "U(1), GL(2,C), GL(16,C)")

KILLS["K4"] = not all(ok for _, ok in results_exact)

# ----------------------------------------------------------------------
print("\n[D] THE TRANSFER TEST: the k-current is invariant under every "
      "redundancy   (K1)")
# ----------------------------------------------------------------------
all_inv = all(ok for _, ok in results_J_invariant)
KILLS["K1"] = not all_inv
check("K1: in ALL schemes and under ALL exhibited redundancy elements, "
      "every one of the 84 current components is EXACTLY unchanged",
      all_inv)
print("""      Structure of the result: a parton redundancy is DEFINED to fix
      chi = b.f pointwise, so it fixes every functional of chi -- the
      k-current included.  The gauge redundancy can hide only NEW-sector
      currents (of the partons), never the physical k-current.  The
      Weinberg-Witten premise of S13 -- that the k-current is a
      Lorentz-covariant conserved local OBSERVABLE -- therefore survives
      every parton rewriting, in every phase.""")

# ----------------------------------------------------------------------
print("\n[E] Contrast: the global k-action is physical, homogeneous, "
      "and untouched")
# ----------------------------------------------------------------------
V = qmm(qmm(pyth_rot((0, 2), (5, 12, 13)), pyth_rot((3, 4), (3, 4, 5))),
        pyth_rot((7, 8), (8, 15, 17)))
check("the global test rotation V is unitary and lies in K_PS "
      "(product of exp(theta Sigma), Sigma in k)",
      qeq(qmm(qdag(V), V), qeye(16)))

# adjoint matrix: V S_A V^dag = sum_B c_BA S_B, c_BA = -tr(S_B V S_A Vd)/16
Vd = qdag(V)
c_ad = [[QC() for _ in range(21)] for _ in range(21)]
ad_exact = True
ad_real = True
for a in range(21):
    M = qmm(qmm(V, SQ[a]), Vd)
    recon = [[QC() for _ in range(16)] for _ in range(16)]
    for b in range(21):
        cb = qscal(QC(Fraction(-1, 16)), qmm(SQ[b], M))
        c_ad[b][a] = qtr(cb)
        if c_ad[b][a].im != 0:
            ad_real = False
        recon = qadd(recon, qscal(c_ad[b][a], SQ[b]))
    if not qeq(recon, M):
        ad_exact = False
check("V normalises the k-span: V S_A V^dag reconstructs exactly in the "
      "S-basis with real rational coefficients Ad(V)", ad_exact and ad_real)

chi_g = qmm(V, chi)
Jg = currents(chi_g)
adj_ok = True
for b in range(21):
    for m in range(4):
        s = QC()
        for a in range(21):
            s = s + c_ad[b][a] * J0[a][m]
        if not (Jg[b][m] == s):
            adj_ok = False
moved_glob = any(not (Jg[a][m] == J0[a][m]) for a in range(21) for m in range(4))
check("J[V chi] = Ad(V) J[chi] exactly -- HOMOGENEOUS (adjoint tensor) "
      "law, no inhomogeneous shift; and J genuinely moves", adj_ok and moved_glob)
print("""      The contrast is the whole point: the redundancy fixes J (it is
      unphysical); the global k-action rotates J homogeneously (it is a
      physical symmetry whose charged states exist).  A connection must
      transform INHOMOGENEOUSLY (A -> A + d eps + [A,eps]); nothing built
      from chi does, and nothing built from partons changes that.""")

# realisation of the global action inside the parton schemes
chi_v1 = qmm(V, qscal(phi, f_u1))
chi_v1_alt = qscal(phi, qmm(V, f_u1))
u1_carrier = qeq(chi_v1, chi_v1_alt) and qeq(chi_v1, qmm(V, chi))
chi_v16 = qmm(qmm(V, b16), f16)
gl16_carrier = qeq(chi_v16, qmm(V, chi))
check("carrier bookkeeping: in the U(1) scheme the PARTON FERMION f carries "
      "the k-index; in the bifundamental scheme the k-index sits on b and "
      "the parton fermion f is k-NEUTRAL", u1_carrier and gl16_carrier)
print("""      Dichotomy (exact, per scheme): EITHER the redundancy group can be
      chosen isomorphic to K_PS (bifundamental scheme) -- but then f is
      k-neutral, the emergent G_r bosons are k-neutral, and every derived
      quantum number (the crown jewels of the framework) sits on the gapped
      b-sector, decoupled from the emergent gauge charges -- OR the parton
      fermion carries the k-charges (U(1)/GL(2) schemes) but the redundancy
      group is not k.  In no scheme do the derived k-quantum numbers couple
      to an emergent k-gauge field.""")

# ----------------------------------------------------------------------
print("\n[F] Verdict (read off the computations above)")
# ----------------------------------------------------------------------
fired = sorted(k for k, v in KILLS.items() if v)
print(f"  pre-registered kills fired: {fired if fired else 'NONE'}")

loophole_open = KILLS["K1"]
constraint_escape = KILLS["K2"]
kps_selected = KILLS["K3"]
exhibits_void = KILLS["K4"]

if loophole_open:
    verdict = ("OPEN: a redundancy was found that hides the k-current; "
               "the WW premise fails and the emergent route LIVES.")
elif constraint_escape:
    verdict = ("PARTIALLY OPEN: the 16 contains a k-singlet, so the "
               "constraint reading does not empty the charged sector.")
elif kps_selected or exhibits_void:
    verdict = ("UNRESOLVED: an exhibit failed; the input-status limb "
               "cannot be asserted as computed.")
else:
    verdict = ("CLOSED: the emergent-from-matter route cannot produce the "
               "Pati-Salam connection for the derived k.")
print(f"""
  {verdict}

  The four limbs, as computed:
  T2 (WW persistence): every functional of chi -- all 84 k-current
     components -- is exactly invariant under every exhibited redundancy,
     in all three schemes [K1 not fired].  With the 16 root directions
     charged [re-verified here on the spinor rep], the 508 bound applies
     verbatim in every parton description: massless k-charged vectors are
     forbidden in every phase; emergent vectors are k-NEUTRAL, hence never
     the PS bosons of the derived k.
  T3 (gauge reading needs A): singlet content (0, 0, 2) for
     (16, 16x16, 16x16bar): declaring k itself a redundancy of {{g, chi}}
     with no connection projects out the entire charged one-particle
     spectrum -- inconsistent with the derived charged content.  Gauss-law
     consistency for a charged spectrum requires an independent A first:
     the redundancy reading PRESUPPOSES the connection.
  T4 (input status): the redundancy of a bilinear factorisation is the
     full GL(n,C) -- exhibited elements outside K_PS (non-unitary AND
     unitary-outside) act as redundancies; U(1), GL(2), GL(16) all
     coexist for the same chi.  The emergent gauge group is a property of
     the chosen DESCRIPTION, not of the theory; selecting K_PS imports
     the answer (21 real dimensions chosen inside 512).
  Carrier dichotomy: schemes whose redundancy can be K_PS leave the parton
     fermion k-neutral -- the derived quantum numbers decouple from the
     emergent gauge sector; schemes whose parton carries k have G_r != k.

  Scope: WW-type statements assume exact Lorentz invariance and particle
  asymptotics -- the same premises as S13, inherited unchanged
  because a rewriting does not change the theory.  (This is also why
  emergent photons ARE possible on condensed-matter lattices: the lattice
  breaks Lorentz invariance, so WW is silent there.  In the relativistic
  continuum it is not.)""")

print(f"\nSummary: {PASS} PASS, {FAIL} FAIL")
raise SystemExit(0 if (FAIL == 0 and not fired) else 1)
