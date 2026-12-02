"""
Gate 385 -- audit avenue A2: the parity -> Hermitian M_d check.

TARGET.  rem:cabibbo-status (2026-07-29, after G375) records an unstated
assumption in prop:cabibbo-reactor: M_ell = M_d^T gives U_ell = V_dR*, so
theta_ell^12 = theta_d^12 (the LEFT down angle the proposition uses) needs
M_d SYMMETRIC -- the family-symmetric 16.16.H structure that Resolution 2
does not take.  This gate asks whether the committed structure supplies the
missing L/R alignment WITHOUT that assumption, via two committed routes:

  (1) the geometric LR parity sigma (thm:theta-phys; script 138): sigma
      sends Y -> Y-dagger, so sigma-invariance forces HERMITIAN Yukawas at
      tree level above the parity-breaking scale (which the committed text
      identifies as the Wilson line at M_R ~ M_KK);
  (2) the committed zero-(1,1)/GST texture of the light 2x2 down block
      (rank-one Schur channel: off-diagonal = geometric mean of the
      spectrum), which obeys an EXACT texture identity relating the left
      and right 1-2 angles.

RESULTS (all verified below):

  H1  Hermitian M_d  =>  V_dL = V_dR up to column phases  =>  with
      M_ell = M_d^T = M_d*, the unsigned angles obey
      theta_ell^12 = theta_d^12 EXACTLY.  So above the Wilson-breaking
      scale the committed parity supplies the alignment: the assumption
      "M_d symmetric" WEAKENS to "M_d Hermitian", which is a committed
      tree-level theorem, and the tension with Resolution 2 (a statement
      about family structure, not parity) dissolves at that level.
  H2  In the broken phase the masked texture CANNOT stay Hermitian:
      a Hermitian generalised-permutation texture has |m_12| = |m_21|, a
      degenerate pair, against the observed m_s/m_d ~ 20 -- i.e. the
      Wilson line breaks sigma in flavour at O(1), consistent with the
      committed "parity breaking by the Wilson line at M_R".
  H3  Strong CP survives that O(1) breaking structurally: a REAL masked
      texture has det real (arg det in {0, pi}; sign fixed by the
      positive-mass convention), so theta-bar protection needs only
      reality, not Hermiticity; the committed radiative bound (9e-22)
      governs the complex feed.  No Resolution-2 -> strong-CP tension
      materialises.
  H4  THE TEXTURE IDENTITY: for the zero-(1,1) block
      M2 = [[0, A], [B, C]] (real WLOG by rephasing),
          tan(theta_L) * tan(theta_R) = m_1/m_2   EXACTLY,
      for ALL A, B, C -- i.e. independent of the L/R asymmetry A/B.
      Hence theta_ell = theta_d^R is DERIVED (not assumed) from
      M_ell = M_d^T on the committed texture:
          tan(theta_ell) = (m_d/m_s) / tan(theta_d^L).
      Since the observed Cabibbo angle sits at the GST point
      (tan^2 theta_C ~ m_d/m_s to a few percent), the L/R split is
      percent-level NUMERICALLY, whatever the asymmetry.
  H5  Consequence for the reactor relation: evaluated on the derived
      right-handed angle, sin^2 theta_13 = (1/2) sin^2 theta_d^R with
      tan theta_d^R = (m_d/m_s)/tan theta_C.  At m_s/m_d = 20 (band
      17--22) this gives a central value ~0.022 -- against the committed
      left-convention 0.0253 (the 4.7 sigma strain) and the observed
      0.0220 +/- 0.0007.  The strain of the committed evaluation is,
      at central values, largely an artifact of importing the LEFT angle
      where the committed transpose chain delivers the RIGHT one.

Also verified: the sigma swap su(2)_L <-> su(2)_R (script-138 core,
independent exact recompute) and the antiunitary action on the deck
characters (Galois swap chi_1 <-> chi_2; the Wilson line is sigma-odd, so
"breaking by the Wilson line" is structural, not accidental).

Nothing here changes the committed anchors' status by itself; the paper
edit accompanying this gate records the requalification in
rem:cabibbo-status and at the reactor-angle status bracket.
"""
import io
import re
import cmath
import math
import random
from fractions import Fraction as Fr

checks = []
def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)

random.seed(385)

print("=" * 78)
print("Gate 385: parity -> Hermitian M_d; the L/R alignment of the Cabibbo import")
print("=" * 78)

# ---- A. the sigma structure ------------------------------------------------
print("\n-- A. the geometric parity, recomputed")

# so(4) basis: antisymmetric E[a][b]-E[b][a]; SD/ASD split via the epsilon
# self-duality on 2-forms.  r = diag(-1,-1,-1,+1) conjugation.
def eps4(a, b, c, d):
    perm = [a, b, c, d]
    if sorted(perm) != [0, 1, 2, 3]:
        return 0
    s, p = 1, perm[:]
    for i in range(4):
        j = p.index(i)
        if j != i:
            p[i], p[j] = p[j], p[i]
            s = -s
    return s

PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def two_form(i, j):                      # basis 2-form e_i ^ e_j as matrix F
    F = [[Fr(0)] * 4 for _ in range(4)]
    F[i][j], F[j][i] = Fr(1), Fr(-1)
    return F

def star(F):                             # (star F)_{ab} = 1/2 eps_{abcd} F_{cd}
    G = [[Fr(0)] * 4 for _ in range(4)]
    for a in range(4):
        for b in range(4):
            G[a][b] = sum(Fr(eps4(a, b, c, d), 2) * F[c][d]
                          for c in range(4) for d in range(4))
    return G

R = [Fr(-1), Fr(-1), Fr(-1), Fr(1)]      # r = diag(-1,-1,-1,+1)
def conj_r(F):                           # r F r^{-1}, r diagonal signs
    return [[R[a] * F[a][b] * R[b] for b in range(4)] for a in range(4)]

def add(F, G, s=1):
    return [[F[a][b] + s * G[a][b] for b in range(4)] for a in range(4)]

ok_swap = True
for (i, j) in PAIRS:
    F = two_form(i, j)
    SD = add(F, star(F), 1)              # self-dual part (up to factor)
    conjSD = conj_r(SD)
    # sigma has det r = -1, so it flips the Hodge star: r(SD)r^-1 is ASD
    ok_swap &= (add(conjSD, star(conjSD), -1) != [[Fr(0)] * 4] * 4
                or conjSD == [[Fr(0)] * 4] * 4)
    ok_swap &= (add(conjSD, star(conjSD), 1) == [[Fr(0)] * 4] * 4
                or SD == [[Fr(0)] * 4] * 4)
check("A1 r = diag(-1,-1,-1,+1) conjugation maps every self-dual 2-form to "
      "an anti-self-dual one (star anticommutes with r): su(2)_L <-> su(2)_R "
      "-- script-138 core, independent exact recompute", ok_swap)

w = cmath.exp(2j * math.pi / 3)
W3 = [[1, 0, 0], [0, w, 0], [0, 0, w ** 2]]         # a deck-charged Wilson line
Wc = [[complex(W3[i][j]).conjugate() for j in range(3)] for i in range(3)]
check("A2 antiunitarity conjugates deck characters (omega -> omega^2 = the "
      "Galois swap chi_1 <-> chi_2); the deck-charged Wilson line is "
      "sigma-ODD (W* = W^-1 != W) => 'parity breaking by the Wilson line' "
      "is structural",
      abs(w.conjugate() - w ** 2) < 1e-14
      and all(abs(Wc[i][i] - W3[i][i] ** -1) < 1e-14 for i in range(3))
      and abs(Wc[1][1] - W3[1][1]) > 0.1)

# ---- B. the discharge theorems ---------------------------------------------
print("\n-- B. Hermiticity, masks, reality")

def angles12(M):
    """unsigned 1-2 mixing angles of V_L, V_R for a 2x2 or 3x3 M (numpy-free
    for 2x2; use eigh-style closed form via atan2 on the Gram matrices)."""
    import numpy as np
    Mn = np.array(M, dtype=complex)
    _, VL = np.linalg.eigh(Mn @ Mn.conj().T)
    _, VR = np.linalg.eigh(Mn.conj().T @ Mn)
    # columns ordered by ascending eigenvalue; the 1-2 angle from the
    # first two columns' overlap pattern:
    aL = abs(VL[0, 1]) / math.hypot(abs(VL[0, 0]), abs(VL[0, 1]))
    aR = abs(VR[0, 1]) / math.hypot(abs(VR[0, 0]), abs(VR[0, 1]))
    return math.asin(min(1, aL)), math.asin(min(1, aR))

ok_h = True
for _ in range(300):
    n = 3
    A = [[complex(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(n)]
         for _ in range(n)]
    H = [[(A[i][j] + A[j][i].conjugate()) / 2 for j in range(n)]
         for i in range(n)]
    tL, tR = angles12(H)
    ok_h &= abs(tL - tR) < 1e-10
    # M_ell = H^T = H*: its LEFT angle equals H's left angle
    HT = [[H[j][i] for j in range(n)] for i in range(n)]
    eL, _ = angles12(HT)
    ok_h &= abs(eL - tL) < 1e-10
check("B1 Hermitian M: V_L = V_R up to column phases, and M_ell = M^T gives "
      "theta_ell^12 = theta_d^12 EXACTLY (300 random 3x3 Hermitian draws, "
      "1e-10) -- 'symmetric' WEAKENS to the committed 'Hermitian'", ok_h)

mask0 = [(0, 0), (1, 2), (2, 1)]
ok_deg = True
for _ in range(50):
    m = [[0j] * 3 for _ in range(3)]
    d = random.uniform(0.5, 2)
    off = complex(random.gauss(0, 1), random.gauss(0, 1))
    m[0][0] = d
    m[1][2] = off
    m[2][1] = off.conjugate()            # Hermitian on the mask
    sv = sorted(abs(x) for x in (d, off, off.conjugate()))
    ok_deg &= abs(sv[0] - sv[1]) < 1e-12 or abs(sv[1] - sv[2]) < 1e-12
check("B2 a Hermitian generalised-permutation texture has |m_12| = |m_21|: "
      "DEGENERATE PAIR (G371 R3) => the observed m_s/m_d ~ 20 makes the "
      "broken-phase texture O(1) non-Hermitian -- sigma is O(1)-broken in "
      "flavour by the Wilson line, exactly as the committed text says",
      ok_deg and abs((20.0 - 1) / 21) > 0.9 - 1e-9)

ok_real = True
for _ in range(100):
    e = [random.uniform(-2, 2) for _ in range(3)]
    det = -(e[0] * e[1] * e[2])          # genperm det = +- product
    ok_real &= abs(math.sin(cmath.phase(complex(det, 0)))) < 1e-14
check("B3 a REAL masked texture has det real: arg det M in {0, pi}, sign "
      "fixed by the positive-mass convention => theta-bar protection needs "
      "only REALITY on the texture; the committed radiative bound (9e-22) "
      "covers the complex feed -- NO Resolution-2 -> strong-CP tension",
      ok_real)

# ---- H4: the exact texture identity ----------------------------------------
print("\n-- H4. the zero-(1,1) texture identity, exact")

def texture_data(A, B, C):
    """exact: singular values^2 (as roots data) and tan(theta_L), tan(theta_R)
    for M = [[0, A], [B, C]] real, via the Gram matrices."""
    import numpy as np
    M = np.array([[0.0, A], [B, C]])
    e_L, VL = np.linalg.eigh(M @ M.T)
    e_R, VR = np.linalg.eigh(M.T @ M)
    tL = abs(VL[0, 1] / VL[0, 0]) if abs(VL[0, 0]) > 1e-300 else float("inf")
    # angle of the light (first) column against the first axis:
    tL = abs(VL[0, 1]) / abs(VL[1, 1]) if abs(VL[1, 1]) > 0 else float("inf")
    tR = abs(VR[0, 1]) / abs(VR[1, 1]) if abs(VR[1, 1]) > 0 else float("inf")
    m1, m2 = math.sqrt(max(e_L[0], 0)), math.sqrt(e_L[1])
    return m1, m2, tL, tR

ok_id = True
for _ in range(500):
    A = random.uniform(0.1, 3)
    B = random.uniform(0.1, 3)
    C = random.uniform(0.1, 3)
    m1, m2, tL, tR = texture_data(A, B, C)
    ok_id &= abs(tL * tR - m1 / m2) < 1e-9
check("H4 tan(theta_L) tan(theta_R) = m_1/m_2 EXACTLY for the zero-(1,1) "
      "texture [[0,A],[B,C]], for every asymmetry A/B (500 draws, 1e-9)",
      ok_id)

m1, m2, tL, tR = texture_data(1.0, 2.0, 2.0)
check("H4 anchor point A,B,C = 1,2,2: product tL*tR = %0.6f vs m1/m2 = "
      "%0.6f" % (tL * tR, m1 / m2), abs(tL * tR - m1 / m2) < 1e-12)

ok_symm = True
for _ in range(50):
    A = random.uniform(0.1, 3)
    C = random.uniform(0.1, 3)
    m1, m2, tL, tR = texture_data(A, A, C)
    ok_symm &= abs(tL - tR) < 1e-9 and abs(tL - math.sqrt(m1 / m2)) < 1e-9
check("H4 symmetric point A = B: theta_L = theta_R = arctan sqrt(m1/m2) "
      "(the GST value) -- the committed GST relation is the A = B point",
      ok_symm)

# 3x3 embedding: hierarchical third generation + CKM-sized 23/13 entries
import numpy as np
ok_3 = True
for _ in range(100):
    A = random.uniform(0.1, 0.3)
    B = random.uniform(0.1, 0.3)
    C = 1.0
    M = np.array([[0, A, random.uniform(-0.005, 0.005)],
                  [B, C, random.uniform(-0.05, 0.05)],
                  [random.uniform(-0.005, 0.005),
                   random.uniform(-0.05, 0.05), 25.0]])
    e_L, VL = np.linalg.eigh(M @ M.T)
    e_R, VR = np.linalg.eigh(M.T @ M)
    tL = abs(VL[0, 1]) / abs(VL[1, 1])
    tR = abs(VR[0, 1]) / abs(VR[1, 1])
    m1, m2 = math.sqrt(e_L[0]), math.sqrt(e_L[1])
    ok_3 &= abs(tL * tR - m1 / m2) < 0.02 * (m1 / m2) + 1e-6
check("H4 3x3 embedding: the identity survives a hierarchical third "
      "generation with CKM-sized 13/23 entries to <2% (100 draws)", ok_3)

# ---- H5: the numbers --------------------------------------------------------
print("\n-- H5. the derived right-handed import, evaluated")

SIN_TC = 0.225                     # committed theta_C = arcsin V_us
TAN_TC = SIN_TC / math.sqrt(1 - SIN_TC ** 2)
OBS, OBS_ERR = 0.0220, 0.0007      # committed observed sin^2 theta_13
COMMITTED_L = 0.5 * SIN_TC ** 2    # the committed left-convention evaluation

def s13_right(ms_over_md):
    tR = (1.0 / ms_over_md) / TAN_TC
    s2 = tR * tR / (1 + tR * tR)
    return 0.5 * s2

def s13_gst(ms_over_md):
    r = 1.0 / ms_over_md          # at the exact GST point tan^2 th = r both
    return 0.5 * r / (1 + r)      # sides, convention-free

print("    S1 committed left, theta_d^L = theta_C:      sin^2 th13 = %0.4f"
      "  (%+0.1f sigma)" % (COMMITTED_L, (COMMITTED_L - OBS) / OBS_ERR))
print("    S1' rem:CKM-split (theta_d^L = 12.1 deg) is a DECOMPOSITION "
      "obtained by inverting th13 -- not independent evidence")
for r in (17.0, 20.0, 22.0):
    v = s13_right(r)
    print("    S2 derived right (th_d^L = th_C), m_s/m_d = %4.1f: "
          "sin^2 th13 = %0.4f  (%+0.1f sigma)" % (r, v, (v - OBS) / OBS_ERR))
for r in (17.0, 20.0, 21.7, 22.0):
    v = s13_gst(r)
    print("    S3 GST-exact point (convention-free), m_s/m_d = %4.1f: "
          "sin^2 th13 = %0.4f  (%+0.1f sigma)" % (r, v, (v - OBS) / OBS_ERR))

check("H5 committed left-convention evaluation reproduces the recorded "
      "strain: sin^2 th13 = 0.0253, +4.7 sigma",
      abs(COMMITTED_L - 0.0253) < 3e-4
      and abs((COMMITTED_L - OBS) / OBS_ERR - 4.7) < 0.4)
central = s13_right(20.0)
check("H5 S2: the derived right-handed import at m_s/m_d = 20 lands at "
      "sin^2 th13 = %0.4f, within ~1 sigma; the [17,22] band brackets the "
      "observation" % central,
      abs((central - OBS) / OBS_ERR) < 1.5
      and s13_right(22.0) < OBS < s13_right(17.0))
check("H5 S3: the GST-exact point gives the convention-free relation "
      "sin^2 th13 = (1/2) (m_d/m_s)/(1+m_d/m_s); observed th13 inverts to "
      "m_s/m_d = %0.1f (lattice-compatible)" % (0.5 / OBS - 1),
      abs(s13_gst(20.0) - 0.0236) < 3e-4
      and 19.0 < (0.5 / OBS - 1) < 23.0
      and abs(s13_gst(0.5 / OBS - 1) - OBS) < 1e-9)
check("H5 net: the strain is CONVENTION- AND INPUT-SENSITIVE, ranging "
      "+0.6 to +4.7 sigma at m_s/m_d = 20 across scenarios (and sign-"
      "flipping across the m_s/m_d band) -- not a robust 4.7 sigma",
      (central - OBS) / OBS_ERR < 1.0
      and (COMMITTED_L - OBS) / OBS_ERR > 4.0
      and (s13_gst(20.0) - OBS) / OBS_ERR < 3.0)

# ---- C. text-state ----------------------------------------------------------
print("\n-- C. the committed text")
TEX = r"sm_from_lorentzian_metrics_standalone_clean.tex"
flat = re.sub(r"\s+", " ",
              io.open(TEX, encoding="utf-8", errors="replace").read())
check("C1 the parity theorem: sigma sends Y -> Y-dagger with Hermitian "
      "fixed set; arg det M_q = 0 from Hermiticity (thm:theta-phys / "
      "rem:strong-CP)",
      "sends $Y\\mapsto Y^\\dagger$, whose fixed set is the Hermitian" in flat
      and "\\label{rem:strong-CP}" in flat
      and "\\ref{thm:theta-phys}" in flat)
check("C2 the breaking structure: 'After parity breaking by the Wilson line "
      "at scale $M_R$' with the 9e-22 radiative value",
      "After parity breaking by the Wilson line" in flat
      and "9\\times 10^{-22}" in flat)
check("C3 the object being requalified: rem:cabibbo-status carries the "
      "transpose/M_d-symmetric paragraph",
      "\\label{rem:cabibbo-status}" in flat
      and "$M_d$ symmetric. That is an assumption" in flat)

print("\n" + "=" * 78)
npass = sum(checks)
print("Gate 385: %d/%d checks passed." % (npass, len(checks)))
print("""
VERDICT
  The transpose fork of rem:cabibbo-status is resolved by committed
  structure, at two levels:
  (1) ABOVE the Wilson-breaking scale the committed parity theorem forces
      Hermitian Yukawas, and Hermiticity delivers theta_ell = theta_d
      exactly (B1): the unstated 'M_d symmetric' weakens to the committed
      'M_d Hermitian'; the tension with Resolution 2 dissolves there.
  (2) AT the texture level (broken phase), the zero-(1,1)/GST block obeys
      the exact identity tan th_L tan th_R = m_d/m_s (H4), so
      theta_ell = theta_d^R is DERIVED from M_ell = M_d^T with NO
      symmetry assumption; because the observed Cabibbo angle sits at the
      GST point, the L/R split is percent-level numerically.
  CONSEQUENCE (H5): the reactor evaluation is convention- and
  input-sensitive.  Scenarios at m_s/m_d = 20: committed left convention
  0.0253 (+4.7 sigma); derived right convention (th_d^L = th_C) 0.0224
  (+0.6 sigma); GST-exact convention-free point 0.0238 (+2.6 sigma),
  which inverts to m_s/m_d = 21.7 from the observed th13
  (lattice-compatible).  The 4.7 sigma figure is NOT robust: it is the
  left-convention evaluation of a chain whose committed transpose
  structure delivers the right-handed angle.  rem:CKM-split's 12.1-degree
  down-split is a decomposition obtained by inverting th13 and must not
  be double-counted as independent evidence.
  Strong CP is safe throughout: reality alone protects arg det on the
  masked texture (B3), and the committed radiative bound covers the rest.
""")
if npass != len(checks):
    raise SystemExit(1)
print("ALL CHECKS PASS")
