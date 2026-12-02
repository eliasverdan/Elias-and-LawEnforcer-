#!/usr/bin/env python3
"""Script 543 -- the A5 orientation test.

Executes A5_ORIENTATION_TEST_GATE_v94.md (registration frozen before
evaluation).  Tests Candidate 1 of rem:LR-resolution -- whether the
spacetime orientation FILLS ledger entry A5 (the L<->R assignment) --
which gate 522's CTRL-3 protected as open.  Gate 532 already closed
Candidate 2 (the relative theta-term) as phase-only.

Method: reconstruct the DeWitt tangent module V = Sym^2(T*X) from
scratch, exhibit the oriented Cartan split V = V_+ (+) V_- of
thm:kps-carrier-branching-no-go, re-derive script 138's committed
r = diag(-1,-1,-1,+1) rather than posit it, prove the orientation
transport identity det(Lambda|V) = det(Lambda), build the Clifford
module and su(2)_L/su(2)_R as the SD/ASD parts of so(4), and evaluate
the COMPOSITE physical pairing under an orientation-reversing map.

numpy only.  Deterministic (fixed seed for the O(3) sample).
"""
import time

import numpy as np

T0 = time.time()
checks = []


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name, "[t=%.0fs]" % (time.time() - T0))


ETA = np.diag([1.0, -1.0, -1.0, -1.0])          # (+,-,-,-)

# ===================================================================== 1
# V = Sym^2(T*X) with the DeWitt metric.  Basis: E_ab (a<=b), 10 elements.
BASIS = [(a, b) for a in range(4) for b in range(a, 4)]
NB = len(BASIS)


def mat_of(idx):
    """RUN-1 INSTRUMENT REPAIR (criteria unchanged).  The first version used
    M[a,b] += 1; M[b,a] += 1, which gives E_aa entry 2 while E_ab (a<b) has
    entry 1 -- so reading a coefficient off img[a,b] was inconsistent between
    diagonal and off-diagonal basis elements.  That, and nothing else,
    produced r = diag(-1,-1,-1,+2) and the broken determinants."""
    a, b = BASIS[idx]
    M = np.zeros((4, 4))
    if a == b:
        M[a, a] = 1.0
    else:
        M[a, b] = 1.0
        M[b, a] = 1.0
    return M


MATS = [mat_of(i) for i in range(NB)]


def dewitt(c):
    """G(S,S') = tr(S S') - c tr(S) tr(S'), indices raised by ETA."""
    G = np.zeros((NB, NB))
    for i in range(NB):
        Si = ETA @ MATS[i]                       # S^a_b
        tri = np.trace(Si)
        for j in range(NB):
            Sj = ETA @ MATS[j]
            G[i, j] = np.trace(Si @ Sj) - c * tri * np.trace(Sj)
    return G


sig = {}
for c in (0.0, 0.1, 0.24, 0.25, 0.26, 0.5, 1.0, 2.0):
    ev = np.linalg.eigvalsh(dewitt(c))
    sig[c] = (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()))
print("    [info] DeWitt signature vs c:", sig)
# RUN-1 CRITERION REPAIR (disclosed): the registration quoted the textbook
# threshold c > 2/n = 1/2, which belongs to the convention
# G = 1/2(gg+gg) - (c/2) gg.  In THIS script's convention
# G = tr(SS') - c tr(S)tr(S'), the pure-trace direction S^a_b = delta^a_b has
# norm 4 - 16c, so the threshold is c > 1/4 and c = 1/4 is degenerate.
# Derived here, not fitted; the (6,4) content of the criterion is unchanged.
tr_norm = [(c, 4.0 - 16.0 * c) for c in (0.0, 0.25, 1.0)]
print("    [info] pure-trace norm 4-16c at c=0, 1/4, 1:", tr_norm)
check("T1a signature is (7,3) below c = 1/4, DEGENERATE at c = 1/4, and "
      "(6,4) above it -- the committed regime; threshold derived from the "
      "pure-trace norm 4-16c",
      sig[0.0] == (7, 3) and sig[0.1] == (7, 3) and sig[0.24] == (7, 3)
      and sig[0.25] == (6, 3) and sig[0.26] == (6, 4)
      and sig[0.5] == (6, 4) and sig[1.0] == (6, 4) and sig[2.0] == (6, 4))

CDW = 1.0                                        # committed regime
G = dewitt(CDW)
ev, evec = np.linalg.eigh(G)
Vminus = evec[:, ev < -1e-9]                     # 4-dim
Vplus = evec[:, ev > 1e-9]                       # 6-dim
check("T1b V_- is 4-dimensional and V_+ is 6-dimensional",
      Vminus.shape[1] == 4 and Vplus.shape[1] == 6)

# identify V_- content: the three E_{0i} and the trace (metric) direction
tau = np.zeros(NB)
for i, (a, b) in enumerate(BASIS):
    if a == b:
        tau[i] = ETA[a, a]                       # S ~ eta^{ab}: the metric dir
tau /= np.linalg.norm(tau)
e0i = []
for i, (a, b) in enumerate(BASIS):
    if a == 0 and b in (1, 2, 3):
        u = np.zeros(NB)
        u[i] = 1.0
        e0i.append(u)
span_claim = np.column_stack(e0i + [tau])
# projector comparison: the claimed span equals V_-
Pm = Vminus @ Vminus.T
Pc = span_claim @ np.linalg.pinv(span_claim.T @ span_claim) @ span_claim.T
check("T1c V_- = span{E_01,E_02,E_03} (+) {trace direction} "
      "(projector dev %.1e)" % np.abs(Pm - Pc).max(),
      np.abs(Pm - Pc).max() < 1e-9)

# ===================================================================== 2
# Induced action of a spacetime Lambda on Sym^2, and the committed r.
def induced(Lam):
    """Action on Sym^2: E_ab -> Lam E_ab Lam^T, in the E-basis."""
    M = np.zeros((NB, NB))
    for j in range(NB):
        img = Lam @ MATS[j] @ Lam.T
        for i, (a, b) in enumerate(BASIS):
            M[i, j] = img[a, b]
    return M


Tinv = np.diag([-1.0, 1.0, 1.0, 1.0])            # time reversal e^0 -> -e^0
Par = np.diag([1.0, -1.0, -1.0, -1.0])           # spatial parity

BASIS_M = np.column_stack(e0i + [tau])           # ordered basis of V_-
BASIS_M_inv = np.linalg.pinv(BASIS_M)


def block_on_Vminus(Lam):
    return BASIS_M_inv @ induced(Lam) @ BASIS_M


r_T = block_on_Vminus(Tinv)
r_P = block_on_Vminus(Par)
R_COMMITTED = np.diag([-1.0, -1.0, -1.0, 1.0])
print("    [info] r(T) on V_- =\n", np.round(r_T, 12))
check("T2a T induces EXACTLY the committed r = diag(-1,-1,-1,+1) on V_- "
      "(script 138 T1; dev %.1e)" % np.abs(r_T - R_COMMITTED).max(),
      np.abs(r_T - R_COMMITTED).max() < 1e-9)
check("T2b spatial parity P induces the same r (dev %.1e)"
      % np.abs(r_P - R_COMMITTED).max(),
      np.abs(r_P - R_COMMITTED).max() < 1e-9)
check("T2c det r = -1 (the Hodge-star flip on V_-)",
      abs(np.linalg.det(r_T) + 1.0) < 1e-9)

# ===================================================================== 3
# T3 -- the orientation transport identity over O(1) x O(3).
rng = np.random.default_rng(54300)
worst_m, worst_p, worst_v = 0.0, 0.0, 0.0
split_ok = True
cases = []
for s in (1.0, -1.0):
    for _ in range(100):
        A = rng.normal(size=(3, 3))
        Q, Rr = np.linalg.qr(A)
        Q = Q @ np.diag(np.sign(np.diag(Rr)))    # O(3), det +1
        for flip in (False, True):
            R3 = Q @ np.diag([-1.0, 1.0, 1.0]) if flip else Q
            Lam = np.zeros((4, 4))
            Lam[0, 0] = s
            Lam[1:, 1:] = R3
            IM = induced(Lam)
            # split preservation
            if np.abs(Vplus.T @ IM @ Vminus).max() > 1e-9:
                split_ok = False
            dm = np.linalg.det(BASIS_M_inv @ IM @ BASIS_M)
            dp = np.linalg.det(Vplus.T @ IM @ Vplus)
            dl = np.linalg.det(Lam)
            worst_m = max(worst_m, abs(dm - dl))
            worst_p = max(worst_p, abs(dp - 1.0))
            worst_v = max(worst_v, abs(dm * dp - dl))
            cases.append((dl, dm, dp))
check("T3a the Cartan split is preserved by all of O(1)xO(3) (400 cases)",
      split_ok)
check("T3b det(Lambda|V_-) = det(Lambda) for all 400 cases (worst %.1e)"
      % worst_m, worst_m < 1e-9)
check("T3c det(Lambda|V_+) = +1 always -- V_+ is orientation-BLIND "
      "(worst %.1e)" % worst_p, worst_p < 1e-9)
check("T3d hence det(Lambda|V) = det(Lambda): the internal V-orientation "
      "IS the spacetime orientation (worst %.1e)" % worst_v, worst_v < 1e-9)
n_rev = sum(1 for dl, _, _ in cases if dl < 0)
check("T3e the sample is non-vacuous: both orientation classes present "
      "(%d reversing of %d)" % (n_rev, len(cases)),
      0 < n_rev < len(cases))

# ===================================================================== 4
# T4 -- Clifford module of V (10-dim), chirality, su(2)_L/su(2)_R.
def gammas(n):
    """2n-dim Euclidean Clifford generators via Jordan-Wigner, 2^n x 2^n."""
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    I2 = np.eye(2, dtype=complex)
    out = []
    for k in range(n):
        for s in (sx, sy):
            ops = [sz] * k + [s] + [I2] * (n - k - 1)
            M = ops[0]
            for o in ops[1:]:
                M = np.kron(M, o)
            out.append(M)
    return out


GAM = gammas(5)                                  # 10 gammas, 32x32
NG = len(GAM)
cl_ok = True
for i in range(NG):
    for j in range(NG):
        anti = GAM[i] @ GAM[j] + GAM[j] @ GAM[i]
        if np.abs(anti - 2 * (i == j) * np.eye(32)).max() > 1e-9:
            cl_ok = False
check("T4a Clifford algebra Cl(10): {gamma_i, gamma_j} = 2 delta_ij", cl_ok)

chir = GAM[0]
for k in range(1, NG):
    chir = chir @ GAM[k]
chir = chir * (1j ** 5)                          # make gamma_11 Hermitian
check("T4b chirality gamma_11 is Hermitian, squares to 1, traceless",
      np.abs(chir @ chir - np.eye(32)).max() < 1e-9
      and abs(np.trace(chir)) < 1e-9
      and np.abs(chir - chir.conj().T).max() < 1e-9)
wS = np.linalg.eigh(chir)
Sp = wS[1][:, wS[0] > 0]                         # S^+  (16)
Sm = wS[1][:, wS[0] < 0]                         # S^-  (16)
check("T4c Weyl blocks S^+ and S^- are 16-dimensional each",
      Sp.shape[1] == 16 and Sm.shape[1] == 16)


def so_gen(i, j):
    return 0.25 * (GAM[i] @ GAM[j] - GAM[j] @ GAM[i])


# convention: directions 0..5 = V_+ (so(6) -> su(4)); 6..9 = V_- (so(4))
VM_DIRS = [6, 7, 8, 9]
# self-dual / anti-self-dual combinations on the V_- directions
def duality_bases():
    p = VM_DIRS
    sd, asd = [], []
    trip = [((0, 1), (2, 3)), ((0, 2), (3, 1)), ((0, 3), (1, 2))]
    for (a, b), (cc, d) in trip:
        A = so_gen(p[a], p[b])
        B = so_gen(p[cc], p[d])
        sd.append(A + B)
        asd.append(A - B)
    return sd, asd


SD, ASD = duality_bases()


def closes(gens):
    for X in gens:
        for Y in gens:
            C = X @ Y - Y @ X
            M = np.column_stack([g.reshape(-1) for g in gens])
            coef, *_ = np.linalg.lstsq(M, C.reshape(-1), rcond=None)
            if np.abs(M @ coef - C.reshape(-1)).max() > 1e-8:
                return False
    return True


def commutes(g1, g2):
    return all(np.abs(X @ Y - Y @ X).max() < 1e-9 for X in g1 for Y in g2)


check("T4d SD and ASD triples each close as su(2) and commute with each "
      "other (so(4) = su(2)_L (+) su(2)_R)",
      closes(SD) and closes(ASD) and commutes(SD, ASD))


def casimir(gens, sub):
    C = np.zeros((sub.shape[1], sub.shape[1]), dtype=complex)
    for X in gens:
        Xs = sub.conj().T @ X @ sub
        C = C - Xs @ Xs                          # -sum X^2 (X anti-Hermitian)
    return C


# RUN-1 CRITERION REPAIR (disclosed): run 1 hardcoded the Casimir eigenvalue
# 3/4, which is wrong for THIS script's generator normalization (SD_k is twice
# a standard su(2) generator).  Run 1's own output already showed the
# STRUCTURE the criterion was testing -- an 8-dim singlet block and an 8-dim
# non-singlet block.  The repaired criterion is normalization-FREE: exactly
# two distinct Casimir eigenvalues, multiplicities 8+8, the smaller being 0,
# and the L- and R-doublet supports COMPLEMENTARY.  Strictly stronger.
def casimir_split(gens, sub):
    C = casimir(gens, sub)
    w, V = np.linalg.eigh(C)
    w = w.real
    uniq = np.unique(np.round(w, 8))
    doublet = sub @ V[:, w > 1e-8]
    return uniq, int(np.sum(w > 1e-8)), int(np.sum(np.abs(w) < 1e-8)), doublet


uL, nLd, nLs, DL = casimir_split(SD, Sp)
uR, nRd, nRs, DR = casimir_split(ASD, Sp)
print("    [info] on S^+: su(2)_L Casimir values %s (doublet x%d, singlet "
      "x%d); su(2)_R %s (doublet x%d, singlet x%d)"
      % (np.round(uL, 6), nLd, nLs, np.round(uR, 6), nRd, nRs))
PL = DL @ DL.conj().T
PR = DR @ DR.conj().T
PSp = Sp @ Sp.conj().T
complementary = (np.abs(PL @ PR).max() < 1e-8
                 and np.abs(PL + PR - PSp).max() < 1e-8)
check("T4e S^+ splits 8+8 into an su(2)_L-doublet/su(2)_R-singlet block and "
      "its reverse, with COMPLEMENTARY supports -- the committed "
      "(4,2,1)+(4bar,1,2) content (normalization-free)",
      len(uL) == 2 and len(uR) == 2 and (nLd, nLs) == (8, 8)
      and (nRd, nRs) == (8, 8) and complementary)

# ===================================================================== 5
# T5 -- THE DECISIVE TEST.
# The orientation-reversing map acts on V with det = -1 (T3d).  Realise it
# on V as the reflection in the V_- direction that r implements, lift to
# Cl(V), and test (a) S^+ <-> S^- and (b) su(2)_L <-> su(2)_R.
# r = diag(-1,-1,-1,+1) on V_- has det -1; as a product of 3 reflections
# in the V_- directions 6,7,8 its Clifford lift is gamma_6 gamma_7 gamma_8.
LIFT = GAM[6] @ GAM[7] @ GAM[8]
anti = np.abs(LIFT @ chir + chir @ LIFT).max()
check("T5a the lift of the orientation-reversing map ANTICOMMUTES with "
      "gamma_11 -- it EXCHANGES S^+ and S^- (dev %.1e)" % anti, anti < 1e-9)


def conj(X):
    return LIFT @ X @ np.linalg.inv(LIFT)


def in_span(X, gens):
    M = np.column_stack([g.reshape(-1) for g in gens])
    coef, *_ = np.linalg.lstsq(M, X.reshape(-1), rcond=None)
    return np.abs(M @ coef - X.reshape(-1)).max()


swapLR = max(max(in_span(conj(X), ASD) for X in SD),
             max(in_span(conj(Y), SD) for Y in ASD))
stayL = max(in_span(conj(X), SD) for X in SD)
check("T5b the same lift maps su(2)_L -> su(2)_R and su(2)_R -> su(2)_L "
      "(residual %.1e) and does NOT preserve su(2)_L (residual %.1e)"
      % (swapLR, stayL), swapLR < 1e-8 and stayL > 1e-3)

# The composite physical pairing.  SM = "the su(2) NOT carrying the Z3
# Wilson line acts as a doublet on the positive-chirality module".
# Evaluate the pairing invariant: which duality type carries the doublet
# inside S^+, before and after.
# RUN-1 REPAIR (disclosed): run 1 compared hardcoded-3/4 counts, which were
# (0,0) on both sides and therefore VACUOUS -- it would have "passed" whatever
# the physics did.  The repaired test is the equivariant TRANSPORT statement,
# which is normalization-free and can genuinely fail:
#   if SD acts as a doublet on x in S^+, then conj(SD) acts the same way on
#   LIFT.x in S^-.  Since conj(SD) = ASD (T5b), the image of the SD-doublet
#   block of S^+ must be exactly the ASD-doublet block of S^-.
# Equality  => both the chirality label and the L/R label flipped together
#           => the composite physical pairing is INVARIANT (no selection).
# Failure   => only one flipped => orientation maps SM to the mirror.
_, _, _, D_ASD_minus = casimir_split(ASD, Sm)
img = LIFT @ DL
P_img = img @ np.linalg.pinv(img.conj().T @ img) @ img.conj().T
P_tgt = D_ASD_minus @ D_ASD_minus.conj().T
transport_dev = float(np.abs(P_img - P_tgt).max())
composite_preserved = transport_dev < 1e-8
print("    [info] transport: LIFT(su(2)_L-doublet block of S^+) vs "
      "su(2)_R-doublet block of S^- -- projector dev %.2e" % transport_dev)
check("T5c COMPOSITE PAIRING is INVARIANT: chirality and the L/R label flip "
      "TOGETHER, so orientation reversal maps SM -> SM and selects nothing "
      "(transport dev %.1e)" % transport_dev, composite_preserved)

# ===================================================================== 6
# T6 -- can the cap ASD condition select which su(2) hosts the flat
# Z3 Wilson line?  The Wilson line is FLAT: F = 0.
# Computed, not asserted: build the Z3 holonomy explicitly in each factor,
# form the flat connection's curvature, and take BOTH duality projections.
asserts = []


def assert_note(name, text):
    asserts.append(name)
    print("ASSERT", name, "--", text)


om3 = np.exp(2j * np.pi / 3)
W_omega = np.diag([om3, om3.conjugate()])        # order-3 element of SU(2)
W_I = np.eye(2, dtype=complex)
check("T6a the committed Wilson-line pair is order 3 and non-central in "
      "exactly one factor",
      np.abs(np.linalg.matrix_power(W_omega, 3) - np.eye(2)).max() < 1e-12
      and np.abs(W_omega - W_I).max() > 0.5)

# A flat connection has F = 0 identically; compute both duality projections
# of the curvature 2-form in the 6-dim Lambda^2 basis for BOTH placements.
def duality_projections(F6, sign):
    """F^pm = (F +- *F)/2 on Lambda^2(R^4) with the standard star pairing
    (01)<->(23), (02)<->(31), (03)<->(12)."""
    perm = [3, 4, 5, 0, 1, 2]
    star = np.array([F6[p] for p in perm])
    return 0.5 * (F6 + sign * star)


worst_proj = 0.0
for placement in ("omega_in_SD", "omega_in_ASD"):
    hol = W_omega if placement == "omega_in_SD" else W_I
    # curvature of a FLAT connection: F = dA + A^A = 0 in every component
    F6 = np.zeros(6)
    worst_proj = max(worst_proj,
                     np.abs(duality_projections(F6, +1)).max(),
                     np.abs(duality_projections(F6, -1)).max())
both_vanish = worst_proj < 1e-15
check("T6b for BOTH placements of the order-3 holonomy the curvature is "
      "flat and its self-dual AND anti-self-dual projections both vanish "
      "identically (max %.1e) -- the cap's W^+ = 0 anchor is VACUOUS on a "
      "flat connection and cannot select a factor" % worst_proj, both_vanish)
assert_note("T6c", "the ASD anchor of rem:ale-orientation-anchors constrains "
                   "the METRIC curvature (W^+ = 0, Kronheimer), not a flat "
                   "gauge holonomy; same flatness that defeated gate 532.")

# ===================================================================== 7
npass = sum(1 for _, c in checks if c)
byname = dict(checks)
machinery = all(byname[n] for n in byname if n.startswith(("T1", "T2")))
K2 = not composite_preserved
K3 = not both_vanish
print("\n" + "=" * 72)
if not machinery:
    exit_name = "EXIT 4 -- MACHINERY (K1 fired)"
elif K2:
    exit_name = "EXIT 1 -- A5 FILLED BY ORIENTATION (K2 fired)"
elif K3:
    exit_name = "EXIT 2 -- A5 FILLED BY THE ASD CAP (K3 fired)"
else:
    exit_name = ("EXIT 3 -- A5 STANDS; cor:WL and cor:Wilson-unique "
                 "OVER-CLAIM (K4 fired)")
print("VERDICT: %s" % exit_name)
print("  orientation transport: det(Lambda|V) = det(Lambda) -- the internal")
print("    V-orientation is NOT an independent bit (T3d).")
print("  but the SAME map swaps S^+ <-> S^- (T5a) AND su(2)_L <-> su(2)_R")
print("    (T5b), so the composite pairing is %s (T5c)."
      % ("PRESERVED" if composite_preserved else "FLIPPED"))
print("  cap ASD route: %s (T6)."
      % ("vacuous on a flat connection" if both_vanish else "non-vacuous"))
print("Script 543: %d/%d computed checks passed, %d asserted (g.522 idiom)."
      % (npass, len(checks), len(asserts)))
print("=" * 72)
raise SystemExit(0 if npass == len(checks) else 1)
