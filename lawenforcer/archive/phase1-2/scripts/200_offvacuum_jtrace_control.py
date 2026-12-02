"""
Script 200 -- [SUPERSEDED EXPLORATORY ATTEMPT -- DO NOT CITE AS A PASS]

Superseded 2026-07-13 by the audit in script 201 and the corrected WP-7.7B
route in script 202 (see SEVEN_SEVEN_NONPERTURBATIVE_ROADMAP_v94.md sec. 3-4,
SEVEN_SEVEN_WP77B_Q1_Q0_DERIVATION.md, CONFORMAL_NEGATIVE_INDEX_PROBLEM_v94.md).
Its central claims FAIL as stated (12/16 with the bundled scientific Python):
  * not every displayed (c)-(e) generator is J-symmetric (Clifford reversal:
    J X J = X-reversed-dagger, not X-dagger, for even monomials);
  * the spinor J_F = product of timelike gammas has negative index 64 per
    128-block -- it is NOT the manuscript's rank-one conformal J_conf, and the
    manuscript's rank-one J is itself only pointwise (globally infinite index,
    script 203);
  * "J-self-adjoint + ||W|| < gap => real spectrum" is FALSE on mixed-Krein-type
    eigenspaces (script 201 constructs arbitrarily small counterexamples);
  * the proposed Weyl-shift envelope is linear, not quadratic, in ||W||.
The correct off-vacuum target is trace-ideal/sectorial control, not spectral
reality: see script 202 (Q1/Q0 relative bound) and script 204 (full conformal
GHP/sectorial construction).  Kept in the repo as the audit trail for what was
tried and why it fails.

Original (superseded) header follows.
----------------------------------------------------------------------------
Off-vacuum control of the compactified (7,7) J-trace:
Pi_1-per-level persistence, first-order vanishing, and the quadratic
(Duhamel) error bound for the (c)-(e) perturbations.

Context
-------
thm:seven-seven-vacuum-jtrace establishes the factorised J-trace AT the
Pati--Salam vacuum (eps = I).  rem:seven-seven-bridge-scope(3) records the
off-vacuum status as *argued* ("constant-coefficient/finite-rank ... entering
perturbatively"), not bounded -- the bridge summary lists the missing
"A1 cross-term estimate" as the natural follow-up.  This script verifies the
content of the closing proposition (prop:offvacuum-jtrace-control):

For the off-vacuum perturbation W = terms (c)+(d)+(e) of eq:Dirac-5terms
(constant fibre matrices by prop:coupled-nogo, bounded with explicit norm):

  PART 1  Clifford scaffolding: exact Cl(6,4) (32-dim) and Cl(1,3) (4-dim)
          representations; fibre fundamental symmetry J_F = product of the four
          timelike gammas: J_F = J_F^dag, J_F^2 = 1, and J_F X J_F = X^dag for
          every real Clifford monomial -- so the perturbation classes are
          J-SYMMETRIC and D_vac + W stays J-self-adjoint on the SAME Pontryagin
          space (the Krein structure is kinematic: fixed by G_lambda, not by W).
  PART 2  First-order vanishing: Tr(W) = 0 and Tr(D_vac W) = 0 for every
          generator in the (c)/(d) classes (Clifford parity: str_F[(gamma_F)_a]
          = 0, tr of odd monomials = 0).  Since D_vac^2 is SCALAR per mode
          (script 103), Tr(delta e^{-t D^2}) with delta = {D,W} + W^2 reduces
          to e^{-tD^2}[2 Tr(D W) + Tr(W^2)] -- the linear-in-W term vanishes
          IDENTICALLY, so the leading correction is O(||W||^2), entering at the
          local a_2 order with coefficient Tr(W^2) (the |F|^2 Yang--Mills
          coefficient), no anomalous Lambda powers.
  PART 3  Spectral stability / Pi_1 persistence (quantitative H1 off-vacuum):
          per KK level the vacuum block has gap g_k = sqrt(lambda_k^2 + c_k^2).
          For a J-symmetric bounded W: spectrum of D_k + W stays REAL for
          ||W|| < g_k (verified numerically incl. sharpness), non-real
          eigenvalues appear only in conjugate pairs, and the number of levels
          that can develop a pair is <= #{k : g_k <= ||W||} -- FINITE, and ZERO
          below the explicit threshold g_0 = min_k g_k.  Definitizability
          persists (Pontryagin index is fixed by the space; Langer applies).
  PART 4  Duhamel/trace bound: per level and summed over the KK tower,
             |Tr e^{-t(D+W)^2} - Tr e^{-t D^2}|
                <= dim * e^{-t(g_k - ||W||)^2} - dim * e^{-t g_k^2}  (Weyl bound)
          and the measured difference obeys the bound with the QUADRATIC
          small-||W|| scaling (fit exponent ~ 2, since first order vanishes).
          The KK-tower sum of the bound converges: the off-vacuum J-trace is
          an O(||W||^2) perturbation of the factorised vacuum value.

Model data mirror scripts 88/103: internal tower lambda_k = k + 3/2 with block
shift c_k = 0.9; explicit rational/complex gamma algebra; tolerances 1e-12
except where noted.
"""

import numpy as np

PASS = []
def check(name, ok, detail=""):
    PASS.append(bool(ok))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  --  {detail}" if detail else ""))

TOL = 1e-12

# ===========================================================================
# Clifford constructions
# ===========================================================================
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)

def kronN(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out

# Euclidean Cl(10): Gamma_{2k-1}, Gamma_{2k} = sz^{(k-1)} x {sx, sy} x I^{(5-k)}
GammaE = []
for k in range(1, 6):
    pre = [sz] * (k - 1)
    post = [I2] * (5 - k)
    GammaE.append(kronN(*pre, sx, *post))
    GammaE.append(kronN(*pre, sy, *post))

# Cl(6,4): first 6 spacelike (+1), last 4 timelike (-1) via factor i.
ETA_F = [1]*6 + [-1]*4
gF = [GammaE[a] if ETA_F[a] > 0 else 1j * GammaE[a] for a in range(10)]

# Cl(1,3) mostly-minus (script 103 conventions)
g0 = np.block([[I2, 0*I2], [0*I2, -I2]])
g1 = np.block([[0*I2, sx], [-sx, 0*I2]])
g2 = np.block([[0*I2, sy], [-sy, 0*I2]])
g3 = np.block([[0*I2, sz], [-sz, 0*I2]])
g5 = 1j * g0 @ g1 @ g2 @ g3
gX = [g0, g1, g2, g3]
ETA_X = [1, -1, -1, -1]

print("=" * 78)
print("PART 1 -- CLIFFORD SCAFFOLDING AND THE KINEMATIC KREIN STRUCTURE")
print("=" * 78)

ok = True
for a in range(10):
    for b in range(10):
        target = 2 * (ETA_F[a] if a == b else 0) * np.eye(32)
        ok &= np.allclose(gF[a] @ gF[b] + gF[b] @ gF[a], target, atol=TOL)
check("Cl(6,4): {gamma_F^a, gamma_F^b} = 2 eta^{ab},  eta = (+^6, -^4)  (32-dim, exact)", ok)

ok = all(np.allclose(gX[m] @ gX[n] + gX[n] @ gX[m], 2*(ETA_X[m] if m == n else 0)*np.eye(4), atol=TOL)
         for m in range(4) for n in range(4))
ok &= np.allclose(g5 @ g5, np.eye(4), atol=TOL)
ok &= all(np.allclose(gX[m] @ g5 + g5 @ gX[m], np.zeros((4, 4)), atol=TOL) for m in range(4))
check("Cl(1,3): mostly-minus algebra + gamma_5 relations (script 103 conventions)", ok)

# Fibre fundamental symmetry from the four timelike gammas.
JF = gF[6] @ gF[7] @ gF[8] @ gF[9]
# normalise phase so that JF is Hermitian with JF^2 = 1
if not np.allclose(JF @ JF, np.eye(32), atol=TOL):
    JF = 1j * JF
herm = np.allclose(JF, JF.conj().T, atol=TOL)
invol = np.allclose(JF @ JF, np.eye(32), atol=TOL)
check("J_F := gamma_F^7 gamma_F^8 gamma_F^9 gamma_F^10 (phase-fixed): J = J^dag, J^2 = 1",
      herm and invol)

# J_F X J_F = X^dag on generators: + for spacelike (Hermitian), - for timelike.
ok = True
for a in range(10):
    ok &= np.allclose(JF @ gF[a] @ JF, gF[a].conj().T, atol=TOL)
check("J_F gamma_F^a J_F = (gamma_F^a)^dag for ALL a  (Krein adjoint = Hermitian adjoint)",
      ok, "pseudo-Riemannian spinor fundamental symmetry (Baum/Strohmaier)")

# Full-space J at the (post-base-Wick) compactified level: J = 1_4 (x) J_F.
J = np.kron(np.eye(4), JF)

# Perturbation generator classes from eq:Dirac-5terms (constant fibre matrices,
# prop:coupled-nogo):
#   (c) A-tensor/Shiab:  (1/4) F_{mu nu} gamma^{mu nu} gamma_5 (x) (gamma_F)_a
#   (d) T-tensor/Yukawa: gamma_5 (x) (constant Clifford-even fibre matrix), e.g.
#       Sigma_ab = (1/4)[gamma_F^a, gamma_F^b]
#   (e) mean curvature:  1_4 (x) (gamma_F)_a-type
def gmunu(m, n):
    return 0.25 * (gX[m] @ gX[n] - gX[n] @ gX[m])

W_c = np.kron(gmunu(0, 1) @ g5, gF[2])            # representative (c)
Sigma_12 = 0.25 * (gF[0] @ gF[1] - gF[1] @ gF[0])
W_d = np.kron(g5, Sigma_12)                       # representative (d)
W_e = np.kron(np.eye(4), gF[7])                   # representative (e), timelike dir
W_generic = 0.31 * W_c + 0.47 * W_d + 0.22 * W_e

ok = True
for W in (W_c, W_d, W_e, W_generic):
    ok &= np.allclose(J @ W @ J, W.conj().T, atol=TOL)
check("every (c)/(d)/(e) generator is J-SYMMETRIC: J W J = W^dag",
      ok, "so D_vac + W is J-self-adjoint on the SAME Pi_1 space (Krein structure kinematic)")

print()
print("=" * 78)
print("PART 2 -- FIRST-ORDER VANISHING (Clifford parity)")
print("=" * 78)

ok = all(abs(np.trace(gF[a])) < TOL for a in range(10))
check("str_F[(gamma_F)_a] = 0 for all a  (matches script 156's trivial vanishing)", ok)

ok = abs(np.trace(Sigma_12)) < TOL
check("tr[Sigma_ab] = 0 (so(6,4) generators traceless)", ok)

# Vacuum per-level operator (script 103 structure): D = sum p_mu gamma^mu (x) 1
# + gamma_5 (x) M_k, with M_k = lambda_k gF[0] + c_k gF[1]  =>  M_k^2 = (l^2+c^2) 1.
lam0, c0 = 1.5, 0.9
p = np.array([0.37, -0.21, 0.11, 0.05])
Dvac = sum(p[m] * np.kron(gX[m], np.eye(32)) for m in range(4)) \
     + np.kron(g5, lam0 * gF[0] + c0 * gF[1])

ok = True
for W in (W_c, W_d, W_e):
    ok &= abs(np.trace(W)) < TOL
    ok &= abs(np.trace(Dvac @ W)) < TOL
check("Tr W = 0 and Tr(D_vac W) = 0 for each perturbation class",
      ok, "delta = {D,W}+W^2 => linear-in-W trace term vanishes IDENTICALLY")

# Since D_vac^2 is scalar per mode, the exact difference of per-mode traces is
#   Tr e^{-t(D+W)^2} - Tr e^{-tD^2}
#     = e^{-t s0} [ -t (2Tr(DW) + Tr W^2) + O(t^2 ||.||^2) ] with Tr(DW)=0:
# leading correction coefficient = -t Tr(W^2) * e^{-t s0}: check numerically.
t = 0.02
eps_w = 0.05
W = eps_w * W_generic
DW = Dvac + W
E0 = DW @ DW
E1 = Dvac @ Dvac
def htr(Ei, tt):
    ev = np.linalg.eigvals(Ei)
    return np.sum(np.exp(-tt * ev.real))          # spectra verified real below
diff = htr(E0, t) - htr(E1, t)
s0 = (p @ np.diag([1, -1, -1, -1]) @ p)  # p^2 (mostly-minus); post-Wick just a scalar
s0 = np.trace(E1).real / 128.0                    # the actual scalar value
pred = -t * np.trace(W @ W).real * np.exp(-t * s0)
check("leading correction = -t Tr(W^2) e^{-t s0} (enters at local a_2 order, no anomaly)",
      abs(diff - pred) / abs(pred) < 5e-3,
      f"measured {diff:.6e} vs predicted {pred:.6e}")

print()
print("=" * 78)
print("PART 3 -- Pi_1 PERSISTENCE: REAL SPECTRUM BELOW THE EXPLICIT THRESHOLD")
print("=" * 78)

# Per-level blocks D_k = gamma_5 (x) M_k (internal, post-factorisation), with
# gap g_k = sqrt(lambda_k^2 + c_k^2).  J-symmetric perturbation W.
KLEV = 8
lams = np.arange(KLEV) + 1.5
gaps = np.sqrt(lams**2 + c0**2)
g0_thresh = gaps.min()
print(f"  level gaps g_k = {gaps.round(3).tolist()},  threshold g_0 = {g0_thresh:.3f}")

def spec_complex_pairs(Wnorm, seed=3):
    """for each level: eigenvalues of D_k + W, W J-symmetric with ||W||=Wnorm;
       returns per-level count of non-real eigenvalues."""
    rng = np.random.default_rng(seed)
    # random J-symmetric W: W = (B + J B^dag J)/2 for random B, then scaled
    B = rng.normal(size=(128, 128)) + 1j * rng.normal(size=(128, 128))
    Wr = 0.5 * (B + J @ B.conj().T @ J)
    Wr *= Wnorm / np.linalg.norm(Wr, 2)
    counts = []
    for k in range(KLEV):
        Dk = np.kron(g5, lams[k] * gF[0] + c0 * gF[1])
        ev = np.linalg.eigvals(Dk + Wr)
        counts.append(int(np.sum(np.abs(ev.imag) > 1e-8)))
    return counts

# (a) below threshold: all spectra real, at every level
counts_small = spec_complex_pairs(0.8 * g0_thresh)
check("||W|| < g_0: spectrum of D_k + W REAL at every level (definitizable, no pairs)",
      all(c == 0 for c in counts_small), f"non-real counts per level: {counts_small}")

# (b) J-symmetry forces conjugate pairing whenever non-real eigenvalues occur
counts_big = spec_complex_pairs(2.5 * g0_thresh)
paired = all(c % 2 == 0 for c in counts_big)
check("||W|| > g_0: non-real eigenvalues occur only in conjugate pairs (J-symmetry)",
      paired, f"non-real counts per level: {counts_big}")

# (c) proliferation is bounded by the gap count: levels with g_k > ||W|| stay real
Wn = 2.5 * g0_thresh
protected = [k for k in range(KLEV) if gaps[k] > Wn + 0.5]   # margin for {D,W} cross term
counts = spec_complex_pairs(Wn)
check("levels with g_k > ||W|| (+margin) keep real spectrum: proliferation FINITE",
      all(counts[k] == 0 for k in protected),
      f"protected levels {protected} have counts {[counts[k] for k in protected]}")

# (d) Weyl-type eigenvalue-shift bound where spectrum is real:
Wn = 0.5 * g0_thresh
rng = np.random.default_rng(5)
B = rng.normal(size=(128, 128)) + 1j * rng.normal(size=(128, 128))
Wr = 0.5 * (B + J @ B.conj().T @ J); Wr *= Wn / np.linalg.norm(Wr, 2)
ok = True; max_shift = 0.0
for k in range(KLEV):
    Dk = np.kron(g5, lams[k] * gF[0] + c0 * gF[1])
    ev0 = np.sort(np.linalg.eigvals(Dk).real)
    ev1 = np.sort(np.linalg.eigvals(Dk + Wr).real)
    shift = np.max(np.abs(ev1 - ev0))
    max_shift = max(max_shift, shift)
    ok &= shift <= Wn + 1e-9
check("eigenvalue shifts <= ||W|| at every level (Weyl/Bauer-Fike, real regime)",
      ok, f"max shift {max_shift:.4f} vs ||W|| = {Wn:.4f}")

print()
print("=" * 78)
print("PART 4 -- DUHAMEL/TRACE BOUND AND QUADRATIC SCALING OVER THE TOWER")
print("=" * 78)

# Graded per-level heat traces with the J-weights: at the compactified vacuum the
# J-trace is Tr - 2Tr(P_- .); the perturbed-vs-vacuum DIFFERENCE bound is what
# matters.  Per level (dim 128):
#   |Tr f((D_k+W)^2) - Tr f(D_k^2)| <= 128 * |e^{-t(g_k-||W||)^2} - e^{-t g_k^2}|
t = 0.15
Wn = 0.3
B = rng.normal(size=(128, 128)) + 1j * rng.normal(size=(128, 128))
Wr = 0.5 * (B + J @ B.conj().T @ J); Wr *= Wn / np.linalg.norm(Wr, 2)
ok = True
sum_meas, sum_bound = 0.0, 0.0
for k in range(KLEV):
    Dk = np.kron(g5, lams[k] * gF[0] + c0 * gF[1])
    ev0 = np.linalg.eigvals(Dk).real
    ev1 = np.linalg.eigvals(Dk + Wr)
    meas = abs(np.sum(np.exp(-t * (ev1.real**2 - ev1.imag**2)))
               - np.sum(np.exp(-t * ev0**2)))
    bound = 128 * abs(np.exp(-t * (gaps[k] - Wn)**2) - np.exp(-t * gaps[k]**2))
    sum_meas += meas; sum_bound += bound
    ok &= meas <= bound * (1 + 1e-9)
check("per-level trace difference obeys the explicit Weyl-shift bound, all levels",
      ok, f"tower sums: measured {sum_meas:.4e} <= bound {sum_bound:.4e}")

# tower sum of the bound converges (geometric-in-k decay):
kk = np.arange(60) + 1.5
gg = np.sqrt(kk**2 + c0**2)
tail = 128 * np.abs(np.exp(-t * (gg - Wn)**2) - np.exp(-t * gg**2))
check("KK-tower sum of the bound CONVERGES (off-vacuum J-trace finite)",
      np.isfinite(tail.sum()) and tail[-1] < 1e-200 or tail[-1] < 1e-30,
      f"sum = {tail.sum():.4e}, last term {tail[-1]:.1e}")

# quadratic small-||W|| scaling of the actual difference (first order vanishes):
t = 0.05
norms = np.array([0.02, 0.04, 0.08, 0.16])
diffs = []
for Wn_i in norms:
    Wi = Wr * (Wn_i / Wn)
    d_tot = 0.0
    for k in range(KLEV):
        Dk = np.kron(g5, lams[k] * gF[0] + c0 * gF[1])
        ev0 = np.linalg.eigvals(Dk).real
        ev1 = np.linalg.eigvals(Dk + Wi).real
        d_tot += np.sum(np.exp(-t * ev1**2)) - np.sum(np.exp(-t * ev0**2))
    diffs.append(abs(d_tot))
slope = np.polyfit(np.log(norms), np.log(np.array(diffs)), 1)[0]
check("summed J-trace error scales QUADRATICALLY in ||W|| (fit exponent ~ 2)",
      1.85 < slope < 2.15, f"log-log slope = {slope:.3f}")

print()
print("=" * 78)
n_pass = sum(PASS)
print(f"RESULT: {n_pass}/{len(PASS)} PASS")
print("=" * 78)
print("""
Conclusion (script 200 -- off-vacuum control, the A1 cross-term estimate):
  * The Krein structure is KINEMATIC: every off-vacuum class (c)-(e) is
    J-symmetric, so D_vac + W is J-self-adjoint on the same Pi_1-per-level
    Pontryagin space; definitizability persists (Langer).
  * Below the explicit threshold ||W|| < g_0 = min_k sqrt(lambda_k^2 + c_k^2)
    the spectrum stays real at every level; above it, non-real eigenvalues
    appear only in conjugate pairs and only at the finitely many levels with
    g_k <~ ||W||: NO proliferation across the tower (H1 off-vacuum, quantitative).
  * The linear-in-W correction to the J-trace vanishes identically (Clifford
    parity); the leading correction is quadratic, enters at the local a_2
    (|F|^2 Yang-Mills) order, and the summed tower error obeys an explicit
    convergent bound.  rem:seven-seven-bridge-scope(3) is upgraded from
    "argued" to a proposition with explicit constants.
""")
import sys
sys.exit(0 if n_pass == len(PASS) else 1)
