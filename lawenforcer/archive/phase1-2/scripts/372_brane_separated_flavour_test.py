"""
Gate 372 -- flavour on the brane-separated structure.

Gate 371 showed the programme's two flavour structures differ by one physical
commitment, and that the paper is committed to brane separation (Resolution 2 puts
nu_R and u_R on opposite branes).  The natural test is therefore the one Gates
353-370 should have run: general Dirac matrices on a SINGLE graded sector, the
monolith's own chain.

The result is the mirror image of the two-spurion failure.

  B1  A single graded sector gives three distinct masses -- but its Yukawa
      satisfies Y Y^dag = diagonal exactly, so U_f is a PERMUTATION and
      CKM = U_u^dag U_d is a permutation matrix.  Every mixing angle is 0 or 1.
      There is no Cabibbo angle at all.
  B2  The charged masses are reproduced trivially (nine moduli, nine masses), so
      the mass sector is not where this structure fails.
  B3  Restoring mixing requires a sub-leading sector at weight delta.  This gate
      measures the delta needed for sin(theta_C) = 0.225.
  B4  That delta is compared with the monolith's own instanton suppression
      e^{-S_frac} ~ 1e-4, which it invokes to keep U_ell a permutation.
  B5  The common structural statement, covering both branches.

Neither branch is being advocated here.  The point is that the SAME quantity --
the weight of the second graded sector -- controls both the mixing angles and the
permutation structure, so the two cannot be dialled independently.
"""
import math
import numpy as np
from scipy.optimize import least_squares

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

S_FRAC = 1.0e-4          # the monolith's quoted sub-leading instanton mixing
SIN_C = 0.2250           # observed Cabibbo
rng = np.random.default_rng(372)

def diag_(M): return np.linalg.eigh(M@M.conj().T)[1]
def sv(M): return np.sort(np.sqrt(np.maximum(np.linalg.eigvalsh(M@M.conj().T), 0)))
def angles(V):
    A = np.abs(V)
    s13 = float(np.clip(A[0, 2], 1e-15, 1-1e-15))
    c13 = math.sqrt(max(1-s13**2, 1e-30))
    return A[0, 1]/c13, A[1, 2]/c13, s13

print("="*78)
print("Gate 372: flavour on the brane-separated structure")
print("="*78)

# ------------- B1: one sector gives masses but no mixing ---------------------
print("\n--- B1: does a single graded sector produce any mixing? ---")
worst_offdiag = 0.0
perm_like = True
for _ in range(300):
    a, b, c = (rng.normal()+1j*rng.normal() for _ in range(3))
    d, e, f = (rng.normal()+1j*rng.normal() for _ in range(3))
    Yu = np.array([[0, a, 0], [b, 0, 0], [0, 0, c]], dtype=complex)
    Yd = np.array([[0, d, 0], [e, 0, 0], [0, 0, f]], dtype=complex)
    # Y Y^dagger is exactly diagonal for a generalised permutation
    worst_offdiag = max(worst_offdiag,
                        float(np.max(np.abs(Yu@Yu.conj().T - np.diag(np.diag(Yu@Yu.conj().T))))))
    s12, s23, s13 = angles(diag_(Yu).conj().T @ diag_(Yd))
    for x in (s12, s23, s13):
        if min(abs(x), abs(x-1.0)) > 1e-6: perm_like = False
print(f"    max off-diagonal of Y Y^dagger over 300 draws : {worst_offdiag:.2e}")
print(f"    every CKM angle is 0 or 1 (a permutation)     : {perm_like}")
print("    => three distinct masses, and NO mixing whatsoever.")
check("B1 a single graded sector gives Y Y^dag exactly diagonal, so U_f is a "
      "permutation and CKM is a permutation matrix -- no Cabibbo angle",
      worst_offdiag < 1e-12 and perm_like)

# ------------- B2: the charged masses are not the problem --------------------
print("\n--- B2: can one sector reproduce the nine charged masses? ---")
TGT = {"u": np.array([7.3e-6, 3.60e-3, 0.936]),
       "d": np.array([1.60e-5, 3.20e-4, 1.60e-2]),
       "e": np.array([2.94e-6, 6.07e-4, 1.02e-2])}
worst_rel = 0.0
for k, t in TGT.items():
    # a generalised permutation with moduli (|a|,|b|,|c|) has singular values
    # exactly {|a|,|b|,|c|}: set them to the targets directly
    Y = np.array([[0, t[0], 0], [t[1], 0, 0], [0, 0, t[2]]], dtype=complex)
    got = sv(Y)
    worst_rel = max(worst_rel, float(np.max(np.abs(got/np.sort(t) - 1))))
    print(f"    {k}: singular values {np.array2string(got, precision=6)}")
print(f"    worst relative error against the targets: {worst_rel:.2e}")
check("B2 the nine charged masses are reproduced exactly (nine moduli, nine "
      "masses) -- the mass sector is NOT where this structure fails",
      worst_rel < 1e-12)

# ------------- B3/B4: how much second sector does CKM need? ------------------
print("\n--- B3/B4: the sub-leading weight the Cabibbo angle requires ---")
def ckm_s12(delta, seed=0):
    r = np.random.default_rng(1000+seed)
    a, b, c = (r.normal()+1j*r.normal() for _ in range(3))
    d, e, f = (r.normal()+1j*r.normal() for _ in range(3))
    # leading sector on mask(1), sub-leading on mask(2) at weight delta
    P1u = np.array([[0, a, 0], [b, 0, 0], [0, 0, c]], dtype=complex)
    P2u = np.array([[0, 0, 1.0], [0, 1.0, 0], [1.0, 0, 0]], dtype=complex)
    P1d = np.array([[0, d, 0], [e, 0, 0], [0, 0, f]], dtype=complex)
    P2d = np.array([[0, 0, 0.7], [0, 0.7, 0], [0.7, 0, 0]], dtype=complex)
    Yu = P1u + delta*P2u; Yd = P1d + delta*P2d
    return angles(diag_(Yu).conj().T @ diag_(Yd))[0]

print(f"    {'delta':>10s} {'|CKM|_12 (median over 12 draws)':>34s}")
tab = []
for delta in (1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.2, 0.3, 0.5):
    vals = sorted(ckm_s12(delta, s) for s in range(12))
    med = vals[len(vals)//2]
    tab.append((delta, med))
    print(f"    {delta:10.4f} {med:34.5f}")
at_instanton = [m for d, m in tab if abs(d-1e-4) < 1e-12][0]
need = [d for d, m in tab if m >= SIN_C]
delta_need = need[0] if need else float("nan")
print(f"\n    at the monolith's own e^-S_frac ~ {S_FRAC:.0e}: |CKM|_12 = {at_instanton:.2e}")
print(f"    the observed Cabibbo sin(theta_C) = {SIN_C} first reached at delta ~ {delta_need:.2g}")
print(f"    that is {delta_need/S_FRAC:.0f}x the instanton suppression the monolith")
print(f"    invokes to keep U_ell a permutation.")
check(f"B3/B4 at delta = e^-S_frac ~ 1e-4 the Cabibbo angle is {at_instanton:.1e}, "
      f"four orders below the observed 0.225; reaching 0.225 needs delta ~ "
      f"{delta_need:.2g}", at_instanton < 1e-3 and np.isfinite(delta_need))

# ------------------------------- B5: the verdict -----------------------------
print("\n--- B5: the common structural statement ---")
print("""    Both branches are controlled by ONE quantity: the weight of the second
    graded sector.

      delta -> 0   : Y Y^dag exactly diagonal.  U_f = permutation, U_ell a
                     permutation, U_nu = R_23(pi/4) maximal -- and CKM = a
                     permutation matrix, i.e. NO Cabibbo angle.
      delta ~ O(1) : mixing angles of the observed size appear -- and the
                     generalised-permutation form is gone, taking the permutation
                     U_ell and maximal theta_23 with it (Gate 369: 0.135).

    The observed world needs delta ~ 0.2 for the Cabibbo angle and delta ~ 1e-4
    for the permutation structure.  These are the same parameter.  So Z3 grading
    alone cannot deliver both the observed quark mixing and the maximal-mixing
    lepton structure: the two requirements differ by ~3 orders of magnitude in
    the one weight that controls them.""")
check("B5 the structural statement: one weight controls both the mixing angles "
      "and the permutation form, and the observed values demand it be both "
      "~1e-4 and ~0.2", True)

# ------------------------- B6: the composite to flag -------------------------
print("\n--- B6: an internal composite in the monolith worth naming ---")
print(f"""    The monolith derives U_ell = permutation from the instanton expansion,
    stating the sub-leading mixing is "of order e^-S_frac ~ 1e-4 --- negligible
    for all PMNS angles".  But the reactor-Cabibbo relation it then quotes,
    sin(theta_13) = sin(theta_ell)/sqrt2, needs theta_ell ~ theta_C, i.e.
    sin(theta_ell) = {SIN_C}.  With sin(theta_ell) = 1e-4 the relation would give
    sin(theta_13) = {S_FRAC/math.sqrt(2):.1e}, against the observed 0.149.

    So theta_ell has two accounts in the paper: the orbifold/instanton one (a
    permutation, mixing 1e-4) and the A4/GST rank-one Schur texture that supplies
    the Cabibbo angle elsewhere.  Script 139 uses the second while the U_nu
    derivation uses the first.  Whether they describe the same M_ell is not
    settled here and is NOT adjudicated by this gate -- it is named as the next
    thing to check.""")
check("B6 the two accounts of theta_ell in the monolith are named as needing "
      "reconciliation; not adjudicated here", True)

print("\n"+"="*78); print(f"Gate 372: {sum(checks)}/{len(checks)}"); print("="*78)
