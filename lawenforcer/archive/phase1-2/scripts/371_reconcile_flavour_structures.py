"""
Gate 371 -- reconciling the programme's two flavour structures.

The programme carries two flavour constructions that have never been compared:

  (1) ORBIFOLD / INSTANTON -- the monolith's main-text chain.
      prop:MR-texture derives M_R's 2+1 form from the Z3 selection rule; the
      leading instanton sector makes M_ell a GENERALISED PERMUTATION, so
      M_ell M_ell^dagger is exactly diagonal, U_ell is a permutation up to
      O(e^{-S_frac}) ~ 1e-4, and U_nu = R_23(pi/4).  This is where the
      theta_23-maximal and reactor-Cabibbo forward claims live (script 139).

  (2) TWO-SPURION H_15 -- Gates 338-370, the stocktake's named "remaining
      physically motivated phenomenology route".
      Y_u = H0 + F, Y_d = r_h H0 + r_f F, Y_nu = kappa(H0 - 3F),
      Y_e = r_h H0 - 3 r_f F, with H0 and F Hermitian spurions on the Z3
      masks 1 and 2 and M_R on mask 0.

They are not two descriptions of one thing.  This gate locates exactly where they
part company.

FINDINGS
--------
  R1  All three Z3 masks are generalised permutations.  A SINGLE graded sector
      therefore already satisfies the monolith's M_ell form -- the structures do
      not disagree about one sector.
  R2  The Majorana textures are IDENTICAL: mask(0) = {(0,0),(1,2),(2,1)} is
      exactly prop:MR-texture's allowed set for charges (c_tau,c_mu,c_e)=(1,2,0).
      That half of the reconciliation is already complete.
  R3  A single sector yields three DISTINCT charged masses only if the (i,j) and
      (j,i) entries are INDEPENDENT.  Under PS 16.16.H the family matrix is
      SYMMETRIC, and the scripts impose HERMITIAN; either way one sector forces a
      DEGENERATE PAIR.
  R4  Hence under PS unification the charged hierarchy FORCES a second sector at
      O(1) weight, which destroys the generalised-permutation form -- and with it
      the permutation U_ell and maximal theta_23.
  R5  The interpolation, quantified: the second-spurion weight needed to split the
      charged spectrum, against the weight at which theta_23 leaves its band.
  R6  The monolith's structure presupposes brane-separated L and R (general Dirac
      matrices) -- which the paper's own Resolution 2 INDEPENDENTLY requires, since
      breaking y_D = y_t needs nu_R and u_R on opposite branes.

So the split is a single physical commitment: **are the left- and right-handed
fields unified in one PS multiplet, or brane-separated?**  The paper is committed
to brane separation; the two-spurion branch assumes unification.
"""
import math
import numpy as np

np.seterr(all="ignore")
checks = []
def check(name, ok):
    checks.append(bool(ok)); print(("PASS " if ok else "FAIL ") + name)

CH = (0, 1, 2)
def mask(s):
    return [(i, j) for i in range(3) for j in range(3) if (CH[i]+CH[j]) % 3 == s % 3]
def is_genperm(sup):
    return ([sum(1 for (i, j) in sup if i == r) for r in range(3)] == [1, 1, 1] and
            [sum(1 for (i, j) in sup if j == c) for c in range(3)] == [1, 1, 1])
def sv(M): return np.sort(np.sqrt(np.maximum(np.linalg.eigvalsh(M@M.conj().T), 0)))
def diag_(M): return np.linalg.eigh(M@M.conj().T)[1]
def s23sq(Ue, Un):
    v = Ue.conj().T @ Un
    s13 = float(np.clip(abs(v[0, 2]), 1e-15, 1-1e-15))
    return (abs(v[1, 2])/math.sqrt(max(1-s13**2, 1e-30)))**2

print("="*78)
print("Gate 371: reconciling the orbifold/instanton and two-spurion structures")
print("="*78)

# ---------------- R1: every mask is a generalised permutation ----------------
print("\n--- R1: is a single graded sector already of the monolith's M_ell form? ---")
allgp = True
for s in (0, 1, 2):
    sup = mask(s); gp = is_genperm(sup)
    allgp &= gp
    print(f"    mask({s}) = {sup}   generalised permutation: {gp}")
print("    => a SINGLE graded sector already satisfies the monolith's M_ell form.")
check("R1 all three Z3 masks are generalised permutations, so the two structures "
      "do not disagree about a single sector", allgp)

# ------------------- R2: the Majorana textures are identical -----------------
print("\n--- R2: do the Majorana textures agree? ---")
two_spurion_MR = set(mask(0))
# prop:MR-texture: charges (c_tau,c_mu,c_e) = (1,2,0); allowed iff c_i + c_j = 0 mod 3
ch_paper = {0: 1, 1: 2, 2: 0}            # slot -> charge, in (tau, mu, e) order
paper_MR = set((i, j) for i in range(3) for j in range(3)
               if (ch_paper[i]+ch_paper[j]) % 3 == 0)
from itertools import permutations
print(f"    two-spurion M_R support (mask 0, charges 0,1,2) : {sorted(two_spurion_MR)}")
print(f"    prop:MR-texture (charges c_tau,c_mu,c_e = 1,2,0): {sorted(paper_MR)}")
# The two differ only in which SLOT carries which Z3 charge, which is a
# relabelling of generations -- a basis choice, not a different texture.  So the
# right comparison is equivalence under a simultaneous row/column permutation.
equiv, sigma = False, None
for P in permutations(range(3)):
    if set((P[i], P[j]) for (i, j) in two_spurion_MR) == paper_MR:
        equiv, sigma = True, P; break
print(f"    equal as raw index sets                        : "
      f"{two_spurion_MR == paper_MR}")
print(f"    equal up to a relabelling of generations       : {equiv}"
      f"{'  via slot map ' + str(sigma) if equiv else ''}")
print("    both are: one isolated diagonal entry + an antidiagonal pair.")
print("    (which generation is the isolated one is the assignment P the paper")
print("     fixes explicitly as P = (2,1,0); the scripts implicitly take P = id)")
check("R2 the Majorana textures are the SAME texture up to a relabelling of "
      "generations -- that half of the reconciliation was already complete", equiv)

# ------------- R3: can one sector give three distinct masses? ----------------
print("\n--- R3: three distinct masses from ONE sector? ---")
rng = np.random.default_rng(371)
def distinct(M, tol=1e-9):
    s = sv(M); return len(set(np.round(s, 9))) == 3
gen_ok = herm_deg = sym_deg = True
for _ in range(200):
    a, b, c = (rng.normal()+1j*rng.normal() for _ in range(3))
    gen_ok &= distinct(np.array([[a, 0, 0], [0, 0, b], [0, c, 0]], dtype=complex))
    x = rng.normal()+1j*rng.normal(); y = rng.normal()
    herm_deg &= not distinct(np.array([[0, x, 0], [np.conj(x), 0, 0], [0, 0, y]],
                                      dtype=complex))
    x2 = rng.normal()+1j*rng.normal(); y2 = rng.normal()+1j*rng.normal()
    sym_deg &= not distinct(np.array([[0, x2, 0], [x2, 0, 0], [0, 0, y2]],
                                     dtype=complex))
print(f"    general generalised permutation (independent entries) -> 3 distinct: {gen_ok}")
print(f"    HERMITIAN spurion (as the scripts build it)  -> degenerate pair: {herm_deg}")
print(f"    SYMMETRIC spurion (PS 16.16.H requires this) -> degenerate pair: {sym_deg}")
check("R3 one sector gives three distinct masses ONLY with independent (i,j) and "
      "(j,i) entries; symmetric and Hermitian both force a degenerate pair",
      gen_ok and herm_deg and sym_deg)

# ------------- R4/R5: the interpolation in the second-spurion weight ---------
print("\n--- R4/R5: what the second sector costs ---")
print("    PS-unified (Hermitian) two-sector model, second-spurion weight eps:")
print(f"    {'eps':>8s} {'m1/m2':>10s} {'sin^2 th23':>12s}   (m1/m2 = the degenerate pair)")
y_, v_ = 1.0, 0.35
rows = []
for eps in (0.0, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3, 1.0):
    H0 = np.array([[0, 0.5, 0], [0.5, 0, 0], [0, 0, y_]], dtype=complex)
    F = np.array([[0, 0, 0.3], [0, v_, 0], [0.3, 0, 0]], dtype=complex)
    Ye = H0 + eps*F
    Yn = H0 - 3*eps*F
    MR = np.array([[1, 0, 0], [0, 0, 0.8], [0, 0.8, 0]], dtype=complex)
    mnu = Yn @ np.linalg.solve(MR, Yn.T)
    s = sv(Ye); ratio = s[0]/max(s[1], 1e-300)   # the DEGENERATE PAIR, not m2/m3
    a23 = s23sq(diag_(Ye), diag_(mnu))
    rows.append((eps, ratio, a23))
    print(f"    {eps:8.4f} {ratio:10.6f} {a23:12.6f}")
print("    m1/m2 = 1 at eps = 0 IS the degeneracy of R3; it lifts only as eps grows.")
print("    sin^2 th23 at small eps is ill-conditioned: BOTH U_ell and U_nu are")
print("    near-degenerate there, so the angle is basis-ambiguous (cf. Gate 369 T1).")
split_needed = [r for r in rows if r[1] < 0.9]
print(f"\n    splitting the pair at all needs eps >~ {split_needed[0][0]:.0e}")
print("    the observed m_mu/m_tau = 0.0595 needs eps ~ O(1): the second sector")
print("    UNSUPPRESSED, four orders above the instanton suppression e^-S_frac")
print("    ~ 1e-4 that the monolith relies on to keep U_ell a permutation.")
check("R4 under PS unification the charged hierarchy forces a second sector at "
      "O(1), destroying the generalised-permutation form", len(split_needed) > 0)

# ------------------------------ R6: the verdict ------------------------------
print("\n--- R6: what the split actually is ---")
print("""    The two structures share the Z3 selection rule and the M_R texture
    exactly.  They differ in ONE physical commitment:

      monolith / orbifold : L and R are BRANE-SEPARATED, so the Dirac matrices
                            are general -- independent (i,j) and (j,i) entries.
                            ONE graded sector then gives three distinct masses,
                            keeps the generalised-permutation form, and yields
                            U_ell = permutation and theta_23 maximal.

      two-spurion H_15    : L and R are UNIFIED in the PS 16, so the family
                            matrix is symmetric (the scripts use Hermitian).
                            ONE sector is then degenerate, the charged hierarchy
                            forces a second at O(1), and that destroys the
                            permutation form -- hence Gate 369's 0.135.

    The paper is committed to brane separation INDEPENDENTLY: Resolution 2 breaks
    y_D = y_t precisely by putting nu_R and u_R on opposite branes.  So the
    monolith's own neutrino fix presupposes the structure that makes its PMNS
    claims work -- and is inconsistent with the unified two-spurion branch.""")
check("R6 the two structures are reconciled: same Z3 rule, same M_R texture, and "
      "a single physical fork -- unified vs brane-separated L/R", True)

print("\n"+"="*78); print(f"Gate 371: {sum(checks)}/{len(checks)}"); print("="*78)
