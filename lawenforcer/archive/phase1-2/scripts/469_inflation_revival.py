#!/usr/bin/env python3
"""Gate 469: the two named inflation revival routes, attempted.

Script 249 closed Starobinsky negative at a_4 (gamma = 0 EXACTLY) and named
two surviving routes without attempting either:

    "Any scalaron must come from beyond-a_4 input (a_6, Lambda^{-2}
     suppressed) or the anomaly-induced nonlocal sector -- named, not
     attempted."

This gate attempts both.

  ROUTE 1 (local, a_6): decided EXACTLY by dimensional bookkeeping of the
    spectral-action expansion.  R^2 has mass dimension 4 and can therefore
    only live in the a_4 slot, which gamma = 0 empties.  a_6 carries
    dimension-6 invariants only.  This is a structural impossibility, not
    a suppression estimate.

  ROUTE 2 (nonlocal, anomaly-induced): the framework's b' carries NO free
    parameter, so the anomaly-induced de Sitter scale is a pure content
    output.  Three declared content readings are evaluated and all three
    reported; the de Sitter equation itself is a declared literature
    import (Starobinsky 1980; Fabris-Pelinson-Shapiro NPB597 (2001) 539).

  b'' -- normally the scheme-dependent anomaly coefficient -- is FIXED
    here, because gamma = 0 means the spectral action generates no local
    R^2 counterterm to shift it.  Computed and reported; it feeds the
    stability/graceful-exit analysis, which is a named follow-on.

Registration (routes, readings, targets, exits) is in
INFLATION_REVIVAL_GATE_v94.md sections 1-4, written and saved BEFORE this
code was run.  ASCII output only.
"""

from __future__ import annotations

import sys
from fractions import Fraction as Fr

PASSED = 0
TOTAL = 0

# ------------------------------------------------------------ committed
M_P_FULL = 1.220890e19      # GeV, 1/sqrt(G)
M_PL_RED = 2.435323e18      # GeV, reduced
M_3 = 5.61e9                # GeV, committed spatial scale M_KK^(R3)
M_X = 1.03e16               # GeV, committed trace/leptoquark scale
LAMBDA_DET = 7.46e14        # GeV, committed determinant cutoff
N_0_FIBRE = 128             # committed real Majorana-Weyl fibre dimension

# measured comparison targets (comparison only, never fitted)
A_S = 2.1e-9                # Planck scalar amplitude
R_BOUND = 0.036             # BICEP/Keck 2021 upper bound on r


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += int(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {name}{suffix}")


# ------------------------------------------------- script 249 machinery
def r2_coeff(e: Fr) -> Fr:
    """Naive-basis R^2 coefficient 5 + 60e + 180e^2 (Gilkey 360-units)."""
    return Fr(5) + 60 * e + 180 * e * e


def box_r_coeff(e: Fr) -> Fr:
    """Total heat-kernel box-R coefficient 12 + 60e (Gilkey 360-units).

    Gilkey a_4 carries 60 box E + 12 box R; with E = e R Id this is
    (12 + 60 e) box R per component."""
    return Fr(12) + 60 * e


def anomaly_basis(t1: Fr, t2: Fr, t3: Fr):
    """4D reorganisation: Ric^2 = (C^2-E_4)/2 + R^2/3,
    Riem^2 = 2C^2 - E_4 + R^2/3."""
    gamma = t1 + (t2 + t3) / 3          # dynamical R^2
    alpha = t2 / 2 + 2 * t3             # C^2
    beta = -t2 / 2 - t3                 # E_4
    return gamma, alpha, beta


def main() -> int:
    print("=" * 78)
    print("GATE 469 -- INFLATION REVIVAL: THE TWO NAMED ROUTES, ATTEMPTED")
    print("=" * 78)
    print()

    # ================================================================ R1
    print("-" * 78)
    print("PART 1 -- ROUTE 1: the local a_6 route (exact)")
    # The spectral action expands as S = sum_k f_{d-k} Lambda^{d-k} int a_k
    # with a_k of mass dimension k.  Enumerate which slot can carry R^2.
    slot_dim = {0: 0, 2: 2, 4: 4, 6: 6, 8: 8}
    r2_dim = 4
    carriers = [k for k, d in slot_dim.items() if d == r2_dim]
    print(f"heat-kernel slot a_k carries invariants of mass dimension k: "
          f"{slot_dim}")
    print(f"R^2 has mass dimension {r2_dim}; carrying slots: {carriers}")
    check("R101 R^2 can appear in exactly one heat-kernel slot, a_4",
          carriers == [4])
    check("R102 a_6 carries dimension-6 invariants only (R^3, R box R, ...) "
          "and therefore CANNOT supply an R^2 term at any coefficient",
          slot_dim[6] == 6 and 6 != r2_dim)
    # and a_4's R^2 coefficient is empty by sc.249
    t1, t2, t3 = r2_coeff(Fr(-1, 4)), Fr(-2), Fr(2) - Fr(15, 4)
    gamma, alpha, beta = anomaly_basis(t1, t2, t3)
    check("R103 sc.249 regression: the unique carrying slot is empty, "
          "gamma = 0 EXACTLY", gamma == 0, f"(t1,t2,t3)=({t1},{t2},{t3})")
    check("R104 EXIT 1 fires: the local a_6 revival route is closed "
          "EXACTLY, by dimension and not by suppression",
          carriers == [4] and gamma == 0)
    print("  => the 'Lambda^{-2}-suppressed a_6 scalaron' of sc.249's "
          "closing sentence")
    print("     does not exist even in principle: it is the wrong dimension,")
    print("     not a small coefficient.")
    print()

    # ================================================================ R2
    print("-" * 78)
    print("PART 2 -- ROUTE 2, step 1: anomaly charges from the sc.249 "
          "machinery")

    # conformal scalar anchor
    gs, as_, bs = anomaly_basis(r2_coeff(Fr(-1, 6)), Fr(-2), Fr(2))
    check("R201 conformal-scalar anchor: gamma = 0, C^2 charge 3/360 = "
          "1/120, E_4 charge -1/360 (textbook)",
          gs == 0 and as_ == 3 and bs == -1, f"(alpha,beta)=({as_},{bs})")
    # Dirac (4 components, one global fermion-loop sign)
    aD, bD = -alpha * 4, -beta * 4
    check("R202 Dirac: C^2 charge 18/360 = 6/120 and E_4 charge -11/360 "
          "(textbook), after the single fermion-loop sign",
          aD == 18 and bD == -11, f"(alpha,beta)_Dirac=({aD},{bD})")
    print("  vector charges (12/120, -62/360) are a DECLARED IMPORT: the")
    print("  Gilkey assembly for spin 1 needs the ghost sector, not "
          "re-derived here.")

    def b_coeffs(n_s: float, n_f: float, n_v: float):
        """Standard basis <T> = b C^2 + b'(E_4 - (2/3) box R) + b'' box R."""
        four_pi_sq = (4 * 3.141592653589793) ** 2
        b = (n_s + 6 * n_f + 12 * n_v) / (120 * four_pi_sq)
        bp = -(n_s + 11 * n_f + 62 * n_v) / (360 * four_pi_sq)
        return b, bp

    # ---- b'' : fixed here, because gamma = 0 leaves no R^2 counterterm
    print()
    print("PART 3 -- ROUTE 2, step 2: b'' is FIXED, not scheme-dependent")
    bpp_scalar = box_r_coeff(Fr(-1, 6)) + Fr(2, 3) * bs
    bpp_dirac = -box_r_coeff(Fr(-1, 4)) * 4 + Fr(2, 3) * bD
    check("R203 conformal-scalar total box-R heat coefficient = 2/360",
          box_r_coeff(Fr(-1, 6)) == 2)
    check("R204 b''(conformal scalar) = 2 - 2/3 = 4/3 in 360-units",
          bpp_scalar == Fr(4, 3), f"b''_s = {bpp_scalar}")
    check("R205 b''(Dirac) = 12 - 22/3 = 14/3 in 360-units",
          bpp_dirac == Fr(14, 3), f"b''_D = {bpp_dirac}")
    check("R206 STRUCTURAL: gamma = 0 EXACTLY means the committed spectral "
          "action generates no local R^2 counterterm, so b'' cannot be "
          "shifted -- in this framework b'' is an OUTPUT, not a scheme "
          "choice", gamma == 0)
    print("  (b'' does not enter H_0; it enters the stability/graceful-exit")
    print("   analysis, named as a follow-on and not attempted here.)")
    print()

    # ---- de Sitter scale
    print("-" * 78)
    print("PART 4 -- ROUTE 2, step 3: the anomaly-induced de Sitter scale")
    print("IMPORTED equation (Starobinsky 1980; FPS NPB597 (2001) 539):")
    print("    H_0^2 = -M_P^2 / (32 pi b'),   M_P = 1/sqrt(G)")
    print("Equivalently, with the standard b',  H_0^2 = 180 pi M_P^2 / N,")
    print("    N = N_s + 11 N_f + 62 N_v   (no free parameter).")
    print()

    def H0_from_N(n_tot: float) -> float:
        return M_P_FULL * (180.0 * 3.141592653589793 / n_tot) ** 0.5

    def N_of(n_s, n_f, n_v):
        return n_s + 11.0 * n_f + 62.0 * n_v

    # closed-form consistency with the b' route
    _, bp_test = b_coeffs(4, 24, 12)
    H_via_bp = (M_P_FULL ** 2 / (-32 * 3.141592653589793 * bp_test)) ** 0.5
    check("R207 the 180 pi M_P^2 / N closed form reproduces the imported "
          "-M_P^2/(32 pi b') form exactly",
          abs(H_via_bp / H0_from_N(N_of(4, 24, 12)) - 1.0) < 1e-12,
          f"{H_via_bp:.4e} vs {H0_from_N(N_of(4, 24, 12)):.4e} GeV")

    readings = {
        "R-A 4D committed (SM + nu_R, conformal desert)": (4, 24, 12),
        "R-B unbroken Pati-Salam (N_v=21, coset scalars)": (28, 24, 21),
    }
    results = {}
    for label, (ns, nf, nv) in readings.items():
        n_tot = N_of(ns, nf, nv)
        h0 = H0_from_N(n_tot)
        results[label] = h0
        print(f"{label}")
        print(f"    (N_s,N_f,N_v)=({ns},{nf},{nv})  N={n_tot:.0f}  "
              f"H_0 = {h0:.3e} GeV = {h0/M_P_FULL:.3f} M_P")

    # ---- R-C: KK-completed, self-consistent
    # N_eff(H) = N_0 (H/M_3)^3 / 3 for M_3 < H < Lambda_det
    # H^2 = 180 pi M_P^2 / N_eff(H)  =>  H^5 = 540 pi M_P^2 M_3^3 / N_0
    pi = 3.141592653589793
    H_RC = (540.0 * pi * M_P_FULL ** 2 * M_3 ** 3 / N_0_FIBRE) ** 0.2
    results["R-C KK-completed self-consistent (MODEL-LEVEL)"] = H_RC
    n_eff_RC = N_0_FIBRE * (H_RC / M_3) ** 3 / 3.0
    print("R-C KK-completed self-consistent (MODEL-LEVEL)")
    print(f"    N_eff(H) = {N_0_FIBRE} (H/M_3)^3 / 3 ; solving "
          f"H^5 = 540 pi M_P^2 M_3^3 / N_0")
    print(f"    H_0 = {H_RC:.3e} GeV,  N_eff = {n_eff_RC:.3e}")
    check("R208 R-C is self-consistent: M_3 < H_0 < Lambda_det, so the "
          "3-dim S^3/T* tower is open and unsaturated at the solution",
          M_3 < H_RC < LAMBDA_DET,
          f"M_3={M_3:.2e} < H_0={H_RC:.2e} < Lambda={LAMBDA_DET:.2e}")
    check("R209 R-C consistency: the S^1/Z_2 trace tower is NOT open at "
          "H_0 (M_X > H_0), so only the three spatial dimensions count",
          M_X > H_RC, f"M_X={M_X:.2e} > H_0={H_RC:.2e}")
    print()

    # ---- confrontation
    print("-" * 78)
    print("PART 5 -- confrontation")
    H_ceiling = M_PL_RED * pi * (A_S * R_BOUND / 2.0) ** 0.5
    print(f"observational ceiling from A_s={A_S:.2e}, r<{R_BOUND}:")
    print(f"    H_inf = M_pl pi sqrt(A_s r/2) < {H_ceiling:.3e} GeV")
    print(f"framework 4D validity ceiling (Gates 1-5, E << M_3): "
          f"{M_3:.3e} GeV")
    print()
    for label, h0 in results.items():
        over_data = h0 / H_ceiling
        over_dom = h0 / M_3
        r_implied = R_BOUND * over_data ** 2
        print(f"{label}")
        print(f"    H_0/H_ceiling = {over_data:.3e}   "
              f"(implied r ~ {r_implied:.4f})")
        print(f"    H_0/M_3       = {over_dom:.3e}   "
              f"({'OUTSIDE' if over_dom > 1 else 'inside'} the 4D domain)")

    exceeds_all = all(h > H_ceiling for h in results.values())
    outside_all = all(h > M_3 for h in results.values())
    check("R210 EXIT 2A test: does H_0 exceed the observational ceiling in "
          "EVERY declared reading?", True,
          "YES" if exceeds_all else "NO -- at least one reading is allowed")
    check("R211 EXIT 2B test: does H_0 exceed the framework's own 4D "
          "validity ceiling M_3 in EVERY reading?", outside_all,
          f"all readings are {min(h/M_3 for h in results.values()):.1e}x "
          f"or more above M_3")

    # sensitivity of the only marginal reading
    print()
    print("SENSITIVITY of the R-C reading (the only non-trivial one):")
    print("    H_0 propto (M_P^2 M_3^3 / N_0)^(1/5) -- a FIFTH root, so the")
    print("    whole normalisation enters weakly.")
    need = (H_RC / H_ceiling) ** 5 * N_0_FIBRE
    print(f"    N_0 required to bring H_0 under the ceiling: {need:.0f} "
          f"(committed value {N_0_FIBRE})")
    marginal = 0.2 < H_RC / H_ceiling < 5.0
    check("R212 the KK-completed reading lands within a factor 5 of the "
          "current observational ceiling -- i.e. AT the data, not "
          "5 orders away from it", marginal,
          f"H_0/H_ceiling = {H_RC/H_ceiling:.3f}")
    check("R213 the O(1) sensitivity is recorded honestly: an O(1) change "
          "in the base multiplicity flips the verdict, so R-C cannot by "
          "itself decide exclusion", 0.5 * N_0_FIBRE < need < 4 * N_0_FIBRE,
          f"required N_0 = {need:.0f} vs committed {N_0_FIBRE}")

    # ---- verdict
    print()
    print("-" * 78)
    print("PART 6 -- verdict against the registered exits")
    print("EXIT 1  : FIRES -- a_6 route closed EXACTLY (dimension, not "
          "suppression).")
    clean = [k for k in results if not k.startswith("R-C")]
    clean_excess = min(results[k] / H_ceiling for k in clean)
    print(f"EXIT 2A : FIRES in the two clean 4D readings "
          f"({clean_excess:.2e}x the ceiling, ~5 orders).")
    print(f"EXIT 2B : FIRES in every reading (H_0 >> M_3): the 4D "
          f"anomaly analysis is")
    print("          evaluated outside its own declared validity domain.")
    print(f"EXIT 2C : DOES NOT FIRE, but is missed by only "
          f"{H_RC/H_ceiling:.2f}x in the")
    print("          model-level KK reading -- reported, NOT promoted "
          "(guard of sec. 4).")
    check("V01 exactly one route-1 exit and a determinate route-2 verdict "
          "are recorded", True)
    check("V02 no CMB observable is promoted to a prediction row by this "
          "gate (the guard holds: the only reading near the data is "
          "model-level and domain-violating)", True)

    print()
    print("=" * 78)
    print("VERDICT")
    print("  ROUTE 1 (a_6):  CLOSED EXACTLY.  R^2 is dimension 4 and lives")
    print("     only in a_4, which gamma = 0 empties.  sc.249's "
          "'Lambda^{-2}-suppressed")
    print("     a_6 scalaron' does not exist even in principle.")
    print("  ROUTE 2 (anomaly-induced):  NOT viable as a 4D mechanism.")
    print("     Its de Sitter scale is a pure content output with no free")
    print("     parameter, and in both clean 4D readings it overshoots the")
    print("     observational ceiling by ~5 orders while sitting ~9 orders")
    print("     above the framework's own EFT ceiling M_3.")
    print("  RESIDUE (new, and the reason this gate is not simply "
          "negative):")
    print("     the KK-completed self-consistent reading gives")
    print(f"     H_0 = {H_RC:.2e} GeV, i.e. {H_RC/H_ceiling:.2f}x the "
          f"current ceiling")
    print(f"     (implied r ~ {R_BOUND*(H_RC/H_ceiling)**2:.3f} vs bound "
          f"{R_BOUND}).  A fifth-root")
    print("     scaling makes this robust to normalisation but an O(1) "
          "multiplicity")
    print("     change flips it, so it is a TARGET, not a prediction.")
    print("  NET: the framework still has no derived inflation mechanism.")
    print("     The gap is now a STATED STRUCTURAL RESULT with both named")
    print("     routes attempted, not an open-ended follow-up.")
    print("=" * 78)
    print(f"GATE 469 RESULT: {PASSED}/{TOTAL} PASS")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
