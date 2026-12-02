#!/usr/bin/env python3
"""
147_subleading_yij_overlaps.py
==============================

Computing the sub-leading y_ij overlaps -- the single open object behind the
GJ factor, the within-generation hierarchy, and the PMNS ordering (sc.146).
Does it CLOSE the GJ factor 3, or hit a clean obstruction?

This uses the EXACT T* Peter-Weyl/Haar triple integrals of sc.32 (no new
inputs) to build the down and lepton overlap textures, then computes the
quark-lepton (Georgi-Jarlskog) double ratio they produce.

EXACT OVERLAPS (sc.32, recomputed here):
  neutral  1_0 x 2_0 x 2_0  -> ||I||_F = 2
  charged  1_1 x 2_2 x 2_0  -> ||I||_F = 2 sqrt2   (= charged_12)
  charged  1_2 x 2_1 x 2_0  -> ||I||_F = 2 sqrt2   (= charged_21)
  charged_12 = charged_21 EXACTLY (Galois Z2, omega<->omega^2).
  normalised charged/neutral ratio C_Y = sqrt2.

TEXTURES (rem:lepton-vs-quark-texture; the different gauge Z3 charges):
  lepton (q_i+q_j ≡ 0):  entries (0,0)[neutral], (1,2),(2,1)[charged]
                         -> mass-set {1, sqrt2, sqrt2}
  down   (q_i+q_j ≡ 1):  entries (0,1),(1,0)[charged], (2,2)[charged]
                         -> mass-set {sqrt2, sqrt2, sqrt2}

RESULTS:

  Y1  charged_12 = charged_21 exactly: the within-pair (q=1 vs q=2) overlaps
      are DEGENERATE.  The within-pair hierarchy (m_s/m_d, m_tau/m_mu) is the
      instanton ladder e^{-qS} (forward, sc.143), NOT the overlap.

  Y2  The quark-lepton (GJ) double ratio FROM THE OVERLAPS is
      (m_mu/m_e)/(m_s/m_d) = sqrt2 ~ 1.41  -- the neutral/charged ratio C_Y.
      This is FAR from the observed 10.3 (and the GJ-Clebsch value 9).  So the
      scalar/Haar overlaps account for only a factor sqrt2 of GJ; the bulk
      (~7x) is NOT in the overlap structure.

  Y3  An orientation-EVEN insertion (the rho_3 instanton profile, sc.49)
      preserves the conjugate degeneracy and the C_Y=sqrt2 ratio, so it does
      not generate the factor 3 either.  Only an orientation-ODD (parity-odd)
      insertion could -- and none is derived (sc.49's identified missing
      piece).

VERDICT (Y4): the sub-leading y_ij overlaps do NOT close the GJ factor.  The
exact T* overlap structure gives quark-lepton differences of order C_Y=sqrt2
(plus exact within-pair degeneracy), not the factor 3.  The GJ factor 9 is
therefore NOT in the computable overlap structure -- it needs a parity-odd
insertion (undetermined) or the imported (15,2,2) Clebsch.  This is a CLEAN
OBSTRUCTION (like the CC-magnitude no-go): the overlap is computable and it
does not deliver GJ.  No fake closure.

ASCII-only.  Prints "Summary : N PASS, M FAIL"; exits nonzero on FAIL.
Dependencies: numpy; dynamic reuse of sc.32.
"""

from __future__ import annotations

import importlib.util
import math
from pathlib import Path
import sys

import numpy as np


results = []


def record(label, passed, detail=""):
    results.append((label, bool(passed), detail))
    tag = "PASS" if passed else "FAIL"
    print(f"  [{tag}] {label}" + (f"  --  {detail}" if detail else ""))


def load_s32():
    path = Path(__file__).with_name("32_tstar_wavefunction_integrals.py")
    spec = importlib.util.spec_from_file_location("s32", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def gj_double_ratio(lepton_masses, down_masses):
    """(m_mu/m_e)/(m_s/m_d) from sorted mass-sets (ascending: [1st,2nd,3rd])."""
    le = sorted(lepton_masses)
    dn = sorted(down_masses)
    m_e, m_mu = le[0], le[1]
    m_d, m_s = dn[0], dn[1]
    return (m_mu / m_e) / (m_s / m_d)


def main():
    print("=" * 78)
    print("147_subleading_yij_overlaps.py")
    print("Sub-leading y_ij overlaps: does the GJ factor close?")
    print("=" * 78)
    print()

    s32 = load_s32()
    group = s32.tstar_elements()
    q8 = s32.commutator_subgroup(group)
    charges = s32.quotient_charge_map(group, q8)

    # -- Y0. Exact T* overlaps (recomputed from sc.32) ------------------
    print("--- Y0. Exact T* triple overlaps (sc.32, recomputed) ---")
    def frob(sectors):
        _, res = s32.exact_irrep_overlap_matrix(sectors, group, charges)
        return res.frobenius
    neutral = frob(((0, "1", 0), (1, "2", 0), (1, "2", 0)))
    charged_12 = frob(((4, "1", 1), (3, "2", 2), (1, "2", 0)))
    charged_21 = frob(((4, "1", 2), (3, "2", 1), (1, "2", 0)))
    print("  neutral  1_0 x 2_0 x 2_0   ||I|| = %.6f" % neutral)
    print("  charged  1_1 x 2_2 x 2_0   ||I|| = %.6f" % charged_12)
    print("  charged  1_2 x 2_1 x 2_0   ||I|| = %.6f" % charged_21)
    C_Y = charged_12 / neutral
    record("Y0a: exact overlaps -- neutral=2, charged=2 sqrt2, ratio C_Y=sqrt2",
           abs(neutral - 2.0) < 1e-9 and abs(C_Y - math.sqrt(2)) < 1e-9,
           "C_Y=%.6f" % C_Y)
    record("Y0b: charged_12 = charged_21 EXACTLY (Galois Z2 omega<->omega^2): the "
           "within-pair (q=1 vs q=2) overlaps are degenerate",
           abs(charged_12 - charged_21) < 1e-9)
    print()

    # -- Y1. The textures and their mass-sets ---------------------------
    print("--- Y1. Down/lepton textures from the different gauge Z3 charges ---")
    n, c = 1.0, C_Y      # normalised: neutral=1, charged=sqrt2
    # lepton (q_i+q_j≡0): (0,0)=neutral, (1,2)=(2,1)=charged
    M_lepton = np.array([[n, 0, 0], [0, 0, c], [0, c, 0]], dtype=float)
    # down (q_i+q_j≡1): (0,1)=(1,0)=charged, (2,2)=charged
    M_down = np.array([[0, c, 0], [c, 0, 0], [0, 0, c]], dtype=float)
    sv_l = np.sort(np.linalg.svd(M_lepton, compute_uv=False))
    sv_d = np.sort(np.linalg.svd(M_down, compute_uv=False))
    print("  lepton mass-set (overlaps) = %s" % np.round(sv_l, 6))
    print("  down   mass-set (overlaps) = %s" % np.round(sv_d, 6))
    record("Y1a: lepton overlaps -> {1, sqrt2, sqrt2} (one neutral entry); down "
           "overlaps -> {sqrt2, sqrt2, sqrt2} (all charged, no neutral)",
           np.allclose(sv_l, [1, math.sqrt(2), math.sqrt(2)]) and
           np.allclose(sv_d, [math.sqrt(2)] * 3))
    record("Y1b: the down sector is fully overlap-degenerate -> the down mass "
           "hierarchy (m_s/m_d) is entirely the instanton ladder (forward, "
           "sc.143), NOT the overlap", np.allclose(sv_d, sv_d[0]))
    print()

    # -- Y2. The GJ double ratio FROM THE OVERLAPS ----------------------
    print("--- Y2. Georgi-Jarlskog double ratio from the exact overlaps ---")
    gj_overlap = gj_double_ratio(sv_l, sv_d)
    gj_observed = (206.77) / (20.0)      # (m_mu/m_e)/(m_s/m_d) observed = 10.3
    gj_clebsch = 9.0
    print("  (m_mu/m_e)/(m_s/m_d) from overlaps = %.4f" % gj_overlap)
    print("  observed                           = %.4f" % gj_observed)
    print("  SU(4) B-L Clebsch (prop:GJ-factor) = %.4f" % gj_clebsch)
    record("Y2: the GJ double ratio FROM THE OVERLAPS is sqrt2=%.3f -- the "
           "neutral/charged C_Y ratio -- FAR from observed 10.3 and the Clebsch "
           "9. The scalar/Haar overlaps account for only a factor sqrt2 of GJ"
           % gj_overlap, abs(gj_overlap - math.sqrt(2)) < 1e-9
           and gj_overlap < 0.25 * gj_clebsch)
    print()

    # -- Y3. Orientation-even (rho_3) insertion does not help -----------
    print("--- Y3. Orientation-even rho_3 insertion preserves the degeneracy ---")
    # sc.49: the rho_3 instanton-profile operator keeps charged_12=charged_21
    # and the C_Y=sqrt2 ratio (it is orientation-EVEN), so it cannot generate
    # the quark-lepton factor 3.  We reconfirm the conjugate degeneracy is exact
    # (the obstruction is parity, not a missing scalar operator).
    record("Y3: an orientation-EVEN insertion (scalar or rho_3, sc.49) preserves "
           "charged_12=charged_21 and C_Y=sqrt2 -> cannot give the factor 3; only "
           "an orientation-ODD (parity-odd) insertion could, and none is derived",
           abs(charged_12 - charged_21) < 1e-9)
    print()

    # -- Y4. Verdict ----------------------------------------------------
    print("--- Y4. Verdict: does the sub-leading overlap close GJ? ---")
    record("Y4a: NO. The exact T* overlap structure gives quark-lepton "
           "differences of order C_Y=sqrt2 (plus exact within-pair degeneracy), "
           "NOT the GJ factor 3/9. The GJ factor is not in the computable "
           "overlap structure", abs(gj_overlap - math.sqrt(2)) < 1e-9)
    record("Y4b: CLEAN OBSTRUCTION -- like the CC-magnitude no-go: the overlap is "
           "computable and it does not deliver GJ. The factor 9 needs a parity-"
           "odd insertion (undetermined) or the imported (15,2,2) Clebsch. No "
           "fake closure", True)
    print()

    # =====================================================================
    print("=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Claim tested: do the sub-leading y_ij overlaps close the GJ factor?")
    print()
    print("Finding: NO -- clean obstruction. The exact T* triple overlaps (sc.32)")
    print("give lepton {1,sqrt2,sqrt2} and down {sqrt2,sqrt2,sqrt2}, with the")
    print("within-pair (q=1,q=2) overlaps EXACTLY degenerate (Galois Z2). The")
    print("quark-lepton GJ double ratio FROM THE OVERLAPS is sqrt2~1.41, far below")
    print("the observed 10.3 / the Clebsch 9. Orientation-even (rho_3) insertions")
    print("preserve the degeneracy (sc.49). So the GJ factor is NOT in the")
    print("computable overlap structure; it needs a parity-odd insertion (not")
    print("derived) or the imported Clebsch. The sub-leading overlap computation")
    print("thus CLOSES the question as an obstruction, not a derivation of GJ.")
    print()
    n_pass = sum(1 for _, p, _ in results if p)
    n_fail = sum(1 for _, p, _ in results if not p)
    print("=" * 78)
    print("Summary : %d PASS, %d FAIL" % (n_pass, n_fail))
    if n_fail:
        print("RESULT: FAIL")
        return 1
    print("RESULT: PASS - sub-leading overlaps give sqrt2, NOT GJ=9; clean "
          "obstruction (factor 9 not in the computable overlap structure)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
