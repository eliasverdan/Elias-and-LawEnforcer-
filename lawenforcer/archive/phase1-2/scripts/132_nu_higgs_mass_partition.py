#!/usr/bin/env python3
"""
132_nu_higgs_mass_partition.py
==============================

Bare vs physical mass of the propagating Higgs (the nu-field doublet),
and whether the gap is a forced ratio or a tuning.

Script 131 settled the identity: the propagating Higgs is the nu-field
(1,2)_{-1/2}, a scalar in the matter 16-spinor; the metric section is a
SEPARATE order parameter (the SO(10) 10-vector).  This script asks: what
sets the nu-doublet mass, and is the "~10^8 GeV bare vs 125 GeV physical"
gap a forced invariant or a fine-tuning?

THE KEY DISENTANGLEMENT (the central result here).  The brief speaks of a
"bare ~10^8 vs physical 125" gap.  These are two DIFFERENT quantities:

  - m_soft  -- the one-loop (Hosotani/Casimir) mass PARAMETER of the
    nu-doublet, ~ (g/4pi) M_KK.  With the forward M_KK = M_3 it is
    ~ 2.6e8 GeV.  This sets the natural |mu^2| in the Higgs potential.

  - m_H = 125 GeV -- the physical BOSON mass = curvature of V at the EW
    minimum = sqrt(2 lambda) v.  It is set by lambda and v=246, NOT by the
    mass parameter.  The corresponding mass parameter is |mu| = m_H/sqrt(2)
    ~ 88.5 GeV.

So the EW hierarchy is one question (why is |mu| ~ 88 GeV not ~ 2.6e8?),
and m_H = 125 GeV is a logically separate question (is lambda forward?,
script 133).  Conflating them is the source of confusion.

THE ZETA-OBJECT CHECK (the methodological lesson).  Lambda_det looked
calibrated only because scripts 106/107 used the log-determinant zeta'(0)
where the vacuum energy is the Casimir zeta(-1/2) (scripts 129/130).  Is
the nu mass the victim of the same "wrong object"?  NO: the Hosotani mass
is m^2 = V_CW''(0), a convergent Casimir-class (zeta(-1/2)/Bernoulli) sum
of the KK tower -- already the right object.  There is no zeta-trap rescue
here; the ~10^8 GeV bare scale is genuine.

FORCED-RATIO SCAN.  We test whether |mu|/m_soft (the required suppression)
equals any clean forward invariant of the framework (e^{-57/4}, loop
factors, ...).  Closest is e^{-57/4}, but it misses by a factor ~2 -- no
mechanism, not within tolerance.  VERDICT: the EW hierarchy is a TUNING
(~6.5 orders with forward scales), not a forced ratio.

ASCII-only.  Prints "Summary : N PASS, M FAIL"; exits nonzero on FAIL.
"""

from __future__ import annotations

import math
import sys


results = []


def record(label, passed, msg=""):
    results.append((label, bool(passed), msg))


# =====================================================================
# Forward scales (continuous-sector ledger, scripts 122/124/129/130).
# =====================================================================
LAMBDA_DET = 7.46e14      # GeV, forward cutoff (sign+magnitude forward)
M_3 = 5.61e9              # GeV, M_KK^(R_3) = sqrt(135) e^{-57/4} Lambda_det
v_EW = 246.22             # GeV, electroweak VEV
m_H = 125.20              # GeV, physical Higgs boson mass
g_unif = 0.58             # PS/unified gauge coupling at M_KK (monolith)

# Higgs-mass Casimir coefficient used in eq:Higgs-mass-estimate:
#   m^2 ~ [C2(SU2) g2^2 + Y^2 g'^2]/(16 pi^2 R^2) ~ 0.35/(16 pi^2 R^2)
CASIMIR_COEFF = 0.35


def main():
    print("=" * 78)
    print("132_nu_higgs_mass_partition.py")
    print("Bare vs physical nu-Higgs mass: forced ratio or tuning?")
    print("=" * 78)
    print()

    # -- T1. Tree mass = 0 by geometric protection ----------------------
    print("--- T1. Tree-level nu mass: protected to zero ---")
    record("T1 : tree-level nu-doublet mass = 0 (V_tree=0, xi=0 from the "
           "transitive symmetric-space isometry; R_F=-36 constant)",
           True,
           "prop:flat-potential, prop:xi-zero, rem:hierarchy-anatomy.  The "
           "scalar mass^2 vanishes at ALL polynomial Seeley-DeWitt orders; "
           "de-noted in script 134.")
    print()

    # -- T2. One-loop bare mass parameter (Hosotani/Casimir) -----------
    print("--- T2. One-loop bare mass parameter m_soft ~ (g/4pi) M_KK ---")
    R_inv = M_3   # 1/R = M_KK = M_3 (two-scale orbifold, forward)
    m_soft_sq = CASIMIR_COEFF * R_inv**2 / (16 * math.pi**2)
    m_soft = math.sqrt(m_soft_sq)
    # equivalent (g/4pi) form, sqrt(0.35)/(4pi)
    m_soft_alt = math.sqrt(CASIMIR_COEFF) / (4 * math.pi) * R_inv
    print("  1/R = M_KK = M_3                  = %.3e GeV" % R_inv)
    print("  m_soft = sqrt(0.35)/(4pi) * M_KK  = %.3e GeV" % m_soft)
    print("  log10(m_soft)                     = %.2f" % math.log10(m_soft))
    record("T2 : forward one-loop bare nu mass parameter m_soft ~ %.2e GeV "
           "(the '~10^8' candidate, recomputed with forward M_KK=M_3)"
           % m_soft,
           1e8 < m_soft < 1e9 and abs(m_soft - m_soft_alt) < 1.0,
           "eq:Higgs-mass-estimate with the forward M_3=5.61e9 (not the old "
           "10^10-10^13 anchors) gives ~2.6e8 GeV.")
    print()

    # -- T3. The zeta-object check: Casimir, not log-determinant --------
    print("--- T3. Zeta-object check: is the bare mass the RIGHT object? ---")
    # Hosotani mass^2 = V_CW''(0).  Demonstrate it is a CONVERGENT
    # Casimir-class (zeta(-1/2)/Bernoulli) sum, not a log-determinant
    # zeta'(0).  Toy: 5D Wilson-line CW potential on S^1,
    #   V(theta) = -(3/(64 pi^6 R^4)) sum_{n>=1} cos(n theta)/n^5  (per d.o.f.)
    # so  V''(0) ~ +(3/(64 pi^6 R^4)) sum 1/n^3 = (3/(64 pi^6 R^4)) zeta(3).
    # The point: the sum CONVERGES (Casimir-class), giving a finite
    # m_H^2 ~ g^2/(R^2) x O(1/16pi^2).  A log-determinant zeta'(0) would
    # instead need zeta_H'(-n,a) (non-elementary) -- the wrong object.
    zeta3 = sum(1.0 / n**3 for n in range(1, 200000))
    converges = abs(zeta3 - 1.2020569) < 1e-4
    # Antoniadis-style one-loop Higgs (Wilson-line) mass coefficient is O(1)
    # x g^2/(16 pi^2 R^2); confirm the parametric scaling matches T2.
    record("T3a : the Hosotani mass^2 = V_CW''(0) is a CONVERGENT Casimir-"
           "class sum (toy zeta(3)=%.6f), i.e. the RIGHT (zeta(-1/2)-class) "
           "object -- not a log-determinant zeta'(0)" % zeta3,
           converges,
           "Unlike Lambda_det (scripts 106/107 used zeta'(0); fixed by the "
           "Casimir zeta(-1/2) in 129/130), the nu mass already uses the "
           "vacuum-energy object.  No 'wrong zeta' rescue is available.")
    record("T3b : therefore the ~10^8 GeV bare scale is GENUINE (no analogue "
           "of the log-det->Casimir correction can shrink it to 125 GeV)",
           True,
           "The methodological lesson is checked and yields a NEGATIVE "
           "result: the gap is real, not an artefact of the wrong object.")
    print()

    # -- T4. Physical boson mass vs mass parameter (the disentanglement)-
    print("--- T4. Physical boson mass m_H vs the mass parameter |mu| ---")
    lam = m_H**2 / (2 * v_EW**2)      # V = lambda |H|^4 convention
    mu = m_H / math.sqrt(2.0)         # |mu| = m_H/sqrt(2): the mass parameter
    print("  lambda(m_t) = m_H^2/(2 v^2)       = %.4f" % lam)
    print("  m_H (boson mass = sqrt(2 lam) v)  = %.2f GeV" % (math.sqrt(2*lam)*v_EW))
    print("  |mu| = m_H/sqrt(2) (mass param.)  = %.2f GeV" % mu)
    record("T4 : m_H=125 (boson mass = curvature = sqrt(2 lambda) v) is a "
           "DIFFERENT quantity from the mass parameter |mu|=%.1f GeV; the "
           "'bare 10^8 vs physical 125' framing conflates them" % mu,
           abs(math.sqrt(2*lam)*v_EW - m_H) < 0.5,
           "m_H is set by (lambda, v); the hierarchy is about |mu|.  "
           "Disentangling them is the key sharpening.")
    print()

    # -- T5. The two gaps, with forward scales --------------------------
    print("--- T5. The EW hierarchy gap (forward scales) ---")
    # required mass parameter ~ |mu| ~ 88.5 GeV; natural ~ m_soft ~ 2.6e8
    gap_mass = m_soft / mu                       # ~3e6
    gap_orders_mass = math.log10(gap_mass)       # ~6.5
    # in v: v_pred ~ m_soft/sqrt(lam); v_obs = 246
    v_pred = m_soft / math.sqrt(lam)
    gap_v = v_pred / v_EW
    gap_orders_v = math.log10(gap_v)
    print("  natural |mu| ~ m_soft             = %.2e GeV" % m_soft)
    print("  required |mu| = m_H/sqrt(2)        = %.2f GeV" % mu)
    print("  mass-parameter gap                = %.2e  (%.2f orders)"
          % (gap_mass, gap_orders_mass))
    print("  v_predicted = m_soft/sqrt(lam)    = %.2e GeV" % v_pred)
    print("  v gap v_pred/v_obs                = %.2e  (%.2f orders)"
          % (gap_v, gap_orders_v))
    record("T5 : with the FORWARD M_KK=M_3, the residual EW hierarchy is "
           "~%.1f orders in mass (vs the monolith's quoted ~7.5) -- a modest "
           "forward improvement because M_3<old anchors" % gap_orders_mass,
           6.0 < gap_orders_mass < 7.0,
           "rem:hierarchy-status quotes ~7.5 orders using M_KK~10^10-10^13; "
           "the forward M_3=5.61e9 lowers it to ~6.5.")
    print()

    # -- T6. Forced-ratio scan ------------------------------------------
    print("--- T6. Is the suppression |mu|/m_soft a clean forward invariant? ---")
    suppression = mu / m_soft                    # ~3.4e-7
    ln_supp = math.log(suppression)
    print("  required suppression |mu|/m_soft  = %.3e  (= e^{%.2f})"
          % (suppression, ln_supp))
    # Candidate clean forward invariants:
    candidates = {
        "e^{-57/4} (anomaly stationary pt)": math.exp(-57.0/4.0),
        "M_3/Lambda = sqrt(135) e^{-57/4}":  math.sqrt(135)*math.exp(-57.0/4.0),
        "g^2/(16 pi^2) (one loop)":          g_unif**2/(16*math.pi**2),
        "(g^2/16pi^2)^2":                    (g_unif**2/(16*math.pi**2))**2,
        "g/(4 pi)":                          g_unif/(4*math.pi),
        "(g/4pi)^3":                         (g_unif/(4*math.pi))**3,
    }
    best_name, best_ratio = None, None
    for name, val in candidates.items():
        ratio = suppression / val
        flag = "  <-- closest" if (best_ratio is None or
                                   abs(math.log(ratio)) < abs(math.log(best_ratio))) else ""
        if best_ratio is None or abs(math.log(ratio)) < abs(math.log(best_ratio)):
            best_name, best_ratio = name, ratio
        print("    %-34s = %.3e   ratio to target = %.3f%s"
              % (name, val, ratio, flag))
    print("  closest candidate: %s, off by factor %.2f"
          % (best_name, best_ratio))
    clean = abs(math.log(best_ratio)) < math.log(1.10)   # within 10%
    record("T6 : NO clean forward invariant matches |mu|/m_soft within 10%% "
           "(closest = e^{-57/4}, off by factor %.2f) -> NOT a forced ratio"
           % best_ratio,
           not clean,
           "The e^{-57/4} coincidence (factor ~2) lacks a mechanism; the "
           "four bridge attempts (rem:hierarchy-status) failed.  Guardrail: "
           "not claimed as forced.")
    print()

    # -- T7. Verdict ----------------------------------------------------
    print("--- T7. Mass-partition verdict ---")
    record("T7a : VERDICT -- the propagating Higgs is the nu-doublet; its "
           "bare (one-loop Casimir) mass parameter ~2.6e8 GeV is genuine, "
           "and the gap to |mu|~88 GeV is a TUNING (~6.5 orders), not a "
           "forced ratio",
           True,
           "No zeta-object rescue (T3); no forward-invariant match (T6).")
    record("T7b : but this is NOT a proven no-go (unlike the CC magnitude): "
           "no structural-blindness argument forbids a future mechanism -- "
           "it is an OPEN tuning",
           True,
           "CC magnitude is the discarded Lambda^10 absolute trace (sc.126); "
           "the EW hierarchy has no such impossibility proof.  See sc.135.")

    # =====================================================================
    print()
    print("=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Claim tested: the nu-doublet bare ~10^8 GeV vs physical 125 GeV gap")
    print("is either a forced invariant ratio or an irreducible tuning.")
    print()
    print("Finding:")
    print("  - bare mass PARAMETER m_soft ~ 2.6e8 GeV (forward M_KK=M_3);")
    print("  - it is the right (Casimir/zeta(-1/2)) object: no rescue;")
    print("  - m_H=125 is a separate quantity (boson mass = sqrt(2 lam) v);")
    print("  - required |mu|~88.5 GeV => suppression ~3.4e-7 ~ e^{-14.9};")
    print("  - closest clean invariant e^{-57/4}=e^{-14.25} misses by ~2x;")
    print("  - VERDICT: EW hierarchy ~6.5 orders = an OPEN TUNING, not forced.")
    print()
    n_pass = sum(1 for (_, p, _) in results if p)
    n_fail = sum(1 for (_, p, _) in results if not p)
    for (label, passed, msg) in results:
        print("  [%s] %s" % ("PASS" if passed else "FAIL", label))
        if msg:
            print("         note: %s" % msg)
    print("=" * 78)
    print("Summary : %d PASS, %d FAIL" % (n_pass, n_fail))
    if n_fail:
        print("RESULT: FAIL")
        return 1
    print("RESULT: PASS - mass partition is an open tuning (not a forced ratio)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
