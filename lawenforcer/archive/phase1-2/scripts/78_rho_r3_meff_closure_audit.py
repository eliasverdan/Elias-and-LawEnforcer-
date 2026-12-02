#!/usr/bin/env python3
"""78_rho_r3_meff_closure_audit.py

Arithmetic audit of the rho / R_3 / M_eff closure, supporting the two
citations of this script in sm_from_lorentzian_metrics_standalone_clean.tex:

  (1) Remark rem:Lambda-fitted-honest (around eq:Delta-required-curve):
      With the DIAGNOSTIC endpoint M_end = M_KK^(R_3) and the local anomaly
      ratio M_KK^(R_3)/Lambda = sqrt(135) e^{-57/4}, the rho equation cannot
      close at sub-Planckian Lambda.  At the determinant benchmark
      Lambda = 4.970e14 GeV the anomaly gives M_KK^(R_3) = 3.740e9 GeV, a
      SUPPLIED splitting Delta ~ 12.1 against the REQUIRED Delta ~ 2.68, and
      the formal joint solution (anomaly ratio + diagnostic endpoint) sits at
      M_KK ~ 1e36 GeV, "seventeen orders above M_Pl".

  (2) Theorem (i)-(v), item (v) "is arithmetic":
      The SUPPORT-channel endpoint eq:rho-support-candidate
          M_eff^2 = (M_S/|rho_fibre|) * Lambda * (M_KK^(R_3)/Lambda)^{2/9}
      with M_S^2 = (8/25)(f6/f5) Lambda^2, |rho_fibre|^2 = 5, obeys the
      additive identity written out in the proof of item (iv):
          log(Lambda/M_eff)
            = -1/2 log( M_S / (|rho_fibre| Lambda) ) + 1/9 log(Lambda/M_KK^(R_3))
            = 1.3020 + 1.3108
            = 2.6128,
      and the induced splitting Delta = 1.02 log(Lambda/M_eff) (+ small
      instanton/Shiab terms) reproduces the required rho splitting at the
      anomaly-closed R_3 scale, closing the ledger
          Lambda_det = 4.970e14 GeV, M_KK^(R_3) = 3.740e9 GeV.

EVERY target value below is COMPUTED from the first-principles inputs
(sqrt(135) e^{-57/4}, the lever-arm coefficients, c(R^2)=125/4, |rho|^2=5,
the Plancherel moment ratio f6/f5) and then ASSERTED against the number the
paper prints.  Nothing is hardcoded-and-compared-to-itself.

Consistency note: the rho/support endpoint uses the exact tanh-corrected
fibre Plancherel ratio f6/f5 = 0.0855 (eq:f-ratio-exact), the SAME value
that fixes kappa^FP = pi^2 (f6/f5) = 0.844.  With this value the additive
decomposition 1.3020 + 1.3108 = 2.6128, the prose figure, and the closed-
form endpoint all agree at M_eff = 3.644e13 GeV (Block C / Block E below).
An earlier revision mixed the asymptotic ratio f6/f5 = 0.1 (the
Beta-function limit eq:f-ratio-asymp, giving 1.2629 + 1.3108 = 2.5737 and
M_eff = 3.790e13) into the decomposition while quoting a stale prose figure
3.2997e13 carried over from the pre-2/9 endpoint; both are now superseded by
the single exact value.
"""

from __future__ import annotations

import math

# ---------------------------------------------------------------------------
# First-principles inputs (NOT closure targets; these are the cited givens)
# ---------------------------------------------------------------------------
M_Z = 91.1876            # GeV, Z mass
M_PL = 1.22e19           # GeV, Planck mass (full)
RHO_EXP = 0.717          # measured custodial ratio

# RG lever-arm coefficients (eq before eq:Delta-required)
B23 = 0.610              # (b2-b3)/(2pi)
B12 = 1.157              # (b1-b2)/(2pi)

# spectral-action lever arm (eq:Delta-spectral-endpoint)
C_PERT = 1.02
DELTA_FIN = 0.011

# determinant-derived benchmark cutoff (the active ledger value)
LAMBDA_DET = 4.970e14    # GeV

# spectral-action structural constants
C_R2 = 125.0 / 4.0       # c(R^2)  -> M_S^2 = (10/c) (f6/f5) Lambda^2 = (8/25)(f6/f5)Lambda^2
RHO_FIBRE_SQ = 5.0       # |rho_fibre|^2
F6_OVER_F5 = 0.0855      # exact tanh-corrected 9D Harish-Chandra moment ratio
                         # (eq:f-ratio-exact); the SAME ratio that fixes
                         # kappa^FP = pi^2 f6/f5 = 0.844 and the paper's
                         # additive decomposition 1.3020+1.3108
TWO_NINTHS = 2.0 / 9.0   # angular trace of the rank-2 projector on Sym^2_0(R^4)

# ---------------------------------------------------------------------------
# Derived quantities
# ---------------------------------------------------------------------------
A_RATIO = math.sqrt(135.0) * math.exp(-57.0 / 4.0)   # M_KK^(R3)/Lambda local anomaly


def delta_required(mass: float) -> float:
    """Required PS splitting from rho matching, eq:Delta-required(-curve).

    coeff = (rho B12 - B23) / (1 + 3/5 rho) = 0.1536...
    """
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 0.6 * RHO_EXP)
    return coeff * math.log(mass / M_Z)


def delta_supplied(lam: float, m_end: float) -> float:
    """Spectral-action supplied splitting, eq:Delta-spectral-endpoint."""
    return C_PERT * math.log(lam / m_end) + DELTA_FIN


def m_s(lam: float, f6f5: float) -> float:
    """Starobinsky mass M_S, M_S^2 = (8/25)(f6/f5) Lambda^2."""
    return lam * math.sqrt((8.0 / 25.0) * f6f5)


def m_eff(lam: float, f6f5: float) -> float:
    """Support-channel endpoint, eq:rho-support-candidate."""
    mkk = A_RATIO * lam
    m_rad_sq = (m_s(lam, f6f5) / math.sqrt(RHO_FIBRE_SQ)) * lam
    return math.sqrt(m_rad_sq * (mkk / lam) ** TWO_NINTHS)


def approx(label: str, got: float, want: float, rel: float) -> bool:
    ok = abs(got - want) <= rel * abs(want)
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {label}: computed={got:.6g}  paper={want:.6g}  "
          f"rel_err={abs(got-want)/abs(want):.2e}  tol={rel:.0e}")
    return ok


def main() -> int:
    print("=" * 78)
    print("78_rho_r3_meff_closure_audit.py  --  rho / R3 / M_eff closure audit")
    print("=" * 78)

    checks: list[bool] = []
    lam = LAMBDA_DET
    mkk = A_RATIO * lam

    # -- Block A: local anomaly ratio -------------------------------------
    print("\n[A] Local anomaly ratio  M_KK^(R3)/Lambda = sqrt(135) e^{-57/4}")
    checks.append(approx("anomaly ratio a = sqrt(135) e^{-57/4}",
                         A_RATIO, 7.524376e-6, 1e-5))
    checks.append(approx("M_KK^(R3) at Lambda_det", mkk, 3.740e9, 1e-3))

    # -- Block B: diagnostic-endpoint divergence (Citation 1) -------------
    print("\n[B] Diagnostic endpoint M_end=M_KK : rho cannot close")
    d_req = delta_required(mkk)
    d_sup = delta_supplied(lam, mkk)
    checks.append(approx("required Delta_req(M_KK)  (paper ~2.68)",
                         d_req, 2.68, 5e-3))
    checks.append(approx("supplied Delta (paper ~12.1)",
                         d_sup, 12.1, 5e-3))
    # supplied vastly exceeds required -> no physical closure
    gap_ok = d_sup > d_req
    print(f"[{'PASS' if gap_ok else 'FAIL'}] supplied >> required "
          f"(no physical solution): {d_sup:.3f} > {d_req:.3f}")
    checks.append(gap_ok)

    # formal joint solution: impose BOTH anomaly ratio M_KK=a*Lambda AND the
    # diagnostic endpoint M_end=M_KK, then solve the rho equation for Lambda.
    #   c_req (log a + log Lam - log M_Z) = C_PERT log(1/a) + DELTA_FIN
    c_req = (RHO_EXP * B12 - B23) / (1.0 + 0.6 * RHO_EXP)
    log_lam = (C_PERT * math.log(1.0 / A_RATIO) + DELTA_FIN
               - c_req * (math.log(A_RATIO) - math.log(M_Z))) / c_req
    lam_joint = math.exp(log_lam)
    mkk_joint = A_RATIO * lam_joint
    print(f"      formal joint Lambda  = {lam_joint:.3e} GeV")
    print(f"      formal joint M_KK    = {mkk_joint:.3e} GeV")
    checks.append(approx("formal joint M_KK (paper ~1e36 GeV)",
                         mkk_joint, 1.0e36, 0.1))
    orders = math.log10(mkk_joint / M_PL)
    checks.append(approx("orders of M_KK above M_Pl (paper ~17)",
                         orders, 17.0, 0.06))

    # -- Block C: support-channel additive identity (Citation 2, item v) --
    print("\n[C] Support endpoint additive identity log(Lambda/M_eff)=2.6128")
    rad_term = -0.5 * math.log(m_s(lam, F6_OVER_F5) / (math.sqrt(RHO_FIBRE_SQ) * lam))
    ang_term = (1.0 / 9.0) * math.log(lam / mkk)
    checks.append(approx("radial term -1/2 log(M_S/(|rho|Lambda)) (paper 1.3020)",
                         rad_term, 1.3020, 1e-3))
    checks.append(approx("angular term 1/9 log(Lambda/M_KK) (paper 1.3108)",
                         ang_term, 1.3108, 1e-3))
    checks.append(approx("sum log(Lambda/M_eff) (paper 2.6128)",
                         rad_term + ang_term, 2.6128, 1e-3))

    # cross-check: the additive identity must equal the closed-form M_eff
    meff = m_eff(lam, F6_OVER_F5)
    log_ratio_closed = math.log(lam / meff)
    checks.append(approx("closed-form log(Lambda/M_eff) matches additive sum",
                         log_ratio_closed, rad_term + ang_term, 1e-9))
    print(f"      M_eff (from additive decomposition) = {meff:.4e} GeV")

    # -- Block D: ledger closure (Citation 2, item v "closure") -----------
    print("\n[D] Ledger closure: rho reproduced at Lambda_det with M_eff endpoint")
    d_sup_eff = delta_supplied(lam, meff)
    d_req_eff = delta_required(mkk)
    # induced rho from the supplied splitting at the M_eff endpoint
    # invert eq:Delta-required: Delta = coeff * log(M_eff_proxy/M_Z) is the
    # required side; closure means supplied(M_eff) ~ required(M_KK).
    closure_resid = abs(d_sup_eff - d_req_eff)
    print(f"      Delta_supplied(M_eff) = {d_sup_eff:.4f}")
    print(f"      Delta_required(M_KK)  = {d_req_eff:.4f}")
    print(f"      |residual|            = {closure_resid:.4f}")
    # The closure carries small instanton/Shiab corrections; the residual must
    # be a small fraction of the lever arm (well under the 12.1-vs-2.68 gap).
    closure_ok = closure_resid < 1.0
    print(f"[{'PASS' if closure_ok else 'FAIL'}] support endpoint closes rho "
          f"(residual {closure_resid:.3f} << diagnostic gap "
          f"{d_sup - d_req:.2f})")
    checks.append(closure_ok)

    # -- Block E: prose M_eff figure matches the additive decomposition ------
    print("\n[E] Prose M_eff figure agrees with the stated additive decomposition")
    PROSE_MEFF = 3.644e13   # GeV, the figure printed in the eq:rho-support-candidate prose
    checks.append(approx("prose M_eff matches closed-form additive M_eff",
                         meff, PROSE_MEFF, 1e-3))
    print(f"      f6/f5 = {F6_OVER_F5} (exact, eq:f-ratio-exact) -> "
          f"M_eff = {meff:.4e} GeV; prose prints {PROSE_MEFF:.4e} GeV.")
    print(f"      kappa^FP = pi^2 f6/f5 = {math.pi ** 2 * F6_OVER_F5:.4f} "
          f"(matches the Higgs-quartic prefactor 0.844).")

    # ---------------------------------------------------------------------
    n_pass = sum(checks)
    n_tot = len(checks)
    print("\n" + "=" * 78)
    print(f"Summary: {n_pass}/{n_tot} PASS")
    print("=" * 78)
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    raise SystemExit(main())
