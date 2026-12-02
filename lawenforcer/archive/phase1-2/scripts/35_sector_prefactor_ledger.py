#!/usr/bin/env python3
"""
35_sector_prefactor_ledger.py
=============================

Fifth step in the v91 T* overlap campaign.

Scripts 32--34 establish the compact-sector Haar branch
C_Y = sqrt(2) and show that it improves the absolute up-sector
Yukawas at the orbifold/down-lepton coupling.  This script asks the
next prefactor question:

    Does the remaining up-vs-down/lepton exponent gap behave like a
    determinant prefactor rather than a second compactification scale?

The answer tested here is yes, at the current v91 level.  The
lepton/down sectors measure a common effective exponent S_eff.  The
up-sector ratio is larger by Delta S ~= 1.12, exactly the determinant
factor F_CKM = exp(1.12) already tracked in the instanton scripts.
Once that bridge is included, the old factor-50 R3-scale spread
collapses to the lepton/down orbifold anchor.  What remains open is
the derivation of F_CKM from the full Y^14 zero-mode/determinant
measure, not another fitted M_KK scale.

Dependencies: standard library only.
"""

from __future__ import annotations

import math


# Mass-ratio inputs used in the paper's hierarchy ledger.
R_UP = 588.0
R_LEPTON = 206.8
R_DOWN_GJ = 180.0

# Existing instanton/determinant inputs.
DELTA_TWO_INSTANTON = 2.07
DELTA_CKM = 1.12
F_CKM = math.exp(DELTA_CKM)
C_Y_HAAR = math.sqrt(2.0)

# SM one-loop alpha_3 running used by the mass-hierarchy scripts.
ALPHA3_MZ = 0.1180
B3_SM = 7.0
MZ_GEV = 91.1876

# CKM split used in the main text after the reactor-angle inversion.
VUS = 0.226
THETA_U_DEG = 0.9


def g_from_sfrac(s_frac: float) -> float:
    return math.pi / math.sqrt(3.0 * s_frac)


def alpha_inv_from_g(g: float) -> float:
    return 4.0 * math.pi / (g * g)


def mkk_from_g(g: float) -> float:
    alpha_inv_mkk = alpha_inv_from_g(g)
    alpha_inv_mz = 1.0 / ALPHA3_MZ
    log_ratio = (alpha_inv_mkk - alpha_inv_mz) * (2.0 * math.pi / B3_SM)
    return MZ_GEV * math.exp(log_ratio)


def charged_prefactor() -> float:
    return 8.0 * C_Y_HAAR


def relerr(value: float, reference: float) -> float:
    return abs(value / reference - 1.0)


def check(label: str, ok: bool, detail: str = "") -> bool:
    status = "PASS" if ok else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{status}] {label}{suffix}")
    return ok


def main() -> int:
    print("=" * 78)
    print("v91 sector-prefactor ledger")
    print("=" * 78)

    s_eff_lepton = math.log(R_LEPTON)
    s_eff_down = math.log(R_DOWN_GJ)
    s_eff_clean = 0.5 * (s_eff_lepton + s_eff_down)
    s_eff_up_raw = math.log(R_UP)
    delta_up_clean = s_eff_up_raw - s_eff_clean

    s_frac_common = s_eff_clean + DELTA_TWO_INSTANTON
    g_common = g_from_sfrac(s_frac_common)
    mkk_common = mkk_from_g(g_common)

    s_frac_up_without_bridge = s_eff_up_raw + DELTA_TWO_INSTANTON
    g_up_without_bridge = g_from_sfrac(s_frac_up_without_bridge)
    mkk_up_without_bridge = mkk_from_g(g_up_without_bridge)

    y_c_haar = charged_prefactor() * math.exp(-s_frac_common)
    y_u_endpoint = y_c_haar / (math.exp(s_eff_clean) * F_CKM)

    print()
    print("Effective-exponent ledger:")
    print(f"  log(m_mu/m_e)                 = {s_eff_lepton:.6f}")
    print(f"  log(9*m_s/m_d)                = {s_eff_down:.6f}")
    print(f"  clean lepton/down S_eff       = {s_eff_clean:.6f}")
    print(f"  log(m_c/m_u)                  = {s_eff_up_raw:.6f}")
    print(f"  up - clean gap                = {delta_up_clean:.6f}")
    print(f"  log F_CKM                     = {DELTA_CKM:.6f}")
    print(f"  F_CKM                         = {F_CKM:.6f}")

    print()
    print("Scale interpretation:")
    print(f"  common S_frac = S_eff_clean + 2.07       = {s_frac_common:.6f}")
    print(f"  common g_PS                              = {g_common:.6f}")
    print(f"  common M_KK from one-loop alpha_3        = {mkk_common:.3e} GeV")
    print(f"  up-only S_frac without determinant bridge= {s_frac_up_without_bridge:.6f}")
    print(f"  up-only g_PS without determinant bridge  = {g_up_without_bridge:.6f}")
    print(f"  up-only M_KK without determinant bridge  = {mkk_up_without_bridge:.3e} GeV")
    print(f"  apparent old scale spread                = {mkk_up_without_bridge / mkk_common:.2f}x")

    print()
    print("Haar-branch absolute Yukawa endpoint at common scale:")
    print(f"  8*C_Y(Haar)                   = {charged_prefactor():.9f}")
    print(f"  y_c/y_t                       = {y_c_haar:.9e}")
    print(f"  y_u/y_t after F_CKM bridge    = {y_u_endpoint:.9e}")

    print()
    print("CKM split diagnostic with Haar charm entry:")
    theta_full = VUS
    theta_u = math.sin(math.radians(THETA_U_DEG))
    second_order_full = theta_full * theta_full
    second_order_split = theta_u * theta_u
    print(f"  full Cabibbo theta_u          = {theta_full:.6f}")
    print(f"  observed split theta_u        = sin({THETA_U_DEG} deg) = {theta_u:.6f}")
    print(f"  full-up second-order shift/y_c= {second_order_full / y_c_haar:.3f}")
    print(f"  split second-order shift/y_c  = {second_order_split / y_c_haar:.3f}")
    print("  (A full up-sector Cabibbo angle would still overwhelm the charm entry;")
    print("   the observed down-dominant split leaves only a few-percent correction.)")

    print()
    print("Integrity checks:")
    ok = True
    ok &= check(
        "F_CKM exponent bridges up vs lepton/down gap",
        abs(delta_up_clean - DELTA_CKM) < 0.02,
        f"gap={delta_up_clean:.6f}, log F_CKM={DELTA_CKM:.6f}",
    )
    ok &= check(
        "common scale is the lepton/down orbifold anchor",
        3e9 < mkk_common < 6e9,
        f"M_KK={mkk_common:.3e} GeV",
    )
    ok &= check(
        "omitting determinant bridge reproduces apparent factor-50 spread",
        35.0 < (mkk_up_without_bridge / mkk_common) < 60.0,
        f"spread={mkk_up_without_bridge / mkk_common:.2f}x",
    )
    ok &= check(
        "determinant bridge predicts observed up ratio",
        relerr(math.exp(s_eff_clean) * F_CKM, R_UP) < 0.02,
        f"pred={math.exp(s_eff_clean) * F_CKM:.3f}, obs={R_UP:.3f}",
    )
    ok &= check(
        "Haar absolute charm remains realistic at common scale",
        0.0065 < y_c_haar < 0.0085,
        f"y_c/y_t={y_c_haar:.6e}",
    )
    ok &= check(
        "full up-sector Cabibbo would overpower charm",
        second_order_full / y_c_haar > 5.0,
        f"shift/y_c={second_order_full / y_c_haar:.2f}",
    )
    ok &= check(
        "observed down-dominant split is perturbative in up sector",
        second_order_split / y_c_haar < 0.05,
        f"shift/y_c={second_order_split / y_c_haar:.3f}",
    )

    print()
    if ok:
        print("RESULT: PASS - sector-prefactor ledger")
        return 0
    print("RESULT: FAIL - sector-prefactor ledger")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
