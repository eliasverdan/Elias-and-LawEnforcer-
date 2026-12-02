#!/usr/bin/env python3
"""
42_sector_prefactor_engine.py
=============================

v91 audit integrating the Y^14 heat-kernel determinant into the
sector-prefactor engine.

Scripts 38--41 derive the determinant bridge

    Delta S_Y = 1.126358896955

from the Y^14 zero-mode/orientation/operator heat-kernel chain.  This
script replaces the nominal empirical input F_CKM=exp(1.12) in the
sector-prefactor ledger and asks whether the same common R3 anchor
selects the normalized-Haar charged branch

    C_Y = sqrt(2)

over the old component branch C_Y=1/3.

PASS means the Y^14 determinant bridge and the normalized-Haar overlap
are mutually consistent in one prefactor table: lepton/down fix the
common instanton action, Y^14 fixes the up-vs-lepton/down bridge, and
the Haar branch gives the observed absolute up-sector endpoint without
moving the R3 scale.
"""

from __future__ import annotations

import math


PASS = 0
FAIL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    if condition:
        PASS += 1
        print(f"  [PASS] {name}" + (f" -- {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" -- {detail}" if detail else ""))


def relerr(value: float, reference: float) -> float:
    return abs(value / reference - 1.0)


def beta(x: float, y: float) -> float:
    return math.gamma(x) * math.gamma(y) / math.gamma(x + y)


def integral_sin_coshalf(a: float, b: float) -> float:
    return (2.0**a) * beta((a + 1.0) / 2.0, (a + b + 1.0) / 2.0)


def su2_sym_char(m: int, scalar_part: float) -> float:
    if abs(scalar_part - 1.0) < 1e-12:
        return float(m + 1)
    if abs(scalar_part + 1.0) < 1e-12:
        return float(((-1) ** m) * (m + 1))
    theta = math.acos(max(-1.0, min(1.0, scalar_part)))
    return math.sin((m + 1) * theta) / math.sin(theta)


def trivial_multiplicity_sym_m(m: int) -> int:
    total = (
        su2_sym_char(m, 1.0)
        + su2_sym_char(m, -1.0)
        + 6.0 * su2_sym_char(m, 0.0)
        + 8.0 * su2_sym_char(m, 0.5)
        + 8.0 * su2_sym_char(m, -0.5)
    )
    return int(round(total / 24.0))


def d_tstar_dirac(k: int) -> int:
    return (
        (k + 1) * trivial_multiplicity_sym_m(k + 1)
        + (k + 2) * trivial_multiplicity_sym_m(k)
    )


def lambda_sq(k: int) -> float:
    return (k + 1.5) ** 2


def y14_alpha0() -> float:
    norm_u = integral_sin_coshalf(4.0, 0.0)
    norm_psi = integral_sin_coshalf(3.0, 6.0)
    inner = integral_sin_coshalf(3.5, 3.0)
    overlap_sq = inner * inner / (norm_u * norm_psi)
    return (2.0 * math.pi**2 / 3.0) * overlap_sq


def y14_delta(k_max: int = 3000) -> float:
    alpha0 = y14_alpha0()
    total = 0.0
    lambda0_four = lambda_sq(0) ** 2
    for k in range(k_max + 1):
        d_k = d_tstar_dirac(k)
        if not d_k:
            continue
        alpha_k = alpha0 * lambda0_four / (lambda_sq(k) ** 2)
        total += 0.5 * d_k * math.log1p(alpha_k / lambda_sq(k))
    return total


def g_from_sfrac(s_frac: float) -> float:
    return math.pi / math.sqrt(3.0 * s_frac)


def alpha_inv_from_g(g: float) -> float:
    return 4.0 * math.pi / (g * g)


def mkk_from_g(g: float) -> float:
    alpha_inv_mkk = alpha_inv_from_g(g)
    alpha_inv_mz = 1.0 / ALPHA3_MZ
    log_ratio = (alpha_inv_mkk - alpha_inv_mz) * (2.0 * math.pi / B3_SM)
    return MZ_GEV * math.exp(log_ratio)


def charged_prefactor(c_y: float) -> float:
    return 8.0 * c_y


def branch_yc(s_frac: float, c_y: float) -> float:
    return charged_prefactor(c_y) * math.exp(-s_frac)


def sfrac_fit_for_yc(c_y: float, yc_obs: float) -> float:
    return math.log(charged_prefactor(c_y) / yc_obs)


# Mass-ratio inputs used by the v91 hierarchy ledger.
R_UP = 588.0
R_LEPTON = 206.8
R_DOWN_GJ = 180.0

# Absolute up-sector mass proxies.
M_TOP_GEV = 172.7
M_CHARM_GEV = 1.27
M_UP_GEV = 0.0022
OBS_YC_YT = M_CHARM_GEV / M_TOP_GEV
OBS_YU_YT = M_UP_GEV / M_TOP_GEV
OBS_MC_MU_PROXY = M_CHARM_GEV / M_UP_GEV
OBS_MC_MU_LEDGER = R_UP

# Existing common-instanton correction.
DELTA_TWO_INSTANTON = 2.07

# One-loop alpha_3 running constants used by the hierarchy scripts.
ALPHA3_MZ = 0.1180
B3_SM = 7.0
MZ_GEV = 91.1876

C_COMPONENT = 1.0 / 3.0
C_HAAR = math.sqrt(2.0)

s_eff_lepton = math.log(R_LEPTON)
s_eff_down = math.log(R_DOWN_GJ)
s_eff_clean = 0.5 * (s_eff_lepton + s_eff_down)
s_eff_up = math.log(R_UP)
delta_empirical = s_eff_up - s_eff_clean

delta_y14 = y14_delta()
f_y14 = math.exp(delta_y14)

s_frac_common = s_eff_clean + DELTA_TWO_INSTANTON
g_common = g_from_sfrac(s_frac_common)
mkk_common = mkk_from_g(g_common)

pred_mc_mu_y14 = math.exp(s_eff_clean) * f_y14

branches = [
    ("component", C_COMPONENT),
    ("haar", C_HAAR),
]

branch_rows = []
for name, c_y in branches:
    yc = branch_yc(s_frac_common, c_y)
    yu = yc / pred_mc_mu_y14
    s_fit = sfrac_fit_for_yc(c_y, OBS_YC_YT)
    g_fit = g_from_sfrac(s_fit)
    mkk_fit = mkk_from_g(g_fit)
    branch_rows.append(
        {
            "name": name,
            "c_y": c_y,
            "yc": yc,
            "yu": yu,
            "s_fit": s_fit,
            "g_fit": g_fit,
            "mkk_fit": mkk_fit,
        }
    )

haar = branch_rows[1]
component = branch_rows[0]


print("=" * 78)
print("v91 sector-prefactor engine with Y^14 determinant")
print("=" * 78)
print()

print("Sector exponent ledger:")
print(f"  clean lepton/down exponent                     = {s_eff_clean:.12f}")
print(f"  up exponent log(m_c/m_u)                       = {s_eff_up:.12f}")
print(f"  empirical up-clean gap                         = {delta_empirical:.12f}")
print(f"  Y14 heat-kernel Delta S                        = {delta_y14:.12f}")
print(f"  F_Y14                                          = {f_y14:.12f}")
print(f"  predicted m_c/m_u from clean*F_Y14             = {pred_mc_mu_y14:.12f}")
print(f"  observed m_c/m_u ledger ratio                  = {OBS_MC_MU_LEDGER:.12f}")
print(f"  raw mass-proxy m_c/m_u                         = {OBS_MC_MU_PROXY:.12f}")
print()

print("Common R3 anchor from lepton/down sectors:")
print(f"  S_frac_common = S_eff_clean + 2.07             = {s_frac_common:.12f}")
print(f"  g_common                                       = {g_common:.12f}")
print(f"  M_KK_common                                    = {mkk_common:.3e} GeV")
print()

print("Branch table at the same common R3 anchor:")
print("  branch       C_Y            y_c/y_t        rel.err yc    y_u/y_t        rel.err yu")
for row in branch_rows:
    print(
        f"  {row['name']:<10s} "
        f"{row['c_y']:<14.12g} "
        f"{row['yc']:<13.6e} "
        f"{relerr(row['yc'], OBS_YC_YT):<12.3%} "
        f"{row['yu']:<13.6e} "
        f"{relerr(row['yu'], OBS_YU_YT):.3%}"
    )
print()

print("Branch-implied scale if forced to fit y_c/y_t:")
print("  branch       S_frac_fit     g_fit          M_KK_fit / M_KK_common")
for row in branch_rows:
    print(
        f"  {row['name']:<10s} "
        f"{row['s_fit']:<14.9f} "
        f"{row['g_fit']:<14.9f} "
        f"{row['mkk_fit'] / mkk_common:.3e}"
    )
print()

print("No-bridge diagnostic:")
pred_no_bridge = math.exp(s_eff_clean)
print(f"  lepton/down ratio without Y14 determinant       = {pred_no_bridge:.12f}")
print(f"  observed up ledger ratio                        = {OBS_MC_MU_LEDGER:.12f}")
print(f"  missing factor                                  = {OBS_MC_MU_LEDGER / pred_no_bridge:.12f}")
print()

print("Integrity checks:")
check(
    "Y14 determinant bridge matches the empirical up-clean exponent gap",
    abs(delta_y14 - delta_empirical) < 0.02,
    f"Y14={delta_y14:.6f}, empirical={delta_empirical:.6f}",
)
check(
    "Y14 determinant predicts m_c/m_u within the v91 tolerance",
    relerr(pred_mc_mu_y14, OBS_MC_MU_LEDGER) < 0.02,
    f"pred={pred_mc_mu_y14:.3f}, obs={OBS_MC_MU_LEDGER:.3f}",
)
check(
    "Haar branch fits the absolute charm endpoint at common R3",
    relerr(haar["yc"], OBS_YC_YT) < 0.03,
    f"yc={haar['yc']:.6e}, obs={OBS_YC_YT:.6e}",
)
check(
    "Haar branch fits the absolute up endpoint after Y14 bridge",
    relerr(haar["yu"], OBS_YU_YT) < 0.05,
    f"yu={haar['yu']:.6e}, obs={OBS_YU_YT:.6e}",
)
check(
    "component branch fails the absolute charm endpoint at common R3",
    relerr(component["yc"], OBS_YC_YT) > 0.50,
    f"yc={component['yc']:.6e}, obs={OBS_YC_YT:.6e}",
)
check(
    "forcing the component branch to fit charm would move the R3 scale",
    abs(math.log(component["mkk_fit"] / mkk_common)) > math.log(10.0),
    f"scale ratio={component['mkk_fit'] / mkk_common:.3e}",
)
check(
    "forcing the Haar branch to fit charm preserves the common R3 anchor",
    abs(math.log(haar["mkk_fit"] / mkk_common)) < math.log(1.5),
    f"scale ratio={haar['mkk_fit'] / mkk_common:.3f}",
)
check(
    "without Y14 determinant the up-sector ratio is not explained",
    relerr(pred_no_bridge, OBS_MC_MU_LEDGER) > 0.50,
    f"pred={pred_no_bridge:.3f}, obs={OBS_MC_MU_LEDGER:.3f}",
)

print()
print("Interpretation:")
print("  The Y14 heat-kernel determinant replaces the empirical F_CKM input")
print("  in the sector ledger.  With the lepton/down common R3 anchor held")
print("  fixed, the normalized-Haar branch C_Y=sqrt(2) reproduces both")
print("  y_c/y_t and y_u/y_t, while the old component branch C_Y=1/3 would")
print("  require a different R3 scale.  The physical prefactor branch is")
print("  therefore selected by compatibility of the Y14 determinant bridge")
print("  with the common compactification anchor.")
print()

if FAIL:
    print(f"RESULT: FAIL - {FAIL} sector-prefactor engine checks failed")
    raise SystemExit(1)

print("RESULT: PASS - Y14 determinant integrated into sector-prefactor engine")
