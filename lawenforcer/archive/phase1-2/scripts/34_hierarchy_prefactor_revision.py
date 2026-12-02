#!/usr/bin/env python3
"""
34_hierarchy_prefactor_revision.py
==================================

Fourth step in the v91 T* overlap campaign.

Scripts 32--33 show that the normalized equivariant/Haar T* overlap
for the charged generation line is sqrt(2), while the older 1/3 factor
is a component-level Clebsch-Gordan branch.  This script quantifies the
consequence of revising the hierarchy formula from

    C_Y = 1/3        (component branch, old displayed formula)

to

    C_Y = sqrt(2)    (derived normalized-Haar baseline)

under the v91 convention that C_Y is the common charged-sector
wavefunction factor for q = 1 and q = 2.  With that convention the
absolute charged Yukawas move by 3*sqrt(2), while adjacent-generation
ratios such as m_c/m_u are unchanged except for the already-computed
two-instanton and CKM/determinant corrections.

Dependencies: standard library only.
"""

from __future__ import annotations

import math


G_ORBIFOLD = 0.67
DELTA_TWO_INSTANTON = 2.07
F_CKM = math.exp(1.12)

M_TOP_GEV = 172.7
M_CHARM_GEV = 1.27
M_UP_GEV = 0.0022

OBS_YC_YT = M_CHARM_GEV / M_TOP_GEV
OBS_YU_YT = M_UP_GEV / M_TOP_GEV
OBS_MC_MU = M_CHARM_GEV / M_UP_GEV


def s_frac(g: float) -> float:
    return math.pi**2 / (3.0 * g**2)


def charged_prefactor(c_y: float) -> float:
    return 8.0 * c_y


def leading_yukawas(g: float, c_y: float) -> tuple[float, float]:
    s = s_frac(g)
    pref = charged_prefactor(c_y)
    return pref * math.exp(-s), pref * math.exp(-2.0 * s)


def corrected_mc_mu(g: float, include_ckm: bool = True) -> float:
    ratio = math.exp(s_frac(g) - DELTA_TWO_INSTANTON)
    if include_ckm:
        ratio *= F_CKM
    return ratio


def corrected_yu_from_yc(g: float, c_y: float, include_ckm: bool = True) -> float:
    yc, _ = leading_yukawas(g, c_y)
    return yc / corrected_mc_mu(g, include_ckm=include_ckm)


def relerr(value: float, reference: float) -> float:
    return abs(value / reference - 1.0)


def check(label: str, ok: bool, detail: str) -> bool:
    status = "PASS" if ok else "FAIL"
    print(f"  [{status}] {label}: {detail}")
    return ok


def main() -> int:
    print("=" * 78)
    print("v91 hierarchy prefactor revision audit")
    print("=" * 78)
    print()
    print("Branch definitions:")
    branches = [
        ("component", 1.0 / 3.0),
        ("haar", math.sqrt(2.0)),
    ]
    for name, c_y in branches:
        print(f"  {name:9s}: C_Y = {c_y:.12g}, 8*C_Y = {charged_prefactor(c_y):.12g}")

    shift = charged_prefactor(math.sqrt(2.0)) / charged_prefactor(1.0 / 3.0)
    print()
    print(f"Common charged-sector shift from old branch to Haar baseline: {shift:.9g}")
    print("  (= 3*sqrt(2); affects absolute charged Yukawas)")

    print()
    print("Leading absolute charged Yukawas by coupling:")
    print("  g       S_frac      yc/yt old      yc/yt Haar     yu/yt old      yu/yt Haar")
    for g in (0.585, 0.591, 0.623, 0.67):
        old_yc, old_yu = leading_yukawas(g, 1.0 / 3.0)
        new_yc, new_yu = leading_yukawas(g, math.sqrt(2.0))
        print(
            f"  {g:0.3f}  {s_frac(g):9.5f}  "
            f"{old_yc:12.5e}  {new_yc:12.5e}  "
            f"{old_yu:12.5e}  {new_yu:12.5e}"
        )

    print()
    print("Orbifold/down-lepton scale endpoint (g = 0.67):")
    s = s_frac(G_ORBIFOLD)
    old_yc, old_yu_leading = leading_yukawas(G_ORBIFOLD, 1.0 / 3.0)
    haar_yc, haar_yu_leading = leading_yukawas(G_ORBIFOLD, math.sqrt(2.0))
    mc_mu_inst = corrected_mc_mu(G_ORBIFOLD, include_ckm=False)
    mc_mu_total = corrected_mc_mu(G_ORBIFOLD, include_ckm=True)
    haar_yu_endpoint = corrected_yu_from_yc(G_ORBIFOLD, math.sqrt(2.0), include_ckm=True)
    print(f"  S_frac                         = {s:.9f}")
    print(f"  observed yc/yt (mass proxy)     = {OBS_YC_YT:.9e}")
    print(f"  old yc/yt                       = {old_yc:.9e}")
    print(f"  Haar yc/yt                      = {haar_yc:.9e}")
    print(f"  leading Haar yu/yt              = {haar_yu_leading:.9e}")
    print(f"  corrected m_c/m_u instanton     = {mc_mu_inst:.6f}")
    print(f"  F_CKM = exp(1.12)               = {F_CKM:.6f}")
    print(f"  corrected m_c/m_u endpoint      = {mc_mu_total:.6f}")
    print(f"  observed m_c/m_u (mass proxy)   = {OBS_MC_MU:.6f}")
    print(f"  Haar yu/yt from endpoint ratio  = {haar_yu_endpoint:.9e}")
    print(f"  observed yu/yt (mass proxy)     = {OBS_YU_YT:.9e}")

    print()
    print("Neutrino strict-ladder impact at the same compact-sector coupling:")
    mnu3 = 0.05
    old_mnu1 = mnu3 * charged_prefactor(1.0 / 3.0) ** 2 * math.exp(-2.0 * s)
    new_mnu1 = mnu3 * charged_prefactor(math.sqrt(2.0)) ** 2 * math.exp(-2.0 * s)
    old_ratio32 = 1.0 / (charged_prefactor(1.0 / 3.0) * math.exp(-s))
    new_ratio32 = 1.0 / (charged_prefactor(math.sqrt(2.0)) * math.exp(-s))
    print(f"  strict m_nu1 old branch         = {old_mnu1:.9e} eV")
    print(f"  strict m_nu1 Haar baseline      = {new_mnu1:.9e} eV")
    print(f"  old -> Haar m_nu1 multiplier    = {new_mnu1 / old_mnu1:.6g}")
    print(f"  strict m_nu3/m_nu2 old branch   = {old_ratio32:.3f}")
    print(f"  strict m_nu3/m_nu2 Haar baseline= {new_ratio32:.3f}")
    print("  (The strict neutrino ladder remains too steep for observed mild mixing.)")

    print()
    print("Integrity checks:")
    ok = True
    ok &= check(
        "old-to-Haar absolute shift",
        abs(shift - 3.0 * math.sqrt(2.0)) < 1e-12,
        f"shift = {shift:.12g}",
    )
    ok &= check(
        "common prefactor cancels from adjacent leading ratio",
        abs((haar_yc / haar_yu_leading) - math.exp(s)) < 1e-9,
        f"yc/yu = {haar_yc / haar_yu_leading:.6f}, exp(S) = {math.exp(s):.6f}",
    )
    ok &= check(
        "Haar yc/yt at g=0.67 matches mass proxy",
        relerr(haar_yc, OBS_YC_YT) < 0.03,
        f"relative error = {relerr(haar_yc, OBS_YC_YT):.3%}",
    )
    ok &= check(
        "corrected endpoint m_c/m_u matches mass proxy",
        relerr(mc_mu_total, OBS_MC_MU) < 0.03,
        f"relative error = {relerr(mc_mu_total, OBS_MC_MU):.3%}",
    )
    ok &= check(
        "Haar endpoint yu/yt matches mass proxy",
        relerr(haar_yu_endpoint, OBS_YU_YT) < 0.05,
        f"relative error = {relerr(haar_yu_endpoint, OBS_YU_YT):.3%}",
    )
    ok &= check(
        "strict neutrino ladder still below cosmological scale",
        new_mnu1 < 0.02,
        f"m_nu1^strict(Haar) = {new_mnu1:.3e} eV",
    )
    ok &= check(
        "strict neutrino hierarchy still too steep",
        new_ratio32 > 20.0,
        f"m_nu3/m_nu2 = {new_ratio32:.1f}",
    )

    print()
    if ok:
        print("RESULT: PASS - hierarchy prefactor revision audit")
        return 0
    print("RESULT: FAIL - hierarchy prefactor revision audit")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
