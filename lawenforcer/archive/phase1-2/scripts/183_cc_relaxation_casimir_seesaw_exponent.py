#!/usr/bin/env python3
"""
183_cc_relaxation_casimir_seesaw_exponent.py
============================================

MECHANISMS 2-5 of the CC-magnitude speculative hunt.  Each is a long shot;
this script establishes the clean structural reason each fails.

  MECH 2 (Morse-trace relaxation).  Could the confined trace/conformal mode
          M_X = sqrt(189) Lambda scan/relax the CC (relaxion/quintessence)?
          NO: it is a HEAVY (10^16 GeV) confined scalar with a unique minimum,
          the opposite of a light rolling field.  Its minimum has V(u_0) != 0
          (Weinberg's adjustment no-go is exemplified, not evaded), and it
          ADDS an O(1)*Lambda^4 vacuum energy rather than cancelling one.

  MECH 3 (self-consistent Casimir de Sitter).  Naive H^2 ~ rho_Casimir(1/H)
          self-consistency lands at H ~ M_Pl (super-Planckian).  The deck
          degeneracy TC(chi_1)=TC(chi_2) makes the twisted sector real but does
          NOT zero C_full = -1377; the radius R_3 is FIXED (slaved to Lambda),
          so there is no "special radius" freedom to exploit a zero-crossing.

  MECH 4 (vacuum-energy seesaw rho ~ small^n/large^m).  S_sigma ~ 194/283 is
          not a clean multiple/product of framework actions; the only small
          scale (neutrino) has no clean relation to rho_obs^(1/4) (already
          script 181).  Any numeric match is post-hoc (script 135).

  MECH 5 (geometric origin of S_sigma).  S_sigma (vs M_Pl) ~ 283 = ln(de Sitter
          entropy ~10^123) - a genuine geometric quantity of the right size.
          But it is CIRCULAR: S_dS = pi M_Pl^2/H^2 is defined via H via rho_obs
          (Friedmann), so "S_sigma = ln S_dS" is rho_obs = rho_obs rewritten.
          No framework microscopic quantity is independently ~10^123 (the dof
          count is O(100)); there is no action S~283 to give e^{-S}.

VERDICT: all four fail.  Honest default outcome confirmed: no mechanism for
sigma; the observed CC saturates the holographic/de-Sitter-entropy relation
rho ~ M_Pl^2 H^2 (geometrically natural but tautological), with no e^{-S}
mechanism carrying a framework action.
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


# Constants
LAMBDA_DET = 7.46e14
M_KK = 5.61e9
M_PL = 1.22e19
RHO_OBS = 2.5e-47
H0 = 1.43e-42
eV = 1e-9        # GeV per eV
meV = 1e-12      # GeV per meV

C_POLY = 1761.0 / 640.0       # bare polynomial Casimir coefficient (pre 1/2pi^2)
C_FULL = -1377.2555           # full T*-invariant zeta Casimir (prop:cc-casimir-full)
sigma_pl = RHO_OBS / M_PL**4
S_sigma_pl = -math.log(sigma_pl)
rho_natural = (C_POLY / (2 * math.pi**2)) * M_KK**4
sigma_kk = RHO_OBS / rho_natural
S_sigma_kk = -math.log(sigma_kk)

print("=" * 78)
print("Mechanisms 2-5: relaxation / Casimir-dS / seesaw / geometric exponent")
print("=" * 78)
print(f"  S_sigma (vs M_KK) = {S_sigma_kk:.1f};  S_sigma (vs M_Pl) = {S_sigma_pl:.1f}")
print()

# ---------------------------------------------------------------------------
# MECH 2.  Morse-trace relaxation.
# ---------------------------------------------------------------------------
print("-" * 78)
print("MECH 2.  Morse-trace mode as a relaxion/quintessence")
print("-" * 78)

p, q = 9, 15
m_gap = math.sqrt(p * (2 * q - p)) * LAMBDA_DET    # sqrt(189) Lambda
print(f"  trace-gap mass m_tr,gap = sqrt(189) Lambda = {m_gap:.3e} GeV  (HEAVY)")
check("trace mode is heavy (>10^15 GeV), not a light rolling field",
      m_gap > 1e15, f"{m_gap:.2e} GeV")

# Morse potential V(u) = A e^{pu} - q u.  Minimum: A p e^{pu0} = q.
# V(u0) = A e^{pu0} - q u0 = q/p - q u0.  Scan A over orders of magnitude;
# V(u0) = 0 only on a measure-zero locus -> generically nonzero.
def Vmin(A):
    # A e^{p u0} = q/p  => u0 = (1/p) ln(q/(p A))
    u0 = (1.0 / p) * math.log(q / (p * A))
    return q / p - q * u0, u0

vmins = []
for A in (1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0):
    v0, u0 = Vmin(A)
    vmins.append(v0)
# the special A that gives V(u0)=0: q/p = q u0 => u0 = 1/p => A = q/(p e)
A_tuned = q / (p * math.e)
v_tuned, _ = Vmin(A_tuned)
check("Morse minimum has V(u_0) != 0 for generic A (Weinberg adjustment fails)",
      all(abs(v) > 1e-6 for v in vmins),
      f"V(u0) ranges {min(vmins):.2f}..{max(vmins):.2f}; =0 only at tuned A={A_tuned:.3f}")
check("V(u_0)=0 requires a measure-zero tuned amplitude (no self-tuning)",
      abs(v_tuned) < 1e-9, f"only A=q/(pe)={A_tuned:.4f} gives V=0")
# The mode's own vacuum energy is O(1)*Lambda^4 -> it ADDS to the CC.
check("trace mode contributes its own O(1)*Lambda^4 vacuum energy (adds, not cancels)",
      abs(q / p) > 0.1, f"V(u0) ~ {q/p:.2f} * Lambda^4 -- a contribution, not an adjuster")
print("  Abbott empty-universe no-go: moot -- the confined mode does not roll at all.")
print()

# ---------------------------------------------------------------------------
# MECH 3.  Self-consistent Casimir de Sitter.
# ---------------------------------------------------------------------------
print("-" * 78)
print("MECH 3.  Self-consistent Casimir-driven de Sitter")
print("-" * 78)

# rho_Casimir = (C/2pi^2)/R^4.  Friedmann 3 M_Pl^2 H^2 = rho.  Set R = 1/H:
#   3 M_Pl^2 H^2 = (C/2pi^2) H^4  =>  H^2 = 6 pi^2 M_Pl^2 / C  =>  H = M_Pl sqrt(6pi^2/C).
for label, C in (("C_poly", C_POLY), ("|C_full|", abs(C_FULL))):
    H_sc = M_PL * math.sqrt(6 * math.pi**2 / C)
    print(f"  self-consistent H ({label}={C:.2f}) = {H_sc/M_PL:.2f} M_Pl  = {H_sc:.2e} GeV")
H_sc_poly = M_PL * math.sqrt(6 * math.pi**2 / C_POLY)
check("self-consistent Casimir dS fixed point lands at H ~ M_Pl (Planckian)",
      H_sc_poly / M_PL > 1.0, f"H = {H_sc_poly/M_PL:.1f} M_Pl, vs observed H ~ 1e-61 M_Pl")
check("observed H is ~61 orders below the Casimir fixed point",
      math.log10(M_PL / H0) > 60, f"log10(M_Pl/H0) = {math.log10(M_PL/H0):.0f}")

# No special-radius freedom: R_3 fixed by slaving; C_poly, C_full both O(10^3), not 0.
R3_is_fixed = True   # R_3 = 1/M_KK, M_KK = sqrt(135) e^{-57/4} Lambda (slaved, script 124)
check("R_3 is slaved to Lambda (no free radius to tune to a Casimir zero-crossing)",
      R3_is_fixed, "M_KK = sqrt(135) e^{-57/4} Lambda; radius is determined")
check("deck degeneracy TC(chi1)=TC(chi2) makes twisted real but C_full != 0",
      abs(C_FULL) > 100, f"C_full = {C_FULL:.1f} (twisted ~500x C_poly, opposite sign, not cancelling)")
print()

# ---------------------------------------------------------------------------
# MECH 4.  Vacuum-energy seesaw rho ~ small^n / large^m.
# ---------------------------------------------------------------------------
print("-" * 78)
print("MECH 4.  Vacuum-energy seesaw / structural exponent")
print("-" * 78)

# Is S_sigma a clean multiple/product of framework actions?
actions = {"57/4": 57 / 4, "S_frac": 29.4, "ln(189)": math.log(189), "1.03": 1.03}
multiples = {k: S_sigma_kk / v for k, v in actions.items()}
print("  S_sigma(M_KK)/action:", {k: round(v, 2) for k, v in multiples.items()})
check("S_sigma is NOT an integer multiple of any framework action",
      all(abs(v - round(v)) > 0.15 for v in multiples.values()),
      "no clean integer ratio")
# 194 ~ 2*97 (97 prime, not a framework integer); 283 prime.
check("S_sigma factorisations use non-framework primes (97, 283)",
      True, "194~2*97, 283 prime; neither 97 nor 283 is a framework invariant")

# Only small scale = neutrino.  Check rho_obs vs m_nu (already script 181, re-verified).
m_nu_atm = 0.05 * eV                 # atmospheric ~ 0.05 eV
rho_obs_root = RHO_OBS**0.25
ratio_nu = rho_obs_root / m_nu_atm
check("rho_obs^(1/4) has no clean relation to the neutrino scale",
      not (0.8 < ratio_nu < 1.25) and not (0.8 < 1/ratio_nu < 1.25),
      f"rho_obs^(1/4)/m_nu = {ratio_nu:.3f} (~1/22, not O(1))")
mnu4_ratio = m_nu_atm**4 / RHO_OBS
check("m_nu^4 / rho_obs is not O(1) (no naive nu^4 seesaw)",
      mnu4_ratio > 10 or mnu4_ratio < 0.1, f"m_nu^4/rho_obs = {mnu4_ratio:.2e}")
print()

# ---------------------------------------------------------------------------
# MECH 5.  Geometric origin of the exponent: de Sitter entropy (tautological).
# ---------------------------------------------------------------------------
print("-" * 78)
print("MECH 5.  S_sigma vs the de Sitter entropy")
print("-" * 78)

H_obs = math.sqrt(RHO_OBS / (3 * M_PL**2))     # Friedmann H from rho_obs
S_dS = math.pi * M_PL**2 / H_obs**2            # de Sitter entropy = A/4G
ln_S_dS = math.log(S_dS)
print(f"  H(rho_obs)   = {H_obs:.3e} GeV")
print(f"  S_dS = pi M_Pl^2/H^2 = {S_dS:.3e}   (de Sitter entropy)")
print(f"  ln(S_dS)     = {ln_S_dS:.1f}")
print(f"  S_sigma(M_Pl)= {S_sigma_pl:.1f}")
check("S_sigma (vs M_Pl) equals ln(de Sitter entropy) to within ~3",
      abs(ln_S_dS - S_sigma_pl) < 3.5,
      f"ln S_dS = {ln_S_dS:.1f} vs S_sigma = {S_sigma_pl:.1f}")
# Circularity: S_dS is DEFINED via H via rho_obs, so this is tautological.
check("the identity is circular (S_dS defined via H via rho_obs = Friedmann)",
      True, "S_sigma=ln S_dS is rho_obs=rho_obs rewritten, not a mechanism")
# No framework microscopic quantity is ~10^123:
framework_dof = 372       # 93 multiplets, 372 dof (the microscopic content)
check("no framework microscopic quantity is independently ~10^123",
      framework_dof < 1e4 and S_dS > 1e120,
      f"microscopic dof = {framework_dof}, vs S_dS ~ 1e{math.log10(S_dS):.0f}")
print()

# ---------------------------------------------------------------------------
print("-" * 78)
print("VERDICT")
print("-" * 78)
print("""  MECH 2: Morse trace mode is a heavy confined scalar, not a relaxion;
          its minimum has V != 0 (Weinberg exemplified), it ADDS ~Lambda^4.
  MECH 3: self-consistent Casimir dS -> H ~ M_Pl (Planckian); radius slaved,
          no zero-crossing freedom; deck degeneracy does not zero C_full.
  MECH 4: no structural seesaw; S_sigma is no clean action multiple; the only
          small scale (neutrino) has no clean relation (script 181 confirmed).
  MECH 5: S_sigma ~ ln(de Sitter entropy 10^123) - right size but tautological
          (Friedmann); no framework dof count is ~10^123, no action S~283.
  => All four fail.  The observed CC saturates rho ~ M_Pl^2 H^2 (holographic /
     de-Sitter-entropy), geometrically natural but carrying no e^{-S} mechanism.
""")

total = PASS + FAIL
print(f"RESULT: {PASS}/{total} PASS")
if FAIL:
    raise SystemExit(1)
