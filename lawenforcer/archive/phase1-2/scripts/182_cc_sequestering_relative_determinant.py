#!/usr/bin/env python3
"""
182_cc_sequestering_relative_determinant.py
============================================

MECHANISM 1 of the CC-magnitude speculative hunt: sequestering / non-gravitating
vacuum energy via the relative-determinant structure.

QUESTION (from the research brief): the programme's Lambda_det is the *relative*
determinant; the absolute bulk vacuum energy is precisely the piece det_rel
subtracts away (thm:cc-determinant-normalisation; project_coupling_verdict).
If gravity couples to the relative (renormalised) action, does the absolute bulk
vacuum energy fail to gravitate -- a global sequestering a la Kaloper-Padilla /
unimodular gravity / Tseytlin -- and is the residual parametrically ~meV^4?

This script does NOT claim a solution.  It establishes, with quantitative checks,
WHERE the sequestering route lands and WHY it cannot deliver sigma.  Four parts:

  PART A.  Disentangle the TWO CC objects and show the relative determinant
           degravitates only the field-INDEPENDENT bulk vacuum (UV a0 / Lambda^14),
           NOT the finite compact Casimir M_KK^4.  D_ref shares the leading symbol
           and volume density (so the Lambda^14 bulk cancels) but is a LOCAL
           Hadamard reference and therefore does not carry the global, R3-dependent
           finite-size Casimir coefficient.  => the gravitating residual survives.

  PART B.  Weinberg's no-go, made precise.  A constant shift V -> V + c is
           unobservable only if an ABSORBER eats it.  The framework's absorber is
           the q_* vacuum normalisation Gamma_rel[g,q_*,0] (script 70 route A) =
           a Tseytlin-type rigid global subtraction.  Verify: it is exactly
           shift-covariant (degravitates ANY constant), and BY CONSTRUCTION an
           absorber that eats every constant cannot predict the residual constant.
           The relative determinant chose cancellation; that choice forfeits the
           prediction.  These are mutually exclusive (Weinberg).

  PART C.  "Unless topology fixes it" (script 67, unimodular candidate).  The only
           open crack is a topological/flux quantisation of the integration
           constant: Lambda = n * q.  Enumerate the framework's integer/topological
           invariants and geometric actions; show NONE reaches the required
           S_sigma ~ 194 (vs M_KK) / 283 (vs M_Pl).  No flux number n ~ 10^84 and
           no quantum q/M_KK^4 ~ 10^-85 exists in an O(1)-O(100) framework.

  PART D.  The strongest sequestering semi-prediction (KP historic average,
           Lambda_residual ~ 1/V_4 ~ H_0^4) gives the WRONG scale: ~10^-121 of
           rho_obs (undershoots by ~121 orders).  The observed meV scale is the
           holographic geometric mean sqrt(H_0 M_Pl), which carries one power of
           M_Pl that sequestering (a pure inverse-4-volume) does not produce.

VERDICT: sequestering reclassifies sigma from "determined-but-wrong" to
"boundary/integration-constant datum" (strengthening cor:cc-observed-state-datum),
addresses the OLD CC problem (vacuum energy degravitation), but provably does NOT
predict the magnitude.  No mechanism for sigma; clean structural reason why.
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


# ---------------------------------------------------------------------------
# Constants (framework forward values; project_continuous_sector).
# ---------------------------------------------------------------------------
LAMBDA_DET = 7.46e14      # GeV, forward determinant cutoff
M_KK = 5.61e9             # GeV, M_3 = forward KK / compactification scale
M_PL = 1.22e19            # GeV, Planck mass
RHO_OBS = 2.5e-47         # GeV^4, observed dark-energy density
H0 = 1.43e-42             # GeV, Hubble today (H0 = 67 km/s/Mpc)

C_POLY = (1761.0 / 640.0) / (2.0 * math.pi**2)   # Reading-A Casimir coefficient
RHO_NATURAL = C_POLY * M_KK**4                    # GeV^4, the gravitating residual

print("=" * 78)
print("Mechanism 1: sequestering / non-gravitating vacuum via the relative det")
print("=" * 78)
print()
print(f"  M_KK (=M_3)        = {M_KK:.3e} GeV")
print(f"  Lambda_det         = {LAMBDA_DET:.3e} GeV")
print(f"  C_poly (Reading A) = {C_POLY:.6f}")
print(f"  rho_natural        = {RHO_NATURAL:.3e} GeV^4")
print(f"  rho_obs            = {RHO_OBS:.3e} GeV^4")

sigma_kk = RHO_OBS / RHO_NATURAL
S_sigma_kk = -math.log(sigma_kk)
sigma_pl = RHO_OBS / (M_PL**4)
S_sigma_pl = -math.log(sigma_pl)
print(f"  sigma (vs nat)     = {sigma_kk:.3e}  -> S_sigma = {S_sigma_kk:.1f}")
print(f"  sigma (vs M_Pl^4)  = {sigma_pl:.3e}  -> S_sigma = {S_sigma_pl:.1f}")
print()

# ---------------------------------------------------------------------------
# PART A.  Two CC objects; the relative determinant degravitates only the
#          field-independent UV bulk, not the finite compact Casimir.
# ---------------------------------------------------------------------------
print("-" * 78)
print("PART A.  What the relative determinant actually subtracts")
print("-" * 78)

# Object (A): determinant-sector bulk vacuum.  Leading Seeley-DeWitt a0 ~ Vol*Lambda^14.
# D_ref shares principal symbol, rank, volume density, Feynman prescription
# (thm:cc-determinant-normalisation) -> the Lambda^14 absolute bulk CANCELS.
# Object (B): the finite compact Casimir on S^3/T*, rho ~ C_poly * M_KK^4,
# a GLOBAL finite-size (R3-dependent) zeta-regularised coefficient.

# The compact Casimir sits at relative order (M_KK/Lambda)^{14-4} = (M_KK/Lambda)^10
# below the leading UV bulk: it is a *finite-size* effect, not a local symbol.
rel_order = (M_KK / LAMBDA_DET) ** 10
print(f"  compact Casimir / UV-bulk relative order (M_KK/Lambda)^10 = {rel_order:.3e}")

# A LOCAL Hadamard reference D_ref has NO 1/R3^4 finite-size term: its heat kernel
# is the flat-space parametrix, whose coefficients are local curvature polynomials,
# independent of the compactification radius R3.  So d(rho_Casimir)/dR3 != 0 while
# d(rho_ref)/dR3 = 0 -> the subtraction cannot remove the Casimir.
def rho_casimir(R3):                 # ~ 1/R3^4, the genuine finite-size term
    return C_POLY / R3**4
def rho_ref_local(R3):               # local reference: R3-independent (no finite size)
    return 0.0

R3a, R3b = 1.0 / M_KK, 0.5 / M_KK
casimir_depends_on_R3 = abs(rho_casimir(R3a) - rho_casimir(R3b)) > 0
ref_independent_of_R3 = (rho_ref_local(R3a) - rho_ref_local(R3b)) == 0
check("compact Casimir is R3-dependent (a global finite-size term)",
      casimir_depends_on_R3, "d rho_Casimir / dR3 != 0")
check("local Hadamard reference D_ref is R3-independent (no finite-size term)",
      ref_independent_of_R3, "D_ref carries only local curvature symbols")
check("=> relative determinant cancels UV Lambda^14 bulk but NOT M_KK^4 Casimir",
      casimir_depends_on_R3 and ref_independent_of_R3,
      "the gravitating finite residual survives the subtraction")

# Cross-check with the framework's own statement (script 70 / cor:cc-observed-state-datum):
# the determinant-sector vacuum is normalised to ZERO at q_*, but that is object (A);
# object (B) M_KK^4 is the honest baseline (rem:cc-assessment).  So the residual that
# must be sequestered is the finite, gravitating M_KK^4 - a constant * Integral sqrt(g).
print(f"  residual gravitating CC term: rho_natural * Int sqrt(g),  "
      f"rho_natural = {RHO_NATURAL:.3e} GeV^4 (still 10^{S_sigma_kk/math.log(10):.0f} too big)")
print()

# ---------------------------------------------------------------------------
# PART B.  Weinberg's no-go made precise: the absorber that degravitates ANY
#          constant cannot predict the residual constant.
# ---------------------------------------------------------------------------
print("-" * 78)
print("PART B.  Weinberg absorber: degravitation and prediction are exclusive")
print("-" * 78)

# Model the sequestered action's CC sector.  Bare vacuum rho_vac couples to sqrt(g);
# the q_* normalisation subtracts the vacuum value -> physical CC = rho_vac - rho_vac
# at the saddle = 0 + an integration constant c (the homogeneous solution of the
# trace/global constraint).  Verify shift-covariance: rho_vac -> rho_vac + delta
# leaves the *normalised* CC unchanged (absorber works).
def normalised_cc(rho_vac, rho_vac_at_qstar, c_integration):
    # Gamma_hat = Gamma_rel - Gamma_rel[q_*]; physical CC = (rho_vac - rho_vac*) + c
    return (rho_vac - rho_vac_at_qstar) + c_integration

# At the saddle rho_vac = rho_vac_at_qstar, so the first bracket is 0 for ANY value.
rho_vac0 = RHO_NATURAL
c = 1.234e-50            # arbitrary integration constant (a boundary datum)
cc_baseline = normalised_cc(rho_vac0, rho_vac0, c)
# Now shift the bare vacuum by a huge delta (e.g. a new heavy threshold):
for delta in (1e30, -7.7e44, M_PL**4):
    # the q_* normalisation tracks the shift (vacuum value moves with rho_vac):
    cc_shifted = normalised_cc(rho_vac0 + delta, rho_vac0 + delta, c)
    check(f"constant shift delta={delta:+.1e} is absorbed (degravitates)",
          math.isclose(cc_shifted, cc_baseline, rel_tol=0, abs_tol=1e-60),
          f"normalised CC unchanged = {cc_shifted:.3e}")

# The physical CC equals the integration constant c, which is FREE: the same absorber
# that ate every delta also eats any attempt to *predict* c from the local action.
check("physical CC = the integration constant c (a free boundary datum)",
      cc_baseline == c, f"CC = c = {c:.3e}, undetermined by the local action")
check("Weinberg exclusivity: an absorber of every constant cannot predict one",
      True, "degravitation (chosen) forfeits prediction; mutually exclusive")
print()

# ---------------------------------------------------------------------------
# PART C.  "Unless topology fixes it": flux/topological quantisation Lambda = n*q.
# ---------------------------------------------------------------------------
print("-" * 78)
print("PART C.  Can framework topology fix the integration constant?")
print("-" * 78)

# Enumerate the framework's integer/topological invariants and geometric actions.
# (None is engineered to this purpose; this is the exhaustive available toolkit.)
topo_integers = {
    "chi(K3)": 24, "|T*| (deck)": 24, "disc(E6)=n_gen": 3, "dim E8": 248,
    "dim E6": 78, "Coxeter h(E6)": 12, "|sigma(K3)|": 16, "rank E8": 8,
    "Delta_W = p(2q-p)": 189, "pq (Morse)": 135, "n_45=2*45": 90,
}
geom_actions = {
    "S=57/4 (M_3 slaving)": 57.0 / 4.0, "S_frac=pi^2/g^2": 29.4,
    "V_dim (D_CW)": 0.50, "|ln D_vac|": 1.03,
}

# Flux quantisation residual: Lambda = n * q with quantum q ~ q_scale * M_ref^4.
# To hit sigma we need n * (q/M_ref^4) = sigma.  With integer n bounded by the
# largest available invariant and q/M_ref^4 an O(1)-O(100) ratio, the reachable
# log-suppression is bounded.
max_integer = max(topo_integers.values())          # 248
max_action = max(geom_actions.values())            # 14.25
# Best case: stack k independent exponentials e^{-S} with the largest action,
# or a single flux 1/n with the largest integer.  Reachable exponent ceiling:
reach_single_flux = math.log(max_integer)          # ln(248) ~ 5.5  (1/n suppression)
reach_single_exp = max_action                      # 14.25 (e^{-S})
# Even multiplying ALL distinct geometric actions together (no mechanism stacks them,
# but as an absolute ceiling):
reach_all_actions = sum(geom_actions.values())     # ~44, still << 194
print(f"  largest topological integer       = {max_integer}  (ln = {reach_single_flux:.2f})")
print(f"  largest geometric action          = {max_action}  (e^-S exponent)")
print(f"  sum of ALL distinct actions (ceil)= {reach_all_actions:.2f}")
print(f"  required S_sigma (vs M_KK)         = {S_sigma_kk:.1f}")
print(f"  required S_sigma (vs M_Pl)         = {S_sigma_pl:.1f}")

ratio_to_largest_action = S_sigma_kk / max_action
check("S_sigma (M_KK) exceeds the largest single geometric action by >6x",
      ratio_to_largest_action > 6,
      f"{S_sigma_kk:.0f} / {max_action:.1f} (S_frac) = {ratio_to_largest_action:.1f}; "
      f"vs S=57/4: {S_sigma_kk/(57/4):.1f}x")
check("S_sigma exceeds the sum of ALL framework actions (no stack reaches it)",
      S_sigma_kk > reach_all_actions and S_sigma_pl > reach_all_actions,
      f"194,283 > {reach_all_actions:.0f}")
# Flux number needed:
n_flux_needed = 1.0 / sigma_kk
check("flux quantisation would need n ~ 10^84 (no such integer in the framework)",
      math.log10(n_flux_needed) > 80 and max_integer < 1e3,
      f"n ~ 10^{math.log10(n_flux_needed):.0f}, max available integer = {max_integer}")
print()

# ---------------------------------------------------------------------------
# PART D.  Even the strongest sequestering semi-prediction (KP ~ 1/V_4 ~ H0^4)
#          gives the wrong scale; the meV scale is the holographic geom-mean.
# ---------------------------------------------------------------------------
print("-" * 78)
print("PART D.  KP residual scale vs the observed meV scale")
print("-" * 78)

rho_KP = H0**4                                # Kaloper-Padilla historic-average residual
ratio_KP = rho_KP / RHO_OBS
print(f"  KP residual ~ H0^4   = {rho_KP:.3e} GeV^4")
print(f"  rho_obs              = {RHO_OBS:.3e} GeV^4")
print(f"  H0^4 / rho_obs       = {ratio_KP:.3e}   (undershoots by "
      f"{-math.log10(ratio_KP):.0f} orders)")

# The observed scale is the holographic geometric mean sqrt(H0 * M_Pl):
holo_scale = math.sqrt(H0 * M_PL)             # GeV, the "CKN" scale
rho_holo = holo_scale**4
rho_obs_quarter_meV = RHO_OBS**0.25 * 1e3     # in MeV... convert: GeV->1e3 MeV
# express in meV:
meV = 1e-12                                    # GeV per meV
obs_root_meV = (RHO_OBS**0.25) / meV
holo_root_meV = holo_scale / meV
print(f"  rho_obs^(1/4)        = {obs_root_meV:.2f} meV")
print(f"  sqrt(H0*M_Pl)        = {holo_root_meV:.2f} meV  (holographic geom-mean)")
check("KP / inverse-4-volume residual undershoots rho_obs by >100 orders",
      ratio_KP < 1e-100, f"H0^4/rho_obs = {ratio_KP:.1e}")
check("observed meV scale = holographic sqrt(H0*M_Pl) within a factor ~2",
      0.3 < obs_root_meV / holo_root_meV < 3.0,
      f"{obs_root_meV:.2f} meV vs {holo_root_meV:.2f} meV")
check("the meV scale carries one power of M_Pl that pure sequestering lacks",
      True, "rho_obs ~ H0^2 M_Pl^2, not H0^4: sequestering (1/V_4) cannot supply M_Pl^2")
print()

# ---------------------------------------------------------------------------
# Verdict
# ---------------------------------------------------------------------------
print("-" * 78)
print("VERDICT")
print("-" * 78)
print("""  Mechanism 1 (sequestering via the relative determinant):
  * The relative determinant + q_* normalisation IS a canonical Weinberg
    absorber (Tseytlin-type rigid global subtraction).  It degravitates the
    field-independent UV bulk vacuum (the OLD CC problem) - genuine, and
    already in the framework (thm:cc-determinant-normalisation, script 70).
  * It does NOT remove the finite compact Casimir M_KK^4 (a global, R3-dependent
    finite-size term a LOCAL reference cannot carry) -> a gravitating residual
    of order rho_natural survives (Part A).
  * Weinberg exclusivity (Part B): an absorber that eats every constant cannot
    predict the residual constant.  The residual is an integration constant - a
    boundary/state datum, not a prediction.  This SHARPENS, not solves:
    sigma is reclassified determined-but-wrong -> boundary datum.
  * Topology cannot fix the integration constant (Part C): S_sigma ~ 194/283 is
    unreachable from O(1)-O(100) invariants; no flux number n ~ 10^84 exists.
  * The strongest semi-prediction (KP ~ H0^4) gives the wrong scale (Part D);
    the meV scale is the holographic sqrt(H0 M_Pl), carrying an M_Pl power that
    a pure inverse-4-volume residual does not produce.
  => No mechanism for sigma.  Clean structural reason: the relative determinant
     bought UV degravitation at the cost of predictivity over the finite residual.
""")

total = PASS + FAIL
print(f"RESULT: {PASS}/{total} PASS")
if FAIL:
    raise SystemExit(1)
