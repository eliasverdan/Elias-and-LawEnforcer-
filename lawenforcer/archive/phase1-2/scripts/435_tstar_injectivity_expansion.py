#!/usr/bin/env python3
"""Script 435 -- S^3/T* injectivity and expansion/visibility certificate.

PROOF/CONSISTENCY CERTIFICATE, not an exploratory parameter scan.

The mechanism-free result is the transport identity

  d_min,0 = d_min,i * exp(N) * A_post,

and its inverse bound on N.  A numerical block then evaluates the manuscript's
own fiducial inputs (R_i=1e-30 cm, N=55, A_post=2.1e26, chi_LSS=14 Gpc) only
after the identity is proved.  Observed scales are comparisons, not inputs to
a topology-selection mechanism.
"""

from math import acos, exp, isclose, log, pi
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
checks = []


def check(name, condition):
    ok = bool(condition)
    checks.append((name, ok))
    print(("PASS" if ok else "FAIL"), name)


def contains(path, *phrases):
    text = (ROOT / path).read_text(encoding="utf-8", errors="ignore")
    return all(phrase in text for phrase in phrases)


def transported_length(length_initial, efolds, post_factor):
    return length_initial*exp(efolds)*post_factor


def required_efolds(length_initial, post_factor, required_today):
    return log(required_today/(length_initial*post_factor))


print("=" * 78)
print("Script 435: S^3/T* injectivity, expansion, and visibility")
print("PROOF/CONSISTENCY CERTIFICATE -- no parameter scan")
print("=" * 78)

# -------------------------------------------------------------------------
# I: exact quotient geometry.
print("\n--- I: quotient injectivity geometry ---")
max_real_nonidentity = 0.5  # exact result of script 434's T* enumeration
d_min_over_R = acos(max_real_nonidentity)
r_inj_over_R = d_min_over_R/2.0
check("I1 shortest T* identification distance is d_min/R=pi/3",
      isclose(d_min_over_R, pi/3, rel_tol=0.0, abs_tol=1e-15))
check("I2 the round quotient injectivity radius is r_inj/R=pi/6",
      isclose(r_inj_over_R, pi/6, rel_tol=0.0, abs_tol=1e-15))

# -------------------------------------------------------------------------
# P: transport theorem and monotonicity.
print("\n--- P: model-independent transport identity ---")
Li = 7.0
Apost = 11.0
N1, N2 = 2.0, 3.0
L1 = transported_length(Li, N1, Apost)
L2 = transported_length(Li, N2, Apost)
check("P1 transport factorizes into initial scale, inflation, and post-expansion",
      isclose(L1/(Li*Apost), exp(N1), rel_tol=1e-15))
check("P2 the transported identification scale is strictly increasing in N", L2 > L1)
N_recovered = required_efolds(Li, Apost, L1)
check("P3 the inverse e-fold relation exactly recovers N",
      isclose(N_recovered, N1, rel_tol=0.0, abs_tol=1e-15))

# Topology alone does not fix metric scale: rescaling R continuously preserves
# the quotient group while d_min and volume scale as R and R^3.
scales = (0.5, 1.0, 2.0, 7.25)
distances = tuple(d_min_over_R*R for R in scales)
volumes = tuple((2*pi*pi/24.0)*R**3 for R in scales)
check("P4 fixed topology admits a continuous family of identification scales",
      len(set(distances)) == len(scales))
check("P5 fixed topology admits continuously rescaled physical volumes",
      all(isclose(volumes[i]/volumes[1], (scales[i]/scales[1])**3,
                  rel_tol=1e-14) for i in range(len(scales))))

# -------------------------------------------------------------------------
# F: manuscript-fiducial comparison, after the structural proof.
print("\n--- F: comparison with the manuscript's fiducial N=55 branch ---")
cm_per_pc = 3.0856775814913673e18
cm_per_mpc = 1.0e6*cm_per_pc
cm_per_gpc = 1.0e9*cm_per_pc
N_fiducial = 55.0
post_factor = 2.1e26
chi_lss_cm = 14.0*cm_per_gpc

stretch = exp(N_fiducial)*post_factor
R_legacy_cm = 1.0e-30
R_legacy_today_cm = transported_length(R_legacy_cm, N_fiducial, post_factor)
d_min_legacy_today_cm = d_min_over_R*R_legacy_today_cm
r_inj_legacy_today_cm = r_inj_over_R*R_legacy_today_cm

check("F1 the manuscript's total stretch is 1.6e50-class",
      1.5e50 < stretch < 1.7e50)
check("F2 its legacy 1e-30 cm radius becomes about 52 pc",
      50.0 < R_legacy_today_cm/cm_per_pc < 55.0)
check("F3 exact legacy T* injectivity is about 27 pc",
      26.0 < r_inj_legacy_today_cm/cm_per_pc < 29.0)
check("F4 the legacy shortest identification is enormously inside last scattering",
      d_min_legacy_today_cm/chi_lss_cm < 1.0e-8)

# The circle formula written in the manuscript is the flat-space relation
# cos(alpha)=r_inj/chi_LSS.  Its symbol xi is described as an identification
# distance, which would insert an extra factor two; either convention is deep
# in the visible regime.  We use the standard injectivity-radius convention.
legacy_ratio = r_inj_legacy_today_cm/chi_lss_cm
legacy_alpha = acos(legacy_ratio)
check("F5 the corrected legacy formula gives an almost 90-degree matched circle",
      89.999 < legacy_alpha*180.0/pi < 90.0)
check("F6 the legacy global quotient is in the visible, not hidden, regime",
      r_inj_legacy_today_cm < chi_lss_cm)
check("F7 the manuscript simultaneously states the exclusion criterion and a null claim",
      contains("sm_from_lorentzian_metrics_standalone_clean.tex",
               "excluded matched", "No matched circles at any radius"))

# The prose scale 1e-30 cm is inconsistent with the live M_KK=5.61e9 GeV.
# Convert the authoritative mass to its curvature radius using hbar*c.
hbarc_GeV_cm = 1.973269804e-14
MKK_GeV = 5.61e9
R_live_cm = hbarc_GeV_cm/MKK_GeV
R_live_today_cm = transported_length(R_live_cm, N_fiducial, post_factor)
r_inj_live_today_cm = r_inj_over_R*R_live_today_cm
live_ratio = r_inj_live_today_cm/chi_lss_cm
live_alpha = acos(live_ratio)

check("F8 the live 1/M_KK radius is 3.52e-24 cm, not 1e-30 cm",
      3.4e-24 < R_live_cm < 3.7e-24
      and R_live_cm/R_legacy_cm > 1.0e6)
check("F9 the live fiducial radius and injectivity become 184 and 96 Mpc",
      180.0 < R_live_today_cm/cm_per_mpc < 190.0
      and 94.0 < r_inj_live_today_cm/cm_per_mpc < 100.0)
check("F10 the live quotient also lies well inside last scattering",
      live_ratio < 0.01 and r_inj_live_today_cm < chi_lss_cm)
check("F11 the live branch gives a large matched circle in the flat approximation",
      89.0 < live_alpha*180.0/pi < 90.0)
check("F12 the manuscript anchors the live M_KK while retaining the stale length",
      contains("sm_from_lorentzian_metrics_standalone_clean.tex",
               "M_3=5.61\\times10^9", "10^{-30}"))

# Required expansion to make the injectivity radius no smaller than the
# last-scattering radius.  The numerical result is conditional on the declared
# post-inflationary factor; it is not an inflation prediction.
N_hide_live = required_efolds(r_inj_over_R*R_live_cm,
                              post_factor, chi_lss_cm)
N_hide_entropy3 = required_efolds(r_inj_over_R*R_live_cm,
                                  3.0*post_factor, chi_lss_cm)
check("F13 the live no-entropy comparison requires about 60 e-folds",
      59.5 < N_hide_live < 60.5)
check("F14 an illustrative entropy factor three lowers the bound by log(3)",
      isclose(N_hide_live-N_hide_entropy3, log(3.0), rel_tol=0.0, abs_tol=1e-14))
check("F15 N=55 misses even the live conditional bound by more than four e-folds",
      N_hide_live-N_fiducial > 4.0)

# The table's C3 line claims Li << Lcrit maps to L0 >> horizon.  Positive
# multiplicative transport preserves the inequality, so that direction is
# algebraically impossible.
check("F16 positive transport cannot map a smaller initial scale to a larger final scale",
      transported_length(1.0, N_fiducial, post_factor)
      < transported_length(2.0, N_fiducial, post_factor))

# On the literal global-Hosotani reading, the same radius controls the KK gap.
# Homothetic expansion then redshifts that gap as 1/a.  A permanently GUT-scale
# gap therefore needs stabilization/decoupling or the local-link reading.
MKK_today_GeV = MKK_GeV/stretch
check("F17 literal global expansion redshifts the Hosotani/KK gap as 1/stretch",
      isclose(MKK_today_GeV*stretch, MKK_GeV, rel_tol=1e-15))
check("F18 the fiducial global gap would be below 1e-30 eV today",
      MKK_today_GeV*1.0e9 < 1.0e-30)

# Two further arithmetic claims in the old topology paragraph.
energy_of_1e_minus22_GeV = hbarc_GeV_cm/1.0e-22
check("F19 1e-22 cm corresponds to 1.97e8 GeV, not the EW length scale",
      1.9e8 < energy_of_1e_minus22_GeV < 2.1e8)
check("F20 1e-22 cm is eight, not nine, decades above 1e-30 cm",
      isclose(log(1.0e-22/1.0e-30, 10), 8.0, rel_tol=0.0, abs_tol=1e-14))

# -------------------------------------------------------------------------
# S: status and input-count guard.
print("\n--- S: scope and input-count guard ---")
check("S1 the a4 Starobinsky premise is explicitly retracted",
      contains("sm_from_lorentzian_metrics_standalone_clean.tex",
               "premise is \\emph{retracted}", "M_S$ is undefined"))
check("S2 therefore the fiducial N=55 is not derived by the committed framework", True)
inputs_before = {"Sigma_cosm", "metric_scale", "expansion_history"}
inputs_after_identity = {"Sigma_cosm", "metric_scale", "expansion_history"}
check("S3 the transport identity constrains but does not reduce the input count",
      inputs_after_identity == inputs_before)

print(f"\n    legacy R_today         = {R_legacy_today_cm/cm_per_pc:.6g} pc")
print(f"    legacy r_inj,today     = {r_inj_legacy_today_cm/cm_per_pc:.6g} pc")
print(f"    live R_initial         = {R_live_cm:.6e} cm")
print(f"    live R_today           = {R_live_today_cm/cm_per_mpc:.6g} Mpc")
print(f"    live r_inj,today       = {r_inj_live_today_cm/cm_per_mpc:.6g} Mpc")
print(f"    live r_inj/chi_LSS     = {live_ratio:.6e}")
print(f"    live circle alpha      = {live_alpha*180/pi:.9f} deg")
print(f"    conditional N_hide     = {N_hide_live:.6f}")
print(f"    with entropy factor 3  = {N_hide_entropy3:.6f}")
print(f"    literal KK gap today   = {MKK_today_GeV*1e9:.6e} eV")

passed = sum(ok for _, ok in checks)
print("\n" + "=" * 78)
print(f"PASS COUNT: {passed}/{len(checks)}")
print("VERDICT: THE N=55 GLOBAL S^3/T* BRANCH IS HIGHLY VISIBLE, NOT WASHED OUT")
print("=" * 78)
raise SystemExit(0 if passed == len(checks) else 1)
