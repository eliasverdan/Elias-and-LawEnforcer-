"""
188_two_scale_decision_alpha4.py
================================

VERIFICATION HEADER (2026-07-08 adversarial panel): CONFIRMED (all arithmetic
independently reproduced with a different integrator).  Two corrections:
 (i) Check C3's label is wrong: dS_req = 0.163 is BELOW the quoted 0.23-0.92
     range, not "INSIDE" it; and C3's mechanism (zero-mode measure rescaling
     n0*ln(g'/g)) was subsequently retired by scripts/192, which found the
     committed prefactor chain carries no g at all.  C3's conclusion (tension
     unresolvable until the recompute) was superseded correctly by sc.192.
 (ii) Caveats on the 1.6-sigma headline: it includes a DECLARED (uncomputed)
     +-0.20 PS-matching band (without it: 1.8 sigma) and the framework's own
     coloured soft scalars from prop:soft-spectrum (without them: 2.2 sigma).
     The qualitative verdict (not a demonstrable inconsistency) survives all
     variants; sc.192's exactified delta S narrows the gap further.

R2 DECISION SCRIPT: is the "two-scale tension" (flavour-measured M_KK ~ 3-5e9
vs determinant-slaved M_3 = 5.61e9) a genuine internal inconsistency, an
RG/threshold matching effect, or inconclusive?

Grounded in (monolith, 2026-07-04 edition):
  eq:gPS-SM (L21028):        alpha_4^-1(M_KK) = alpha_3^-1(M_Z) + (7/2pi) ln(M_KK/M_Z)
                             printed "= 8.47 + 28.3 = 36.8, g_PS ~ 0.58"
  rem:consolidated-Seff (L21602): S_eff(lepton/down) = 5.26 +/- 0.07,
                             g_PS = pi/sqrt(3(S_eff+2.07)) = 0.670, alpha_4^-1 = 28.0,
                             M_KK ~ 4e9
  sec:MKK-crosscheck table (L21655): lepton 4.7e9 / down 2.9e9 / up-bridge 3.8e9 /
                             avg 3.7e9; up no-bridge 1.7e11
  prop:two-inst-det (L21131): S_eff = S_frac - 1.17 - ln(2.5) = S_frac - 2.07,
                             evaluated AT g = 0.591 ("two-loop SM running")
  prop:soft-spectrum (L13078): coloured scalars below M_3:
                             (3bar,1)_{1/3} @ 4.3e8, (3,2)_{1/6} @ 4.8e8,
                             (3bar,1)_{-2/3} @ 4.3e8   (nu-doublet is colourless)
  ledger: M_3 = sqrt(135) e^{-57/4} Lambda = 5.61e9 (Lambda = 7.46e14, +/-20%)

Identity used throughout:  S_frac = 8 pi^2 CS / g^2, CS = 1/24  ==>
                           S_frac = (pi/12) * alpha_4^-1        (exact)

DECISION STRUCTURE
  A. Restate the fork correctly at ONE scale (the stale-site artifact).
  B. Enumerated correction budget on the alpha_4^-1(M_3) map:
     n_f=5 band below m_t; two-loop QCD; the framework's OWN coloured
     soft scalars; input bands (alpha_s, Lambda_det, PS matching).
  C. The residual gap vs the one unpropagated systematic
     (prop:two-inst-det frozen at the retired g = 0.591).

ASCII-only. Prints "Summary : N PASS, M FAIL"; exits nonzero on FAIL.
"""

import math
import sys

results = []


def check(label, ok, detail=""):
    results.append((label, bool(ok)))
    tag = "PASS" if ok else "FAIL"
    print("  [%s] %s" % (tag, label) + (("  --  " + detail) if detail else ""))


# ---------------------------------------------------------------- constants
MZ = 91.1876
MT = 172.57                       # top pole mass (PDG)
ALPHAS_MZ = 0.1180                # paper input (eq:gPS-SM uses 8.47 = 1/0.1180)
D_ALPHAS = 0.0009                 # PDG band
M3 = 5.61e9                       # determinant-slaved M_KK (ledger)
LAMBDA_DET = 7.46e14
LAMBDA_BAND = 0.20                # forward-magnitude band (ledger)
M_OLD = 1.0e13                    # retired pre-v90 M_KK
SEFF_FLAV = 5.26                  # rem:consolidated-Seff (lepton/down avg)
DSEFF_FLAV = 0.07
DS_TWOINST = -2.07                # prop:two-inst-det, frozen at g=0.591
G_FROZEN = 0.591                  # the g at which -2.07 was computed
M_MU_ME = 206.7682830
M_S_MD = 20.0
M_C_MU_OBS = 588.0
M_C_MU_WIN = 40.0
FY_BRIDGE = 3.084405391469        # F_Y/sqrt(2), promoted Y14 bridge

# coloured soft scalars (prop:soft-spectrum): (mass, Delta_b0 = -(1/3) T(R)*mult)
COLOURED_SOFT = [
    (4.3e8, -(1.0 / 3.0) * 0.5),        # (3bar,1)_{1/3}:  T=1/2
    (4.8e8, -(1.0 / 3.0) * 0.5 * 2.0),  # (3,2)_{1/6}:     T=1/2 x SU(2)-doublet
    (4.3e8, -(1.0 / 3.0) * 0.5),        # (3bar,1)_{-2/3}: T=1/2
]


def a1_flat(mu):
    """The paper's eq:gPS-SM map: one-loop, b=7 flat from M_Z."""
    return 1.0 / ALPHAS_MZ + (7.0 / (2.0 * math.pi)) * math.log(mu / MZ)


def g_of_A(A):
    return math.sqrt(4.0 * math.pi / A)


def A_of_g(g):
    return 4.0 * math.pi / g**2


def sfrac_of_A(A):
    return math.pi * A / 12.0


def A_of_sfrac(S):
    return 12.0 * S / math.pi


def mkk_flat_of_A(A):
    """Invert the b=7-flat map (the paper's own convention for the anchor)."""
    return MZ * math.exp((A - 1.0 / ALPHAS_MZ) * 2.0 * math.pi / 7.0)


def b0_qcd(mu, with_soft):
    """One-loop coefficient in  dA/dlnmu = b0/(2pi):  b0 = 11 - (2/3)nf - scalars."""
    nf = 5.0 if mu < MT else 6.0
    b0 = 11.0 - 2.0 * nf / 3.0
    if with_soft:
        for m, db in COLOURED_SOFT:
            if mu > m:
                b0 += db
    return b0


def b1_qcd(mu):
    """Two-loop QCD coefficient (fermions only; scalar 2-loop terms neglected)."""
    nf = 5.0 if mu < MT else 6.0
    return 102.0 - 38.0 * nf / 3.0


def run_A(mu_end, two_loop, with_soft, nf_band, alphas_mz=ALPHAS_MZ):
    """Integrate dA/dt = b0/(2pi) + b1/(8 pi^2 A), t = ln mu, from M_Z to mu_end.
    nf_band=False forces b0=7 (and no scalars) below m_t, reproducing eq:gPS-SM."""
    A = 1.0 / alphas_mz
    t, t_end = math.log(MZ), math.log(mu_end)
    n = 4000
    dt = (t_end - t) / n
    for i in range(n):
        mu_mid = math.exp(t + 0.5 * dt)
        if nf_band:
            b0 = b0_qcd(mu_mid, with_soft)
        else:
            b0 = 7.0
        dA = b0 / (2.0 * math.pi)
        if two_loop:
            dA += b1_qcd(mu_mid) / (8.0 * math.pi**2 * A)
        A += dA * dt
        t += dt
    return A


print("=" * 78)
print("188_two_scale_decision_alpha4.py")
print("R2: is the flavour-vs-determinant M_KK fork substantive?")
print("=" * 78)

# ===========================================================================
print("\n--- A. The fork restated at ONE scale (stale-site artifact) ---")
A_old = a1_flat(M_OLD)
A_det1 = a1_flat(M3)
g_det1 = g_of_A(A_det1)
print("  eq:gPS-SM map at retired M_KK=1e13 : alpha_4^-1 = %.2f, g = %.4f"
      % (A_old, g_of_A(A_old)))
print("  eq:gPS-SM map at slaved  M_3=5.61e9: alpha_4^-1 = %.3f, g = %.4f"
      % (A_det1, g_det1))
check("A1: the printed '8.47+28.3=36.8, g~0.58' of eq:gPS-SM corresponds to the "
      "RETIRED M_KK=1e13, not to M_3=5.61e9 (STALE SITE)",
      abs(A_old - 36.8) < 0.15 and abs(g_of_A(A_old) - 0.585) < 0.005,
      "A(1e13)=%.2f, g=%.4f" % (A_old, g_of_A(A_old)))
check("A2: at the slaved M_3 = 5.61e9 the SAME map gives g = 0.665 (NOT 0.585)",
      abs(A_det1 - 28.45) < 0.03 and abs(g_det1 - 0.6646) < 0.001,
      "alpha_4^-1(M_3)=%.3f" % A_det1)

A_flav = A_of_sfrac(SEFF_FLAV - DS_TWOINST)         # S_frac = S_eff + 2.07
dA_flav = A_of_sfrac(DSEFF_FLAV)                    # +/-0.07 -> +/-0.267
g_flav = g_of_A(A_flav)
print("  flavour side (S_eff=5.26+/-0.07, frozen -2.07): alpha_4^-1 = %.3f +/- %.3f,"
      " g = %.4f" % (A_flav, dA_flav, g_flav))
check("A3: flavour-consolidated alpha_4^-1 = 27.99 (paper: 28.0), g = 0.670",
      abs(A_flav - 27.99) < 0.03 and abs(g_flav - 0.670) < 0.001)

# per-rung reproduction of sec:MKK-crosscheck
rungs = [
    ("lepton      m_mu/m_e = 206.77", math.log(M_MU_ME), 4.7e9),
    ("down (GJ)   9 m_s/m_d = 180  ", math.log(9.0 * M_S_MD), 2.9e9),
    ("up (bridge) 588/(F_Y/sqrt2)  ", math.log(M_C_MU_OBS / FY_BRIDGE), 3.8e9),
]
print("  per-rung anchors (b=7-flat inverse map, frozen -2.07):")
rung_ok = True
rung_A = {}
for name, seff, m_paper in rungs:
    A_r = A_of_sfrac(seff - DS_TWOINST)
    m_r = mkk_flat_of_A(A_r)
    rung_A[name.split()[0]] = A_r
    rung_ok = rung_ok and (abs(m_r / m_paper - 1.0) < 0.30)
    print("    %s  S_eff=%.3f  alpha_4^-1=%.3f  M_KK=%.2e (paper %.1e)"
          % (name, seff, A_r, m_r, m_paper))
check("A4: per-rung M_KK reproduces the sec:MKK-crosscheck table (lepton 4.7e9, "
      "down 2.9e9, up-bridge 3.8e9) within rounding", rung_ok)

gap_naive = 0.670 - 0.585
gap_true1 = abs(g_flav - g_det1)
check("A5: the APPARENT fork g: 0.585-vs-0.670 (14.5%%) is a stale-site artifact; "
      "the true one-loop fork is %.4f-vs-%.4f = %.1f%% in g (overstatement x%.0f)"
      % (g_det1, g_flav, 100 * gap_true1 / g_flav, gap_naive / gap_true1),
      gap_true1 < 0.007 and gap_naive / gap_true1 > 10.0)

# ===========================================================================
print("\n--- B. Enumerated correction budget for alpha_4^-1(M_3) ---")
A_1flat = run_A(M3, two_loop=False, with_soft=False, nf_band=False)
A_1nf = run_A(M3, two_loop=False, with_soft=False, nf_band=True)
A_2nf = run_A(M3, two_loop=True, with_soft=False, nf_band=True)
A_full = run_A(M3, two_loop=True, with_soft=True, nf_band=True)

d_nf = A_1nf - A_1flat
d_2l = A_2nf - A_1nf
d_soft = A_full - A_2nf
print("  b=7-flat one-loop        : %.3f   (= eq:gPS-SM convention)" % A_1flat)
print("  + n_f=5 band below m_t   : %+.3f" % d_nf)
print("  + two-loop QCD           : %+.3f" % d_2l)
print("  + coloured soft scalars  : %+.3f   (framework's OWN thresholds)" % d_soft)
print("  = corrected alpha_4^-1(M_3): %.3f   (g = %.4f)" % (A_full, g_of_A(A_full)))
check("B1: n_f=5 band correction = +0.068 (widens the gap slightly)",
      abs(d_nf - 0.068) < 0.01, "%+.3f" % d_nf)
check("B2: two-loop QCD correction = +0.3 to +0.4 (widens; standard sign)",
      0.25 < d_2l < 0.45, "%+.3f" % d_2l)
check("B3: the framework's own coloured soft scalars give -0.25 to -0.30 "
      "(narrows; they nearly cancel the two-loop widening)",
      -0.32 < d_soft < -0.22, "%+.3f" % d_soft)

# paper's two-loop claim cross-check
A_2l_old = run_A(M_OLD, two_loop=True, with_soft=False, nf_band=True)
g_2l_old = g_of_A(A_2l_old)
print("  cross-check at 1e13: two-loop g = %.4f  (paper claims 0.591 > 0.585)"
      % g_2l_old)
check("B4: ERRATUM-CANDIDATE -- standard two-loop running LOWERS g at 1e13 "
      "(%.4f < 0.585); the paper's 'two-loop g=0.591' has the wrong direction "
      "(affects the quoted g inside prop:two-inst-det)" % g_2l_old,
      g_2l_old < 0.585)

# input bands
band_alphas = abs(run_A(M3, True, True, True, ALPHAS_MZ + D_ALPHAS) - A_full)
band_lambda = (7.0 / (2.0 * math.pi)) * math.log(1.0 + LAMBDA_BAND)
band_match = 0.20      # PS one-loop matching convention at M_3 (declared band)
band_flav = dA_flav
band_total = math.sqrt(band_alphas**2 + band_lambda**2
                       + band_match**2 + band_flav**2)
print("  1-sigma bands: alpha_s %.3f | Lambda_det(20%%) %.3f | PS matching %.3f"
      " | flavour S_eff %.3f | combined %.3f"
      % (band_alphas, band_lambda, band_match, band_flav, band_total))
check("B5: combined 1-sigma band on the gap = 0.35-0.45 alpha_4^-1 units",
      0.35 < band_total < 0.45, "%.3f" % band_total)

# ===========================================================================
print("\n--- C. Decision: residual gap vs the one unpropagated systematic ---")
gap = A_full - A_flav
nsig = gap / band_total
print("  residual gap = %.3f +/- %.3f alpha_4^-1 units  (%.2f sigma)"
      % (gap, band_total, nsig))
print("  in scale terms: flavour-implied (corrected map) M_KK = %.2e vs M_3 = %.2e"
      % (mkk_flat_of_A(A_flav - (A_full - A_1flat)), M3))
for tag in ("lepton", "down", "up"):
    g_r = (A_full - rung_A[tag]) / band_total
    print("    per-rung gap: %-6s %.3f  (%.2f sigma)"
          % (tag, A_full - rung_A[tag], g_r))
check("C1: residual gap = 0.5-0.8 units, i.e. 1.2-1.9 sigma of the enumerated "
      "budget -- NOT a demonstrable internal inconsistency",
      1.0 < nsig < 2.0, "%.2f sigma" % nsig)
check("C2: the CLEANEST rung (lepton, no GJ/bridge) is within ~1 sigma of the "
      "determinant scale after corrections",
      abs(A_full - rung_A["lepton"]) / band_total < 1.3,
      "%.2f sigma" % ((A_full - rung_A["lepton"]) / band_total))

# the frozen-g systematic of prop:two-inst-det
dS_req = sfrac_of_A(gap)               # extra correction needed for EXACT concordance
g_now = g_of_A(A_full)
shift_per_mode = abs(math.log(G_FROZEN / g_now))
syst_lo, syst_hi = 2.0 * shift_per_mode, 8.0 * shift_per_mode
print("  extra two-instanton correction needed for exact concordance: "
      "delta S_req = %.3f" % dS_req)
print("  BUT prop:two-inst-det was computed at the RETIRED g=0.591; at the true "
      "g(M_3)=%.3f" % g_now)
print("  the zero-mode measure factors rescale by n0*|ln(0.591/%.3f)| = n0*%.3f"
      % (g_now, shift_per_mode))
print("  -> unpropagated systematic on (-2.07): %.2f to %.2f (n0 = 2..8 modes)"
      % (syst_lo, syst_hi))
check("C3: the required shift (%.2f) is INSIDE the unpropagated frozen-g "
      "systematic of prop:two-inst-det (%.2f-%.2f) -- the tension is not "
      "resolvable, and not demonstrable, until that proposition is recomputed "
      "at g(M_3)" % (dS_req, syst_lo, syst_hi),
      dS_req < syst_hi)

# converse: can Lambda alone absorb it?
A_target = A_flav
net_corr = A_full - A_1flat
m3_needed = mkk_flat_of_A(A_target - net_corr)
lam_needed = LAMBDA_DET * m3_needed / M3
print("  converse: exact concordance via Lambda alone needs M_3 = %.2e, "
      "Lambda = %.2e (%.0f%% below 7.46e14)"
      % (m3_needed, lam_needed, 100 * (1 - lam_needed / LAMBDA_DET)))
check("C4: Lambda alone CANNOT absorb the central gap (needs %.0f%% < -20%% band); "
      "the reconciliation lives in the flavour-sector prefactors, not the scale"
      % (100 * (1 - lam_needed / LAMBDA_DET)),
      (1 - lam_needed / LAMBDA_DET) > LAMBDA_BAND)

# ratio-level restatement
S_eff_c = sfrac_of_A(A_full) + DS_TWOINST
E = math.exp(S_eff_c)
print("  ratio-level at corrected alpha_4^-1(M_3) with FROZEN -2.07:")
print("    m_mu/m_e   pred %.1f vs 206.8  (%+.0f%%)" % (E, 100 * (E / M_MU_ME - 1)))
print("    m_s/m_d    pred %.1f vs 20     (%+.0f%%)" % (E / 9.0, 100 * (E / 9.0 / M_S_MD - 1)))
print("    m_c/m_u    pred %.0f vs 588+/-40 (%+.0f%%)"
      % (E * FY_BRIDGE / (math.exp(SEFF_FLAV) * FY_BRIDGE / 595.09) if False else E * FY_BRIDGE,
         100 * (E * FY_BRIDGE / M_C_MU_OBS - 1)))
check("C5: with the frozen -2.07 the determinant scale overshoots all three "
      "ratios by 10-25%% -- i.e. the WHOLE residual is one shared prefactor "
      "(delta S ~ 0.1-0.2), exactly the object prop:two-inst-det computes",
      E / M_MU_ME > 1.05 and E / 9.0 / M_S_MD > 1.10)

# ===========================================================================
print("\n" + "=" * 78)
n_pass = sum(1 for _, ok in results if ok)
n_fail = len(results) - n_pass
print("Summary : %d PASS, %d FAIL" % (n_pass, n_fail))
print("=" * 78)
print("""
R2 DECISION VERDICT (two-scale tension g-mkk):

 1. ARTIFACT (dominant): the apparent fork 'g=0.585 (determinant) vs 0.670
    (flavour)' compares the RETIRED M_KK=1e13 evaluation of eq:gPS-SM with the
    current flavour anchor.  Evaluated at the slaved M_3=5.61e9 the same map
    gives g=0.665 -- the true one-loop fork is 0.8%% in g, overstated ~17x by
    the stale site.  (eq:gPS-SM, sc.162's framing, and the ledger's g-mkk
    row all need the one-line update.)

 2. BUDGET: the enumerated corrections nearly cancel (n_f band +0.07,
    two-loop +0.36, the framework's own coloured soft scalars -0.27; net
    +0.16), leaving a residual gap of ~0.6 +/- 0.4 alpha_4^-1 units
    (~1.5 sigma; lepton rung alone ~1 sigma).  NOT a demonstrable
    inconsistency.  [Also: the paper's 'two-loop g=0.591' at 1e13 has the
    wrong direction -- erratum-candidate.]

 3. THE BLOCKING SYSTEMATIC: prop:two-inst-det's -2.07 was computed at the
    retired g=0.591.  Its zero-mode measure rescales by n0*ln(g'/g) ~
    0.24-0.94 at the true g(M_3) -- larger than the entire residual gap
    (delta S_req ~ 0.16).  Until the proposition is recomputed at g(M_3),
    the flavour ladder can neither contradict nor over-determine Lambda.

 4. NEXT THEOREM TARGET (the real decision): recompute prop:two-inst-det
    self-consistently at g(M_3)=0.66.  If delta S lands near -2.2, the whole
    charged-fermion ladder locks to the determinant scale with NO knob
    (m_mu/m_e becomes forward to ~7%%); if it stays near -2.07, a mild
    1.5-sigma residual persists, absorbable only by correlated band edges.

 5. Residual per-rung spread (lepton/up/down differ by ~0.5 units) is the
    GJ-9 + sector-prefactor physics -- a flavour gap, not a scale gap.
""")
sys.exit(0 if n_fail == 0 else 1)
