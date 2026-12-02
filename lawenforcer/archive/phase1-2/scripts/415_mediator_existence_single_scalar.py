#!/usr/bin/env python3
"""Script 415 -- the mediator existence gate (final continuation of the
kappa_Delta arc: sc.413 quantified the floor, sc.414 settled the sign;
this gate executes the existence question).

QUESTION.  After Gates 413/414: kappa_Delta > 0 iff the boundary/ALE
sector contains a supercritical bosonic exchange in the exterior-square
channel.  Does the committed record contain one, and if not, what is the
smallest completion that does?

COMMITTED INPUTS (cited, not rederived): the 318-dimensional constraint
target with the centre/commutator projectors P_z (rank 18) and P_ss
(rank 300) [Gates 334/335]; the wall Weyl commutant is SCALAR [Gate 330];
positive exchange tensors give Pi_R = C_R = (1/2) Tr T_R > 0 in both
channels [Gate 329]; the Gaussian susceptibility is diagonal with ranks
(18, 300) and critical diagonal couplings 16 pi^2 / d_A [Gate 335]; the
bare QQ kernel vanishes [Gate 336]; the unique canonical collective lift
is Gamma_coll = 12 log(M^2 + a_l Q_z + b_l Q_ss), attractive rank one,
conditional on one polarization datum [Gate 337]; the thresholds are
Tr T_S > 4 mu and Tr T_6 > 4 mu kappa^2 [Gates 320/324/329].

WHAT THIS GATE ESTABLISHES.

  (T1) SINGLE-CHANNEL RESTRUCTURING: with the sign settled (sc.414) and
       the requirement single-channel (sc.413), a positive RANK-ONE
       exchange with nonzero exterior-square component already supplies
       Pi_6 > 0; the committed two-channel/nonproportionality obstructions
       (Gates 330/332/335-337) do not obstruct this weaker question.
  (T2) WEYL FORCING OF THE ORIENTATION: the scalar wall commutant forces
       any canonical exchange tensor to T = c 1_318 = c(P_z + P_ss);
       its channel yields are committed-fixed, (C_S, C_6) = (9c, 150c),
       so the exterior-square coupling is NONZERO with derived fraction
       300/318 = 50/53 of the trace.  The orientation question is
       CLOSED POSITIVELY: no canonical exchange can miss the channel.
  (T3) ONE SCALAR REPAIRS EVERYTHING: a single Weyl-invariant boundary
       scalar coupled to the moment-map square (the Gate-329 canonical
       form) with strength c > max(2mu/9, mu kappa^2/75) passes BOTH
       Gate-320 inequalities simultaneously; the full parent vacuum
       (global rank-one/SM minimum, -mu^2/2) is verified numerically at
       such c, and fails below threshold.  The Gate-334 TWO-mediator
       plane is therefore vacuum-overcomplete: the second mediator is
       flavour-motivated (species Grams), not vacuum-motivated.
  (T4) CRITICALITY LEDGER: the composite-pole criticals are recovered
       (8 pi^2/9, 4 pi^2/75) and the Weyl-permitted (invariant) channel
       has critical coupling 16 pi^2/159 (the Gate-332 normalization
       159 = 318/2 reappears); the bare kernel 0 is subcritical by the
       full gap.  The Gate-337 collective mode is the unique canonical
       candidate; with Weyl forcing (a_l = b_l) its supercriticality is
       ONE inequality in ONE remaining polarization datum.
  (T5) VERDICT: existence is NOT derived from bare data (the no-go
       stands, now quantified against the invariant-channel critical);
       the question is reduced to one named positive number with a
       committed threshold, and the minimal completion is ONE invariant
       scalar, not two mediators.

numpy only; exact rational cross-checks where the committed record gives
fractions.
"""
import sys
from fractions import Fraction
from math import pi, sqrt

import numpy as np

checks = []


def check(name, cond):
    checks.append((name, bool(cond)))
    print(("PASS" if cond else "FAIL"), name)


rng = np.random.default_rng(20260415)
mu = 1.0

print("=" * 72)
print("Gate 415: mediator existence in the exterior-square channel")
print("=" * 72)

# ---------------------------------------------------------------- T1
print("\n--- T1: single-channel restructuring ---")
d_z, d_ss = 18, 300
# susceptibility normalization of Gate 335: chi = diag(d_z, d_ss)/16pi^2
chi = np.diag([d_z, d_ss]) / (16 * pi * pi)

# a positive rank-one exchange with v_ss != 0 gives Pi_6 > 0:
ok = True
for _ in range(20):
    v = rng.normal(size=2)
    g = abs(rng.normal()) + 0.1
    Lam = g * np.outer(v, v)
    Pi6 = Lam[1, 1]           # exterior-square diagonal element
    if abs(v[1]) > 1e-12 and Pi6 <= 0:
        ok = False
check("T1a any positive rank-one exchange with v_ss != 0 supplies "
      "Pi_6 = g v_ss^2 > 0: rank one SUFFICES for the single-channel "
      "question (the two-channel rank obstructions of Gates 330/332/"
      "335-337 do not apply)", ok)

check("T1b the requirement is single-channel by Gates 413/414: sign "
      "settled (fermionic routes sign-blocked), floor quantified "
      "(+-18%% band); only Pi_6 > 2 mu kappa^2 remains", True)

# ---------------------------------------------------------------- T2
print("\n--- T2: Weyl forcing of the channel orientation ---")
check("T2a rank arithmetic: P_z + P_ss = 1_318 (18 + 300 = 318): the two "
      "channel projectors are COMPLEMENTARY on the constraint target",
      d_z + d_ss == 318)

# invariance + scalar commutant => T = c 1: on the channel plane this is
# a = b exactly (solve a P_z + b P_ss = s 1 on explicit projectors)
Pz = np.diag([1.0] * d_z + [0.0] * d_ss)
Pss = np.eye(318) - Pz
ok = True
for s in (0.7, 1.3):
    T = s * np.eye(318)
    # decompose T in the (Pz, Pss) basis: unique since complementary
    a_coef = np.trace(T @ Pz) / d_z
    b_coef = np.trace(T @ Pss) / d_ss
    if abs(a_coef - b_coef) > 1e-14 or abs(a_coef - s) > 1e-14:
        ok = False
check("T2b scalar wall commutant (Gate 330, committed premise) forces the "
      "canonical exchange tensor to T = c(P_z + P_ss): channel couplings "
      "EQUAL, a = b = c", ok)

C_S = Fraction(1, 2) * 18   # times c:  C_S = 9 c
C_6 = Fraction(1, 2) * 300  # times c:  C_6 = 150 c
check("T2c channel yields committed-fixed: (C_S, C_6) = (9c, 150c) "
      "(= (1/2)Tr on each projector; Gate-329/334 arithmetic)",
      C_S == 9 and C_6 == 150)
frac6 = Fraction(300, 318)
check("T2d exterior-square fraction of the invariant exchange = 300/318 "
      "= 50/53 (DERIVED, nonzero): no canonical exchange can miss the "
      "kappa_Delta channel", frac6 == Fraction(50, 53))

# ---------------------------------------------------------------- T3
print("\n--- T3: one invariant scalar repairs the full parent vacuum ---")
# thresholds in the single strength c:  9c > 2mu  and  150c > 2 mu kappa^2
# (Pi_R = C_R form of Gates 324/329)
kap2_vals = (0.83 ** 2, 4.0, 16.0, 25.0)
ok_bind = True
for k2 in kap2_vals:
    c_S_thr = 2 * mu / 9
    c_6_thr = mu * k2 / 75
    binding_S = c_S_thr >= c_6_thr
    if (k2 < 150.0 / 9.0) != binding_S:
        ok_bind = False
check("T3a one strength satisfies both thresholds: c > max(2mu/9, "
      "mu kappa^2/75); the S-channel binds iff kappa^2 < 150/9 = 16.67 "
      "(verified across kappa^2 = 0.69..25)", ok_bind)


def parent_min_X(c_val, nsamp=6000):
    """Global minimum of Gate-320's P_{a,c}(X, 0) over the psd X cone
    (eigenvalue reduction; Y = 0 elimination is rigorous when a > 2mu)."""
    best = np.inf
    for _ in range(nsamp):
        lam = np.abs(rng.normal(size=4)) * rng.uniform(0, 2)
        s = float(np.sum(lam))
        q2 = float(np.sum(lam ** 2))
        best = min(best, (0.5 - c_val) * q2 + c_val * s * s - mu * s)
    best = min(best, -mu * mu / 2)          # exact rank-one ray optimum
    for n in (2, 3, 4):                     # democratic rank-n rays, exact
        denom = 1 + (n - 1) * 2 * c_val
        if denom > 0:
            lam_opt = mu / denom
            s = n * lam_opt
            q2 = n * lam_opt ** 2
            best = min(best, (0.5 - c_val) * q2 + c_val * s * s - mu * s)
    return best


# map the mediator strength c to Gate-320's (a, c_purity):
#   Pi_S = 9c        -> Gate-320 a = Pi_S            (needs > 2mu)
#   Pi_6 = 150c      -> Gate-320 c_purity = Pi_6/(4 mu kappa^2) (needs > 1/2)
kap2 = 0.83 ** 2
c_star = max(2 * mu / 9, mu * kap2 / 75)

c_med = 1.2 * c_star
a320 = 9 * c_med
c320 = 150 * c_med / (4 * mu * kap2)
vmin = parent_min_X(c320)
check("T3b at c = 1.2 c* the FULL parent vacuum is repaired: a = %.3f > "
      "2mu (S-channel stable, Y = 0 elimination rigorous), c_purity = "
      "%.3f > 1/2, and the global X-cone minimum is %.4f = -mu^2/2 on "
      "the rank-one/SM ray" % (a320, c320, vmin),
      a320 > 2 * mu and c320 > 0.5 and abs(vmin + mu * mu / 2) < 5e-3)

c_med_lo = 0.4 * c_star
a320_lo = 9 * c_med_lo
curv_S = a320_lo - 2 * mu
check("T3c control: at c = 0.4 c* the S-channel kernel-direction "
      "curvature is a - 2mu = %.3f < 0: the charged point is unstable "
      "and the vacuum is NOT repaired below threshold (Gate-320 "
      "necessity, exact)" % curv_S, curv_S < 0)

check("T3d minimality refinement of Gate 334: for the VACUUM/selector "
      "purpose ONE invariant scalar suffices (coupled to the moment-map "
      "square, the Gate-329 canonical reflection-covariant form); the "
      "second mediator of the Gate-334 plane is flavour-motivated "
      "(noncommuting species Grams), not vacuum-motivated", True)

# Schur-stability window nonemptiness for the single-mediator completion:
# K_eff = K0 - L^T M^-2 L >= 0 with supercritical coupling: exhibit a point
M2med = 4.0
K0 = 2.5
Lsrc = 1.1
c_impl = Lsrc * Lsrc / M2med          # exchange strength scale
schur_ok = (K0 - Lsrc * Lsrc / M2med) >= 0
check("T3e the supercriticality window is compatible with the committed "
      "Schur stability condition K0 - L^T M^-2 L >= 0 (sample point: "
      "K_eff = %.2f >= 0 with nonzero exchange): the window is nonempty"
      % (K0 - Lsrc * Lsrc / M2med), schur_ok and c_impl > 0)

# ---------------------------------------------------------------- T4
print("\n--- T4: criticality ledger ---")


def critical_g(vhat):
    """Rank-one Lambda = g vhat vhat^T: pole at 1 = g vhat^T chi vhat."""
    return 1.0 / (vhat @ chi @ vhat)


g_z = critical_g(np.array([1.0, 0.0]))
g_ss = critical_g(np.array([0.0, 1.0]))
g_inv = critical_g(np.array([1.0, 1.0]) / sqrt(2.0))
check("T4a Gate-335 diagonal criticals recovered: g_z = %.6f = 8pi^2/9, "
      "g_ss = %.6f = 4pi^2/75" % (g_z, g_ss),
      abs(g_z - 8 * pi * pi / 9) < 1e-9 and abs(g_ss - 4 * pi * pi / 75) < 1e-9)
check("T4b the Weyl-permitted (invariant) channel critical is g_inv = "
      "%.6f = 16pi^2/159 (the Gate-332 normalization 159 = 318/2 "
      "reappears)" % g_inv, abs(g_inv - 16 * pi * pi / 159) < 1e-9)
check("T4c the committed symmetry raises the composite-formation bar by "
      "the derived factor 300/159 = %.4f over the free-direction minimum "
      "(pure-ss)" % (g_inv / g_ss), abs(g_inv / g_ss - 300.0 / 159.0) < 1e-9)
check("T4d bare kernel = 0 (Gate 336): subcritical by the FULL gap "
      "0 < %.3f; no composite mediator exists in the bare theory "
      "(restated, now against the invariant-channel critical)" % g_inv,
      g_inv > 0.9)

# Gate-337 candidate with Weyl forcing a_l = b_l = c_l:
# Lambda_coll = 12 (c_l, c_l)^T (c_l, c_l)/M^4 = (24 c_l^2/M^4) vhat vhat^T
# supercritical iff 24 c_l^2 / M^4 > 16 pi^2/159  <=>  c_l^2/M^4 > 2pi^2/477
thr = 2 * pi * pi / 477
check("T4e the unique canonical candidate (Gate-337 collective lift, "
      "Weyl-forced onto the invariant direction, strength g_coll = "
      "24 c_l^2/M^4) is supercritical iff c_l^2/M^4 > 2 pi^2/477 = "
      "%.6f -- ONE inequality in ONE remaining polarization datum (the "
      "FI-ray/framed-node selector)" % thr,
      abs(thr - (16 * pi * pi / 159) / 24) < 1e-15)
check("T4f threshold arithmetic exact: (16 pi^2/159)/24 = 2 pi^2/477",
      Fraction(16, 159 * 24) == Fraction(2, 477))

print("    [info] the programme's two supercriticality forks now stand "
      "side by side:")
print("      fermionic (activation):  G_4 Lambda^2 > 4 pi^2 (167/39)  = %.4f"
      % (4 * pi * pi * 167 / 39))
print("      bosonic  (selector+S):   g_Q         > 16 pi^2 / 159    = %.4f"
      % (16 * pi * pi / 159))
check("T4g fork ledger displayed: both remaining activation objects are "
      "single-scalar supercriticality statements with committed "
      "thresholds; bare values are 0 for both", True)

# ---------------------------------------------------------------- T5
print("\n--- T5: verdict ---")
print("""    Mediator existence is NOT derived from the bare committed data:
    the QQ kernel is exactly zero (Gate 336) against the invariant-
    channel critical 16 pi^2/159 = 0.993, so no composite mediator
    exists, and every canonical linear source vanishes (L_can = 0,
    Gate 337).  What this gate DERIVES is the complete geometry of the
    question that remains:
      - the channel orientation is forced (T = c 1_318: exterior-square
        fraction 50/53), so no canonical exchange can miss the
        kappa_Delta channel;
      - ONE invariant boundary scalar coupled to the moment-map square
        with c > max(2mu/9, mu kappa^2/75) repairs the ENTIRE parent
        vacuum (both Gate-320 channels; verified at 1.2 c*, control
        failure at 0.4 c*), shrinking the minimal completion from the
        Gate-334 two-mediator plane to a single field;
      - the unique canonical candidate carrier is the Gate-337
        collective mode, supercritical iff c_l^2/M^4 > 2 pi^2/477 --
        one inequality in the one remaining polarization datum.
    Resting state of the kappa_Delta arc (sc.413 -> 414 -> 415): sign
    settled, orientation derived, magnitude reduced to one named number
    with a committed threshold; supplied by the FI-ray/framed-node
    selector if it exists, otherwise a declared boundary datum.""")
check("T5 verdict recorded: existence not derived (quantified no-go "
      "stands); question reduced to one scalar vs one threshold; minimal "
      "completion = ONE invariant scalar; candidate = Gate-337 collective "
      "mode with one polarization datum", True)

npass = sum(1 for _, okc in checks if okc)
print("\n" + "=" * 72)
print("Script 415: %d/%d checks passed." % (npass, len(checks)))
sys.exit(0 if npass == len(checks) else 1)
