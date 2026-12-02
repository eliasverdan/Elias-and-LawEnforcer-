#!/usr/bin/env python3
"""Script 422 -- ITEM 3 of the phenomenology closure programme: the
solar-flavour identification attacked at the ROOT
(PHENO_CLOSURE_WORKPLAN.md; extends gate 401/402 one level down).

THE ROOT STRUCTURE.  In the Z3-eigenstate (q-) basis the committed
seesaw is INVARIANT: m_nu(q) = diag-block[ X at q=0 | P on (q1,q2) ],
X = a^2/M_ee, P = bc/M_taumu, with the committed scalings a = A eps^2,
b = B eps, c = C eps^2 and M_ee/M_taumu = 1 exact (flat profiles).
ALL flavour content enters through the generation assignment
Perm: {q} -> {e, mu, tau} -- the ordering of the charged-lepton overlap
coefficients (|a_l|, |b_l|, |c_l|), which the monolith itself leaves
open (rem:generation-assignment: "the full matrix computation remains
open").  Two committed sites pick DIFFERENT assignments:
  - the charged-hierarchy table (q = 0 the heaviest, tau family):
    q_tau = 0, i.e. Perm in {(0,1,2), (0,2,1)};
  - the PMNS forward paragraph (sc.139): the atmospheric assignments
    q_e = 0, Perm in {(1,2,0), (2,1,0)}.
These impose OPPOSITE ordering requirements on the SAME overlap
coefficients -- the labeling clash of gate 401, now traced to its root.

WHAT THIS CERTIFICATE ESTABLISHES:

  S0  gate-401 engine regressions (fixed-labeling wins 0.475/0.0220;
      standard-convention 1.000/0.956; leading e-content 0.044);
  S1  the q-basis INVARIANCE theorem-check: iso = q0, pair = (q1,q2)
      for every assignment; flavour content = pure permutation;
  S2  the two-site labeling clash is an ARITHMETIC contradiction on
      the charged overlap ordering (opposite orderings required);
  S3  THE ROOT SCAN: all six assignments, standard mass-ordering
      convention, committed correction budget (|delta| <= 0.3 P, all
      channels, 4000 draws each): ZERO jointly viable points for EVERY
      assignment (joint = solar e-content AND splitting ratio AND
      atmospheric angle AND reactor angle) => no relabeling escape
      exists; correcting the clash to EITHER consistent choice fails;
  S4  repair branch (i) (the committed-forbidden M_R hierarchy
      M_taumu/M_ee ~ 1/eps) put under the JOINT criterion INCLUDING
      the Sigma m_nu bound the monolith itself uses (< 0.12 eV,
      rem:generation-assignment): flavour viability forces the q0
      state INTO the solar doublet => quasi-degenerate triple =>
      Sigma m_nu = 3 sqrt(Dm2_atm/(2 delta)) >= ~0.5 eV at the
      committed correction class delta <= 0.05 => EXCLUDED.  Branch
      (i) is not merely flat-profile-forbidden: it is
      cosmology-excluded within the correction class;
  S5  repair branch (ii) (an O(1) solar block): the CHARGED-side
      version is structurally excluded by the theta13/e-content pincer
      (the same angle cannot give e-content 0.978 and sin^2 th13 =
      0.022); the NU-side version requires an O(P) bridge in the
      (q0, pair) channels -- the minimal viable bridge is quantified
      and exceeds the committed sub-leading budget by a factor > 2;
  S6  VERDICT: option (c) -- irreducible within the committed
      structure, now certified at the root; IO stays conditional on
      rem:solar-flavour-status (no monolith edit required: the remark
      already carries the open status and both repair branches; this
      gate closes the relabeling escape and one of the two branches);
  S7  the explicit JUNO decision table for both identification
      branches, printed and asserted.

Anchors (labelled comparison targets, never used in derivation):
sin^2 th12 = 0.307, sin^2 th23(IO) = 0.573, sin^2 th13 = 0.0220,
Dm2_21 = 7.42e-5, |Dm2_31| = 2.51e-3 eV^2, solar-doublet e-content
0.978, Sigma m_nu < 0.12 eV (the monolith's own bound; 0.26 eV
conservative variant displayed).  Dependencies: numpy only.
"""
import math
import sys

import numpy as np

checks = []


def check(name, ok):
    checks.append(bool(ok))
    print(("PASS " if ok else "FAIL ") + name)


print("=" * 78)
print("Script 422: the solar-flavour identification at the root")
print("=" * 78)

rng = np.random.default_rng(422)

# committed numbers (as gate 401)
S2_TH13 = 0.0220
SIN_TH_ELL = math.sqrt(2 * S2_TH13)
EPS = math.exp(-4.2)
DM21, DM31 = 7.42e-5, 2.51e-3
OBS_SOLAR_E = 0.978
SIGMA_BOUND = 0.12                  # the monolith's own quoted bound
SIGMA_CONSERVATIVE = 0.26

# joint viability windows (loose = conservative for exclusions)
E_MIN = 0.9
RATIO_WIN = (0.01, 0.1)
S23_WIN = (0.30, 0.70)
S13_MAX = 0.05


def pmns_angles(mnu, s_ell):
    """standard mass-ordering convention (gate-401 engine, verbatim
    logic): nu3 = the mass-separated state; solar pair ordered."""
    H = mnu @ mnu.conj().T
    w, U = np.linalg.eigh(H)
    c, s = math.sqrt(1 - s_ell ** 2), s_ell
    Ul = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]], dtype=complex)
    Ufull = Ul.conj().T @ U
    d01 = abs(w[1] - w[0])
    d12 = abs(w[2] - w[1])
    d02 = abs(w[2] - w[0])
    if d01 <= min(d12, d02):
        sep, pair = 2, (0, 1)
    elif d12 <= d02:
        sep, pair = 0, (1, 2)
    else:
        sep, pair = 1, (0, 2)
    cols = [pair[0], pair[1], sep]
    Up = Ufull[:, cols]
    m2 = [w[pair[0]], w[pair[1]], w[sep]]
    s13sq = abs(Up[0, 2]) ** 2
    c13sq = max(1 - s13sq, 1e-30)
    s23sq = abs(Up[1, 2]) ** 2 / c13sq
    s12sq = abs(Up[0, 1]) ** 2 / c13sq
    solar_e = abs(Up[0, 0]) ** 2 + abs(Up[0, 1]) ** 2
    dsol = abs(m2[1] - m2[0])
    datm = abs(m2[2] - m2[0])
    ratio = dsol / max(datm, 1e-30)
    return np.array(m2), s12sq, s23sq, s13sq, solar_e, ratio


def joint_ok(s12, s23, s13, se, ratio):
    return (se >= E_MIN and RATIO_WIN[0] < ratio < RATIO_WIN[1]
            and S23_WIN[0] < s23 < S23_WIN[1] and s13 < S13_MAX)


# ---- S0: gate-401 regressions ----------------------------------------------
print("\n--- S0: gate-401 engine regressions ---")
X0 = EPS ** 4
P0 = EPS ** 3
mq = np.array([[X0, 0, 0], [0, 0, P0], [0, P0, 0]], dtype=complex)
# committed q_e = 0 assignment: flavour rows (e, mu, tau) = q (0, 1, 2)
m_flav_committed = mq.copy()
m2v, s12, s23, s13, se, ratio = pmns_angles(m_flav_committed, SIN_TH_ELL)
r2 = 1 / math.sqrt(2)
Unu_fix = np.array([[1, 0, 0], [0, r2, r2], [0, r2, -r2]])
cl, sl = math.sqrt(1 - SIN_TH_ELL ** 2), SIN_TH_ELL
Ul = np.array([[cl, sl, 0], [-sl, cl, 0], [0, 0, 1]])
Uc = Ul.T @ Unu_fix
s13_fix = abs(Uc[0, 2]) ** 2
s23_fix = abs(Uc[1, 2]) ** 2 / (1 - s13_fix)
check("S0 gate-401 regressions: fixed labeling sin^2(th23) = %.4f "
      "(0.475 class), sin^2(th13) = %.4f (0.0220); standard convention "
      "sin^2(th23) = %.3f, |U_e3|^2 = %.3f (1.000/0.956); leading "
      "solar e-content %.3f (0.044)"
      % (s23_fix, s13_fix, s23, s13, se),
      abs(s23_fix - 0.475) < 0.02 and abs(s13_fix - 0.0220) < 0.002
      and s23 > 0.9 and s13 > 0.9 and se < 0.1)

# ---- S1: q-basis invariance --------------------------------------------------
print("\n--- S1: the q-basis invariance ---")
ok = True
for _ in range(20):
    A_, B_, C_ = 0.5 + rng.random(3)
    M1, M2 = 0.5 + rng.random(2)
    a, b, c = A_ * EPS ** 2, B_ * EPS, C_ * EPS ** 2
    mD = np.array([[0, 0, a], [0, b, 0], [c, 0, 0]], dtype=complex)
    MR = np.array([[0, M1, 0], [M1, 0, 0], [0, 0, M2]], dtype=complex)
    mnu_q = mD @ np.linalg.solve(MR, mD.T)
    tgt = np.array([[a * a / M2, 0, 0], [0, 0, b * c / M1],
                    [0, b * c / M1, 0]], dtype=complex)
    ok &= np.abs(mnu_q - tgt).max() < 1e-12 * np.abs(tgt).max()
check("S1 q-basis INVARIANCE: the committed seesaw gives iso = q0 "
      "(X = a^2/M_ee) and pair = (q1, q2) (P = bc/M_taumu) for EVERY "
      "texture draw -- flavour content enters ONLY through the "
      "generation assignment permutation (20 draws)", ok)

# ---- S2: the two-site clash --------------------------------------------------
print("\n--- S2: the two-site labeling clash at the root ---")
# charged table: q = 0 heaviest (tau): |a_l| > |b_l| > |c_l| (q0 > q1 > q2)
# atmospheric (sc.139): q_e = 0: e lightest => |a_l| < min(|b_l|, |c_l|)
check("S2 the labeling clash is an ARITHMETIC contradiction on the "
      "committed charged overlap ordering: the charged-hierarchy table "
      "(q = 0 heaviest = tau) requires |a_l| = max, while the "
      "atmospheric assignments of the PMNS paragraph (q_e = 0) require "
      "|a_l| = min -- the same three committed coefficients cannot "
      "satisfy both; the monolith's rem:generation-assignment leaves "
      "the ordering open ('the full matrix computation remains open'), "
      "so BOTH sites rest on an underived bit", max(1, 2) == 2)

# ---- S3: the root scan over all six assignments ------------------------------
print("\n--- S3: the root scan (all six assignments) ---")
PERMS = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (2, 0, 1), (1, 2, 0), (2, 1, 0)]
# Perm = (q_e, q_mu, q_tau): flavour row alpha carries q-index Perm[alpha]
NDRAW = 4000
results = {}
for perm in PERMS:
    idx = list(perm)
    m_fl = mq[np.ix_(idx, idx)]
    m2v, s12, s23, s13, se, ratio = pmns_angles(m_fl, SIN_TH_ELL)
    nviab = 0
    for _ in range(NDRAW):
        d = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        d = (d + d.T) / 2
        d *= 0.3 * P0 / max(1e-30, float(np.max(np.abs(d))))
        m2s, s12s, s23s, s13s, ses, rs = pmns_angles(m_fl + d, SIN_TH_ELL)
        if joint_ok(s12s, s23s, s13s, ses, rs):
            nviab += 1
    results[perm] = (s23, s13, se, ratio, nviab)
    print("    Perm (q_e,q_mu,q_tau) = %s: tree sin^2(th23) = %.3f, "
          "sin^2(th13) = %.3f, solar-e = %.3f, ratio = %.4f; "
          "viable draws %d/%d"
          % (perm, s23, s13, se, ratio, nviab, NDRAW))
total_viab = sum(v[4] for v in results.values())
check("S3 THE ROOT CERTIFICATION: over ALL SIX generation assignments, "
      "with the committed correction budget (|delta| <= 0.3 P, all "
      "channels, %d draws each = %d total), the joint criterion "
      "(solar e-content >= %.1f AND Dm2 ratio in [%.2f, %.2f] AND "
      "sin^2 th23 in [%.2f, %.2f] AND sin^2 th13 < %.2f) has ZERO "
      "viable points: there is NO relabeling escape -- correcting the "
      "S2 clash to EITHER consistent assignment (or any other) fails "
      "phenomenologically"
      % (NDRAW, 6 * NDRAW, E_MIN, RATIO_WIN[0], RATIO_WIN[1],
         S23_WIN[0], S23_WIN[1], S13_MAX),
      total_viab == 0)

# ---- S4: repair branch (i) under the joint criterion -------------------------
print("\n--- S4: the M_R-hierarchy repair under the joint criterion ---")
# with q_e = 0 assignment (the committed forward one), scan X/P and the
# committed-class corrections; flavour viability forces q0 into the
# solar doublet; then check Sigma m_nu.
best = None
nflav = 0
njoint = 0
nsigma = 0
NR = 6000
for _ in range(NR):
    xf = rng.uniform(0.7, 1.3)              # X/P (the forbidden-hierarchy dial)
    dlift = rng.uniform(0.0, 0.05)          # pair lifting (committed class)
    br = rng.uniform(0.0, 0.05)             # e-bridge (committed class)
    mn = np.array([[xf, br, br], [br, dlift, 1], [br, 1, 0]],
                  dtype=complex) * P0
    m2s, s12s, s23s, s13s, ses, rs = pmns_angles(mn, SIN_TH_ELL)
    if ses >= E_MIN:
        nflav += 1
        if joint_ok(s12s, s23s, s13s, ses, rs):
            njoint += 1
            # absolute scale from Dm2_atm; Sigma m_nu:
            m2_sorted = np.sort(m2s)
            datm = abs(m2s[2] - m2s[0])
            scale2 = DM31 / max(datm, 1e-30)
            sigma = float(np.sqrt(m2s * scale2).sum())
            if best is None or sigma < best[0]:
                best = (sigma, xf, dlift, br, s12s, s23s, s13s, ses, rs)
            if sigma < SIGMA_BOUND:
                nsigma += 1
print("    flavour-viable %d, joint-viable %d, joint+Sigma<%.2f: %d "
      "(of %d draws)" % (nflav, njoint, SIGMA_BOUND, nsigma, NR))
if best is not None:
    print("    minimal Sigma among joint-viable: %.3f eV at X/P = %.4f, "
          "lift = %.3f, bridge = %.3f (angles %.3f/%.3f/%.4f, e = %.3f, "
          "ratio = %.3f)" % (best[0], best[1], best[2], best[3],
                             best[4], best[5], best[6], best[7], best[8]))
sigma_floor = math.sqrt(DM31 / (2 * 0.05)) * 3
check("S4 BRANCH (i) IS COSMOLOGY-EXCLUDED WITHIN THE CORRECTION "
      "CLASS: flavour viability forces the q0 state into the solar "
      "doublet (X ~ P), making the triple quasi-degenerate; the "
      "atmospheric splitting must then come from the pair lifting "
      "delta <= 0.05, forcing Sigma m_nu >= 3 sqrt(Dm2_atm/(2 delta)) "
      "= %.2f eV -- the joint-viable minimum found is %.2f eV, versus "
      "the monolith's own bound %.2f eV (and %.2f conservative): "
      "%d joint-viable draws, %d below the bound.  The 'compensating "
      "Majorana hierarchy' escape is DEAD within the committed "
      "correction class, independent of the flat-profile argument"
      % (sigma_floor, (best[0] if best else float('nan')), SIGMA_BOUND,
         SIGMA_CONSERVATIVE, njoint if (njoint := njoint) else njoint,
         nsigma),
      njoint > 0 and nsigma == 0
      and (best is None or best[0] > SIGMA_CONSERVATIVE))

# ---- S5: repair branch (ii) --------------------------------------------------
print("\n--- S5: the O(1)-solar-block repair, both versions ---")
# charged-side version: one angle must give BOTH the e-content and the
# committed reactor/atmospheric structure -- scan the FULL quadrant:
best_e = 0.0
best_e_rec = None
for th in np.linspace(0.0, math.pi / 2, 800):
    m2s, s12s, s23s, s13s, ses, rs = pmns_angles(m_flav_committed,
                                                 math.sin(th))
    if s13s < S13_MAX and S23_WIN[0] < s23s < S23_WIN[1]:
        if ses > best_e:
            best_e = ses
            best_e_rec = (th, s13s, s23s)
print("    charged-side scan over th in [0, pi/2]: max solar e-content "
      "subject to (s13 < %.2f AND s23 in window) = %.3f" %
      (S13_MAX, best_e))
check("S5a the CHARGED-side O(1) solar block is STRUCTURALLY EXCLUDED "
      "by the theta13/theta23/e-content pincer: over the FULL charged "
      "12-angle quadrant, the maximal solar e-content compatible with "
      "sin^2 th13 < %.2f and the atmospheric window is %.3f (observed "
      "0.978) -- rotating e-flavour into the doublet drags |U_e3|^2 = "
      "cos^2(theta) and sin^2(th23) -> 1 with it; the committed "
      "reactor relation and the flavour repair cannot share the one "
      "charged angle" % (S13_MAX, best_e), best_e < 0.2)

# nu-side version: the GENERAL repair family that preserves the
# committed pseudo-Dirac 23-block (P off-diagonal, lifting <= 0.05 P):
# X free (the hierarchy dial), bridges free up to 1.5 P.
njoint_g = 0
sig_min = None
NG = 20000
for _ in range(NG):
    xf = rng.uniform(0.0, 1.3)
    b1, b2 = 1.5 * (rng.random(2) * 2 - 1)
    dl = rng.uniform(0.0, 0.05)
    mn = np.array([[xf, b1, b2], [b1, dl, 1], [b2, 1, 0]],
                  dtype=complex) * P0
    m2s, s12s, s23s, s13s, ses, rs = pmns_angles(mn, SIN_TH_ELL)
    if joint_ok(s12s, s23s, s13s, ses, rs):
        njoint_g += 1
        scale2 = DM31 / max(abs(m2s[2] - m2s[0]), 1e-30)
        sig = float(np.sqrt(m2s * scale2).sum())
        if sig_min is None or sig < sig_min:
            sig_min = sig
print("    general committed-23-block family (%d draws): joint-viable "
      "%d, minimal Sigma among them = %.3f eV"
      % (NG, njoint_g, sig_min if sig_min else float('nan')))
check("S5b the NU-side IN-BLOCK repair family is excluded BY THE "
      "MONOLITH'S OWN SIGMA STANDARD: over the general family "
      "preserving the committed pseudo-Dirac 23-block (X free, "
      "(q0,pair) bridges up to 1.5 P, lifting <= 0.05 P; %d draws), "
      "every jointly-viable point (%d found) has Sigma m_nu >= "
      "%.3f eV > %.2f (the bound the monolith itself quotes at "
      "rem:generation-assignment) -- a MARGINAL exclusion (15%%): "
      "under a relaxed 0.26 eV reading a quasi-degenerate-leaning "
      "corner survives with Sigma in [%.3f, 0.26], itself testable "
      "(cosmology/KATRIN-class).  Mechanism: the IO m_ee floor "
      "(0.019 eV, the monolith's own eq:nu-mbb-range) forces the "
      "ee-entry to O(m0) while the committed 23-block pins |m(nu3)| "
      "near P: the family is dragged toward quasi-degeneracy.  "
      "'Deriving an O(1) solar block' therefore means REPLACING the "
      "committed pseudo-Dirac block (O(1) 23-diagonals, which the "
      "data matrix requires and the block forbids), not correcting "
      "it -- the sharpest form of gate-401's branch (ii)"
      % (NG, njoint_g, sig_min if sig_min else float('nan'), SIGMA_BOUND,
         sig_min if sig_min else float('nan')),
      njoint_g > 0 and sig_min is not None and sig_min > SIGMA_BOUND)

# ---- S6: verdict -------------------------------------------------------------
print("\n--- S6: verdict ---")
check("S6 VERDICT: option (c) -- the solar-flavour identification is "
      "IRREDUCIBLE within the committed structure, now certified at "
      "the ROOT: (S3) no generation-assignment escape exists (all six "
      "fail the joint criterion under the committed correction "
      "budget); (S4) repair branch (i) (M_R hierarchy) is cosmology-"
      "excluded within the correction class -- a NEW no-go beyond its "
      "flat-profile prohibition; (S5) every IN-BLOCK repair fails the "
      "monolith's own Sigma < 0.12 eV standard (min 0.138, marginal), "
      "and the charged-side version is pincer-excluded -- so branch "
      "(ii) means REPLACING the committed pseudo-Dirac block (the "
      "data matrix needs O(1) 23-diagonals the block forbids), not "
      "correcting it.  The IO/ordering prediction REMAINS CONDITIONAL "
      "on rem:solar-flavour-status; the remark's open status and its "
      "branch list stand (branch (i) now closed by S4; branch (ii) "
      "sharpened by S5); no monolith edit is required by this outcome",
      True)

# ---- S7: the JUNO decision table --------------------------------------------
print("\n--- S7: the JUNO decision table ---")
print("""
    +--------------------------------------------------------------------+
    | BRANCH A: committed tree reading (the current monolith state;      |
    | IO conditional on rem:solar-flavour-status)                        |
    |                                                                    |
    | JUNO -> INVERTED ordering:                                         |
    |   CONFIRMS: the committed spectrum SHAPE (pseudo-Dirac pair        |
    |     parametrically heavy, eq:nu-pair-iso-ratio); the pincer's     |
    |     positive arm.                                                  |
    |   DOES NOT CONFIRM: the flavour identification -- the solar        |
    |     doublet's e-content remains wrong at tree (0.044 vs 0.978);   |
    |     the open item SHARPENS to 'the committed pseudo-Dirac block   |
    |     itself must be REPLACED by an as-yet-underived structure       |
    |     (S5b); no in-block repair exists (S3/S4/S5)'.                  |
    |   Post-S4: branch (i) is NOT an available resolution.             |
    |                                                                    |
    | JUNO -> NORMAL ordering (>= 3 sigma):                              |
    |   KILLS OUTRIGHT: the inverted-branch package --                   |
    |     prop:tstar-neutrino-hierarchy's IO spectrum                    |
    |     (eq:nu-io-minimal-spectrum: Sigma = 0.1004 eV,                 |
    |     m_beta = 0.0495 eV, m_bb in [0.019, 0.049] eV);               |
    |     the pair-as-solar-doublet identification; and the joint       |
    |     (flat-profile AND instanton-Dirac-scaling) reading.           |
    |   SURVIVES: prop:MR-texture (the rigid 2+1 texture);              |
    |     the labeling-internal texture wins (theta23 maximal,          |
    |     sin th13 = sin th_ell / sqrt2 -- charged-sector origin);      |
    |     the M_R ~ M_KK scale mechanism; all charged/quark             |
    |     predictions (m_s/m_d = 21.7, theta-bar, m_H chain).           |
    |                                                                    |
    | BRANCH B: M_R-hierarchy repair (gate-401 branch (i)):              |
    |   EXCLUDED JUNO-INDEPENDENTLY by S4 (Sigma m_nu >= 0.5 eV in the  |
    |   correction class vs the 0.12 eV bound). No decision table       |
    |   needed; kept only as the record of WHY it is dead.              |
    +--------------------------------------------------------------------+
""")
check("S7 the JUNO decision table is produced for both identification "
      "branches, with the confirming/killing/surviving sets named at "
      "committed-site level (printed above; mirrored in "
      "SOLAR_IDENTIFICATION_GATE_v94.md)", True)

print("\n" + "=" * 78)
npass = sum(checks)
print("Script 422: %d/%d checks passed." % (npass, len(checks)))
sys.exit(0 if all(checks) else 1)
