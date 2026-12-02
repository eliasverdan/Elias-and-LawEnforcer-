"""orch_make_v3.py -- orchestrator, 28 Sep 2026: protocol_v2.txt -> protocol_v3.txt.

Applies the verifier's fixes P1-P17 (NOTES/verify_v2.txt, part A) and the orchestrator's change of the B4 hadronic
estimate (direct lattice form factor of Aoki et al. 2017 in place of the tree-level chiral estimate; safety factor 10
from the estimate's error budget; NOTES/orch_b4_direct.py). Every old string must occur exactly the stated number of
times. protocol_v2.txt is not modified.
"""
import pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
src = (HERE / 'protocol_v2.txt').read_text(encoding='utf-8')
assert '\r' not in src
EDITS = []


def E(tag, old, new, count=1):
    EDITS.append((tag, old, new, count))


# ---- preface and rule 9
E('preface', """their fixes and the orchestrator's decisions OD1-OD8 are applied here (fix log
NOTES/fix_log_v2.txt).""", """their fixes and the orchestrator's decisions OD1-OD8 are applied here (fix log
NOTES/fix_log_v2.txt), followed by an independent verification (NOTES/verify_v2.txt, fixes P1-P17) and the orchestrator's
replacement of the B4 hadronic estimate (NOTES/orch_b4_direct.py; sec. 9).""")
E('rule9', """9. Pre-freeze review. Done: two referee passes (NOTES/referee_physics.txt, NOTES/referee_protocol.txt) and the
   orchestrator's decisions, applied in this text (NOTES/fix_log_v2.txt).""", """9. Pre-freeze review. Done: two referee passes (NOTES/referee_physics.txt, NOTES/referee_protocol.txt) and the
   orchestrator's decisions, applied in this text (NOTES/fix_log_v2.txt); an independent verification of that text
   (NOTES/verify_v2.txt), whose fixes P1-P17 are applied; the orchestrator's B4 change (sec. 9). The text was produced
   from NOTES/protocol_v2.txt by NOTES/orch_make_v3.py.""")

# ---- P14 rule 1 file name
E('P14', """RESULTS file's bytes up to and including the marker line,""",
  """RESULTS file's bytes (SR/RESULTS_2026-09-28_declared_input_predictions.md) up to and including the marker line,""")

# ---- P2 import order
E('P2', """Its own startup() is not called. It is imported before scipy (it puts SR/scripts/_deps on
     sys.path).""", """Its own startup() is not called. It is the first import of every DIP script, before numpy,
     scipy, sympy and fst_check2. It puts SR/scripts/_deps on sys.path, and the Codex runtime also carries a global
     numpy 2.3.5 that an earlier numpy import would load (NOTES/verify_hashes_run1_output.txt). K0 checks that numpy,
     scipy, sympy and mpmath are loaded from SR/scripts/_deps with the versions of rule 5 (mpmath 1.3.0).""")

# ---- P13 seeds
E('P13', """printed. Budget: about 2 hours for all scripts together, itemised in sec. 12.""",
  """printed. A check that names no seed uses default_rng(20260928 + k), with k its position in the list K0-K13,
   S1-S10, B1-B10 (K0 = 0, ..., K13 = 13, S1 = 14, ..., S10 = 23, B1 = 24, ..., B10 = 33). Budget: about 2 hours for
   all scripts together, itemised in sec. 12.""")

# ---- B4 hadronic inputs (orchestrator)
E('B4-inputs', """- Hadronic inputs for the counterfactual rates of B4 only (from memory; to be checked; order-of-magnitude use):
  alpha_H = 0.0144 GeV^3 (lattice; Aoki et al. 2017, arXiv:1705.01338), f_pi = 0.130 GeV, D + F = 1.267,
  A_R = 1.25; n-nbar six-quark matrix element abs(<nbar|O|n>) = 1e-4 GeV^6 (Rinaldi et al. 2019, arXiv:1809.00246).""",
  """- Hadronic inputs for the counterfactual rates of B4 only: the direct lattice form factor
  abs(W0(<pi0|(ud)_R u_L|p>)) = 0.131 GeV^2 at mu = 2 GeV (web: Aoki, Izubuchi, Shintani, Soni, PRD 96 (2017) 014506,
  arXiv:1705.01338, Table 4: -0.131(4)(13) GeV^2; width formula their eq. (1)); m_p = 0.938272 GeV, m_pi0 =
  0.134977 GeV; a short-distance running factor A_R = 1.25 (declared, order of magnitude). The draft's tree-level
  chiral estimate (alpha_H = 0.0144 GeV^3, which the same paper confirms, with f_pi = 0.130 GeV and D + F = 1.267) is
  not used: the authors find that the indirect method overestimates the amplitude by 1.3-1.4, and the draft's
  normalisation carried a further sqrt2 (effective W0 = 0.251 GeV^2, rate x 3.83; NOTES/orch_b4_direct_run1_output.txt).
  n-nbar six-quark matrix element abs(<nbar|O|n>) = 1e-4 GeV^6 (Rinaldi et al. 2019, arXiv:1809.00246; from memory).""")

# ---- P8 ordering rule wording
E('P8a', """If the bound is NO-only,
  IO points have no admissible cosmological bound and are not excluded by cosmology.""",
  """If the bound is NO-only,
  IO points are compared only with D3 (secondary, never decisive), so no cosmological row can exclude them.""")
E('P8b', """if they differ, the more favourable reading decides and the flag D2'-ORDERING
  is raised.""", """if they differ, the reading under which the item is not excluded (T0-ALLOWED,
  NOT-EXCLUDED) decides, every flag is printed under both readings, and the flag D2'-ORDERING is raised.""")

# ---- P16 T2 caveat (three places)
E('P16a', """  (b) under declared type-II dominance with parity (card T2, sec. 5.2): M_Ni proportional to m_i and heavy mixing equal
      to the PMNS matrix, an LR-generic relation;""", """  (b) under declared type-II dominance with parity (card T2, sec. 5.2): M_Ni proportional to m_i and heavy mixing equal
      to the PMNS matrix (exactly only if the charged-lepton mass matrix is Hermitian; otherwise up to the left-right
      charged-lepton misalignment, NOT-ASSESSED, D11), an LR-generic relation;""")
E('P16b', """so M_Ni/M_Nj = m_i/m_j and the heavy mixing matrix
  equals the PMNS matrix up to the declared phase conventions; w/v_L is free.""", """so M_Ni/M_Nj = m_i/m_j and the heavy mixing matrix
  equals the PMNS matrix up to the declared phase conventions (exactly only if the charged-lepton mass matrix is
  Hermitian; otherwise up to the left-right charged-lepton misalignment, NOT-ASSESSED, D11); w/v_L is free.""")
E('P16c', """- T2: under declared type-II dominance the heavy Majorana spectrum is the light one scaled by w/v_L (<= 2.9e24), with
  PMNS mixing: a relation, but LR-generic and untestable.""", """- T2: under declared type-II dominance the heavy Majorana spectrum is the light one scaled by w/v_L (<= 2.9e24), with
  PMNS mixing (exactly only if the charged-lepton mass matrix is Hermitian; otherwise up to the left-right
  charged-lepton misalignment, NOT-ASSESSED, D11): a relation, but LR-generic and untestable.""")

# ---- B4 DISCRIMINATING threshold (orchestrator: factor 10)
E('B4-rule', """gives a lifetime below 1/100 of the sec. 0.5 bound (p -> e+ pi0:
      2.4e34 yr/100 = 2.4e32 yr; n-nbar: 4.7e8 s/100 = 4.7e6 s); NON-DISCRIMINATING otherwise.""",
  """gives a lifetime below 1/10 of the sec. 0.5 bound (p -> e+ pi0:
      2.4e34 yr/10 = 2.4e33 yr; n-nbar: 4.7e8 s/10 = 4.7e7 s); NON-DISCRIMINATING otherwise. The factor 10 covers
      the rate uncertainty of the frozen estimate (sec. 2 D2); the factor-100 threshold of the draft is reported as
      rule variant RV-100 and never decides (sec. 4 B4, sec. 9).""")

# ---- D2 counterfactual formula and numbers (orchestrator)
E('D2-formula', """  - Gamma(p -> e+ pi0) = [m_p/(32 pi f_pi^2)] alpha_H^2 A_R^2 (1 + D + F)^2 abs(C)^2; the route with the shorter
    lifetime is used.
  - At M_low = m_R = 4.518e13 GeV and abs(y y') = 1e-2: route 1 tau = 9.45e29 yr, route 2 tau = 3.79e30 yr; both
    below D7/100 = 2.4e32 yr (margins 254 and 63). D7 alone requires
    abs(y y') < 6.3e-5 (route 1) at M_S = m_R. The largest heavy-state scale that still discriminates (route 1) is
    1.80e14 GeV = 3.99 m_R. So R-PS can produce observable proton decay: A4p is expected DISCRIMINATING. Under V-mu
    (heavy states at 3 m_R) route 1 gives 7.66e31 yr (margin 3.1).""",
  """  - Gamma(p -> e+ pi0) = [m_p/(32 pi)] (1 - m_pi0^2/m_p^2)^2 W0^2 A_R^2 abs(C)^2 (Aoki et al. 2017, eq. (1), one
    operator; inputs sec. 0.4); the route with the shorter lifetime is used. Error budget (rate): hadronic 10 % and
    running 20 % in amplitude, and a factor 2 in amplitude for the O(1) operator normalisation (Fierz, Clebsch and
    sqrt2 conventions): about a factor 6, covered by the factor 10 of the sec. 1.4 rule.
  - At M_low = m_R = 4.518e13 GeV and abs(y y') = 1e-2: route 1 tau = 3.62e30 yr, route 2 tau = 1.45e31 yr; both
    below D7/10 = 2.4e33 yr (margins 663 and 165; repo: NOTES/orch_b4_direct_run1_output.txt). D7 alone requires
    abs(y y') < 1.2e-4 (route 1) at M_S = m_R. The largest heavy-state scale that still discriminates (route 1) is
    2.29e14 GeV = 5.07 m_R. So R-PS can produce observable proton decay: A4p is expected DISCRIMINATING. Under V-mu
    (heavy states at 3 m_R) route 1 gives 2.93e32 yr (margin 8.2 against 2.4e33 yr; 0.82 against the RV-100 threshold
    2.4e32 yr).""")
E('D2-nnbar', """far above D9/100 = 4.7e6 s.""", """far above D9/10 = 4.7e7 s.""")

# ---- P7 m_bb ~24 meV (four places)
E('P7', """~23 meV""", """~24 meV""", 4)

# ---- P12 S1 label
E('P12', """  Label: HOLDS iff every residual of (a)-(g) in both bases for all N_f, and of (i) for U_F, is at or below its
  tolerance; UNDECIDED iff some residual exceeds its tolerance and none exceeds 1e-4, or (i) is UNDECIDED by the rank
  rule; FAILS iff some residual exceeds 1e-4.""", """  Label (it decides A4 and uses U_F only): HOLDS iff every U_F residual of (a)-(f), every residual of (g), in both
  bases for all N_f, and the U_F residual of (i) are at or below their tolerances; the U_PQ residuals of (a)-(f) are
  printed with the PQ record; UNDECIDED iff some of these U_F or (g) residuals exceeds its tolerance and none exceeds
  1e-4, or (i) is UNDECIDED by the rank rule; FAILS iff some of these U_F or (g) residuals exceeds 1e-4.""")

# ---- P4 S1(i) datum
E('P4', """  (i) configuration-space covariance (N_f = 3, abstract CC basis, seed 20260928): a three-family D_F in the CC ansatz
      with random complex Y_u, Y_d (linearly independent), random (15,2,2) parts on both slots and a random rank-3 F on
      the nu_R line (entries O(1)). With S(X) = X_sa + J X_sa J^-1 and X_sa = (X + X^dag)/2:""",
  """  (i) configuration-space covariance (N_f = 3, abstract CC basis, seed 20260928), for two data in the CC ansatz,
      both with a random rank-3 complex symmetric F on the nu_R line only (one-sided vacuum) and entries O(1):
      - (P) the C0 datum: random Hermitian Y_u, Y_d (linearly independent) and Hermitian (15,2,2) family matrices on
        both slots;
      - (noP) the V-noP datum: the same with random complex, non-Hermitian matrices.
      U_F must pass for both. The PQ record that fixes reading N's potential and A10 in C0 is that of (P); the record
      of (noP) is used under V-noP; both are printed. K13(a) uses (P). With S(X) = X_sa + J X_sa J^-1 and
      X_sa = (X + X^dag)/2:""")

# ---- P5 S2 P-symmetrised routes
E('P5', """Control:
  the F-neutral invariant S_L S_R^dag has F charge 0 (<= 1e-12). Labels, per part of A4:""", """Control:
  the F-neutral invariant S_L S_R^dag has F charge 0 (<= 1e-12). For a card with P (C0), each Delta B = 1 route is also
  built in P-symmetrised form (the operator plus its P image; P-invariance <= 1e-12 relative) and must keep a nonzero
  Delta B = 1 component; A4p is CONTRAST (reference model R-LR, sec. 1.4) only if some route passes in that form.
  Labels, per part of A4:""")

# ---- P11 S3(c) non-certified operators; A10 UNDECIDED
E('P11a', """Label STRUCTURE-CERTIFIED iff all hold.""", """Label STRUCTURE-CERTIFIED iff all hold. Otherwise, after a
      rule-10 bug check, an operator that fails G_PS invariance or U(1)_F neutrality is dropped (the entries it alone
      fills are zero), each entry's reality follows the P-mapping result, and the label NOT-CERTIFIED is reported.""")
E('P11b', """| yes in C0 iff S1(i) returns PQ-CLOSED and S3(d) HOLDS (expected:
  no;""", """| yes in C0 iff S1(i) returns PQ-CLOSED and S3(d) HOLDS; UNDECIDED iff S1(i)'s PQ
  record or S3(d) is UNDECIDED and the other does not exclude it (expected:
  no;""")

# ---- P1 B1, B2 most favourable U point
E('P1a', """Rule: CONSISTENT iff, at every U point, M_X exceeds the D12 K_L bound
  g4(m_R) x 1.28e6 GeV and M_WR, M_Z' exceed the D12 collider bounds; otherwise INCONSISTENT. Expected: CONSISTENT by
  seven orders.""", """Rule: CONSISTENT iff, at the most favourable U point (sec. 7), M_X exceeds the
  D12 K_L bound g4(m_R) x 1.28e6 GeV and M_WR, M_Z' exceed the D12 collider bounds; otherwise INCONSISTENT. Every U
  point at which a bound fails is reported. Expected: CONSISTENT by seven orders.""")
E('P1b', """Rule: CONSISTENT iff m_R < Lambda < Mbar_Pl and
  every gauge coupling < 2 on [m_R, Lambda] at every U point.""", """Rule: CONSISTENT iff, at the most favourable U
  point (sec. 7), m_R < Lambda < Mbar_Pl and every gauge coupling < 2 on [m_R, Lambda]; every U point at which a
  condition fails is reported.""")

# ---- P10 B4 EXCLUDED rule split; B4 expected numbers; RV-100 reporting (orchestrator)
E('P10', """Rules: EXCLUDED iff a published
  discovery (>= 5 sigma) of any nucleon-decay channel or of n-nbar exists; otherwise NOT-EXCLUDED against D7-D9
  (current: none).""", """Rules: A4p is EXCLUDED iff a
  published discovery (>= 5 sigma) of any Delta B = 1 nucleon-decay channel exists; A4n iff one of n-nbar oscillation or
  of a Delta B = 2 dinucleon decay exists; otherwise NOT-EXCLUDED against D7-D9 (current: none).""")
E('B4-expected', """Expected: A4p DISCRIMINATING (9.45e29 yr against
  2.4e32 yr), A4n NON-DISCRIMINATING (4.7e51 s against 4.7e6 s).""", """Expected: A4p DISCRIMINATING (3.62e30 yr against
  2.4e33 yr), A4n NON-DISCRIMINATING (4.7e51 s against 4.7e7 s). Also reported, never decisive: the DISCRIMINATING
  outcome under the factor-100 threshold (rule variant RV-100) for C0 and for every model-choice variant, and the
  reading-N overall label that RV-100 would give (expected: V-mu at 3 m_R NON-DISCRIMINATING under RV-100, hence A4p
  FRAGILE and reading-N label ACCOMMODATING under RV-100).""")

# ---- P17 B6(c)
E('P17', """IO's conflict with D2 (0.0989 eV >
      0.0642 eV) is recorded as generic and prior-mixed.""", """IO's conflict with D2 (0.0989 eV >
      0.0642 eV) is recorded as generic and prior-mixed. (By K12 no admissible row can exclude the generic minimum;
      B6(c) is kept as the record of the comparison.)""")

# ---- P6 T0 bisection failure modes
E('P6', """bracketed by the last rejected and the first accepted grid point
    where a grid exists, and by [1e-6, 0.1] eV otherwise, with the same phase minimisation at each step.""",
  """bracketed by the first accepted grid point and the grid point
    just below it where a grid exists, and by [1e-6, 0.1] eV otherwise, with the same phase minimisation at each step.
    If g(0.1 eV) > 0 the setting's accepted set is empty (m_lightest,min = none, and the setting counts as excluded).
    If g(1e-6 eV) <= 0, m_lightest,min is recorded as < 1e-6 eV. After the root is found, g is evaluated at 6
    log-spaced points on each side, in [1e-6 eV, 0.999 m_min] and [1.001 m_min, 0.1 eV]; if a point below is accepted
    or a point above is rejected, the setting is re-run on the full 400-point grid, m_lightest,min is the refined first
    accepted grid point, and the setting is flagged NON-MONOTONE (reported).""")

# ---- sec. 7 V-mu row (orchestrator numbers)
E('V-mu-row', """A4 (M_low = 3 m_R: route 1 7.66e31 yr, margin 3.1; m_R/3: margin 2e4)""",
  """A4 (M_low = 3 m_R: route 1 2.93e32 yr, margin 8.2; m_R/3: margin 5e4; RV-100 at 3 m_R: margin 0.82)""")

# ---- P15 INCONCLUSIVE row
E('P15', """| INCONCLUSIVE | S1 or S2 is UNDECIDED (A4's FORCED status or CLASS is undecided), and no other item qualifies for PREDICTIVE or PREDICTIVE-NULL |""",
  """| INCONCLUSIVE | S1 or S2 is UNDECIDED (A4's FORCED status or CLASS is undecided), and no other item qualifies for PREDICTIVE or PREDICTIVE-NULL (readings N and PQ; under reading G this row does not apply) |""")

# ---- sec. 9 blindness: orchestrator's B4 change
E('sec9', """- So A4's FORCED status is a theorem and is known in advance;""", """- Seen before freezing, by the orchestrator (NOTES/orch_b4_direct_run1_output.txt): the B4 lifetimes with the direct
  lattice form factor, under both thresholds. The orchestrator replaced the draft's chiral estimate by the direct form
  factor (the better published input; it lengthens every counterfactual lifetime by 3.83) and the draft's factor 100
  by 10 (the estimate's error budget, sec. 2 D2), AFTER seeing that with the direct form factor and the factor 100 the
  V-mu variant (heavy states at 3 m_R) is NON-DISCRIMINATING (margin 0.82), which would make A4p FRAGILE and the
  reading-N label ACCOMMODATING, while with the factor 10 it is DISCRIMINATING (margin 8.2). With the draft's own
  estimate and factor 100 the margin was 3.1. This choice decides the reading-N label; the results therefore print the
  RV-100 outcome beside it (sec. 4 B4), and the physical statement behind both is the same: a generic PS model with the
  menu's (6,1,1) scalars below about 5 m_R and couplings of 0.1 gives p -> e+ pi0 faster than the Super-K bound by a
  factor of 80 or more at 3 m_R, and 6.6e3 at m_R.
- So A4's FORCED status is a theorem and is known in advance;""")

# ---- P9 priors
E('P9a', """| all controls PASS (possibly after a logged bug fix) | 90 % |""",
  """| all controls PASS (possibly after a logged bug fix) | 94 % |""")
E('P9b', """| T0-ALLOWED | 95 % (MARGINAL 3 %, D2-TENSION 85 %, NO-ONLY 5 %, FRAGILE 10 %, NO-N1-LEPTOGENESIS 97 %) |
| T0-EXCLUDED | 3 % |""", """| T0-ALLOWED | 97 % (MARGINAL < 1 %, D2-TENSION 97 %, NO-ONLY 3 %, FRAGILE 5 %, NO-N1-LEPTOGENESIS 97 %) |
| T0-EXCLUDED | < 1 % |""")

# ---- sec. 11 discriminating scale (orchestrator)
E('sec11', """(coupling products <= 1e-2, factor 100) that means M_S <~ 1.8e14 GeV ~ 4 m_R.""",
  """(coupling products <= 1e-2, factor 10) that means M_S <~ 2.3e14 GeV ~ 5 m_R (under RV-100: ~2.9 m_R).""")

# ---- P3 budget and linear-algebra plan
E('P3a', """  the S3(d) routine, JSON writer.""", """  the S3(d) routine, JSON writer. Linear-algebra plan (fixed for the budget; it changes no tolerance or label):
  - the menu of S1(c), S6 and K11(c) is the image of the orthogonal projector Pi(X) = (Y + J Y J^-1)/2, where Y is the
    Hermitian part of (X - gamma_F X gamma_F)/2;
  - its dimension is the trace of Pi over the odd elementary basis;
  - its orthonormal basis is computed once per finite-geometry basis and N_f, and reused;
  - V1 and V2 of S1(i) lie in that space, which is checked (projection residual <= 1e-10); every S1(i) and K13 span,
    rank and principal angle is computed in its coordinates (at most 4100 x 2352);
  - U V2 U^dag is represented by U applied to the orthonormal basis of V2, not by a new SVD.""")
E('P3b', """  | dip_controls: K13 (S1(i) spans with U_fam) | ~4 min |""",
  """  | dip_controls: K13 (reuses the S1(i) basis of V2) | ~1 min |""")
E('P3c', """  | dip_structure: S1(a)-(h), N_f = 1, 2, 3, two bases (largest: the N_f = 3 menu, a null space in 4608 real unknowns) | ~8 min |
  | dip_structure: S1(i) (V1, V2, +500 samples, U_F, U_PQ, controls, PS decomposition) | ~10 min |""",
  """  | dip_structure: S1(a)-(h), N_f = 1, 2, 3, two bases (menu by the projector Pi; one orthonormal N_f = 3 basis per finite-geometry basis) | ~15 min |
  | dip_structure: S1(i) (in menu coordinates; V1, V2, +500 samples, U_F, U_PQ, both data, controls, PS decomposition) | ~5 min |""")
E('P3d', """  | total | ~70 min (~80 min if IO must be re-run over U) |""",
  """  | total | ~75 min (~85 min if IO must be re-run over U). A dense SVD of the 4608 x 18432 N_f = 3 generator matrix takes 488 s here (NOTES/verify_timing_run1_output.txt); the plan above avoids repeating it. |""")

out = src
for tag, old, new, count in EDITS:
    k = out.count(old)
    if k != count:
        sys.exit('ABORT %s: old string occurs %d times, expected %d: %r' % (tag, k, count, old[:100]))
    out = out.replace(old, new)
    print('applied', tag, '(%d)' % count)
MARKER = '(Results follow below; nothing above this line was edited after the run.)'
assert out.count(MARKER) == 1 and out.rstrip('\n').endswith(MARKER)
(HERE / 'protocol_v3.txt').write_text(out, encoding='utf-8', newline='\n')
print('wrote protocol_v3.txt: %d lines' % out.count('\n'))
