# The last undecided vacuum mechanism: what can still decide Test S (scoping, 13 October 2026)

*Written at the author's request of 13 Oct 2026 ("lets attempt the last undecided vacuum mechanism"), after the options
synthesis (`../dynamics_options_2026-10-13/OPTIONS.md` §0 item 4, §4 step 3). Exploratory; it designs the test that
follows. Labels: [R] record, [C] computed, [I] inference, [E] estimate.*

## 0. Where Test S stands [R]

`../../RESULTS_2026-09-30_testS_superselected_D5.md` (frozen 837e4481, run 30 Sep).

**The setting.** In the spectral cone reading the declared vacuum D5 is a saddle with six colour-triplet shape
tachyons at −2c₂ in K-units, −2M_eff² physically *(30 Oct, spectral-action audit: the equality mixed the two; Test S converts correctly)*.
- On M⁴ × L(3,1), with the flat W_B = exp(2πi(B−L)) holonomy, the six modes are twisted and pay the Kaluza–Klein gap
  3/R².
- The decisive ratio is σ = μ*²/(2t_K²M_eff²):
  - μ* is the scale where the Pati–Salam couplings meet (it fixes R);
  - t_K = 0.633 is the zeta-regularised threshold factor;
  - M_eff² = ΣM⁴/ΣM², over the heavy-neutrino spectrum of a leptogenesis pass.
- The W_R mass comes from the spectral link L1: m_WR = √(ΣM²/8).

**The result.** MARGINAL.
- 49 strict passes of Test BAU-L's cone cards.
- σ from 0.08 to 1.107: 38 entries at or below σ_lo = 0.59, 11 between, none at or above σ_hi = 2.04.
- The five entries with σ ≥ 1 are all X-parity P, history H2, at the chart ceiling y_t^PS = √(4π), with
  M ≈ (4e4–1e9, 3.0e12, 8.1e13) GeV, m_WR(L1) ≈ 2.9e13 GeV and r = m_WR(L1)/m_R = 0.63.

**What a pass would mean (the frozen §6 FULL reading).** D5 becomes "a stable discrete datum on the cone in the W_B
sector".
- It is kinematics, not dynamics.
- The input count does not fall. Minus the D5 bit, the leptoquark sign and the hard constraint; plus the sector, K, its
  stabilisation, brane families and a bulk finite triple for X.
- Test M's 4D Pati–Salam running is lost (options 1 and 2 exclude each other).

## 1. What is left undecided, and which items can decide it

### 1.1 The precision items

**(a) One-loop corrections to the twisted masses** (the item the frozen §6 names as uncovered; the 5 % figure below is
the [E] weight on the gap).
- Estimate [E]: the holonomy-dependent part is finite (the local divergences do not know W_B).
- It comes from the Z₃ image terms of the 7D propagator on L(3,1): images at Hopf distance 2πR/3.
- For a 7D quartic with 4D coupling λ ~ 8g²ρ ≈ 2.6, and N ~ 10 fields in the loop:
  Δm²_tw ~ 6.6 λ R³ · 1.5e-3/R⁵ · N ~ 0.1–0.3/R².
- Gauge loops (g² ≈ 0.32, Casimir ~ 4) give about half of that.
- Against the gap 3/R² this is 3–10 %, with either sign.

**(b) The loop order of the scale chain.**
- One- to two-loop running moved σ_max from 1.872 to 1.107 [R]. μ* is exponentially sensitive to the slopes.
- Three-loop SM running and two-loop matching at m_WR and at the KK scale shift ln μ* by a few per cent [E], i.e. σ by
  about ±10 %.

**(c) Smaller items** [R]: the matching scheme (tree 0.932 vs MS-bar 1.107); the t_K scheme (scalar towers 1.111); the
vev-shifted towers (R8: 1.112).

**Net.** With everything computed at the next order, σ_max ≈ 1.1 ± 0.15. That:
- cannot reach σ_hi = 2.04, the frozen pass, which needs +84 %;
- cannot fall below σ_lo = 0.59;
- straddles the physical criterion σ = 1.

**The precision items cannot decide Test S.** A new test with a computed band would almost certainly end MARGINAL
again. [E]

### 1.2 The consistency item (decisive)

**Why the label rests on a few entries.**
- The 28 entries with r ≥ 1 have σ ≤ 0.557 < σ_lo, by the pre-run bound (frozen §1.6 (iv)).
- So every entry that keeps Test S MARGINAL has r < 1: under the link, its W_R mass lies below the m_R = 4.518e13 GeV at
  which its leptogenesis was computed.
- On the cone that leptogenesis input is inadmissible (frozen §1.1, "the cone needs M_WR ≤ m_WR(L1)").
- Test S-nu, planned since 30 Sep (`../outside_dynamics_2026-09-30/S2_topological_vacuum.txt` C2), was to recompute
  them. It was gated on OVERLAP and never ran.

**The consistent question.** Is there a cone (doublet-content) heavy spectrum that:
- passes T0 leptogenesis strictly, under Test BAU-L's rules, when the leptogenesis is computed at its own link W_R mass
  M_WR = √(ΣM²/8);
- and has σ ≥ σ_hi?

How the outcomes read:
- **No consistent pass above σ_lo:** Test S becomes FAIL under the link. The W_B mechanism is closed, D5 stays a
  declared hard constraint, and P_U is closed as REFORMULATION.
- **A consistent pass at or above σ_hi:** the candidate spectra are consistent, and D5 is kinematically stabilised in the
  W_B sector, for those spectra, with all of §0's caveats.
- **Otherwise:** MARGINAL, now on consistent entries.

What depends on M_WR inside the leptogenesis [R: `scripts/bau_common.py` l.377–382, 770–775; `scripts/baul_common.py`
l.46–60]:
- the carrier w = 2M_WR/g_R, which enters the seesaw (M_R = wG) and the type-II scale vt_EW = 174²/w_BAU;
- the chart ceiling vt_ceil ∝ 1/w;
- the decoupling temperature T_g = M_WR/13 and the start temperatures of the two histories;
- the dilution factor for M_i > M_WR;
- g_R(M_WR);
- the scale of the T0 Dirac masses (m_D at m_R; the running to M_WR changes them by about 1–2 % [E]).

The heavy spectrum then depends on M_WR through the reconstruction. So the link is a fixed-point condition, which a
scan over a grid of M_WR values handles.

## 2. Design of the decisive test (Test S-nu)

- **Scan.** Run Test BAU-L's cone cards (L-II with its sub-scans L-II-U and L-II-Y, under X-parity P; L-II+, under
  P∘Z₂^L) unchanged in every rule.
  - Use a grid of W_R masses M_WR,k below m_R, with every M_WR-dependent input re-derived at M_WR,k as listed in §1.2.
  - Pattern: the BAU-L wrapper's run-time module overrides inside each worker job (the record's practice in BAU-E,
    BAU-S and BAU-L).
- **Link consistency.**
  - A strict pass at M_WR,k is L1-consistent if its own √(ΣM²/8) lies within the grid cell of M_WR,k.
  - It is branch-admissible (elementary gauge kinetic terms) if √(ΣM²/8) ≥ M_WR,k. These are recorded, not decisive:
    the record calls a hand-chosen m_WR Habit B.
- **σ.** Evaluate each consistent pass with Test S's frozen machinery, at its M_WR,k (`scripts/tss_common.py`):
  MS-bar chain, two loops, t_K = 0.632944, chat4 = 1/2.
- **Labels.** Test S's rules on the L1-consistent set (FULL / OVERLAP / MARGINAL / FAIL with σ_hi = 2.04 and
  σ_lo = 0.59), plus the same rules on the branch-admissible set as a record.
- **Cost.** BAU-L's run took 3834 s on 8 workers (4–6 h CPU) at one M_WR. A grid of 5–8 values is about 5–9 h wall,
  plus building, controls, dry runs and a referee: one to two days.
- **Prior** [I]: FAIL ≈ 40 %, MARGINAL ≈ 35 %, OVERLAP ≈ 25 %.
  - Lowering M_WR raises μ* and allows lighter link spectra, both of which raise σ.
  - But T_g = M_WR/13 falls below M₂ ≈ 3e12 GeV, so N₂ stays in gauge equilibrium longer: the W_R scattering rate at
    T ≈ M₂ rises from about 0.02 H to about 0.1 H at M_WR ≈ 3e13 GeV [E]. And the type-II scale 1/w grows.

## 3. Scope notes

- Brane-family loops generate brane-localised X terms. They are excluded by the frozen setting's declaration (§0.3
  there: "no brane-localised X terms"). One loop regenerates them with a UV-sensitive coefficient, which splits the
  doubly degenerate lowest twisted level of each character [E]. This is a radiative-stability caveat on the whole W_B
  setting. It is recorded here; no test can settle it inside the declared setting.
- The moduli of K and the tunnelling out of the W_B sector stay unchecked (frozen R7).
- Whatever Test S-nu finds, the vacuum is not derived: a pass makes D5 kinematic in a declared sector with more inputs.

## 4. Status (13 October 2026, 16:20)

- Built (build_report.txt), decisions applied by the orchestrator on the author's instruction, refereed (freeze after
  fixes; every Major and Minor finding adopted), frozen: SR/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md, prefix
  e49ee447. The decisive set is the union of cell-consistent passes and converged fixed points of an extended search;
  a recorded variant tests D2 (H2 at T_RH = 1e12 GeV).
- Real controls run 1: ALL PASS. Real run 1 (16:15-20:28): **OVERLAP; P_U SUPERSELECTED.** R0 reproduced Test BAU-L
  exactly (1301 points). 17 grid-cell entries and 25 exact fixed points have sigma >= sigma_hi (up to 87 and 53), at
  M_WR = 1.0e13-2.4e13 GeV, carried by L-II's untuned sub-scan (X-parity P, mostly H1) with the producing state at the
  tail boundary; robust in every variant and in H2-FIXED. Under X-parity P o Z2^L the OVERLAP rests on one cell entry
  whose exact fixed point is not strict (fragile). Results and reading: the protocol file, below the freeze record.
- What it means (sec. 0 of this note): D5 is kinematically stabilisable in the W_B sector for these spectra; a declared
  sector with more inputs, not a derived vacuum.
