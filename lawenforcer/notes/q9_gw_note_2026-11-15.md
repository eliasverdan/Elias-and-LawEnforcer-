# Test Q9-GW: the su(16) Gildener–Weinberg race finished, and the combination round's S1 answered (15 November 2026)

*The stock-take of 15 Nov named the su(16)/Q9 race as the one count-neutral trade left: S1 of the combination round,
which would put (i), (ii) and the m_R tuning in one sector. Asked whether to run it or screen door-0 ideas, the author
said "do both".*

- *Files (this folder):*
  - *`BRIEF.txt`: the brief. Its prefix sha256 is e46e56bb…8cfc (witness in the main session's scratchpad, 15 Nov
    12:05).*
  - *`working/REPORT_Q9GW.txt`: Agent R's report.*
  - *`working/TVR_FROZEN.txt` and `tvr_check.py`: Part C's protocol, frozen 12:48:21 with prefix sha256 1f3a36ad…c5bb,
    and its code. Outputs are `tvr_*`; dev runs are in `dev/`.*
  - *`working/RACE_NOTE_DRAFT.txt`: adopted as `N/vacuum_su16_gw_race_2026-10/NOTE.md`.*
  - *`working/REFEREE.txt`: refereed once, with 1 MUST, 5 SHOULD and 12 MINOR findings, all applied here or in the race
    NOTE. `DISPOSITIONS.txt` takes precedence over the working reports.*
- *Run 2 of the race lives in the race's own folder. Nothing else was edited. Nothing is committed.*

## 0. Short answer

- **The verdict is Q9GW-FAIL-B. The referee checked it and it stands.**
- **(a) BAND.**
  - At all ten sampled points with κ in [1.018125, 1.056875], D5 is the first flat direction, and its GW vacuum is
    the deepest state a 120-start arena finds.
  - D5 is flatter than E at t1, by 3.8e-2 at the bottom of the band falling to 6.3e-3 at the top.
  - The missing point, κ = 1.04, was a disk-space failure in run 1. Rerun with the unchanged code, it is D5-GW.
- **(c) Scales: yes, under control.**
  - BIG's m_R is the W_R mass (BIG l.4410-4412). It is reached at κ ≈ 1.046, so κ − 1 ≈ 0.046. M_N = 1.479e14 GeV is
    reached at κ ≈ 1.048.
  - The flow is perturbative across the band. The quartic is at most 45 % of the tree-unitarity bound, and the Yukawa
    and gauge couplings at most 43 % of √(4π).
  - The κ mapping is a scale match only. g_L and g_R differ by 5 % at t1, against exact-parity matching.
- **(b) The light up-type doublet at a stable D5: fails.**
  - The doublet ordering flips at κ ≈ 1.041–1.042. The down-type doublet is lighter below, the up-type one above.
  - At the four up-type points (κ = 1.05, 1.055, 1.05625, 1.056875):
    - The lighter doublet is up-type, with frame-corrected up share 1.000 and no mixing.
    - With it tuned massless by a PS-invariant common bidoublet mass, a Φ-only state with H = 0, at the PS scale, is
      deeper than D5. It is 339, 128, 109 and 100 times deeper than the tuned D5 vacuum, and 11.0, 12.8, 13.6 and 14.0
      times deeper than the untuned one (DOUBLET-DEEPER).
    - The tuned D5 stays a local minimum by the protocol's second-order check (no negative Hessian eigenvalue), at
      3–14 % of its depth. No bounce was computed. S1's kill line is DOUBLET-DEEPER.
    - With the doublet exactly massless, quartic order decides. A one-scale estimate gives an effective doublet quartic
      d − k_B²/(16B) < 0 here, so D5 is probably a saddle [I, added 16 Nov; not computed].
  - At the down-type points (κ = 1.025, 1.03, 1.04), the induced H mass lifts D5 above the symmetric point at about
    0.53 of the tree tuning, before the doublet is massless (GW-LOST). D5 survives as a minimum above V0 up to about
    0.62. These points fail (b1) anyway.
  - Scope:
    - four sampled up-type points;
    - the PS-invariant common bidoublet mass;
    - the GW reading, one loop, one family.
    No point lies between 1.04 and 1.05, which contains the m_R point. The trends and the generic argument below make
    a pass there implausible.
- **Why it fails, generically** (the referee's derivation, checked against the stored numbers):
  - In the GW reading D5's depth is loop-sized: V* = −B s*⁴/2, with B = Σ/(64π²) and Σ = Σ_i n_i k_i² over D5's
    spectrum.
  - Making a doublet with positive portal k_B massless needs m_Φ²(μ*) = −k_B ρ*². Its Φ-only tree vacuum is
    −k_B² ρ*⁴/(16 d).
  - The ratio is R = k_B²/(32 B d) = 2π² k_B²/(Σ d), a tree quantity over a loop quantity. Here it is 26.4–26.8 at
    one scale, before any correction.
  - The same positive portal, run from μ0, induces a positive H mass on D5, which makes things worse.
  - Escaping needs one of these, plus short running:
    - a loop-small portal, k_B < √(32 B d) ≈ 0.044 against 0.226 here;
    - or a large doublet quartic, d > 0.7 against 0.027 here.
  - The same mechanism already appears in BIG's gauge-loop line (l.3916-3920): there the dilaton exchange, of one-loop
    stiffness, outweighs the doublet's own quartic.
- **Count consequence** (fixed in the combination round, before this test):
  - (ii) stays declared.
  - R1 then exchanges (i) and the m_R tuning for a declared κ in a band, the compact L-R sign and B3. That is net +1
    with the B3 swap and +2 without.
  - No input falls. The record has no count-neutral trade left open.
- **What it means** [I].
  - The positive half is real. One declared coupling in a window (with the compact sign) gives D5 by running and the
    record's m_R by transmutation, under perturbative control.
  - But in any transmutation (GW) reading, a light electroweak doublet at a stable D5 needs one of two things:
    - its portal to the Majorana field must be loop-small in magnitude, of either sign;
    - or its quartic must be large.
    *Corrected 16 Nov: this read "loop-small or negative". The referee's derivation covers k_B > 0. For k_B < 0, a
    one-scale argument gives the same order, k_B² < 16Bd (SPEC J3; [I], not refereed).*
  - That is a new, sharp requirement on (ii). It adds to Test BNL's T3R-odd splitting.

## 1. Proposed record lines

- **SPEC J3 (ii): APPLIED 16 Nov** at the author's instruction ("Apply SPEC lines"), in corrected form: the portal must
  be loop-small in magnitude, with the k_B < 0 case marked [I].
- **The combination round's NOTE §1, S1:** a dated line: run 15 Nov, Q9GW-FAIL-B. The one count-neutral trade is closed.
- **START_HERE and the context packs** (the record session's files): the race is complete and noted, and Test Q9-GW
  failed at (b).
- **BIG l.4155-4162** (the Q9-family paragraph ends "Depth is thus established only in the uniform exchange class"): a
  sentence could add that with classical scale invariance the race finds D5 first in a band of κ, and that a tuned
  doublet is then deeper by a loop factor.

## 2. Deviations from the brief (referee S1)

- **D4, one-loop tuning** in place of TV's tree formula. It was in the code from the first dev run, so it was fixed
  before any Part C result. Under the tree formula every point is GW-LOST, so (b) fails either way.
- **D3, the doublet-scale search continued below t\*.** It was chosen after the κ = 1.053 dev run. It is immaterial:
  the deciding competitor at every point comes from the multi-start at μ\*, and the clamped ratios are 96–311.
- **Dev runs before the freeze:** the full pipeline at κ = 1.053 (inside the deciding window) and 1.035, plus the
  frame stage at 1.056875. None is cited.
- **Smaller changes:**
  - an extra local-minimum clause for D5-STAYS;
  - far starts scaled by μ\*, not ρ\*;
  - TV C5's untuned depth replaced by the tuned one (the untuned ratios are now given above);
  - TV C3's d_eff not reported;
  - a NO-TUNE label, never triggered;
  - κ = 1.04 run in full as an informative point;
  - phase K at 6 threads, not 12.
