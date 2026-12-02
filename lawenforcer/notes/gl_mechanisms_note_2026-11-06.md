# Making the gauge-loop vacuum work more cleanly: mechanisms and observed physics (6 November 2026)

Exploratory brainstorm, written at the author's request after Workstream 1. Not pre-registered and not refereed.
§5 (added 6 Nov, evening) records the results of the four follow-ups of §4, which were pre-registered and, except the
inline neutrino check, refereed. §6 (added 6 Nov, late) records the two window tests with the (15,2,2), GL-W and GL-M,
also pre-registered and refereed. On 7 Nov §6.3 was updated with GL-N's referee read and Tests GL-HS and GL-Z (all
refereed), and §6.4–6.5 record light-Higgs tests that another session ran in this folder. §7 (7–8 Nov) records fixes
1 and 2 (GL-T, GL-EB), Test S2, the B1-origin scoping and Test GL-NR (§7.6, refereed), which corrects GL-N's TENSION
in §5.1, §6.2 and §6.3 item 3. §7.7 (9 Nov) records Test GL-NT (refereed): with a declared non-thermal leptogenesis
history, tuned type-I fits readmit the window that §7.6 excludes.
Tags:
- [R] record, with the source named;
- [A] an argument made here;
- [E] an estimate made here, not a computation of record.

N = `spectral_route_2026-09/notes/`. W1 = Workstream 1 of `N/gauge_loop_so77_2026-11-05/` (protocol and corrections
in `working/W1_PROTOCOL.txt`; REPORT §4). X-numbers are entries of the closed register,
`N/vacuum_bit_loop_2026-10/working/B_closed_register.txt`.

The author's request: "we need to think about what mechanisms, or what observed physics exists that we havent
incorporated into the framework that could make this work more cleanly. it can be anything, even including the CC,
dark energy, dark matter and other things like this".

## 0. In brief

- **What W1 shows.** Gauge loops, run from a start that does not see the shape of the Majorana mass, select D5 on the
  decuplet-only carrier. They do so at every grid point, in either reading, with no ghost and no declared sign. No
  other dynamics in the record does this.
- **What it doesn't show.** The vacuum reaches the right-handed scale only where the running is out of control. The
  premises B1–B3 are declared, and the signs (ii) and (iv) come out wrong.
- **Genericity.** Everything W1 does holds for any left–right-symmetric Pati–Salam model with this content (W1 R11)
  [R]. What it supports is the content the geometry selects: Pati–Salam, exact parity, and the strict reading's
  minimal elementary carrier. It does not support the geometry beyond that content.
- **The reframing [A].** We no longer need physics that selects the shape; the gauge loops do that. We need three
  other things:
  1. a reason for a shape-blind start (premise B1);
  2. a boundary scale of about 200 times the right-handed mass, 0.4–1.5×10¹⁶ GeV (§1);
  3. the two Higgs-sector signs, (ii) and (iv).
- **A reversal.** The record's cosmology and gravity results were dead ends because they are shape-blind (X92, X24)
  [R]. Shape-blindness is exactly what premise B1 asks for. Whether gravity or cosmology can deliver it at the right
  scale is the question.
- **Best leads [A]:**
  - a separate shape-blind strongly coupled sector at about 10¹⁶ GeV (compositeness, §2.1(b));
  - whether W1's strong-coupling limit is a controlled prediction (§2.4);
  - the (15,2,2), which the observed fermion masses require, for the signs (§2.3(b)).
- **Cosmology [E].** Inflation is the only cosmological ingredient that plausibly connects, through the scale: the
  inflation energy scale for r ≈ 10⁻³–0.03 lies in the window.
- **Dark energy, the cosmological constant and dark matter** do not attack the open problems (§2.6).

## 1. What the mechanism needs (from W1, all [R] unless marked)

| Need | W1 status | Source |
|---|---|---|
| B1: shape-neutral quartic at Λ_b (zero, or λ_N times the squared total norm) | declared | W1 R7 |
| B2: decuplet-only carrier, no sextet (6,1,1) | declared; it is the strict reading's minimal elementary carrier | crux §11.1, §6; W1 R7 |
| B3: classical scale invariance (Gildener–Weinberg reading) | declared; unprotected at about 10⁻⁵ [Corrected 11 Nov: that figure was X22's estimate for the 12D hybrid and was never computed for this window. B3 is three mass conditions with parity and PQ, of which the doublet tuning (v) already breaks Φ's. The norm mass must stay below B v² to 2 B v², i.e. 2×10⁻⁵–10⁻⁴ Λ_b² at m_R: about 10⁻⁴ of its loop-natural size, and about 10⁻⁵ if the Higgs matching is not re-tuned (estimates). [Figures corrected later on 11 Nov: the scoping took Λ_b/m_R for Λ_b/M_WR. With Λ_b/M_WR = 29–34 the bound is 5–7×10⁻⁵ Λ_b² (2 B v²: 1.0–1.4×10⁻⁴), a few parts in 10⁴ of the natural size, and about 4×10⁻⁵ for the Higgs criterion; `../boundary_sector_scoping_2026-11-11/working/DISPOSITIONS_BS.txt`, item S4.] B1's strong limit does not supply it, and the m_R/Λ tuning that the GW reading was said to remove (W1 R7) reappears here.] | X22; QG scoping; `../b3_origin_scoping_2026-11-11/` (refereed; `working/DISPOSITIONS_B3.txt`) |
| Fermion number (added 11 Nov) | The content allows 229 quartics; the engine runs the 191 that are neutral under U(1)_X, X = fermion number (3B + L). The other 38 (X = ±4, ±8) are zero: one declared global symmetry, which gravity or the Λ_b sector need not respect. **Adopted for the benchmark (the author, 11 Nov): the ℤ₃ generated by exp(2πiX/3) is gauged.** It is the known instanton-exact remnant of B + L, anomaly-free with Pati–Salam for three families (sufficiency argued, not from a bordism table). It forbids the 38 quartics and every operator with X not a multiple of 12, survives D5 as baryon triality (no walls), makes the proton exactly stable, and allows ΔB = 3 and all lepton-number violation. One declared discrete gauge choice in place of one declared global symmetry; the count does not fall; not specific to three families; generic to this content. It excludes gauged Spin(7,7) boosts. The PQ-charged zeros are not covered. The benchmark's fits use nothing it forbids (charge check, unrefereed) | `../qg_eft_statement_2026-11-11/` (M1) and `../fermion_number_fix_2026-11-11/` (both refereed; their `working/DISPOSITIONS_*.txt` take precedence) |
| Boundary scale | in band only at the grid's lowest Λ_b = 10¹⁶ GeV | W1 R5, S6 |
| Self-coupling at Λ_b | λ_N ≈ 0.6–1, within an e-fold of the Landau pole | W1 R5, S2 |
| Majorana couplings | the largest must be 0.4 or more | W1 R7 |
| Doublet sign (ii) | wrong, from the Majorana–Dirac Yukawa box; gauge loops do not split the doublets | W1 R9 |
| (15,2,2) ordering (iv) | wrong (leading-log estimate) | W1 R10 |
| Robustness | the strongest leg fails: two-loop gauge running with a factor-two scale rise moves every in-band point out | W1 S1 |
| Light electroweak doublet | the positive norm portal makes it heavy, so it needs a tuning, input (v) | W1; vacuum_gw_bidoublet |

**The key number.** Near the strong-coupling end, the GW vacuum sits at a fixed fraction of the boundary scale:
- M_WR = 5.1–6.2×10¹³ GeV at Λ_b = 10¹⁶ (λ_N = 30);
- 1.52×10¹⁴ at 3×10¹⁶;
- 5.0×10¹⁴ at 10¹⁷ [R: W1 R5, S6].

So M_WR ≈ Λ_b/(160–200). With M_WR in the band [0.6, 1.7] m_R = 2.7–7.7×10¹³ GeV, the strong-coupling reading needs
**Λ_b ≈ 0.4–1.5×10¹⁶ GeV** [E]. The part below 10¹⁶ is an extrapolation of the ratio; W1 did not run there. The ratio
is set by the field content: 128 real scalars make the norm coupling run fast and pull it towards a small value at low
scales. That caps the hierarchy the loops can make [A].

**One premise is not foreign to the framework.** The strict reading of the global form already makes the (10,1,3) the
minimal elementary carrier, with the parity partner and a bidoublet (crux §11.1) [R]. The sextet appears only on the
spectral reading's linear field, where the reading dependence enters; V-6, the run with the sextet, was never done.

**One thing W1 already does better than the 20 Oct scale-free test.** There, a zero portal let a mixed D5-plus-doublet
direction go flat first, breaking electroweak symmetry at the Pati–Salam scale (PHI0-NOWHERE) [R]. Here the
shape-neutral start gives the bidoublet a positive portal. W1's minimiser on the full sphere, bidoublet included, has
Δ_L = Φ = 0, and there is no negative direction at D5 at the Gildener–Weinberg scale [R: W1 R2, S4]. The cost is that
a light doublet is a tuning.

## 2. Candidates

### 2.1 Where a shape-blind start could come from (B1)

**(a) Gravity [A].** Gravity couples to the total stress tensor. The scalar couplings it induces are all O(n)-symmetric,
which is exactly a shape-neutral start. This covers graviton loops, a curvature coupling ξRφ² that is the same for
every field, and the fixed-point quartics of asymptotically safe gravity. The record's verdict "index-blind" on
asymptotic-safety boundary data (X24) [R] names the property B1 needs.
- **The scale is wrong.** Gravity would set the start at the reduced Planck mass, or at the construction's species
  scale, 10^17.1–10^17.3 GeV [R: cosmology brainstorm]. W1 has no in-band point for Λ_b ≥ 3×10¹⁶ [R]. A flat
  Planck-scale potential breaks near 10¹⁹ GeV (X23) [R].
- Bringing gravity's cutoff down to 10¹⁶ GeV needs about (M̄_Pl/Λ_b)² ≈ 6×10⁴ species [E], far more than the
  construction has.
- **Verdict:** right property, scale wrong by a factor 10–100.

**(b) A separate strongly coupled sector: compositeness [A].** Suppose the Pati–Salam scalars are bound states formed at
Λ_b. The natural boundary condition is then the compositeness limit, with the self-coupling at its strong end (as in
Bardeen–Hill–Lindner).
- W1 already shows this limit lands in the band at Λ_b = 10¹⁶ GeV: M_WR → 5.1–6.2×10¹³ GeV [R].
- So λ_N becomes a limit rather than a chosen number, one fewer free parameter. The result also stops depending on
  what happens near Λ_b, because the strong end is attracting.
- **Caveats [R]:**
  - Compositeness from the Standard Model fermions' own interactions is dead. The sextet channel binds first (X153):
    the fermion-induced lock again. The binding sector must therefore be separate and shape-blind, and must bind the
    decuplet and the bidoublet, not the sextet.
  - The majorant's own strong sector was tried (W5) and gets strong too early, at 3×10¹⁵ GeV or below (W6).
  - The record lists "a second strong sector" as a way out, and grades it model building (REPORT §11).
- **Verdict:** the most direct fit to W1's numbers. It stays model building until a sector is named.
- **Tested 7 Nov [R: GL-Z, §6.3 item 2, refereed]:** a composite of the decuplet itself is closed at one loop. Its
  strong Majorana coupling brings back the fermion-induced lock, and keeps it even at weak coupling below Λ_f. A
  shape-blind binding sector must leave the Yukawas perturbative at Λ_b.

**(c) Cosmology [R + A].** Cosmological effects on internal fields are shape-blind (X92: Hubble masses 2H² in every
direction). But cosmology sets initial conditions and backgrounds, not the couplings at Λ_b. So it cannot supply B1.
What it can do is make the history consistent:
- Monopoles require Pati–Salam to break before inflation ends [R: cosmology brainstorm].
- On the decuplet-only carrier, X83's objection (the sextet goes tachyonic first) does not apply.
- The consistent picture is: shape-blind Hubble masses during inflation, then the gauge-loop potential takes the fields
  into D5. This needs no history-based selection and conflicts with nothing. It gives no new number.

### 2.2 Where the scale could come from (Λ_b ≈ 0.4–1.5×10¹⁶ GeV)

**(a) The energy scale of inflation [E].**
- V^{1/4} ≈ 1.0×10¹⁶ (r/0.01)^{1/4} GeV, from V = (3π²/2) A_s r M̄_Pl⁴ with A_s = 2.1×10⁻⁹.
- Λ_b = V^{1/4} needs r ≈ 2×10⁻⁴ up to the current bound, 0.036 (BICEP/Keck).
- Starobinsky (R²) inflation, the record's QG-I route, has V^{1/4} ≈ 7.5×10¹⁵ GeV, inside the window.
- H_inf ≈ 2.5×10¹³ (r/0.01)^{1/2} GeV, about m_R/2. So the Pati–Salam scale sits near the Hubble rate at the end of
  inflation.
- **Testable:** LiteBIRD and CMB-S4 aim at σ(r) ≈ 10⁻³.
- **Status:** a coincidence, not a mechanism. Many scales sit near 10¹⁶ GeV, so the look-elsewhere effect is large. It
  becomes a mechanism only if one sector sets both scales, for instance if the strong sector of §2.1(b) also drives
  inflation.
- **Conflicts [R]:**
  - axion dark matter with f_a ≈ v_R would need r ≲ 10⁻¹² (cosmology brainstorm);
  - the R² route is NEEDS-D5-EXTENSION and in tension with ACT (Test QG-I).

**(b) The top or Higgs mass through criticality [R].**
- The record's multiple-point fits put the Higgs's critical scale at 10^15.25–10^16.53 GeV (Test M-Sigma), which
  overlaps Λ_b.
- But that was in the doublet content. With the (10,1,3) carrier, the Planck-scale version had no M_h fit (Test LD
  BROKEN).
- A one-boundary version is untested in W1's content: Higgs criticality and the shape-neutral Pati–Salam start at the
  same Λ_b. If it worked, one scale would carry m_R and M_t (or M_h), and the count could fall.

**(c) The majorant's strong-coupling scale.** Closed, as Workstream 5 states it (W5, W5C, W6) [R].

**(d) Gauge unification.** The Pati–Salam couplings meet at about 9×10¹⁴–10¹⁵ GeV (W2), not 10¹⁶ [R].

### 2.3 The two Higgs-sector signs

**(a) Sign (iv) on the decuplet carrier [A].**
- The record's anti-correlation pits (iv) against the sextet: every mechanism monotone in the Casimir gets one of (iv)
  and the orientation right (crux §14.1, K_krein_graph) [R]. With no sextet there is no orientation to lose.
- Under a positive momentum cutoff, the Λ² terms make the (15,2,2) heavier, which is what (iv) needs. On the decuplet
  they are norms (Schur), so they leave D5 alone [R: W1 addendum].
- But that reading has mass terms, and the GW vacuum needs B3. This is a tension, not a solution.

**(b) The (15,2,2) that the observed fermion masses need [A].**
- The ratios b/τ, s/μ and d/e need the (15,2,2) with its own Yukawas. W1's basis lacked it; R10 is a leading-log
  estimate only [R].
- Those Yukawas add terms to both splittings that do not follow the Casimir.
- **Test W1-Σ:** do they flip (ii) and/or (iv) at the in-band points?

**(c) The doublet sign is the seesaw's own sign [R].** The up-type doublet couples to the heavy ν_R. This is robust
(crux ledger (ii); W1 R9). A lighter up-type doublet needs an α₃-type portal of the right sign, which a shape-neutral
start does not have.

### 2.4 Making the scale robust

**(a) Many scalars help [E].** There are 128 real scalars.
- The two-loop to one-loop ratio of the norm coupling is (3n+14)/(n+8) × 6λ_N/(16π²) ≈ 0.11 λ_N. That is about 10 % at
  λ_N = 1 and about 1 % near m_R. Here g = 6λ_N converts W1's normalisation to the O(n) model's V = (g/4!)(φ²)².
- Because the strong end attracts, M_WR is insensitive to what happens near Λ_b.
- A check along these lines could upgrade W1's "formal one-loop pass with no robust content", or confirm it.

**(b) Self-consistent thresholds [A].** The GW vacuum predicts its own heavy spectrum: W_R, Z′, the light scalon at
√(8B)·v_R, ν_R = f·v_R, and the other scalars.
- Recomputing m_R with that spectrum would replace the ×0.6–1.7 band [R: crux Remark decl:rem:scale] by the scenario's
  own.
- M_WR(GW) ≈ 1.1–1.4 m_R at the strong end would then become a sharp consistency test.

### 2.5 Observed physics as cross-checks (each could kill the window)

**(a) Neutrino masses [R + E].**
- The band needs a largest Majorana coupling of 0.4 or more, so the heaviest ν_R is about 5–7×10¹³ GeV [E].
- The record's leptogenesis passes have M_3 = 4.8×10¹³–1.88×10¹⁴ GeV (Test BAU run 1, as read out in Test S) [R]. The
  band's ν_R masses are at the lower end of that range. [Corrected 7 Nov: that range is a superset read-out, and its
  light edge holds only passes the record has excluded by sign; see §5.1, GL-N.]
- Pati–Salam ties the Dirac neutrino masses to the up quarks. Type I alone then gives m_3 of order 0.1 eV [E], above
  DESI DR2's Σ < 0.064 eV. The record's packages also use type II and reach Σ = 60–64 meV (crux §13) [R].
- **Check:** does an in-band point coincide with a passing package? This takes hours.

**(b) The Higgs mass [A + R].**
- The shape-neutral start fixes the bidoublet's quartic too, so M_h is not free. That makes it a check.
- In the GW reading the scalon is light, so the heavy-scalar threshold is near-singular. That is the lesson of Test P
  [R], so this check is fragile.

**(c) Leptogenesis and reheating [A].**
- If Pati–Salam breaks during inflation, T_RH must stay below the restoration temperature.
- Thermal leptogenesis needs T_RH ≳ M_1.
- QG-I's surviving histories reheat at T_RH ≤ 4.7×10¹⁰ GeV, below every tested leptogenesis history [R].

### 2.6 Dark energy, the cosmological constant, dark matter

**The cosmological constant [R + A].**
- No route to the scale or the signs.
- The GW breaking adds a vacuum energy of order −B·v_R⁴ ≈ −(10¹³ GeV)⁴.
- Henneaux–Teitelboim unimodular gravity, or sequestering, makes vacuum energy non-gravitating. Both are compatible
  with the construction; the kill audit's item 3 needs an hour's check and is housekeeping that removes no input [R].
- B3 is often motivated by the hierarchy and cosmological-constant problems. But the record finds it unprotected (X22),
  and protecting it on the gravity side needs small agravity couplings (QG scoping) [R].

**Dark energy [R].**
- If DESI's evolving dark energy holds, the construction needs a declared quintessence; no light spectral scalar exists
  (kill audit C13).
- A dilaton, which promoting B3 to spontaneously broken exact scale invariance would give, could be that field. The QG
  scoping found a separate Pati–Salam-singlet dilaton admissible under strict K2, but it adds inputs, and its portal
  must be ≲ 8×10⁻¹¹ ξ_s.

**Dark matter [R].**
- R = +1 on every admissible field, so nothing is stable and dark matter is declared (cosmology brainstorm §3).
- Axion dark matter with f_a ≈ v_R needs r ≲ 10⁻¹², which conflicts with §2.2(a).
- **The one link to the mechanism [A]:** if §2.1(b)'s separate sector exists, its stable bound states could be dark
  matter. That is model building, and their stability needs a symmetry the strict reading allows.

**Summary [A].** None of dark energy, the cosmological constant or dark matter attacks the open problems: the scale,
B1, or the signs. Inflation is the only cosmological ingredient that plausibly connects, through the scale.

## 3. Closed in the record, not re-proposed

- X83, X84, X85, X91, X92: cosmology as the vacuum's selector.
- X153: compositeness from the Standard Model fermions.
- X21: the multiple-point principle on the shape, with the sextet.
- X22: classical scale invariance at w.
- X23: a flat Planck-scale potential.
- X24: asymptotic safety fixing the shape.
- Axion dark matter at the Pati–Salam scale with high-scale inflation.
- Workstream 5's identification of the boundary with the majorant's strong-coupling scale.

## 4. Next steps, ranked

Each step goes through SPEC, rule R5 and the genericity screen before it runs, with frozen priors.

1. **Cheap cross-check (hours): §2.5(a).** Compare the neutrino packages with W1's in-band Majorana couplings. It can
   kill the window early.
2. **Test W1-C (1–2 days): the strong-coupling limit, controlled.**
   - Content: the large-n two-loop size, and self-consistent thresholds (§2.4).
   - Output: whether "Λ_b ≈ 200 M_WR" is a controlled prediction, and its band.
   - Prior that it upgrades W1's pass: about 35–50 % [A].
3. **Test W1-Σ (a few days): the (15,2,2) with the fermion-mass Yukawas.**
   - Question: do signs (ii) and (iv) flip at the in-band points?
   - Prior: about 15–25 % [A]. A flip would lower the count, the first clause of R5.
4. **Scoping (a day): one sector for Λ_b and V^{1/4}.** What would set both, and what r does it imply?
5. **One-boundary scoping: Higgs criticality and the shape-neutral Pati–Salam start at the same Λ_b, in W1's content.**

**What a success would buy [A]:**
- If steps 2 and 5 pass, Λ_b becomes one scale that fixes m_R and perhaps M_t or M_h. The count could then fall by one.
- If §2.2(a) can be made principled, it gives a prediction: r ≈ 10⁻³–0.03.
- By R5's second clause any pass would still be generic to left–right-symmetric Pati–Salam with this content. The first
  clause, a fall in the count, would still count.

## 5. Results of the four follow-ups (6 November 2026)

Run at the author's request ("do all 4 in parallel"). Each step froze its protocol before any decisive number. The
three agent-run steps were refereed independently with the referees' own code, and the corrections are applied below
each protocol's marker and in each report. The two referee MUST-FIX findings were re-run in the main session with the
tests' own code (`working/main_checks/`), and both were confirmed. The inline neutrino check (GL-N) was refereed on
7 November (`working/referee_gln.txt`). Its MUST-FIX was confirmed in the main session with the record's own pass rule
(`working/main_checks/check_gln_admitted.py`).

| Step | Question | Result | Files |
|---|---|---|---|
| GL-N, §4 step 1 | Do the in-band Majorana couplings fit the record's neutrino spectra? | COMPATIBLE on the frozen range; TENSION against the passes the record still admits at the best-fit angles; PARTIAL with δ and θ₂₃ free (refereed). The TENSION rested on a floor of the record's searches, and the rerun is GL-NR (§7.6) | `working/GLN_PROTOCOL.txt`, `nu/`, `working/referee_gln.txt` |
| GL-C, step 2 | Is Λ_b ≈ 200 M_WR a controlled prediction? | λ_N removed as a limit; Λ_b is only the one-loop pole; count unchanged | `glc/GLC_REPORT.txt`, `working/GLC_PROTOCOL.txt`, `working/referee_glc.txt` |
| GL-S, step 3 | Does the (15,2,2) flip (ii) or (iv)? | (ii) UNCHANGED; (iv) UNCHANGED on the frozen grid, MIXED with the fits between; count unchanged | `gls/GLS_REPORT.txt`, `working/GLS_PROTOCOL.txt`, `working/referee_gls.txt` |
| GL-I, step 4 (scoping) | Can one sector set Λ_b and the inflation scale? | CONFLICT at ξ = 1/6 | `scope/SCOPING_GLI_GLO.txt`, `working/referee_scope.txt` |
| GL-O, step 5 (scoping) | Higgs criticality and the shape-neutral start at one Λ_b? | FRAGILE as frozen; FAIL within the model | `working/GLO_PROTOCOL.txt`, same referee |

**R5.** No step lowers the count of declared inputs, and every step is generic to left–right-symmetric Pati–Salam with
this content. R5 is not met.

### 5.1 What each step found [R: the files above]

- **GL-N** (refereed 7 Nov, `working/referee_gln.txt`; its MUST-FIX confirmed in the main session).
  - In W1's normalisation M_N = f M_WR/g_R exactly. The record's Majorana coupling is G = f/√2.
  - The in-band M_3 is 4.4–8.1×10¹³ GeV. The frozen rule gives COMPATIBLE: that interval overlaps
    4.8×10¹³–1.88×10¹⁴ GeV.
  - But that range is a superset read-out. Its light edge holds only Test BAU run 1's vt < 0 passes, which Test BAU-S
    excludes by sign.
  - Every pass the record's searches found at the best-fit angles has M_3 ≥ 8.9×10¹³ GeV, and GL-N read that as
    TENSION on W1's f grid. The floor was a limit of those searches (GL-NR V2 and its referee, 8 Nov, §7.6): targeted
    searches find best-fit passes the record admits at M_WR = m_R with M_3 = 6.6×10¹³ and 8.1×10¹³ GeV, in H2 and
    in H1.
  - With δ and θ₂₃ free, f_max = 0.5 and 0.5681 meet ten H2 passes of Test BAU-D (6.2–7.7×10¹³ GeV, R_lo ≤ 1.62).
    f_max = 0.4 meets none that stays inside its P_F size window.
  - At GL-C's and GL-W's self-consistent threshold points M_3 ≤ 4.6–4.7×10¹³ GeV. That lies below even the frozen
    range.
  - Those passes were computed at M_WR = m_R. Carried to the in-band M_WR at fixed masses, they need a type-II
    coefficient larger by (M_WR/m_R)² or more.
  - Type I alone gives 0.08–0.15 eV at m_R, against 0.065 eV there. So the type-II term the record already uses is
    needed.
- **GL-C (the scale; decuplet-only content B2).**
  - C1 ASYMPTOTE: at one loop M_WR converges as λ_N → ∞. The windows are Λ_b = 7.65×10¹⁵–1.53×10¹⁶ GeV, with
    Λ_b/M_WR = 163–201.
  - C2 CONTROLLED, narrowly: two-loop running of the gauge couplings and quartics, a three-loop estimate and a factor-2
    scale variation move M_WR by F = 1.165–1.180, against a threshold of 1.25.
    - W1's wider scale range gives SHIFTED.
    - Starting the two-loop treatment at λ_N = 2 converges to F = 1.198.
  - BR-UNCONTROLLED: the two- and four-loop O(128) flows have UV fixed points. So Λ_b is the one-loop pole of the
    perturbative trajectory, and its relation to a compositeness scale is uncertain by a factor of about 1.4–1.5 either
    way.
  - C3 CONSISTENT: the vacuum's own heavy spectrum lowers m_R by 3–4 %, and self-consistent points exist just below
    C1's windows (Λ_b^sc = 7.1–8.6×10¹⁵ GeV). For (0.5681, D) the point also satisfies W1's own convention, on
    8.73–8.85×10¹⁵ GeV (referee; confirmed).
- **GL-S (the signs; content B2 + (15,2,2)).**
  - D5 is still flat first at W1's points: global multistart at 90 of 90 pairs.
  - (ii): at first order the only up/down-asymmetric term is the PSD Majorana–Dirac box (THEOREM). Second-order
    Σ-Yukawa terms of either sign, up to about 10⁻⁵ v², decide only where the box is tiny.
  - (iv): wrong at every frozen fit; the (3̄,2)₋₁/₆ leptoquark pair lies below the light doublet. The admissible fits
    between F(0.7) and F(0.9) (y ≈ 1.04–1.5 at m_R) put it above (referee M1; confirmed). There, though, the computed
    light doublet is pure φ_d, falling towards zero mass, while the fit assumed a Σ-dominated light Higgs. So the flip
    is not a self-consistent solution.
- **GL-O.**
  - Tuning the light up-type doublet with a declared mass destabilises W1's GW vacuum: the record's DOUBLET-DEEPER,
    recurring in W1's content.
  - The instability comes from B1's norm portal. Outside B1, M_h becomes an input (128–191 GeV, set by the bidoublet's
    own quartic).
- **GL-I.** At ξ = 1/6 the GW well survives the Hubble mass only for Λ_b ≲ 0.4–0.6×10¹⁶ GeV, or r ≲ 10⁻³. Reheating
  then needs T_RH ≲ 2–5×10¹¹ GeV. No paper sets both scales.

### 5.2 What changed in the picture

- **The window depends on the content [R: GL-S R3, R9, R12; referee S3].** The (15,2,2) is the renormalisable way to
  split m_b from m_τ at m_R. With it inside the norm, M_WR ≈ Λ_b/27–29 instead of Λ_b/160–200.
  - W1's band at Λ_b = 10¹⁶ GeV is gone, so W1's frozen K3 would fire on its own grid.
  - The band reappears at Λ_b ≈ 1–2×10¹⁵ GeV. This is EXPLORATORY (X1), with two points reproduced by the referee.
  - With Σ outside the norm, every Σ component is tachyonic at D5.
  - So the shape selection survives the field the fermion masses need, at least at W1's points. At the X1 band points
    only local stability was checked, not a global multistart. The scale window does not survive: §1's key number,
    0.4–1.5×10¹⁶ GeV, holds only for B2.
- **Consequences of the move, by scaling only [E, not computed].**
  - Inflation: with V^{1/4} = Λ_b, the ratio of 6ξH² to Bv² scales as (Λ_b/M_WR)² Λ_b². It falls by about 2000 at
    Λ_b ≈ 1.5×10¹⁵ GeV, so GL-I's conflict would likely disappear. So would §2.2(a)'s coincidence: r would be about
    10⁻⁶–10⁻⁵ there.
  - The majorant's tree-unitarity scale (3–4×10¹⁵ GeV, W6) lay below the B2 band's starting scales (6.5–7.9×10¹⁵ with
    the boost thresholds). With Σ it would lie above the band's Λ_b (about 0.7–2.2×10¹⁵ at the strong end, without
    those thresholds). W5's identification, closed for B2, is therefore not settled for the content with Σ.
- **The signs and the light Higgs remain the obstruction [R].**
  - (ii) is fixed at first order by the seesaw's own box.
  - (iv) comes out right only where the fit is inconsistent with the computed light state.
  - A light doublet destabilises W1's vacuum under B1.
- **What the strong limit means [R: GL-C BR].** λ_N is removed as a parameter, but only by trading it for an unnamed
  strongly coupled boundary, whose scale is a one-loop label.

### 5.3 Open, in the order these results suggest [A]

1. Done: see §6. The window for the content the fermion masses need, frozen: GL-C's limit, thresholds and flat-first checks with Σ
   inside the norm, plus GL-O's light-doublet stability with Σ. This settles the X1 window and the two scaling
   consequences of §5.2.
2. A self-consistent light-Higgs composition for (iv): the fit's assumed state equal to the computed light state. It
   needs the declared PQ breaking (iii), and so the 191-element basis.
3. A referee read of GL-N, and the record's neutrino and leptogenesis fit rerun at the in-band M_WR (GL-N's reading).

## 6. The window with the (15,2,2): Tests GL-W and GL-M (6 November 2026, late)

Run at the author's request ("Yes, run it", to §5.3 item 1). Each test froze its protocol before any decisive number,
and each was refereed independently with the referee's own code. The corrections are applied below each protocol's
marker and in each report. GL-M's MUST-FIX was re-run in the main session with GL-M's own code and confirmed
(`working/main_checks/check_glm_largef.py`).

A note on names: another session's older test is also called GL-W ("run candidate 1"; `scope_w/`,
`working/GLW_PROTOCOL.txt`). It is a different test. This GL-W's protocol is `glw/GLW_PROTOCOL.txt`.

| Test | Question | Result | Files |
|---|---|---|---|
| GL-W | Where is the strong-limit window with Σ inside the norm, and does it survive D5, thresholds and a light doublet? | Window Λ_b = 1.52–2.52×10¹⁵ GeV; D5-FIRST; CONSISTENT in the extended convention only; light doublet MIXED; overall SURVIVES, but only through F(0.8), which is not a self-consistent light Higgs | `glw/GLW_REPORT.txt`, `glw/GLW_PROTOCOL.txt`, `working/referee_glw_sigma.txt` |
| GL-M | Does that window meet the scale where the Spin(7,7) boost sector becomes strongly coupled (W6)? | COINCIDENCE-FAILS, ROBUST on W1's Majorana grid; above the grid it meets for f ≈ 0.77–0.95, a tuning | `glm/GLM_REPORT.txt`, `working/GLM_PROTOCOL.txt`, `working/referee_glm.txt` |

**R5.** Neither test lowers the count of declared inputs. Both windows are one-loop field theory, generic to
left–right-symmetric Pati–Salam with this content. Only GL-M's comparison scale (W6's) belongs to the framework.

### 6.1 What each test found [R: the files above]

- **GL-W (the window itself).**
  - The strong limit exists, and every case and fit has a window: Λ_b = 1.52–2.52×10¹⁵ GeV, with Λ_b/M_WR = 29–34. For
    B2 it was 7.65×10¹⁵–1.53×10¹⁶ GeV and 163–201. At the window's lower edge M_WR = 1.11–1.14 m_R.
  - D5 is flat first at all 60 window points checked (global multistart). So the gauge loops still pick the right
    shape where the band is met.
  - Thresholds: the vacuum's own heavy spectrum gives m_R(own) ≈ 0.98 m_R. Self-consistent points exist only in the
    extended convention, at Λ_b^sc = 1.28–1.45×10¹⁵ GeV, just below the windows.
  - The light doublet: tuned light, it leaves D5 the global minimum only for the fit F(0.8) (13 of 60 points). For
    F(0.5), F(0.7) and F′(0.5) the doublet direction is 2–7 times deeper than D5: GL-O's DOUBLET-DEEPER again. The
    referee found the same pattern at one loop on the (D5, doublet) plane, and found F(0.8) stable at single
    threshold-consistent points.
  - But F(0.8)'s stable doublet is pure φ_d, not the fit's light Higgs, which is mostly Σ. With the fit's Higgs the
    vacuum is unstable at all 60 points. With PQ exact, a pure φ_d light Higgs gives m_t = 0 and
    m_b = m_τ = 203 GeV at m_R. So SURVIVES is the literal output of a rule that never asked whether the stable doublet
    is the fit's Higgs. GL-O's M_h = 160–169 GeV for it is formal.
  - (iv) is right only for F(0.8), with the same inconsistency. (ii) is unchanged except at f = 10⁻⁵, where it is
    near-degenerate (about 10⁻⁸ v²).
  - Inflation: the GW well survives the Hubble mass everywhere, with r = 5×10⁻⁶–4×10⁻⁵.
  - Higher orders: about 25 % in M_WR, an estimate and not a lower bound.
- **GL-M (the comparison with the boost sector).**
  - With Σ in the running, scenario A's equal-coupling point P_A moves to M_b = 1.00×10¹⁵ GeV, f = 2.46×10¹⁵ GeV. The
    boost sector becomes strongly coupled at R = 3.34–6.17×10¹⁵ GeV. W4's N3 relation has no point at 4πf, and at the
    NDA cutoff only a degenerate one, at 1.125 m_R.
  - On W1's Majorana grid (f ≤ 0.568), the window at P_A is 1.52–2.43×10¹⁵ GeV. That is below R by a factor 1.37–1.52
    in all 27 cases, and the miss survives two-loop gauge running and the 2μ* scale. At the degenerate point the
    window lies far above. COINCIDENCE-FAILS; W5's frozen form fails too.
  - Above the grid (referee; confirmed in the main session) the window rises through R. It meets R for f ≈ 0.77–0.95
    with the three families equal. It is MARGINAL, just above R, at f ≈ 0.97, the one-loop quasi-fixed point. A
    compositeness start does not bring f there over the running available (GL-Z, §6.3 item 2). Choosing f to meet R is
    a tuning of a declared input.
  - The argument that the one-loop pole's uncertainty cannot close the miss is an estimate, made after the result.
  - The record's B2 points meet R (S3), but they are not self-consistent with Σ. The compact-parent match disappears
    when the compact parent is compared with its own scale.

### 6.2 What changed in the picture

- **The scale [R].** With Σ, Λ_b ≈ 30 M_WR and the window is 1.52–2.52×10¹⁵ GeV. §1's 0.4–1.5×10¹⁶ GeV and §2.2's
  Λ_b ≈ 200 M_WR hold only for B2. GL-S's X1 band overlaps the computed window only in its upper part.
- **§5.2's two scaling consequences, now computed [R].**
  - Inflation: confirmed. GL-I's conflict disappears, and so does any observable r (about 10⁻⁵).
  - The majorant: W5's identification is closed for the content with Σ on W1's Majorana grid. It holds only if the
    Majorana couplings are raised to about 0.77–0.95. A compositeness start does not raise them there (GL-Z, §6.3
    item 2): it leaves f(m_R) at 1.9–2.9, above D5's weak-coupling threshold of about 0.95, so D5 is lost.
  - Remark sign:neutral in the crux paper stays true, but its reason reverses. With Σ the window lies below the boost
    sector's strong-coupling scale, not above it. This is a suggested side remark; no paper has been edited.
- **The light Higgs is the obstruction in both contents tested [R].** With B2 (GL-O) and with B2 + Σ (GL-W), a doublet
  tuned light destabilises the GW vacuum through B1's norm portal. The one exception is a fit whose assumed light Higgs
  is not the computed one. GL-H (§6.4; another session, refereed) makes this a computed result with Σ: on its grid no
  light Higgs is self-consistent. GL-HS (§6.3 item 1, refereed) extends it to the strong limit: self-consistent states
  exist there, but none has a long-lived electroweak vacuum within the first-order cap on (iii).
- **The neutrino side [R: GL-N, refereed 7 Nov; GL-NR, refereed 8 Nov, §7.6].** Rerun at the window's
  M_WR = 1.14–1.70 m_R, the record's fits admit the window, at the best-fit angles and in H2 and H1, only with the
  triplet band fixed at [m_R/3, 3 m_R] and the parity boundary of the type-II coefficient near the Planck scale. Every
  such pass needs M_Δ = 0.20–0.30 M_WR. With the triplet at the breaking scale (M_Δ in [M_WR/3, 3 M_WR]; the window's
  own spectrum puts every heavy scalar at about 0.63 M_WR or above), or with the parity boundary at the window's Λ_b,
  which B1 fixes, no admitted pass lies in the window's M_3 range. At the self-consistent threshold points they miss
  even the old superset range. (GL-N's TENSION at the best fit rested on a floor of the record's searches; §5.1.)
  (9 Nov: this holds for the thermal histories. With a declared non-thermal history, tuned type-I fits pass inside the
  window: GL-NT, §7.7.)

### 6.3 Open [A]

1. A self-consistent light-Higgs composition (§5.3 item 2). Closed. GL-H (λ_N ≤ 3, §6.4): none on its grid. GL-HS
   covers the strong limit λ_N = 10⁴, at GL-W's window and its F(0.8) points (`glhs/GLHS_REPORT.txt`,
   `working/GLHS_PROTOCOL.txt`; refereed in `working/referee_glhs.txt`, both MUST-FIXes confirmed in the main session
   with GL-HS's own code, `working/main_checks/check_glhs_corners.py`).
   - Self-consistent compositions exist: 21 at f = 10⁻⁵ on the frozen tan β grid, and more between its values, also at
     f ≥ 0.3. None is admissible: Higgs window EMPTY, (iv) WRONG, F(0.8) not self-consistent.
   - In the bulk of the family the scalon exchange K²/(4B) beats Λ_h ≈ 0.02. K = λ_h/2 ≈ 0.04–0.05 is an identity of
     the scale-invariant potential, and B ≈ 0.0085, so λ(m_R) = −0.20 to −0.10 within the cap below.
   - Two corners are closed by other conditions.
     - Near the Σ-Yukawa edge (s ≈ 1.35–1.6, a strip the frozen search did not cover) the electroweak vacuum would
       exist and be stable (M_h 136–154 GeV, main session). But S1 fails there (the up state is heavier) and so does
       (iv).
     - Near tan β → 1 the cap |E| ≤ 0.01 on the declared (iii) decides. Off the grid there are self-consistent
       solutions with short-lived vacua (M_h 69–80 GeV). A long-lived vacuum needs |E| ≈ 0.02–0.025, and 125 GeV needs
       |E| ≈ 0.035: an accommodation by tuning (iii).
   - At the strong limit only B1 keeps a D5 vacuum, and B1 is an unstable ray of the quartic flow (it must hold to
     about 10⁻⁶). *10 Nov: that figure is an estimate for the portal coupling at λ_N = 10⁴. At λ_N = 1, without the
     (15,2,2), the D5-first starts form a region with B1 0.3 % (in the flow's metric) from its nearest face
     (Test B1T, refereed; §7.9).*
   - GL-HR (§6.5) finds the same cap at the X1 band setting: 125 GeV needs |E| ≈ 0.03, about three times the
     first-order regime.
   - One loop, rank-one E at m_R; the decoupled boundary is ORDER-EXCLUDED (D4).
2. A compositeness (Bardeen–Hill–Lindner) start. Closed at one loop by GL-Z (`glz/GLZ_REPORT.txt`,
   `working/GLZ_PROTOCOL.txt`; refereed in `working/referee_glz.txt`, both MUST-FIXes confirmed in the main session
   with GL-Z's own code, `working/main_checks/check_glz_missed_zero.py`). Verdict NO-COINCIDENCE; GL-M's continuity
   word COINCIDENCE-FAILS.
   - f does not reach its quasi-fixed point over the running available: f(m_R) = 1.9–2.9 inside the windows and
     1.1–1.4 even at Λ_b = 2.4×10¹⁸ GeV, against 0.97 (three families) and 1.08 (one). The 0.97 is the
     infinite-running value.
   - The strong Majorana coupling reshapes B1's start within about 0.01 e-fold. Its fermion box lifts D5 eight times
     more than the fully spread direction, a spread or bidoublet direction goes negative first, and the quartic runs
     away. This is the record's fermion-induced lock. D5 is flat first at no point checked.
   - The lock does not need the strong region. At weak coupling D5 stops being the first flat direction above
     f ≈ 0.95 (three families; 1.25 for one), and the compositeness trajectories stay above that below Λ_f.
   - The GW windows that the frozen rules count are formal. They form at the onset of a blow-up of the one-loop flow
     (B from 16 up to 10⁶–10⁹), and F_UV sets their place: above F_UV ≈ 100 they move up with it. Some meet R, but
     only with F_UV chosen or for a start that does not converge, and never with D5 first. GL-Z's code missed several
     of them (the D5 zero falls just before the runaway stop); they change no verdict.
   - The top is accommodated by the composition, not predicted.
   - So B1's shape-blind start needs a scalar-only pole at Λ_b with perturbative Yukawas. A composite of the decuplet
     does not supply it.
3. GL-N's referee read (§5.3 item 3). Done 7 Nov (§5.1). The rerun of the record's neutrino and leptogenesis fit at
   the in-band M_WR is Test GL-NR (8 Nov, §7.6; refereed, `working/referee_glnr.txt`).
   - Frozen verdicts: H2 and H1 ADMITTED-BEST-FIT with the record's absolute M_Δ band; P_F EXCLUDED with the band
     moving with M_WR; overall ADMITTED-BEST-FIT (the union of the classes).
   - Read with the window's own scales the window is excluded (§6.2): the moving band, the window's computed triplet
     mass and P_F's boundary at Λ_b each remove every window pass. This holds for the thermal histories; a declared
     non-thermal history readmits the window with tuned type-I fits (GL-NT, 9 Nov, §7.7).
   - GL-N's referee item 5 (an H2 pass carries over to M_WR = k m_R with vt → k vt at fixed heavy masses) holds.
   - The best-fit floor of 8.9×10¹³ GeV that GL-N used was a limit of the record's searches (GL-NR V2). So the
     sentence that stood here, "at the best-fit angles there is no admitted H2 pass in reach to carry over", was wrong.

### 6.4 Two light-Higgs tests from another session [R: the files named]

Another session ran these two tests in this folder on 6 November, each with a frozen protocol. They are recorded here;
this session did not run them.

- **GL-W, candidate 1** ("run candidate 1"; `working/GLW_PROTOCOL.txt`, `scope_w/`; no referee read was found). It
  does not include Σ, so it uses content B2 with Λ_b = 10¹⁶ GeV.
  - The bidoublet starts with its own couplings: c = λ_N A² + λ_P P² + 2s√(λ_N λ_P) AP. Two conditions must hold: D5
    flat first, and a positive matched quartic for a light H_u.
  - Two of the three cases have a GW point (λ_N = 1, patterns D and S). In each of them, 2 of the 21 grid points are
    admissible, both with s = 0.5: M_h = 133.9 GeV at λ_P = 0.03 and 143.6–143.7 GeV at λ_P = 0.1.
  - Verdict: WINDOW-EXCLUDES. The range 133.9–143.7 GeV misses 122.2–128.2 GeV.
  - At s = 1 (B1 literal) the matched quartic is negative. At s = 0 D5 is not flat first.
  - Its own reading: the positivity rule cuts off the metastable region, where 125 GeV lies (the SM needs
    λ(m_R) ≈ −0.0086). An interior s would give 125 GeV, but only with s tuned, which is a fit.
  - GL-H's control C3 reproduces its masses (133.88 and 143.59 GeV).
- **GL-H** (`glh/GLH_REPORT.txt`, `working/GLH_PROTOCOL.txt`). It was refereed in `working/referee_glh.txt` (2 MUST-FIX,
  4 SHOULD-FIX, 3 MINOR), and its verdicts stand.
  - The question: does the light Higgs with Σ work when computed self-consistently? The Yukawa fit is imposed on the
    computed lowest neutral-doublet state, and the fit is iterated.
  - Grid:
    - GL-S's nine X1 band points (Λ_b = 1–2×10¹⁵ GeV, λ_N = 0.3–3), × λ_P/λ_N ∈ {0.3, 1}, × s_b ∈ {0.5, 1}. Σ sits in
      the light-Higgs norm with Φ.
    - Two models of the PQ-breaking input (iii), each a rank-one up–down mixing at m_R.
    - 83-element PQ-neutral running, exact to first order in (iii). The 191-element basis was not run.
  - Verdicts: Higgs window EMPTY; (iv) NOT-SELF-CONSISTENT. Of 108 records, none is self-consistent.
  - Why it fails:
    - The computed lowest up-type state is Σ-dominated (Φ share 0.07–0.35). The exception is a narrow window,
      |s| ≈ 0.003, which only the B1 point (λ_P = λ_N, s_b = 1) reaches.
    - Fitting the top on a Σ-dominated state needs y ≈ 15–19 or s ≈ 95.
    - Inside the window, perturbative fixed points exist (y ≈ 0.83 or 1.45). But there the fitted Higgs is the highest
      of the four neutral-doublet states. And the matched λ(m_R) = −0.144 to −0.152 has no electroweak vacuum, because
      the dilaton exchange K²/(4B) (K ≈ 0.042, B ≈ 0.008) outweighs Λ_h ≈ 0.018 (referee).
  - Not covered: the strong limit λ_N = 10⁴, where GL-W's window and its F(0.8) survivor sit. [A] GL-W's own
    strong-limit data show both of GL-H's failure modes: the fits' Higgs is unstable at 60 of 60 points, and F(0.8)'s
    stable doublet is pure φ_d. So EMPTY was expected there as well. GL-HS has since computed it (§6.3 item 1):
    EMPTY, (iv) WRONG, with the S2 and S1 qualifications.
- **What the two add [A].**
  - Without Σ: B1's literal portal (s = 1) leaves no electroweak vacuum, and a halved portal (s = 0.5) gives
    134–144 GeV. 125 GeV needs s tuned in between.
  - With Σ: no light Higgs is self-consistent on GL-H's grid.
  - The common cause is B1's norm portal. It makes the dilaton exchange K²/(4B) as large as a tree coupling, against
    the GW coefficient B, which is only loop-sized. At the strong limit (GL-HS) the declared (iii) can cancel part of
    it near tan β = 1, but only with |E| two to four times GL-H's first-order cap.
  - Neither test lowers the count (R5).

### 6.5 Test GL-HR: what the boundary needs for a correct light Higgs (7 November 2026) [R: `glhr/GLHR_REPORT.txt`, `working/GLHR_PROTOCOL.txt`, `working/referee_glhr.txt`]

The author asked to "figure out what is needed to get the higgs right" and work backwards. GL-HR is the inverse map:
frozen at 10:25Z (prefix sha256 9436b410…), 177 boundaries at the X1 band setting (1.5×10¹⁵ GeV, λ_N = 1, 0.4D), then
L2's 36 variants. Refereed twice; all verdicts stand after the corrections.

- **Families.** L0: GL-H's boundary widened (s_b ∈ [−1, 1], λ_P/λ_N 10⁻²–10). L1: one norm per irreducible multiplet
  (Δ, Φ, Σ) with three portals. L2: small direction-dependent shifts of the light block at m_R.
- **Verdicts (frozen rules).** L0 EMPTY, L1 EMPTY, L2 EMPTY; overall OBSTRUCTED. The named obstruction is the
  first-order cap on the PQ input (iii), |E| ≤ 0.01, against M_h at the boundaries where ORDER and the band hold.
- **What each ingredient does.**
  - A separate Σ norm with an A–Σ portal fixes the composition: the lowest up state becomes pure Φ, as y_t needs. This
    gives 18 self-consistent L1 chains, M_h 88.6–151.9 GeV, but every one fails ORDER (a pure-Σ direction lies at
    V ≈ −0.0095 against V(D5) = +0.019; checked by the referee).
  - Large Φ and Σ norms with a sizeable A–Φ portal restore ORDER and the band. There the light state is self-consistent
    along the whole curve, but with |E| ≤ 0.01 the Higgs is only 95–110 GeV (scalon exchange still too strong).
- **Exploratory (cannot change a verdict).** Relaxing the cap at the best boundary (pF 0.3, q 3, sAF = sAS = sFS = 1):
  M_h rises from ~95 GeV at |E| 0.01 to 118.5 at 0.019 and 126.5 GeV at 0.029. There C1–C4 all hold: ORDER D5, M_WR
  1.12 m_R, long-lived vacuum, and (iv) of the right sign (+0.033). This is the first point in the record with all of
  them together. But E then shifts the light eigenvalue by ~30 % of Λ_h, so the first-order K, the unrun E and E's
  absence from the running are not controlled; 126.5 GeV is indicative only.
- **Requirement list [A].** (1) separate Φ and Σ norms; (2) A–Σ and A–Φ portals; (3) a PQ-breaking up–down mixing about
  three times the first-order regime; (4) the portal or E tuned to land 125 GeV. Cost: at least five boundary numbers
  beyond λ_N, plus (iii) beyond first order. Accommodation, not prediction; the count rises (R5).
- **Open.** E's running on the 191-element basis (the control that decides whether the 126.5 GeV point survives); other
  band settings; which direction wins at the L1 ORDER failures.

### 6.6 Test GL-HE: the GL-HR point with the PQ mixing computed (7 November 2026) [R: `glhe/GLHE_REPORT.txt`, `working/GLHE_PROTOCOL.txt`, `working/referee_glhe.txt`]

- **Method.** The PQ-breaking input (iii) set by PQ-charged boundary couplings at Λ_b; all 191 X-neutral quartics run at
  one loop, so E(m_R) is computed; matching exact in E. Frozen protocol, refereed (2 MUST-FIX applied).
- **Verdict (frozen rules): SURVIVES-TUNED.** At GL-HR's best boundary (pF 0.3, q 3, all portals 1), b86 = −0.096 and
  b84 = −9.2×10⁻⁴ give |E(m_R)| = 0.0283 and C1–C4 all hold: M_h = 126.2 GeV, ORDER D5 (16 random starts, referee),
  M_WR 1.12 m_R, long-lived vacuum, (iv) right sign (+0.033). E does not tilt D5; the exact K equals the first-order one.
- **Tuning.** Set by b84 (window width ~20 % of its value); the three portals need ~1.5–2.3 % (a 1 % shift in sAF moves
  M_h by ~4 GeV). Over nearby points with C1–C3, M_h runs ~109–138 GeV: 125 GeV is accommodated, not predicted.
- **Cost (R5).** 5 L1 boundary numbers plus PQ couplings (4 under the frozen count, 2 effective). The count rises.
- **Status [A].** The first self-consistent light Higgs in the record together with the D5 selection, but by fitting.
  Two-loop effects (~2–3 GeV) are comparable to the window. Not run: sig = −1 branch, other band settings.
- *Note, 11 Nov 2026 (Test GL-JN's referee, §7.10).* Inherited limits of this matching, found at A as well: with the
  one-loop B recomputed at the matching scale M_h runs from 123.4 to 128.1 GeV for scales of 0.5–2 m_R; D5 at A is a
  local minimum of the scale-invariant quartic, but the tuned tree potential has the DOUBLET-DEEPER point below it,
  and the lifetime criterion is taken on the SM quartic at the matching scale. No bounce has been computed.
- *Caution, 11 Nov 2026 (Check PP and Test GL-JN3, both refereed; §7.12).* Point A's four PQ-charged couplings are set
  for Δ_R only, so its boundary breaks the left–right parity that the benchmark assumes (6.2×10⁻⁵ on the unit sphere).
  SURVIVES-TUNED and 126.2 GeV (125.10 with dK1) hold for that boundary only. Parity fixes the partners up to one
  common phase. With real couplings and the fit re-solved at sAF = 1, A gives 115.89 GeV (partners with tied signs) or
  135.34 GeV (opposite signs), both outside the window. A parity-invariant A needs one more number fitted to M_h
  (sAF 0.979, or b84 × 1.52, on the tied completion).
- *Note, 11 Nov 2026 (Test GL-JN4, refereed; §7.13).* This entry's stage-A rule, re-applied with each coupling tied
  to its parity partner (real, tied signs), gives b84, b85, b86, b93 = 1.50, 3.40, 0.996, 1.49 times A's. With that
  direction the amplitude alone closes the fit at sAF = 1 and the light sector returns (K1 of §7.11: 124.75 GeV).
  The factor on b84 is this entry's tuned number, re-set from the same target; it is not a new prediction. Point A
  itself, in its own Majorana setting, was not rerun.

## 7. Fixes 1 and 2: Tests GL-T and GL-EB (7–8 November 2026)

After a brainstorm on §6's failures (chat, 7 Nov), the author asked to "do both fix 1 and 2 to see which work". The
brainstorm traced GL-HS's empty window (§6.3 item 1) to two mechanisms:
- a loop-soft dilaton (B ≈ 0.0085) against a tree-sized portal (K = λ_h/2 ≈ 0.045);
- the fermion lock that caps f near 0.95 (GL-Z).

Fix 1 attacks the first mechanism by dropping B3. Fix 2 computes (iii) instead of declaring it. Each test was frozen,
run by an agent, refereed independently, and its MUST-FIXes were re-checked in the main session.

### 7.1 Test GL-T (fix 1): no classical scale invariance [R: `glt/GLT_REPORT.txt`, `working/GLT_PROTOCOL.txt`, `working/referee_glt.txt`]

- **Question.** Drop premise B3 (the Gildener–Weinberg reading) and use W1's mass-term reading P1: one common
  shape-neutral mass term, plus the declared doublet tuning (v).
  - The setting: B1 at λ_N = 10⁴, content B2 + Σ, and Λ_b below GL-W's window, so that V_4(D5; m_R) > 0 and the
    dilaton has a tree stiffness B_rad.
  - Is there a controlled light Higgs at 122–128 GeV, with the cap |E| ≤ 0.01 on (iii) kept?
  - The frozen control criterion is tree unitarity in the O(248)-singlet channel at m_R: |a0| ≤ 1/2.
- **Verdict (frozen rules): UNCONTROLLED.** Frozen at 18:32Z (b8786c4a…). The referee read found 2 MUST-FIX, 6 SHOULD-FIX
  and 8 MINOR; both MUST-FIXes were confirmed with GL-T's own code (`working/main_checks/check_glt_mustfix.py`). Every
  verdict stands.
  - Window solutions exist in all four cases: M_h 122.3–127.4 GeV at Λ_b ≈ 5.7–8.3 m_R (2.6–3.75×10¹⁴ GeV), model G,
    tan β 0.02–0.5, |E| ≤ 0.007, long-lived.
  - None is controlled. a0 = 0.81–0.97 there, and no self-consistent P1 solution has a0 < 0.53. GL-W's own GW windows
    sit at a0 = 0.44–0.51, at the strict edge.
  - (iv) is MIXED overall and RIGHT at the window. R5 is NOT MET. With the lenient bound |a0| ≤ 1 the reading is
    WORKS; with the tree-level cubic it FAILS.
- **What the referee changed.**
  - The mechanism is not the one the brief expected. With the tree stiffness alone, K grows along with B_rad, so the
    exchange K²/(4B_rad) = 0.049–0.061 still beats Λ_h = 0.034–0.042 at every window solution. The window exists only
    because the one-loop correction makes the cubic coupling 21–29 % smaller, which cuts the exchange by 37–49 %. That
    correction is four to six window widths in λ.
  - The matching used two spectra: an untuned ray for B_rad and a tuned plane for the rest. Done consistently, M_h is
    about 2 GeV lower at fixed Λ_b, and the matching becomes scale-stable to about 1 GeV. A window remains in all four
    cases, but it is narrower (about 0.2–0.26 e-fold) and lower in Λ_b (upper edge about 7.2–7.4 m_R).
  - The window's lower edge is set by ORDER, and it is marginal. A pure-Φ direction lies within 0.2–0.5 % of D5 there,
    and below it at one window solution's own composition.
  - At record level: GL-H's model of (iii), used by GL-H, GL-HS and GL-T, is not SU(2)_L-invariant. The effect here is
    negligible.
- **Reading [A].**
  - Fix 1 reaches 125 GeV only where the scalar sector is at the edge of perturbative unitarity, and where the matched
    quartic is a small difference of large one-loop terms. It is not a controlled fix.
  - It also moves the scale away from W5's identification. The P1 window lies a factor 9–24 below the boost sector's
    strong range R (GL-M); GL-W's window misses it by a factor of only 1.4–1.5.

### 7.2 Test GL-EB (fix 2): (iii) computed at the strong limit [R: `gleb/GLEB_REPORT.txt`, `working/GLEB_PROTOCOL.txt`, `working/referee_gleb.txt`]

- **Question.** Keep B1 at λ_N = 10⁴ and the GW reading. Make (iii) four PQ-charged boundary couplings at Λ_b and run all
  191 couplings at one loop, so that E(m_R) is computed. Does GL-HS's tan β → 1 corner then give a feasible light Higgs?
  This uses a vendored copy of GL-HE's machinery (§6.6).
- **Verdict (frozen rules): SURVIVES-TUNED.** Frozen at 18:25Z (beda1040…). The referee read found 2 MUST-FIX,
  6 SHOULD-FIX and 6 MINOR; both MUST-FIXes were confirmed with GL-EB's own code
  (`working/main_checks/check_gleb_mustfix.py`). The other words stand as the rules' outputs: CONVERGED in λ_N,
  NO-ATTRACTOR, PQ count 4, (iv) RIGHT over the feasible records, R5 NOT MET.
  - With the frozen formula, the headline point is feasible: M_h = 125.13 GeV, |E(m_R)| = 0.030 computed, tan β 0.994,
    with ORDER, GW, band and a long-lived vacuum. There are 12 feasible records at 122.7–126.9 GeV.
  - The tuning sits in two small couplings, b84 and b85 (< 10⁻³ of the largest). Both are required: with them set to
    zero there is no fit at all.
  - The charged couplings' strong-limit exponents are exactly 24 and 528 (one-loop group theory). So the pole region
    rescales every PQ-charged direction by the same factor and selects none: (iii) stays several numbers.
- **What the referee changed.**
  - The matching formula GL-EB inherits from GL-HS omits the one-loop correction dK1 to the cubic coupling between the
    dilaton and h². In the GW reading B is itself one loop, so this term is of the same order as Λ_h.
    - At the headline point dK1 = +0.19 K, and M_h falls from 125.1 to 110.8 GeV (109.4 GeV with the tuned stiffness).
    - GL-HS's formula is not scale-stable: it gives 138 to 78 GeV for μ = m_R/2 to 2 m_R. The corrected one gives
      109–114 GeV.
    - With the correction, one of the 23 candidate records stays in the window: P1 at |E(m_R)| ≈ 0.039, 122.6–123.1
      GeV, at the lower edge and inside the remaining theory error. The second corner point (P2) has none.
  - (iv): the PQ-charged couplings give the coloured Σ states a holomorphic mass block, which couples conjugate sectors
    and which GL-HS's iv_at does not see. At the headline point Δ_iv (CW) is +0.003, not +0.018, and the tree value is
    negative. The word RIGHT stands.
- **Reading [A].** With the corrected matching, fix 2 reaches the Higgs window at most at its lower edge, on one corner
  point, at |E(m_R)| ≈ 0.04, with four PQ boundary numbers (two of them tuned). It is an accommodation, generic to
  left-right-symmetric Pati–Salam; nothing is predicted.
- *Caution, 11 Nov 2026 (§7.12).* Computed on PQ-charged couplings set for Δ_R only, without their parity partners,
  and not rerun with them. The one record on the lower edge is at risk [A: a referee's inference; nothing computed].
- *Note, 11 Nov 2026 (§7.13).* Test GL-JN4 does not cover this entry: its four couplings come from its own 4 × 4
  solve. Whether the same solve with tied columns restores the record on the lower edge is not computed; at §7.11's
  K1 a tied boundary costs 0.1–0.2 GeV even with E(m_R) restored [E].

### 7.3 Which fix works [A]

Neither works cleanly.
- **Fix 1 (GL-T)** reaches 125 GeV without enlarging (iii), but only near the Landau pole, where the singlet-channel
  amplitude is 0.8–0.97, and only through a one-loop correction four to six window widths in size: UNCONTROLLED.
- **Fix 2 (GL-EB)** is under perturbative control at m_R (a0 = 0.48), but with the corrected matching it reaches the
  window only at its lower edge on one corner point, inside the theory error. It costs four PQ numbers, two of them
  tuned.
- Neither lowers the count of declared inputs (R5).
- The one-loop dilaton–h² cubic decides both outcomes, with opposite signs. In GL-T (the P1 reading) it is −0.21 to
  −0.29 K and raises M_h by tens of GeV. In GL-EB (the GW reading) it is +0.05 to +0.24 K and lowers M_h by 4–19 GeV.

**Record-level findings (from the two referee reads; the other session's files are not edited).**
1. GL-HS's matching formula omits dK1 in every record that uses it in the GW reading: GL-H, GL-HS, GL-HR, GL-HE, GL-SQ
   (§6.7, through GL-HE's `full_record`) and GL-EB.
   - Its size is −0.039 (P1) and −0.012 (P2) in λ(m_R) at GL-EB's corner. GL-T found −0.005 and +0.017 at GL-HS's two
     bulk records.
   - The EMPTY verdicts at λ(m_R) ≈ −0.15 do not change.
   - The other session's results near the window, checked in the main session on 8 Nov
     (`working/main_checks/check_dk1_other_session.py`, with that session's own code read-only plus GL-T's Wplane):
     - At GL-HR's L1 boundaries (λ_N = 1–3) dK1 is small, +0.02 to +0.075 K, and moves M_h by −0.4 to −2.1 GeV.
     - GL-HE's A point goes from 126.21 to 125.10 GeV, still in the window and long-lived. Its (iv) is unchanged: the
       coloured holomorphic block there is 6×10⁻⁶.
     - GL-SQ's seven C1–C3 points span 118.0–131.9 GeV (was 119.2–132.7). Four are in the window, as before, but the
       set changes: (pF, q) = (0.533, 1.69) drops to 120.2 GeV and (0.169, 5.33) enters at 127.8 GeV.
     - GL-HR's exploratory 126.5 GeV (declared E) is the uncontrolled version of GL-HE's A point and is superseded by it.
     - So the large shift is specific to B1's strong-limit corner (GL-EB: dK1 = +0.16 to +0.24 K). The other session's
       accommodations stand, to within about 1–2 GeV.
2. GL-HS's iv_at reads the coloured mass from the Hermitian sector blocks only. That is exact without PQ-charged
   couplings (GL-H, GL-HS, GL-HR). With Σ Σ-type charged couplings (GL-HE, GL-SQ, GL-EB) the holomorphic block must be
   included.
3. GL-H's model of (iii), Re(E z_u z_d), is not SU(2)_L-invariant (GL-T's referee); the effect on M_h was 0.01 GeV in
   GL-T.
4. GL-T's ray used an untuned spectrum for the radial stiffness (GL-T RC2). In the GW reading the same correction to B
   is small (2–3 %; GL-EB RC3).

### 7.4 After §7.3: Test S2 and the write-ups (8 November 2026) [R: `../spectral_conditions_s2_2026-11-08/REPORT.txt`, `PROTOCOL.txt`, `referee_s2.txt`]

The author asked to "check the results from the other session and see what the state of things is, and where we can go
from here". §7.3 has the check. The main session then recommended S2 (the one untested survivor of the other session's
state-principle scoping, `../state_principle_scoping_2026-11-07/`) together with a write-up update, and the author
answered "yes, let's do your recommendations".

- **Test S2.** Do the Dąbrowski–Sitarz Hodge condition and the second-order condition, imposed on the Pati–Salam
  finite Dirac operator, single out D5 among the record's 14 Majorana orbits?
  - Frozen at 11:09Z (81132438…). The referee read found 0 MUST-FIX, 4 SHOULD-FIX and 9 MINOR, all applied below the
    protocol's marker and in the report. Every verdict stands.
  - Frozen reading, on A_PS: BLIND (all fail), D5 included, for one family and for three. This follows from three
    theorems:
    - the Hodge condition contains the first-order condition;
    - every nonzero Majorana block breaks the first-order condition on A_PS;
    - the second-order identity has a block that only the Majorana term reaches, and it forces that term to zero.
    So the frozen outcome was fixed before any run; on A_PS these conditions are used outside the papers' setting.
  - Pre-registered reading V-EQ (each orbit on its own first-order-reduced algebra):
    - the Hodge condition passes D5 and two charge-breaking rivals, CB and CB(1/2);
    - the second-order condition passes 12 of 14;
    - D5 is told apart from CB only by the reduced algebra's dimension, which is the record's own premise D5.
  - Post hoc: the real (not complexified) Clifford algebra passes D5 alone. Within the orbits that pass the complex
    reading it is exactly "rank one in SU(2)_R", the first clause of the crux's Assumption ass:vacuum. It is input (i)
    restated, and it uses an algebra that both cited papers explicitly complexify.
  - Rule R5: net 0 in both readings. Of the scoping's survivors, S1 (MPP) and now S2 are closed; S3 (gauge-loop
    self-consistency) remains, very weak, with its simplest form already failed (W4/W6). *14 Nov (record update): Test MPP (`mpp/MPP_REPORT.txt`, 7 Nov), which closes S1, is unrefereed: no referee read of it was found; Test S2 is refereed (`../spectral_conditions_s2_2026-11-08/referee_s2.txt`).*
- **The crux paper.** Remark `sign:neutral` and the sentences that summarise it now carry §§6–7, refereed (4 MUST-FIX,
  9 SHOULD-FIX, 14 MINOR, all applied). The build is clean at 84 pp. See `crux_paper/README.md`, 8 Nov.
- **The vacuum-selection note** (`../vacuum_selection_note_2026-11-07/`, another session's) is not edited. Its proposed
  update is `VACUUM_NOTE_EDITS_PROPOSED.md` in this folder.

### 7.5 Where could B1 come from? A scoping (8 November 2026) [R: `../b1_origin_scoping_2026-11-08/SCOPING_REPORT.txt`; not refereed, main-session spot check]

The author asked whether to try S3 or something different. The main session advised against S3 (prior about 2 %; its
simplest form failed in W4 and W6; GL-M's miss). The author chose "both options": this scoping, and Test GL-NR (§7.6).

- **Verdict: nothing survives.** B1 stays declared, so input (i) stays an input. Rule R5 is not met.
- **The norm observation (THEOREM, checked numerically).** For every scalar that is an inner fluctuation of D_F, the
  kinetic, mass and curvature terms share one Gram matrix, with no cross terms between multiplets. So in canonical
  normalisation tr D_F² is a universal multiple of the total norm, and (tr D_F²)² has exactly B1's equal-weight form.
  - But the record's D_F carries only Φ, Δ_R and the sextet (6,1,1)_R (80 real fields). A ν_L Majorana line would add
    Δ_L and a second sextet; a 126-type Dirac seed along B−L would add the (15,2,2).
  - The spectral action has no double-trace term. Its own quartic depends on shape, 5–240 times GL-HS's tolerance, and
    the f₀ lock ties it to the gauge kinetic terms.
- **Every induced square has the wrong sign (THEOREM).** A sector that couples to the scalars only through the norm,
  with a positive measure, gives a concave induced potential: the heavy singlet, the dilaton (−B²/4A) and the fuzzy
  induced action (−N²/48) are cases. Fermions could give the right sign, but strict K2 excludes Pati–Salam-neutral
  fermions.
- **The other candidates are closed.**
  - A U(1) D-term needs supersymmetry, which strict K2 excludes; the only equal-charge U(1) is W1's PQ.
  - There is no O(N) ultraviolet fixed point for scalars alone (triviality), and Litim–Sannino's has a negative double
    trace.
  - Gravity with many species needs 0.9–2.6×10⁶ species, against the construction's 144–412.
  - A named fermion-loop compositeness sector (about 2000 extra Weyl fermions) is MODEL-BUILDING; (tr D_F²)² put in by
    hand, or a maximal-symmetry principle, restates B1.
- **The coincidence (rule fixed at 16:22Z, before the computation).** With the (15,2,2) in the running, the Pati–Salam
  gauge couplings meet at 1.08×10¹⁵ GeV at one loop (NEAR, a factor 1.41 below the window) and at 1.00×10¹⁵ GeV at two
  loops (MISSES, a factor 1.515). W2 already had both numbers. Even a match would tie only Λ_b to the spectral cutoff,
  not supply B1.
- **Main-session spot check.** The T4 rule's file predates the T4 code. The meeting scales reproduce W2's output
  exactly. The trace and sign checks reproduce in the scoping's outputs.

### 7.6 Test GL-NR: the neutrino and leptogenesis fits at the window's M_WR (8 November 2026) [R: `glnr/GLNR_REPORT.txt`, `working/GLNR_PROTOCOL.txt`, `working/referee_glnr.txt`]

Option 2 of the author's "both options" (§7.5). Frozen 95dec6a7 at 16:45:03Z, before any decisive number. Refereed with
the referee's own frame and reader: 2 MUST-FIX, 5 SHOULD-FIX, 4 MINOR. Both MUST-FIX items and two SHOULD-FIX numbers
were re-checked in the main session with GL-NR's own code (`working/main_checks/check_glnr_mustfix.py`,
`check_glnr_should.py`). The corrections X1–X7 are below the protocol's marker.

- **The question.** The record's neutrino and leptogenesis fits (Tests BAU, BAU-S, BAU-D; type I + type II) were run at
  M_WR = m_R. The window has M_WR = k m_R with k = 1.11–1.70, and M_3 ≤ m3max(k) = 0.5681 k m_R/g_R. GL-NR reruns the
  fits there, with M_WR = k m_R as run-time overrides of the record's code: 24 targeted searches and 4,859 evaluations.
- **The frozen verdicts stand.** With the record's triplet band fixed at [m_R/3, 3 m_R] ("absolute"), H2 and H1 are
  ADMITTED-BEST-FIT: 15 window-pass points, two of them at the best-fit angles, both from the targeted searches. With
  the band moving with M_WR, P_F is EXCLUDED (search-based). Overall (the union): ADMITTED-BEST-FIT.
- **Read with the window's own scales, the fits exclude the window [R: referee items 1–2, re-checked].**
  - B1 makes the quartic shape-blind at Λ_b. The parity-odd couplings that induce the triplet's vev are charged under
    a separate rephasing of each multiplet and the norm is not, so they vanish there (THEOREM, given B1). That puts
    the type-II coefficient's boundary at Λ_b ≈ 30 M_WR, not in the record's band up to the Planck scale. Then none of
    the 79 window-pass evaluations stays inside its size window (margins 0.35–0.60), and readmission would need that
    boundary 12–22 times higher. Four referee searches in this reading find no strict pass.
  - Every absolute-band window pass needs M_Δ = 0.20–0.30 M_WR. But the window computes its scalar masses: every heavy
    scalar except the scalon lies at 0.635 M_WR or above (ESTIMATE, tree level at μ*). There every pass fails by a
    factor 4.5 or more. The record's band is declared around the breaking scale, so the moving band is the reading to
    lead with.
  - The moving band alone excludes the window only thinly: by 6 % in M_3 with the angles free, off GL-NR's k grid
    (12 % on it), which is a factor 1.25 in the size window. Six referee searches in Test BAU-D's light-pass cells find
    no lighter pass.
- **H1 is not an edge effect [R: referee item 3].** The referee found H1 window passes below the cap (M_3/m3max
  0.846–0.965), so under the frozen rules neither history rests on the running of f and g_R. They fail X1 and X2 like
  the rest.
- **GL-N's TENSION was a search floor [R: V2, referee item 4].** At M_WR = m_R itself the two new best-fit points are
  admitted passes, in H2 and in H1, with M_3 = 6.6×10¹³ and 8.1×10¹³ GeV. That is below the 8.9×10¹³ GeV floor GL-N
  used, and below the record's H1 floor of 1.08×10¹⁴. So GL-N's TENSION, as a comparison of masses, was wrong; §5.1,
  §6.2 and §6.3 item 3 are corrected. Its conclusion, that the best-fit neutrino side does not fit the window,
  survives for the reasons above.
- **Edges.** The best-fit points sit on three edges at once: vt on the reconstruction's existence edge, the H2 producer
  at the tail edge z_start = 3, and M_3 at the search cap. Test BAU-E's z_start > 2 check was not run on them.
- **R5: not met.** It is a cross-check that can only remove the window, generic to left–right-symmetric Pati–Salam with
  type-I + type-II seesaw. Under the window's own premises it does remove it, as protocol s.9 allowed.
- **Main-session check.** GL-NR's reader and stored windows (reproduced to 2×10⁻¹⁵), with an own linear interpolation
  of Λ_b in k: 0 of 79 inside at Λ_β = Λ_b (margins 0.352–0.596; 0.360–0.598 with the top at the largest Λ_b of any
  window row). `eval_fixed` with the record's Λ band reset to Λ_b excludes all 7 best-fit window-pass evaluations by
  size. M_Δ,max = 0.197–0.298 M_WR; the scalar floor is 0.6349–0.6555 M_WR, in W1's canonical coordinates; the largest
  margin there is 0.221. The referee's five below-cap H1 passes and its off-grid gap point (margin 1.0018 at
  k = 1.2375) reproduce exactly in GL-NR's frame.
- **The vacuum-selection note** (another session's) states GL-N's floor in its item 5. A replacement is proposed as E6
  in `VACUUM_NOTE_EDITS_PROPOSED.md`; the note itself is not edited. The crux paper does not state GL-N's tension and
  is unchanged.
- **9 Nov pointer.** The exclusion holds for the thermal histories H1 and H2 and for the record's type-II-dominated
  passes. Under X1 + X2, type-I fits exist inside the window, and they pass with a declared non-thermal history
  (Test GL-NT, §7.7).

### 7.7 Test GL-NT: non-thermal leptogenesis at the window, under X1 + X2 (9 November 2026) [R: `glnt/GLNT_REPORT.txt`, `working/GLNT_PROTOCOL.txt`, `working/referee_glnt.txt`]

On 9 Nov the author asked whether a pre-big-bang state could supply the vacuum input. The record closes that: initial
orientations do not survive inflation (X92; §2.1(c)). The one early-universe choice the record declared and never
varied is the leptogenesis history, and §7.6's exclusion is a shortfall in the asymmetry. GL-NT asks whether a declared
non-thermal history readmits the window. Frozen 6780e5d1 at 18:04:49Z, before any decisive number. Refereed with the
referee's own code: 0 MUST-FIX, 6 SHOULD-FIX, 7 MINOR; the verdicts stand. The main session re-checked the referee's
numbers from GL-NT's stored outputs (`working/main_checks/check_glnt_referee.py`) and corrected one, the type-II share.
The corrections are below the protocol's marker (Y1–Y8).

- **Gate K0: under its own premises the window has neutrino fits.** With X1 and X2, every k and both angle settings
  give fits inside the window's cap: 288, all type-I points (branch class 8), with M_1 ≈ 10⁴–3×10⁶, M_2 ≈ 10⁹–3×10¹¹
  and M_3 = 2.4–15×10¹² GeV. The type-II term is 4×10⁻⁶–4×10⁻⁴ of the heaviest light mass. The fits hold in every
  reading of the triplet band [R: referee item 1].
- **They are tuned.** N_2 and N_3 each give 0.8–2.4 eV to the light mass matrix and cancel to about 0.05 eV. K_2 ≈ 10³
  is the same fact [R: item 6; re-checked; THEOREM for a rank-one term].
- **The thermal histories fail.** Under H1 and H2 these fits give no strict pass (largest R_lo 3×10⁻⁶ against 0.98).
- **A declared non-thermal history readmits them: READMITTED-BEST-FIT** (READMITTED-ANGLES-FREE as well). An inflaton
  decays into N_2 pairs at T_RH ≈ 3–9×10⁹ GeV, with m_φ just above 2M_2 (about 10¹¹ GeV) and a branching ratio of about
  2×10⁻³. Inside GL-W's computed window the smallest branching ratio is 2.3×10⁻³ at the best-fit angles (k = 1.25) and
  1.4×10⁻³ with the angles free (k = 1.40); the k = 1.1312 rows lie below the window [R: item 3]. The ratio grows in
  proportion to m_φ and stays ≤ 1 up to m_φ ≈ 10¹⁴ GeV.
- **What it rests on** [R: items 2, 4, 5]:
  - counting the inflaton's decay product as core, a pre-registered choice; the record's tail rule read literally would
    admit no row;
  - T_RH ≲ M_2/12 (BR_req 0.80 at z_p = 10, 1.4×10⁻³ at z_p = 15);
  - an inflaton outside B1's norm and B3's sector, as J9's declared inflaton already is; strict K2 and B2 hold;
  - D5 surviving inflation, not computed: H_inf below GL-I's bound (0.9–1.4×10¹³ GeV at ξ = 1/6) and, with the
    coupling at threshold, a small-field inflaton. The coupling shifts N_2's Majorana coupling by λφ/v_R, which reaches
    GL-Z's limit of 0.95 at φ ≈ 2×10¹⁶–3×10¹⁷ GeV.
- **The R² scalaron does not do it by itself.** At its mass (3×10¹³ GeV) the branching ratio must be ≥ 0.25 inside the
  window. A pure scalaron gives at most about 4×10⁻³, and an R² plateau breaks GL-W's own inflation bound, as Test QG-I
  found (J9) [R: item 4].
- **What changes.** §7.6's "read with the window's own scales, the fits exclude the window" holds for the thermal
  histories and for the record's type-II-dominated passes. With a declared non-thermal history, tuned type-I fits
  readmit the window. The neutrino side returns to "(i) CONDITIONAL on B1–B3", now also conditional on the declared
  history (four declared parameters where H2 had one) and on the window between GL-W's f grid values (very likely the
  same; ARGUED).
- **R5: not met.** Count-neutral as an item: it removes an exclusion, not an input. Generic to left–right-symmetric
  Pati–Salam with type-I + type-II seesaw and non-thermal leptogenesis.
- *Note, 11 Nov 2026.* Run at point A in Test GL-JN (§7.10): joint with A's vacuum, Higgs and (iv) by the frozen
  rule, with the Higgs mass on the window's lower edge at the rule's candidates.
- *Note, 11 Nov 2026 (scoping RHF, refereed; `../reheating_field_scoping_2026-11-11/REPORT.txt`,
  `working/DISPOSITIONS_RHF.txt`, which takes precedence).* The history's field is not one of the model's scalars.
  It needs Γ_total = H(T_RH), about 1e-10 of its mass or less. The scalon's own decay into the producer exceeds
  that by 26.5 z_p², at least 1.1e3 over every stored admitted row (NUMERICAL); the heavy scalars are wider
  still; input (iii) is explicit breaking with no PQ field. GL-NT's alternative coupling (a renormalisable
  portal with mixing into the radial mode; its report) is closed by the same vertex. An outside gauge singlet works with two
  non-zero numbers (its mass between 2M_2 and 2M_3, one dimension-five coupling), plus a declared flavour
  alignment, every renormalisable portal declared zero (mixing with the scalon below 7e-7 to 4e-8) and a declared
  domination; the admission rule bounds η_B and does not fix it. R5 not met. Not computed by anyone: a supercooled
  Gildener–Weinberg transition, excluded by SPEC J9 as a requirement and by its reheating to 1.4e13 GeV.

### 7.8 Tests IRU and QFP: can the quartics be other than declared? (9–10 November 2026) [R: `../ir_universality_2026-11-09/FRAMEWORK.md`, `working/IRU_PROTOCOL.txt`, `working/referee_iru.txt`, `working/DISPOSITIONS_IRU.txt`; `../quartic_qfp_2026-11-10/FRAMEWORK.md`, `working/QFP_PROTOCOL.txt`, `working/referee_qfp.txt`, `working/DISPOSITIONS_QFP.txt`]

On 9 Nov the author asked for a new framework to test. Two were proposed, each drops B1 and asks whether the flow
itself fixes the quartics. Both use W1's engine (content B2 with the bidoublet, no (15,2,2)), both were frozen before
any decisive number, and both were refereed with the referee's own code on 10 Nov. Committed ac35022.

- **Test IRU: a generic strongly coupled scalar sector. IRU-SPLIT, and its kill condition fires by one start.**
  - No infrared-free fixed ray of the 37-coupling scalar flow is stable (29, 99 and 556 solutions in the three
    subspaces; at least 7, 13 and 25 unstable directions). The flow is a gradient flow, and 3000 random starts per
    subspace all end on runaway rays [NUMERICAL].
  - From the two ensembles run, D5 is the first flat direction in 1 of 48 starts. The pooled 95 % limit is about 10 %.
  - The strong limit adds nothing: the scalar flow is homogeneous, so the exit does not depend on the size of the
    start. This agrees with GL-EB's A1 (shape couplings are not washed out).
  - Beyond the protocol (the referee; 8 to 16 starts per ensemble): the D5 rate depends on the measure and on the
    distance from B1. Close to B1 in the flow's own metric it is up to 3 of 12. The basin has not been sized.
    *10 Nov, later: sized along 64 directions by Test B1T (§7.9).*
- **Test QFP: quartics at an infrared quasi-fixed point of the gauge and Yukawa couplings. QFP-NONE.**
  - Along a field direction the flow of the quartic is a convex quadratic in the 37 couplings. Its minimum is
    positive at all twelve coupling sets tested (0.07 to 0.25 for one direction; 0.29 along D5 at the central point).
    So the one-loop quartic beta function has no real zero there, whatever the quartics are [COMPUTER-ASSISTED].
  - The same holds for fixed ratios c = ρh with h = g4², gR², f², y3² running.
  - It is a statement about coupling ratios. With the Yukawa couplings dominant an infrared-stable zero exists (at
    W1's gauge couplings, f ≈ 3.6–4, above √(4π)); its potential is unbounded below and D5 is among its highest
    directions.
  - A by-product for this note: at the central point the quartic along D5 falls towards the infrared at a rate of at
    least 0.28/(16π²) per e-fold whatever the 37 quartics are. That extends W1's "V₄(D5) < 0 at m_R" from B1 starts
    to all starts, as a bound; it is weak (it forces an exit between 10¹⁶ GeV and m_R only for V(D5) ≤ 0.010).
- **What changes here.** Nothing in §§6–7's verdicts. §6.3's "only B1 keeps a D5 vacuum, and B1 is an unstable ray"
  now has the full coupling space behind it for starts far from B1. B1 stays a premise.
- **R5: not met**, for both. FD §9.2 row 7 is updated.

### 7.9 Test B1T: how exactly must B1 hold? (10 November 2026) [R: `../b1_tolerance_2026-11-10/working/B1T_PROTOCOL.txt`, `working/referee_b1t.txt`, `working/DISPOSITIONS_B1T.txt`]

Run at the author's request ("Both in parallel", 10 Nov), next to the large-N_F scoping (FD §9.2 row 6). It uses W1's
engine: content B2 with the bidoublet, no (15,2,2), Λ_b = 10¹⁶ GeV. The protocol was frozen (acb7e82b) before any
tolerance was computed, and the test was refereed with the referee's own code on 10 Nov (1 MUST, 9 SHOULD, 8 MINOR,
all applied below the protocol's marker). Not committed.

- **Design.** The start is λ_N(c_N + ε|c_N|_M e), where M is the metric that makes the scalar flow a gradient flow
  and e runs over 64 parity-even directions. ε\* is the largest ε at which D5 is still the first flat direction
  above m_R.
- **Verdict: B1T-NARROW** (frozen rule: 10⁻⁴ ≤ ε_min < 10⁻² at λ_N = 1; prior 50 %).
  - ε_min = 3.2×10⁻³ over the 64 directions, median 1.8×10⁻². Along the normal of the nearest face it is 2.9×10⁻³
    (referee).
  - The referee's linearised minimisation over all directions finds nothing nearer, and the 40 basis results exclude
    a flat face below 7×10⁻⁴ [NUMERICAL]. The word would change only below 10⁻⁴.
- **Scaling.** ε_min falls as λ_N^(−0.92) between λ_N = 0.1 and 10⁴, so the absolute departure λ_N ε_min stays at
  2.3–5.6×10⁻³ |c_N|_M. At λ_N = 10⁴ it is 5.6×10⁻⁷. That is the order of GL-HS's "about 10⁻⁶" (§6.3) but not the
  same quantity: GL-HS's figure is an estimate for one coupling in the content with the (15,2,2).
- **What the number is (the referee's MUST-FIX).** It is the distance from B1 to the nearest face of the region of
  D5-first starts. It is not the size of that region.
  - The nearest faces are the bidoublet's. With everything else neutral, the bidoublet's quartic may be lowered by
    7–8 % and raised with no failure found; the portal may be raised by 4 % and at least halved.
  - Along the family λ_N A² + λ_P P² + 2s√(λ_N λ_P) AP the region reaches M-distances 0.10–0.33 from B1: D5 is first
    at the perfect squares (s = 1) with λ_P/λ_N from 0.1 to 2. §6.4's GL-W (candidate 1) had three of these points.
  - So a start that is shape-neutral to ε_min is sufficient for D5, not necessary.
  - The main session reran this finding with its own script, a larger search and a saddle check
    (`working/main_check_b1t/`): five far points D5-first, two not, the face at 2.90–2.93×10⁻³, the 7.3 %.
- **Limits.**
  - One loop, near the pole. The numbers are in M; in the Euclidean norm of the 37 coefficients 63 of 64 tolerances
    are 1 % or more.
  - The fast outcome test cannot see D5 turning into a saddle. That affects 4 of 256 recorded passes, none of which
    carries a quoted figure.
  - Seven of the 64 failures at the window are D5 no longer going flat above the fixed scale m_R, which is a
    statement about the scale.
  - Not done: the same sizing with the (15,2,2), where the window sits; a tolerance for the window's numbers (μ\*,
    the light doublet) and not only for D5 coming first.
- **What changes here.** §6.3's "B1 … must hold to about 10⁻⁶" is the relative figure at the strong limit. At the
  window B1 lies in a region of D5-first starts, 0.3 % in M from its nearest face. The declared item is a start in
  that region; B1 is one point of it. Nothing in §§6–7's verdicts changes.
- **R5: not met.** A declared region is one declared item, as a declared ray is.

### 7.10 Test GL-JN: the non-thermal neutrino history joined to point A (10–11 November 2026) [R: `../gl_joint_nt_2026-11-10/gljn/GLJN_REPORT.txt`, `working/GLJN_PROTOCOL.txt`, `working/referee_gljn.txt`, `working/DISPOSITIONS_GLJN.txt`]

Run at the author's request ("do both neutrinos at point a, and bau-d and m-j", 10 Nov). The record had the window's
pieces separately: point A (§6.6) with three equal Majorana couplings 0.4, and GL-NT's hierarchical fits (§7.7),
never run at A. GL-JN asks whether one point on A's boundary has all six of: a GW point in the band; D5 first and a
local minimum at its flat point; a self-consistent Higgs in the window with dK1 and a long-lived vacuum; (iv) of the
right sign; an H3-admitted fit in the point's own frame; and Majorana couplings in the running equal to the fit's to
2 %. The protocol was frozen (6f07ed94) after the controls, and the test was refereed with the referee's own code on
11 Nov (0 MUST, 8 SHOULD, 9 MINOR, all applied). The dispositions file takes precedence. Not committed.

- **Verdict (frozen rule; stands after refereeing, with changes): GL-JN-JOINT (re-tuned 1), with the Higgs mass on
  the window's lower edge and unresolved at the rule's candidates.**
  - Three of the four candidates (f₃ = 0.043–0.075, M₃ = 4–7×10¹² GeV) have all six after one iteration: M_WR =
    1.154 m_R; D5 first (36 and 44 starts) and a strict local minimum modulo the gauge orbit (the referee's Hessian);
    (iv) +0.031; BR 2.1–3.9×10⁻³; T_RH 3–5×10⁹ GeV; closure −0.08 %.
  - The re-tuned number is the amplitude of A's four PQ-charged couplings, 0.973 → 0.812. The third-family fit fixes
    it, as in GL-HE. With A's boundary untouched the top Yukawa coupling is off by 11 %.
  - M_h with dK1 is 122.29 GeV, 0.09 GeV above the record's edge 122.2. At the same inputs the engine's second GW
    convention gives 122.21 and exact heavy spectra 122.42; the missing half of the N₃ threshold adds about +0.2;
    one standard deviation of M_t or α_s gives 121.5 or 121.3; the scale of the one-loop coefficient B moves M_h by
    4.3 GeV per e-fold. This order of calculation cannot tell the pass from a fail.
  - The fourth candidate (f₃ on GL-NT's cap) stops at the neutrino side; without the cap its closure fails by 2.7 %.
- **The trend, and a post-hoc reading.** On A's boundary family M_h rises with f₃: 122.3 GeV for every f₃ below
  0.08, 123.1 at 0.24, 125.5 at 0.44, 127.5 at 0.57. The frozen rule's smallest-BR picks have a small f₃ and so
  land on the edge; they are also tuned type-I points (N₂ and N₃ cancel by 13–22 in the light masses). X5, chosen
  after the first results (f₃ = 0.444, M₃ = 4.2×10¹³ GeV), has all six at iteration 0, with M_h = 125.50 GeV,
  amplitude 1.006, BR 2.2×10⁻², T_RH 5×10⁸ GeV and a cancellation of 2.2. It cannot carry the word.
- **Side results.**
  - The couplings that induce the left triplet's vev vanish at Λ_b at A by a rephasing of Δ_L, and the Yukawa box
    alone generates them, at 0.63 of the coefficient the neutrino side uses (inside its band). So §7.6's X1 holds
    at A's boundary too, and BAU-S's P_F formula is checked in sign and, for one family, in size.
  - The matching holds half of a heavy neutrino's leading log (it projects the see-saw block). At A this is
    immaterial (−0.04 GeV).
  - Every point of the GL-H line (§6.4–§7.2) with λ(m_R) < 0 has the record's DOUBLET-DEEPER point below D5 in the
    tuned tree potential: 4(Λ_h − K²/4B) < 0 implies K²/4Λ_h > B/2. At C1 it is 2.8 times deeper. "Long-lived" is
    GL-H's criterion on the SM quartic, whose worst point is the matching scale itself. No bounce has been computed
    in the two-field potential; a Fubini estimate gives an action of about 1500 (C1) and 3000 (A) against the 400
    needed [E]. *Correction, 11 Nov (GL-JN2's referee, §7.11):* 400 is the electroweak-scale figure; GL-H's
    criterion read at m_R asks 511, so the factors are 2.9 (C1) and 5.9 (A). The estimate is for the SM-like
    direction, not for the two-field path.
- **What changes here.** §7.7's "not run at A" is closed as an accommodation: the non-thermal history and point A
  are compatible on A's boundary family once the amplitude is re-solved. There is room in M_h only if the fit's
  heaviest Majorana coupling is about 0.35–0.49 (an estimate resting on one post-hoc point). The thermal route at A
  is another session's Test GL-J (`../gl_joint_2026-11-10/`).
- **R5: not met**, by construction. One accommodating benchmark. Against A the count rises: the fit's flavour
  parameters and H3's four numbers replace one Majorana number. Nothing is predicted.
- **Not done.** A pre-registered rerun whose candidate rule does not prefer a small f₃, closed to iteration 1; two
  loops; the bounce. The engine's Majorana matrix is diagonal and is not the fit's. GL-NT's limits are carried.
  *Note, 11 Nov:* the rerun was done the same day: §7.11.
- *Caution, 11 Nov (Check PP and Test GL-JN3; §7.12).* The verdict and 122.29 GeV hold on point A's parity-breaking
  boundary only (§6.6). No candidate of this test has been rerun with the parity partners; by Check PP the amplitude
  alone cannot hold the window there.
- *Note, 11 Nov (Test GL-JN4, refereed; §7.13).* GL-JN4 reran §7.11's candidates only. On the tied completion with
  the rule's direction K1 lost 0.17 GeV against the stored boundary; this entry's candidate at 122.29 GeV would then
  sit near 122.1, at or just below the window's lower edge [E from K1's shift; not computed]. The word of this entry
  has no counterpart on a parity-complete boundary.

### 7.11 Test GL-JN2: the rerun at a heavier third neutrino (11 November 2026) [R: `../gl_joint_nt2_2026-11-11/gljn2/GLJN2_REPORT.txt`, `working/GLJN2_PROTOCOL.txt`, `working/referee_gljn2.txt`, `working/DISPOSITIONS_GLJN2.txt`]

Run at the author's request ("Yes, run it", 11 Nov) to settle the Higgs margin that §7.10 left on the edge. The
candidate rule was fixed in advance: the admitted fits whose third Majorana coupling is nearest point A's own 0.40,
from a pool of GL-JN's 17 fits plus the fits of four new-seed searches; every candidate closed to iteration 1; ORDER
from 44 starts with a new seed and the Hessian's zero modes counted; the Higgs mass graded "with room" under a fixed
list of variations. The protocol was frozen (cb09fa73) after the controls, and the test was refereed with the
referee's own code (0 MUST, 4 SHOULD, 10 MINOR, all applied or noted). The dispositions file takes precedence. Not
committed.

- **Verdict (frozen rule; stands after refereeing, with changes): GLJN2-JOINT-ROOM (re-tuned 1).** At K1 the Higgs
  mass with dK1 is 124.92 GeV, 0.3 GeV below the window's centre. "Room" is room against the engine's two
  conventions, exact heavy spectra and one standard deviation of M_t or α_s. The scale of the one-loop B is left to
  the window and nearly fills it.
  - The pool: 54 admitted fits, 50 distinct, 13 with f₃ in [0.20, 0.568]. Both candidates are new-seed fits: K1
    (f₃ = 0.411 in A's frame, M₃ = 3.85×10¹³ GeV) and K2 (0.425). X5 is the third nearest and was not run.
  - K1 at iteration 1: M_WR = 1.144 m_R; amplitude 0.9716 (A: 0.9734); D5 first from two independent sets of 44
    starts; (iv) +0.0336; BR 2.18×10⁻², T_RH 5.6×10⁸ GeV; closure +0.01 to +0.03 % at the fit's own vt, +0.05 to
    −1.5 % across P_F's window. K2 has all six too (125.12 GeV).
  - M_h with dK1 at K1 (GeV): 124.92 frozen; 124.87 in the engine's other convention; 124.88 with exact spectra;
    124.83 with both; 125.69 / 124.16 for M_t ± 0.30 GeV; 123.95 / 125.89 for α_s ± 0.0009. Both unfavourable
    together: 123.2.
  - The scale of B (reported, not graded): 123.20 GeV at 0.5 m_R, 127.95 at 2 m_R (K2: 128.10), 128.46 at 2.2 m_R,
    which is outside. The band is 3.4 GeV per e-fold, as wide as the window, and unchanged in kind from §7.10.
- **What is new, and what is not.** The Higgs mass at this f₃ followed from §7.10's trend to 0.001 GeV (a line in
  f₃² through X5 and K2), so it was not blind in substance. K1, K2 and X5 are one family of fits, found by four
  seed sets of four at the best-fit angles; this is not a second, independent point. New and blind: the closure in
  the point's own frame, ORDER and the Hessian there, the M_t and α_s re-solves, and the neutrino side at
  iteration 1. These fits are not tuned type-I points: N₂ and N₃ cancel by 2.3, against 13–22 in §7.10.
- **Objects of two phrases.** "Strict local minimum" is of the scale-invariant quartic before the doublet tuning
  (ten zero modes = nine Goldstone directions and the radial one; the lowest non-zero level, +0.037, is the light
  doublet, which the tuning removes). After the tuning the vacuum is long-lived by GL-H's criterion, not a
  minimum. The deeper doublet point is 2.3 times deeper than D5 (2.5 with dK1 in K); the Fubini estimate is 2787
  against the 511 that the criterion asks at m_R [E]. No bounce has been computed.
- **The neutrino side sits on edges.** K1 is in the pool by 0.064 % in vt in A's frame (the H3 search polishes BR
  against that edge). In its own frame it uses a type-II coefficient of 0.0091, against 0.0217 computed by the
  engine and 0.0084 at the bottom of P_F's allowance. If the tree-level M_Δ were 3.7 % lower the stored vt would
  leave the window; the rule's one move of vt restores the fit with a closure of −0.5 %.
- **How far the word depends on the design** (the referee's iteration-0 records). ROOM holds for targets of about
  0.33–0.51. Below, the nearest fits give 123.1 GeV (f₃ = 0.24) and 122.8 GeV (f₃ = 0.19, BR 3.6×10⁻³): in the
  window, without room. So room is not a property of the admitted fits in general: it belongs to f₃ ≈ 0.33–0.51,
  found at the best-fit angles only, at a branching ratio of 2.2×10⁻² instead of 2–7×10⁻³.
- **What changes here.** §7.10's "on the edge and unresolved" is resolved for the central value: a joint point of
  the same construction exists 0.3 GeV from the window's centre. §7.10's estimate "room only for f₃ of about
  0.35–0.49" now rests on computed points (0.33–0.51).
- **R5: not met**, by construction. One more declared choice (which admitted fit). Nothing is predicted.
- **Not done.** The two-loop term of B; a bounce in the tuned two-field potential; the SM side's own theory error;
  X5 at iteration 1. GL-NT's limits are carried.
- **Caution, 11 Nov (Check PP and Test GL-JN3; §7.12).** GLJN2-JOINT-ROOM (re-tuned 1) and 124.92 GeV hold on the
  parity-breaking boundary only. With the parity partners (real, tied signs) K1 has 115.65 GeV at sAF = 1. With sAF
  fitted to M_h (0.979) it is a joint point again, GLJN3-JOINT (re-tuned 2), but at another point (amplitude 0.699,
  tan β 0.413) and with the Higgs flag by construction. "Room" is not established there: the scale row exceeds the
  window at 2 m_R.
- **Note, 11 Nov (Test GL-JN4, refereed; §7.13).** On the tied-sign completion with the direction re-derived by
  §6.6's rule both candidates are joint again at sAF = 1 with the amplitude alone re-solved: K1 124.75 GeV, K2
  124.96 GeV; scale row 122.97–127.83 GeV, inside the window throughout. The Higgs flag there is by construction
  (M_h follows E(m_R), which the rule restores). The findings are the vacuum order with exact parity, (iv), the
  neutrino row and the closure.

### 7.12 Check PP and Test GL-JN3: the benchmark with its parity partners (11 November 2026) [R: `../parity_partner_check_2026-11-11/REPORT.txt`, `MAIN_CHECK.txt`; `../gl_joint_nt3_2026-11-11/gljn3/GLJN3_REPORT.txt`, `working/GLJN3_PROTOCOL.txt`, `working/referee_gljn3.txt`, `working/DISPOSITIONS_GLJN3.txt`]

The strong-CP scoping of 11 Nov (`../theta_bar_scoping_2026-11-11/`, unrefereed) noticed that the benchmark boundary
sets its four PQ-charged couplings for the right-handed triplet only. Check PP added the left-handed partners (at the
author's request, "Yes, check it"); Test GL-JN3 reran the joint test with them ("Yes, rerun it"). GL-JN3's protocol
was frozen (841514c2) after the controls. One referee read both with its own parity map, solver, starts and neutrino
driver (1 MUST, 6 SHOULD, 7 MINOR, all applied or noted). No stored number was found wrong; the changes are to what
the two words mean. The dispositions file takes precedence. Not committed.

- **The defect (PP-BREAK; stands, with changes).** The stored boundary of §6.6, §7.10 and §7.11 is not invariant
  under left–right parity: 6.2×10⁻⁵ on the unit sphere, in every phase convention of parity. "As is" the numbers
  move at the 10⁻⁴ level, but the third-family fit no longer closes (top residual +0.24), and closing it moves the
  amplitude and with it the Higgs mass.
- **Two completions, not one (the referee's MUST-FIX).** The gauge and Yukawa side has an exact PQ symmetry, so parity
  is defined only up to a PQ rotation and fixes the partners up to one common phase, which no rephasing removes.
  With real couplings there are two. At sAF = 1 with the fit re-solved:

  | Partners | Amplitude (K1) | M_h with dK1, K1 | M_h with dK1, A |
  |---|---|---|---|
  | none (stored, breaks parity) | 0.972 | 124.92 GeV | 125.10 GeV |
  | tied signs | 0.604 | 115.65 GeV | 115.89 GeV |
  | opposite signs | 1.684 | 135.29 GeV | 135.34 GeV |

  Both completions leave the window 122.2–128.2 GeV, on opposite sides. The sign is a declared item. By continuity a
  CP-violating phase should hold the window at sAF = 1 with the amplitude alone [A; not computable with the engine's
  real light fit]; it would be a number fitted to M_h all the same, and CP-odd.
- **Verdict of GL-JN3 (frozen rule; stands, with changes): GLJN3-JOINT (re-tuned 2), on the completion with real
  couplings and tied signs.** The two numbers are the amplitude (fixed by the third-family fit, as before) and sAF,
  moved from 1 to 0.979 by the earlier tests' own rule, which aims at 125 GeV.
  - K1 at iteration 1: amplitude 0.699; M_WR = 1.137 m_R; M_h with dK1 125.14 GeV in the frozen convention at
    μ = m_R; long-lived by GL-H's criterion; (iv) +0.0323; BR 2.18×10⁻², T_RH 5.6×10⁸ GeV; closure +0.005 to
    +0.015 %. K2 has all six too (sAF 0.977, 125.92 GeV).
  - Recomputed by the referee: K1's record, three of the M_t and α_s variations, the vacuum search (77 more starts,
    another seed), the neutrino row. No second root of the fit at K1's sAF (a scan, not a proof).
- **What the word does not say.**
  - The Higgs mass is fitted, not met: sAF is one number for one observable (d ln M_h / d ln sAF = −2.9; the window
    corresponds to sAF in [0.970, 0.987]). The central step was not blind (Check PP's probe had seen it).
  - With the scale of the one-loop B varied, M_h runs from 123.30 to 128.40 GeV for 0.5–2 m_R and leaves the window
    above 1.93 m_R (K2: 1.72 m_R). §7.11's "nearly fills the window" becomes "exceeds it at 2 m_R".
  - The accepted point is one member of a family, chosen by the order of the rule. Post hoc: b84 alone × 1.52 at
    sAF = 1 gives 124.98 GeV and returns §7.11's K1 (amplitude 0.973, tan β 0.568); the opposite-sign completion
    passes the same step at sAF 1.026 (125.97 GeV). Neither has a vacuum search or a neutrino side, and neither
    lowers the count.
- **The vacuum with exact parity.** D5 and its mirror image (the same vacuum with Δ_L) are degenerate at tree level
  and at one loop; "D5 first" means that this pair is the lowest orbit found (91 + 77 starts). The potential does not
  choose between them. The stationary points with both triplets are saddles; a second local minimum (Φ only) lies
  5.7×10⁻³ higher. A degenerate pair means domain walls unless one vacuum is selected before or during inflation
  [A]; this joins §7.7's carried limit.
- **Mechanism.** The partners do not enter the light doublet block at D5. Through the running they move c₈₄(m_R)
  from −9.0×10⁻⁴ to −6.0×10⁻⁴ (tied) or −1.2×10⁻³ (opposite); that alone carries 97 % of the top residual. The fit
  reads the top coupling from the small Φ component of the light down-type doublet, so closing it costs amplitude.
- **Reach.** Affected and cautioned: §6.6, §7.10, §7.11. Computed on the same parity-breaking couplings and not
  rerun: GL-SQ (§6.7; numbers affected, the word likely not), GL-EB (§7.2; at risk), and the undecided strip of
  GL-J0 (`../gl_joint_2026-11-10/`) [A for all three: nothing computed]. Not affected: the tests with a declared E
  at m_R (GL-H, GL-HS, GL-HR, GL-T) and those without PQ-charged couplings (B1T, GL-NR, GL-NT).
- **Strong CP.** The partners' phase is one more declared CP-odd zero of the scalar potential, missing from the
  scoping's list. Nothing was recomputed for θ̄.
- **R5: not met.** Against §7.11 the list gains one number fitted to M_h and two declared items listed for the first
  time: real couplings (which the benchmark always had) and the sign of the partners (new). Nothing is predicted;
  the Higgs mass is now an input.
- **Not done.** A frozen chain on the opposite-sign completion or on the b84 member; GL-SQ, GL-EB and GL-J0 with
  partners; K2 by the referee's own code; the two-loop term of B; a bounce. GL-NT's limits are carried.
  *Note, 11 Nov:* the chain on the b84 member was run the same day in another form, as Test GL-JN4 (§7.13): the rule
  re-applied, b84 × 1.500 instead of 1.519. "The Higgs mass is now an input" above is superseded there: it is
  accommodated through §6.6's upstream fit, as in §7.11. The opposite-sign completion still has no frozen chain.

### 7.13 Test GL-JN4: the benchmark's own direction rule with the parity partners (11 November 2026) [R: `../gl_joint_nt4_2026-11-11/gljn4/GLJN4_REPORT.txt`, `working/GLJN4_PROTOCOL.txt`, `working/referee_gljn4.txt`, `working/DISPOSITIONS_GLJN4.txt`]

Run at the author's request ("Test b84 member", 11 Nov) to follow §7.12's post-hoc b84 route through a frozen chain.
The design changed the route's form: instead of scaling b84 by a fitted factor, §6.6's stage-A rule for the direction
of the four PQ-charged couplings was re-applied with each coupling tied to its parity partner, at sAF = 1, with the
fitted b84 factor kept as a fallback that was never entered. The protocol was frozen (ec59fac0) after the controls,
and the test was refereed with the referee's own code (1 MUST, 8 SHOULD, 8 MINOR, all applied or noted). No stored
number was found wrong; the changes are to what the word means. The dispositions file takes precedence. Not
committed, except that another session's commit ffc152a holds a mid-run copy of the folder (the same frozen prefix,
an incomplete protocol and report).

- **Verdict (frozen rule; stands, with changes): GLJN4-JOINT (re-tuned 1), on the completion with real couplings and
  tied signs.** The rule is non-degenerate on the tied vectors (rank 4, condition 2.43) and multiplies b84, b85,
  b86, b93 by 1.50, 3.40, 0.996, 1.49. With that direction the amplitude alone closes the third-family fit.
  - K1 at iteration 1: amplitude 0.9667 (§7.11: 0.9716); tan β 0.5645; M_WR = 1.144 m_R; M_h with dK1 124.75 GeV in
    the frozen convention at μ = m_R; long-lived by GL-H's criterion; (iv) +0.0334; BR 2.18×10⁻², T_RH 5.6×10⁸ GeV;
    closure +0.010 to +0.025 %. K2 has all six too (124.96 GeV).
  - Recomputed by the referee: the rule, K1's record, the M_t and α_s variations, the vacuum search (96 more starts,
    another seed), the neutrino row in its own frame, the scale row, K2's record.
- **The Higgs flag is by construction (the referee's MUST-FIX).** At this benchmark the light sector is a function of
  E(m_R), the doublet mixing at the matching scale. With E(m_R) set exactly to the stored benchmark's on the tied
  vectors and the fit closed, M_h with dK1 returns to 124.83 GeV against 124.92 (124.88 on the opposite-sign
  vectors) [referee, post hoc]. M_h responds to one ratio of the direction, b84/b86 (30 GeV per unit); setting b85
  or b93 to zero moves it by 0.015 GeV or less. The rule sets that ratio from a target that §6.5 and §6.6 fitted to
  a light Higgs. So the extra number of §7.12 was not removed: the upstream fit of b84 was re-applied to the new
  boundary.
- **Two words for one benchmark.** A control before the freeze ran the same chain from A's direction and accepted the
  fitted factor b84 × 1.519 at its first trial (125.00 GeV), which the frozen rules call "(re-tuned 2)". The rule's
  point is that point with b84/b86 lower by 0.84 %. The difference is whether the factor is called derived (from the
  upstream target) or fitted (to 125 GeV). The outcome was computable in advance from §7.12 (c₈₄(m_R) gives the
  factor 1.505, and 124.7 GeV [E]); blind were the vacuum search, the neutrino side, the closure and K2.
- **What the test establishes.** With the partners present (b127 = −0.095 at Λ_b, a second charged entry as large as
  b86), everything that E(m_R) does not fix stays within 0.5 % of §7.11's K1: the Hessian's lowest non-zero level
  (+0.0368), (iv), the left-triplet level (−0.15 %), the type-II coefficient (+0.2 %), the induced left vev, the
  neutrino row and the closure.
- **The vacuum with exact parity.** The pair {D5, mirror} is the lowest orbit found and degenerate (103 + 96
  starts; every start with unequal triplets ends on one of the two). A second local minimum (Φ only) lies 4.6×10⁻³
  higher with a soft direction; the other ends are saddles. §7.12's remark on domain walls applies unchanged.
- **Limits of "in the window".**
  - With the scale of the one-loop B varied, M_h runs from 122.97 to 127.83 GeV for 0.5–2 m_R: inside the window
    throughout, by 0.8 and 0.4 GeV. Under M_t and α_s: 123.79–125.73 GeV.
  - b84 may be 8.7 % lower or 11.2 % higher before M_h leaves the window.
  - The setting of the rule is a lever [referee, post hoc]: over nine settings M_h is 124.04–124.85 GeV. The (y, s)
    at which the target is declared moves it by −0.7 GeV, and moves the stored benchmark of §7.11 by the same
    amount. The window survives in all nine; the rule's non-linearity is 0.005 GeV.
- **Mechanism (answers §7.12's "not traced").** The partner of entry 84 feeds c₈₄(m_R) through one term of the
  one-loop running, the Δ_R–Δ_L portal quartic (basis entry 5, boundary value 2), which mixes entries 84 and 125
  with coefficients 120 and 30. The eigenvectors are e₈₄ ± ½ e₁₂₅, the tied and the opposite-sign vectors. The tied
  response is 0.667 of the untied one at A's numbers; that is not exact (0.658–0.693 for Λ_b between 2.25×10¹⁵ and
  5×10¹⁴ GeV).
- **The other sign (post hoc; no word).** The same rule on the opposite-sign completion gives 124.92 GeV at K1's
  iteration-1 couplings, the pair {D5, mirror} lowest in a reduced search of 59 starts, and an admitted neutrino
  row. It has no iteration of its own, no K2 and no frozen chain. Its Higgs flag would again follow from the rule.
- **A control.** Control C2 met the three numbers the brief names in both of its runs. A clause the builder added
  ((iv) to 10⁻⁷) failed in the first run and was relaxed before the freeze; the main session ruled that the verdict
  stands.
- **R5: not met.** The list is §7.11's, with re-derived values for the four PQ-charged couplings. Two declared items
  stand beside it: the sign of the partners (§7.12) and the setting of the rule (always there; listed for the first
  time). The parity defect of §7.12 is repaired at §7.11's count of fitted numbers, with no gain. Nothing is
  predicted; the Higgs mass is accommodated through the upstream fit.
- **Not done.** A frozen chain for the opposite sign; point A itself and the points of §6.7, §7.2, §7.10 and GL-J0
  with partners (§7.10's candidate would sit near 122.1 GeV [E]); CP-violating partner phases; the two-loop term of
  B; a bounce. The engine, the beta functions and GL-NT's code were used by test and referee alike, not audited.
  GL-NT's limits are carried.

### 6.7 Test GL-SQ: the perfect-square boundary [R: `glsq/GLSQ_REPORT.txt`, `working/GLSQ_PROTOCOL.txt`, `working/referee_glsq.txt`]

(Placed after §7 only because §7 was written meanwhile by another session.) Frozen b62aa46e, 52 of ~106 jobs (scope reduced before the freeze), refereed (0 MUST; every verdict stands).
- **Verdict: OUTPUT-WIDE-ACCOMMODATES; control INDETERMINATE.** 7/43 perfect-square points hold C1-C3, M_h 119.2-132.7 GeV; 4 hold C1-C4 (3 if job 50 duplicates idx 134). The span comes from the free PQ coupling b86 (dM_h/d ln b86 = 19.5 GeV). The free-portal control (±20 %) has no C1-C3 point, so narrowing cannot be judged.
- Passing points lie on a thin line lS = q pF = 0.90; one grid step off loses the band or ORDER.
- **Theory.** A tree-level heavy singlet gives the square with the WRONG sign (a positive square needs a D-term-like auxiliary field or strong coupling). One-loop running does not preserve the square: portals at m_R (0.994, 1.056, 0.986), at or above GL-HE's 1.5-2.3 % widths. Singlet one-loop effects not computed.
- **R5.** Three portals become one premise; M_h is still a fit. Route (perfect square) weak; b86 remains the open tuning.

### 7.14 Pointers added on 12 November 2026
- **The mechanism on the two-step line** (`../gl_two_step_scoping_2026-11-12/NOTE.md`; Tests TS-N1, TS-N2; refereed once, `DISPOSITIONS_TS.txt` takes precedence): TS-RAISES-COUNT. On Φ + Δ_L + Δ_R (20 real scalars) the neutral triplet direction is first at 864 of 864 grid points and M_WR = m_R is reached at weak coupling; no light doublet (0.06–1.2 M_WR, the norm portal), sign (ii) wrong or tied, count +3 at the least. Generic.
- **Test B1T with the (15,2,2)** (`../residue_rundown_2026-11-12/NOTE.md` §5, RR5; refereed once): sized on 18 directions in place of the form's 120. Not REGION by measurement (ε_min 1.33×10⁻³, a NO-EXIT face; bidoublet face between 2.37×10⁻³ and 3.16×10⁻³, 7.1 to 9.5 %); not RAY as far as a linear search went.

### 7.15 Pointer added on 13 November 2026
- **The window's reach beyond one loop** (`../upstream_frameworks_check_2026-11-13/NOTE.md` §8, Check LN; refereed once, its `DISPOSITIONS.txt` takes precedence): REACH-UNCERTAIN. Λ_b/M_WR = 28.85–33.74 reproduces from the engine. With V = (λ_N/4)(φ·φ)² and n = 248, the two-loop term equals the one-loop term at λ_N = 8.889. Computed corrections at a stand-in bare coupling 10⁴ are at most +15 % of the logarithm; the first 1/n piece grows with the logarithm of the bare coupling and is unbounded at the window's limit. The reach is set at weak coupling (0.31 of 3.4–3.5 e-folds above λ_N = 1); time gained at strong coupling feeds through with a factor 0.5–0.9. GL-C's "factor of about 1.4–1.5 either way" for the pole against a compositeness scale is wider on one side at leading order in 1/n: the pole lies 2.1 × (π/a) or 6.7 × (1/a) above a lattice cutoff and 1.65 × below a sharp one. No verdict moves.

### 7.16 Pointer added on 16 November 2026
- **The benchmark and the number of families** (`../family_number_scan_2026-11-11/REPORT.txt`, scoping FNS, run 11 Nov; refereed once, `working/DISPOSITIONS_FNS.txt` takes precedence): the benchmark's own conditions do not select the family number. Holding GL-JN's point C1 and changing only the number N of complete families: N-RETUNED at N = 2 and N = 4 (GL-JN's N1–N4 close after re-tuning declared numbers already counted: the fit's amplitude, sAF and Λ_b, with Λ_b placed by hand; M_h with dK1 125.39 and 124.90 GeV), UNDETERMINED at N = 1 and 5, outside the engine's perturbative control at N = 6 and 7, and excluded at N ≥ 8 or 9 by the generic loss of perturbativity for complete families (the edge moves between one and two loops; it is not a bound with a margin). Whether N = 4 needs one re-tuned number or two beyond the fit depends on where the fourth family's threshold is put (M_Z or 1 TeV), so that count is not a result. Untouched, with the top fit open, M_h with dK1 is 141.0, 132.9, 122.3, 110.0, 94.5 GeV for N = 1 to 5; only the sign (iv) is family-blind. By reading only, the non-thermal history needs a second heavy neutrino in the type-I corner alone; three comes from the light-neutrino data. Limits: one loop on the scalar side; C1 only, on the parity-breaking boundary of §7.12; N5 and N6 not evaluated at N ≠ 3; no neutrino fit at N ≠ 3. R5 not met: the family number stays declared.

## Rider, 22 Nov 2026 (audit HA; appended, the lines above are unchanged)

- `../higgs_matching_audit_2026-11-22/` (refereed once, MAJOR REVISION; `DISPOSITIONS_HA.txt` takes precedence) audited the
  light-Higgs matching at six of the B1 solutions (GL-HS, Test HSM).
- At m_R / mu_m, GL-HS's formula is close to a direct one-loop computation (heavy modes only): -0.025 to +0.042 in
  lambda. No verdict changes there.
- But the one-loop answer is not stable under the matching scale. From mu_m to 4 mu_m it moves by 0.12-0.15 in lambda,
  driven by the scalon stiffness B, which grows 1.7-2.0x from heavy-scalar loops near the pole. So l.701 ("The EMPTY
  verdicts at lambda ~ -0.15 do not change") holds at mu_m only. The B1 light-Higgs EMPTY verdicts are not
  established at one loop: at 4 mu_m the points give 104-130 GeV, straddling the window.
- Record-level flags, not computed:
  - near-degenerate partner doublets at 7e9-1.3e11 GeV in 13 of 46 solutions;
  - the light nu_R Dirac Yukawa (= y_t) missing from the SM running below m_R.
- HA4 found that GL-HE's and GL-SQ's report headers say "Not refereed", against this note's "refereed".

## Rider, 22 Nov 2026 (computation CB; appended, the lines above are unchanged)

- `../scalon_stiffness_two_loop_2026-11-22/` (refereed once, MAJOR REVISION; `DISPOSITIONS_CB.txt` takes precedence)
  computed the two-loop effective potential at four of the B1 points (GL-HS B1_w1 and three Test-HSM points).
- Label B-UNCONTROLLED: fixed-order perturbation theory does not settle the scalon stiffness B over [mu_m, 4 mu_m].
  - V2 is 4-9 % of V1 at mu_m and 34-41 % at 4 mu_m. At 4 mu_m the D5 vacuum is gone at all four points.
  - Between mu_m and 2 mu_m the vacuum is stabilised, but B overshoots.
- At mu_m, l.701's EMPTY reading survives two loops: lambda^(2) is -0.14 to -0.20, and two loops move it 0.006-0.023
  further from the window. Every two-loop lambda computed at any scale lies 0.10-0.29 below the window.
- The verdict across scales is not established. The B1 light-Higgs question stays open.

## Rider, 22 Nov 2026 (ranking RK; appended, the lines above are unchanged)

- `../higgs_mechanism_ranking_2026-11-22/` (refereed once, MAJOR REVISION of the reading; `DISPOSITIONS_RK.txt` takes
  precedence) ranks this line's working light-Higgs candidates by a frozen rule: control, then the window, then added
  items. It extends §7.3 ("Neither works cleanly").
- Only the benchmark on its parity-complete boundary (§7.13, GL-JN4 K1, 124.75 GeV) works under the record's controls.
  - It costs 11-13 added items.
  - Two levers are set with M_h in view: b84/b86, and the choice of neutrino fit (M_h rises with f3; §7.10-7.11).
- Then, in order:
  - the declared E above its cap at the meeting-point start, which is GL-EB's mechanism uncorrected;
  - GL-EB (§7.2, lower edge);
  - GL-SQ (§6.7, which contains point A);
  - GL-T (§7.1, uncontrolled);
  - S1 (premise only).
- [A] Every candidate in the top four reaches the window through E(m_R) = 0.028-0.046, 2.8-4.6 times the first-order
  cap. Computed E of that size is within the record's control. The record's other lever, B, is open.
- No candidate has had the direct matching re-run at several scales (audit HA's method) or the two-loop potential
  (computation CB).

## Rider, 22 Nov 2026 (check BV; appended, the lines above are unchanged)

- `../benchmark_check_bv_2026-11-22/` (refereed once, MINOR REVISION of the reading; `DISPOSITIONS_BV.txt` takes
  precedence) puts the benchmark (§7.13, GL-JN4 K1, and K2) through both checks. It uses audit HA's direct matching at
  x = mu/m_R = 0.5, 1, 2 and 4, and computation CB's two-loop potential. Frozen label: BV-HOLDS.
  - At m_R the record's formula with dK1 agrees with the direct one-loop matching to 0.0006 in lambda (124.56 against
    124.75 GeV at K1).
  - The direct one-loop matching drifts 4.2 GeV over x = 0.5-2, and at x = 0.5 it sits 0.2 GeV below the window.
  - At two loops M_h stays inside the window over that range: 123.2-125.2 GeV at both points and under both treatments
    of the two-loop running, and 122.8-125.2 GeV over three extractions of it. The margin at 2 m_R (0.6-1.0 GeV) is the
    size of the residual scale dependence.
  - Fixed order is good at m_R, marginal at 2 m_R, and fails at 4 m_R (no two-loop vacuum). B1's points failed at the
    same ratio to the matching scale.
  - Two deviations, both forced: control C4 and treatment (b)'s extraction moved to 2 m_R. At m_R the tree D5 quartic is
    -3.2e-4, so the radial mode and the D5 Goldstones are tachyonic at m_t^2 = 0. They are light states, so the direct
    matching is unaffected.
- Ranking RK's costs and vacuum caveats for the benchmark stand. Nothing lowers the count.

## Rider, 23 Nov 2026 (scoping MD; appended, the lines above are unchanged)

- `../mixing_dial_md_2026-11-23/` (refereed once, MAJOR REVISION of its typicality reading; `DISPOSITIONS_MD.txt` takes
  precedence) asks whether anything in the benchmark's declared setting (§7.13) sets the PQ mixing's direction.
  Frozen label: MD-NONE.
  - On K1's family the dial is one parameter. The light Higgs's Phi_d share (2.8 %), tan b (0.56) and y(m_R) move
    together, and the window is y +-1.8 %. Given the direction, the top mass fixes E's amplitude.
  - Not set by the vacuum (E keeps PQ charge 2 under any PQ plus gauge Cartans), nor by an attractor of the running
    (s1/s2 = 1.08 over the 28 parity-even, CP-even directions), nor by any single coupling.
  - GL-H's minimal-mixing model P has no fit at the benchmark, as GL-H R1 found at its own points. The Hermitian blocks
    do not mix Phi and Sigma at P134.
  - Random PQ breaking reaches the y window a few times per mille. The Higgs-window fraction was not computed.
- Flag (DISPOSITIONS_MD F13). The frozen V0 read-out is not sign-safe. On the physically identical -E branch light_fit's
  h is not M4's eigenvector, so V0 is wrong while V0_own is right (at -K1: no vacuum against 124.754 GeV). Any V0 on a
  closed fit with that sign pattern should be checked by comparing the plane K with lam_h/2.

## Rider, 23 Nov 2026 (check RI; appended, the lines above are unchanged)

- `../rg_improved_matching_ri_2026-11-23/` (refereed once, MAJOR REVISION of its reading; `DISPOSITIONS_RI.txt` takes
  precedence) redoes the benchmark's matching with the couplings run with the field: the single-scale RG improvement,
  with k the prescription factor. Frozen label: RI-HOLDS.
  - Two loops, with the plane along the light direction at the vacuum's scale: M_h 125.32, 125.79, 124.70 GeV at
    k = 1/2, 1, 2. The spread is 1.09 GeV, against fixed order's 1.17 under (a), so the improvement does not appreciably
    shrink the scale dependence.
  - At k = 4 there is no one-loop vacuum inside the couplings' range; at two loops a shallow vacuum gives 113.1 GeV.
  - With the fields run as well, B is within 1-3 % of the fixed-scale value: not a lever.
  - The two-loop running (Check BV's treatment (b)) is not included, so the margin question under (b) stays open.
- DISPOSITIONS_MD F13's K check at K1 passes at m_R (RI's referee: r is the lowest eigenvector there to 7e-18).

## Rider, 23 Nov 2026 (check VC; appended, the lines above are unchanged)

- `../vacuum_caveats_vc_2026-11-23/` (refereed once, MAJOR REVISION of its reading; `DISPOSITIONS_VC.txt` takes
  precedence) computes the benchmark's two vacuum caveats. It works on the 18-field subspace of D5, its mirror and the
  doublets, at one loop. Frozen labels: VC-T-SAFE and VC-H-VIOLATED.
  - (C1) The deeper vacuum is a pure-Phi doublet point with D5 off. It is 3.8 times D5's depth at m_R (2.4-5.0 over
    0.5-2 m_R), deeper than the recorded 2.30.
    - Tunnelling into it is negligible: the bounce action is at least 1473 (between 2430 and 2776 at m_R), against
      511 needed.
  - (C2) After inflation D5 and its mirror are not re-chosen.
    - D5 is lost only at T = 1.5e13 GeV, and K1's history reaches at most 1.1e12 GeV.
    - This needs the field to be at D5 when inflation ends.
  - New: with xi = 1/6 the light Higgs is tachyonic during inflation, m^2 = -0.44 H^2. The D5 vev's shift de-tunes it
    (K/2B = 1.22).
    - It is safe only for H_inf below about 1e9 GeV (ESTIMATE).
    - K1's recorded history (GL-NT's H3, m_phi = 1.35e10 GeV) gives H_inf >= 6.7e9 GeV for the declared plateau or
      quadratic inflatons.
    - So that history needs a small-field inflaton, outside the declared class (the small-field option above,
      l.860-861), or curvature couplings other than 1/6.
- Flag (DISPOSITIONS_VC F6): the benchmark's one-loop tuning along the tree light direction r leaves the true light
  doublet tachyonic off the (n, r) plane.
  - The doublet sits at -1.5e-3 m_R^2 at m_R, rotated 0.05 rad from r (0.17 rad at 2 m_R).
  - Tuned correctly, the matched quartic moves by +0.0002, +0.0008 and +0.0046 at 0.5, 1 and 2 m_R. That is about
    +0.05, +0.25 and +1.4 GeV in Check BV's one-loop M_h (ESTIMATE).
  - The M_h values of BV and RI need a re-run along the one-loop light direction.

## Rider, 23 Nov 2026 (check LD; appended, the lines above are unchanged)

- `../light_direction_ld_2026-11-23/` (refereed once, MINOR REVISION of its reading; `DISPOSITIONS_LD.txt` takes
  precedence) re-runs the benchmark's matching along the one-loop light direction. Frozen labels: LD-HOLDS (Check BV's
  rules) and LD-RI-HOLDS (Check RI's rules).
  - At m_R: 124.82 GeV at one loop, 125.17 GeV at two loops (BV: 124.56, 124.92).
  - Under BV's treatment (b): 125.10, 125.17 and 124.83 GeV at 0.5, 1, 2 m_R. The spread is 0.34 GeV for the primary
    extraction (BV: 1.75), and about 0.45-0.97 GeV under BV's other extractions (ESTIMATE).
  - Under treatment (a) and at one loop the spreads grow, to 2.5 and 5.5 GeV. At 4 m_R the one-loop value is 130.0 GeV,
    above the window (not a label input).
  - RG-improved: 125.30, 125.89 and 126.18 GeV at k = 1/2, 1, 2.
- So VC's flag (F6) is settled at one loop. The benchmark stays in the window under every frozen rule, with the record's
  two-loop treatment flatter than before. Nothing lowers the count.

## Rider, 24 Nov 2026 (check IH; appended, the lines above are unchanged)

- `../inflation_higgs_ih_2026-11-24/` (refereed once, MAJOR REVISION of its reading; `DISPOSITIONS_IH.txt` takes
  precedence) computes the benchmark's light Higgs during inflation, replacing VC's ESTIMATE. Frozen label:
  IH-MARGINAL.
  - xi_eff = -0.042 at m_R: the tree response (1/6)(1 - K/2B) = -0.033 with the record's two-loop K and B, plus a
    one-loop curvature threshold of -0.009. Every matching case is tachyonic.
  - With the one-loop curved-space SM potential, RG-improved: H_max = 3.15e9 GeV at central inputs. That is 2.1 times
    below K1's H_K1 = 6.75e9 GeV (GL-NT's H3), and at H_K1 there is no inflationary minimum.
  - It holds with the measured M_h for M_t <= 172.36 GeV or alpha_s >= 0.1186. With K1's own matched quartic it needs
    M_h >= 125.57 GeV (treatment (b) gives 124.8-125.2; the RG-improved matching 125.89 and 126.18 at k = 1, 2).
  - H_max grows by a factor 1.2 per +0.1 GeV of matched M_h, so the benchmark's history is tied to its M_h.
- Rescues at central inputs: a small-field inflaton with m_phi / H >= 4.3 (the option of l.860-861), or curvature
  couplings about 20 % away from 1/6. Nothing lowers the count.

## Rider, 24 Nov 2026 (check IH-R; appended, the lines above are unchanged)

- `../inflation_ri_ihr_2026-11-24/` (refereed once, MAJOR REVISION of its reading; `DISPOSITIONS_IHR.txt` takes
  precedence) repeats the inflation bound at the record's RG-improved matching (Check RI's aligned procedure along r1).
  Frozen label: IHR-MARGINAL.
  - xi_eff is -0.059, -0.049 and -0.059 at k = 1/2, 1, 2 (about -0.043, -0.039, -0.049 with the d_tau terms and the
    threshold at the RG-improved vacuum; ESTIMATE).
  - H_max is 0.51, 1.81 and 3.26 H_K1: K1's history survives at k = 1 and 2.
  - Each verdict turns on the matched M_h (125.30, 125.89, 126.18 GeV) against about 125.6 GeV, by margins below the
    matching's own uncertainty. With the measured M_h it fails at every k.
- So whether K1's history survives inflation is undecided at the record's precision. Nothing lowers the count.

## Rider, 25 Nov 2026 (audit AA, checks IC, ST, ST-R, ST-E, ST-L, audit AA-R; appended, the lines above are unchanged)

- Seven pieces of 23-25 Nov ask which of §7.13's added items the light Higgs needs, and how tightly. Each was frozen
  and refereed once; each folder's dispositions take precedence.
  - `../added_items_audit_aa_2026-11-23/` (Audit AA): 9 hard items of Ranking RK's 11-13.
  - `../inertness_checks_ic_2026-11-23/` (Check IC): the partner sign, the rule's setting, b85 and b93 pass the seven
    flags; 9 to 7.
  - `../sigma_tie_st_2026-11-24/` (Checks ST, ST-R, ST-E, ST-L): the Σ norm, λ_N and the mixing.
  - `../added_items_reaudit_aar_2026-11-24/` (Audit AA-R; `DISPOSITIONS_`../added_items_reaudit_aar_2026-11-24/`.txt`): the final table, stated at m_R.
- **The count of hard items is 7:** λ_N, pF, q, the portals, the mixing E_ud(m_R), real couplings, the choice of fit.
  Nothing lowers the baseline count. M_h is still accommodated, through the mixing's fitted value 0.02826.
- **The Higgs lever is one coupling at m_R.** E_ud(m_R) = −(√3/8) c₈₆(m_R) (numerical). At a fixed boundary M_h is a
  function of it: 20.85 GeV per unit of ln E_ud, to 10⁻⁵ GeV over the rule's eight settings [referee]. This is §7.13's
  "the Higgs flag is by construction", stated at m_R. The rule's setting, which §7.13 calls a lever, is the value of
  this coupling and not a separate item.
- **With the mixing held** the Σ norm moves M_h by 1.03 GeV over pS = 0.7-1.4, against 16.1 GeV with the direction
  held. pF and λ_N act directly: 0.05-0.075 GeV per 1 % of pF, about −3 GeV per decade of λ_N. The Σ norm still sets
  M_WR/m_R (0.96-1.67), must follow b84/b86 for the top fit to close, and must stay below about 1.43 [E].
- **Passing the flags is not having K1's standing.** λ_N over 0.3-3 and the Σ norm over 0.7-1.4 pass the seven flags
  with the vacuum search. They lose K1's own rows (§7.13, "Limits of 'in the window'") at λ_N = 3 (121.34 GeV at
  0.5 m_R) and at pS = 0.7 and 0.8 (129.23 and 128.48 GeV at 2 m_R). Neither is inert. An item now counts as inert only
  if its variants keep the flags and those rows, with a 0.5 GeV size test where a row decides by less than 0.3 GeV.
- **The partner sign** (§7.13, "The other sign") is inert with the rule re-applied, which holds the mixing target:
  +0.16 GeV, rows inside. With K1's direction held the opposite sign has no benchmark [referee], as §7.12's table at
  A's direction already suggested (115.89 against 135.34 GeV).
- **The tie pS = λ_N** (Check ST) holds the seven flags at 127.40 GeV and lacks K1's standing. It is not a reduction.
- **What the light Higgs needs** (`../added_items_reaudit_aar_2026-11-24/` NOTE s.4): the mixing to 12-16 % (about 3 % for K1's standing), pF to tens of
  per cent, the portals to under 1 % [E; not varied in this line], λ_N within a factor of 2-3, and the fit choice.
- Not done: pF, the portals, real couplings and the fit choice by Check IC's procedure; two-loop, RG-improved or direct
  matching and the neutrino side at any variant.
