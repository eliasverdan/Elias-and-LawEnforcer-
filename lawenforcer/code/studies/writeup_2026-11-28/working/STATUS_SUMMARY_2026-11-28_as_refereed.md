# State of the construction, the benchmark and its inputs (28 November 2026)

*A summary of the record, written at the author's request on 28 Nov (BRIEF_WU.txt). It supersedes
`../status_summary_2026-11-25/NOTE.md`. No new result. Each line follows the source named in section 7; dispositions files
take precedence over notes and reports. Where no dispositions file exists the line says so and names what it rests on.
"Refereed" means read by a separate model instance with its own code; it is not peer review.*

## 1. The construction

Unchanged since 25 Nov (BIG, abstract and Table `led:tab:inputs`).

What the geometry gives, under its stated premises:
- The space of metric values at a point carries the DeWitt metric. One condition fixes it up to scale, with signature (6,4).
- That signature selects the content of one generation: Pati-Salam and not SO(10), sixteen fermions including a
  right-handed neutrino, and the observed hypercharges.
- If the vacuum takes its simplest algebraic form, exactly the Standard Model symmetry is left unbroken.
- With exact left-right parity and breaking in one step, the measured gauge couplings put the right-handed scale near
  4.5×10¹³ GeV, as in any such Pati-Salam model.

What it does not give: the gauge fields (not part of the metric; no geometric origin tested supplies them); a dynamics that
selects the vacuum; the numbers. "The geometry selects what a generation is, not how it behaves."

**Vacuum-selection audit (24-25 Nov; refereed by separate instances, no dispositions file: the audit's REPORT.md §0 and
its referee files in `working/` are the source).** The one unproved step of the gauge-loop selection is now a theorem: the
Standard-Model orbit is the unique maximiser of tr M_V⁴ on the (10,1,3) for 0 < g_R²/g_4² < 6 (physical value 0.91).
D5 is first flat at all 1134 grid points and survives two-loop running at the 24 points tested, but it is the deepest
minimum found only at the 648 points with λ_N ≥ 0.03. The shape-neutral start is a repulsive ray: direction-dependent
quartics must stay below about 0.02-0.10 absolute (3.5-9 % of λ_N at λ_N = 1). The rule "loops pick the maximiser of
tr M_V⁴" is not a general principle: of 134 representations it wins provably in 37, numerically in 45 and loses in 52;
for the SO(10) 126 it is not proved. The vacuum-selection note was revised on 25 Nov after the audit (its fidelity referee:
MINOR REVISION, fixes applied).

## 2. The construction's declared inputs

Seven inputs and θ̄, unchanged (BIG, Table `led:tab:inputs`).

| | Input | Why it stays declared |
|---|---|---|
| (i) | The Majorana vacuum: one heavy right-handed neutrino per family | no dynamics tested sets it; gauge loops set its direction only from a declared start |
| (ii) | The splitting that makes the top doublet the light one | wrong sign from the spectral potential; at one loop right only in tuned windows |
| (iii) | Peccei-Quinn breaking for one family | implied by (vi) at three families |
| (iv) | The sign that puts the (15,2,2) above the (1,2,2) | no sign at tree level; scheme-dependent at one loop |
| (v) | The two scalar masses that set m_R and v | tunings, as in every spectral model |
| (vi) | The number of families and the Yukawa matrices | nothing counts the families; declared matrices fit and predict nothing |
| (vii) | The reading: a separate gauge bundle with elementary gauge fields | not on the fibre; no geometric origin |
| θ̄ | The strong-CP angle | parity does not set it at tree level |

## 3. The benchmark

A model built on top of the construction to see whether its content can hold a working vacuum and a light Higgs. It is an
accommodation: it adds inputs and predicts nothing on its own.

**What changed since 25 Nov.** The colour sextet (6,1,1) is now included (premise B2, "no sextet", dropped), and the
adopted point is **H_b** (Test BS, refereed; adopted on the referee's recommendation). K1 remains the point without the
sextet.

**Setting at H_b.**
- Content: Δ_R, Δ_L (10,1,3), Φ (1,2,2), Σ (15,2,2), and one sextet completing the 126, in the decuplets' norm.
- A classically scale-invariant start at Λ_b = 1.375×10¹⁵ GeV (re-declared, −8.3 % from K1's 1.5×10¹⁵, to restore
  M_WR/m_R). Gauge and Yukawa loops choose the vacuum (Gildener-Weinberg reading).
- Boundary quartic: (√λ_N A + √pF F + √pS S)², A, F, S the squared norms; λ_N = 1, pF = 0.3, pS = 0.9; four
  Peccei-Quinn-charged couplings with their parity partners. Exact left-right parity; conserved fermion number.
- **Sextet number exact** (or Test BS's convention: sextet with X = 0 and its own number). It keeps the quartics linear in
  the sextet at zero. All H_b results assume it (DISPOSITIONS_BS item 1; entry spec S6 ii).

**Why the sextet is harmless (Tests FG/V-6 and BS, refereed).** D5 and its mirror stay the lowest pair found at every point
run (SEL-HOLDS). The sextet shifts the Λ_b window down rigidly: ×0.79-0.81 with one sextet, ×0.65-0.67 with one per side
(record's window criterion). At Λ_b = 1.5×10¹⁵ it raises M_WR by 9.7 % (BS1(a), 1.2556 m_R; no tachyon); re-setting Λ_b
to 1.375×10¹⁵ restores 1.1445 m_R (BS1(b)). Two sextets (Sym²(C⁸)): M_WR +19.7 %, on a reduced set of starts (BS2(a)).

**Numbers at H_b** (DISPOSITIONS_BS stages 2-3; DISPOSITIONS_RIDERS; window 122.2-128.2 GeV).

| Quantity | H_b | K1 (for comparison) |
|---|---|---|
| Higgs mass, one loop with cubic correction | 124.95 GeV | 124.75 |
| Same, over the variation rows V0-V7 | 123.99-125.90 GeV | |
| Scale row, top end | 128.03 GeV (0.17 inside) | 0.37 inside |
| M_WR / m_R | 1.144 | 1.144 |
| Two-loop, tree light direction (BV) | 123.33-125.15 GeV, BV-HOLDS, margin 1.13 GeV at 2 m_R | margin 1.03 |
| One-loop light direction (LD) | 125.04 / 125.35 at m_R, LD-HOLDS | |
| RG-improved (RI), aligned | 125.52 / 125.97 / 124.81 GeV, RI-HOLDS | |
| Light doublet in inflation (VC-H) | m²/H² = −0.410, tachyonic | −0.442 |
| Inflation (IH, IH-R) | IH-MARGINAL; IHR-MARGINAL: k = ½ fails by 0.136 GeV, k = 1, 2 pass by 0.47, 0.65 | undecided |
| Vacuum order | D5 + mirror lowest of 127 starts | |
| Neutrino side | joint at once with K1's Majorana couplings (N6 to 0.013 %) | |

- Not re-run at H_b: K1's VC-T-SAFE (D5 survives after inflation up to T = 1.5×10¹³ GeV) is not verified at either sextet
  point. The sextet's own share of the two-loop shifts (+0.10 to +0.22 GeV) was never isolated.
- The fixed-Λ_b alternative H_a2 (Λ_b 1.5×10¹⁵, M_h 123.62 GeV) is weaker: BV-SHIFTS (5.2 MeV below the edge at 2 m_R,
  inside the method's 0.6-1.8 GeV uncertainty), IHR-FAILS on estimated inputs.
- Whether the declared history survives inflation stays undecided at the record's precision, as for K1.

**The map of the robust region (Test WR, refereed; λ_N = 1, mixing held under Rule S, fit re-solved at each point, vacuum
searched).**
- R-FLAGS (all seven flags hold): one connected region, about pF 0.14-0.44 (to 0.5 at pS 0.7) × pS 0.55-1.45, plus an
  open corner at pF > 0.45, pS 0.5-0.65 that the grid did not close.
- R-STANDING (also K1's standing, every variation row inside the window): a strip, pF about 0.18-0.33 for pS about
  0.95-1.45, narrowing to 0.27-0.33 at pS 0.9, floor near pS 0.87. About a quarter of the flag area (0.25-0.27, an upper
  bound).
- H_b sits at the strip's low-pS tip (margin +0.17 GeV). The bidoublet weight pF is the tight number; the tie pS = λ_N
  (0.3, 1.0) lies inside the strip.
- The diagonal pF = pS is not excluded under the flags ((0.575, 0.575): M_h 123.19 GeV, M_WR/m_R 0.877) but misses the
  standing by 4.8 GeV there. The featureless start pF = pS = λ_N, (1, 1), fails (M_h 111.6 GeV).
- Named points: the Casimir point (0.23, 0.85) and GL-SQ (0.169, 0.90) pass the flags only; HB's (0.25, 1.0) has the
  standing on H_b's content (without HB's second sextet).
- Not run: λ_N ≠ 1, portals, the riders and the neutrino side at grid points, the same map at K1. **Test SP is asking which
  outputs stay put across the strip (pending, section 6).**

**The top-mass relation (conditional).**
- Test THM (two loops; unrefereed report): THM-UNDECIDED, M_t* = 172.34 GeV, σ_tot 0.67 GeV.
- Test THM2 (NNLO): label THM2-PREDICTS as corrected by its referee, who inserted the computed four-loop QCD term:
  **M_t* = 172.63 + 0.368 (α_s − 0.1180)/0.001 GeV, σ_th ≈ 0.15, σ_tot ≈ 0.36 GeV.** The history survives inflation iff
  M_t ≤ M_t*. The world average (172.57 ± 0.29 GeV) sits 0.06 GeV below the edge: compatible, not confirmed.
- Caveats, all to travel with the number: a one-sided bound, not a value; conditional on the benchmark and on K1's declared
  history (H = 6.75×10⁹ GeV, ξ_eff ≈ −0.05 from K1, N_e = 60), not on the geometry; in effect SM metastability during
  inflation; a small-field inflaton (m_φ/H ≥ 4.3) removes it. H_b's own ξ_eff was not inserted. Three-loop RGE
  coefficients were not checked by the referee.
- **Source status:** another session's work; REFEREE_THM2.txt only, **no dispositions file**; the report still carries the
  pre-correction 172.45 GeV; **uncommitted**. It replaces the older IH-R statement ("a top about 0.2 GeV lighter").

## 4. The benchmark's inputs

**4.1 Premises of the setting.** Declared, not derived: the shape-neutral start in its per-multiplet form; classical scale
invariance; conserved fermion number (gauged Z₃); exact parity; Λ_b = 1.375×10¹⁵ GeV (set by the M_WR band); the
light-doublet tuning (v); and, new, **sextet number** in place of "no sextet" (a swap: the premise count is unchanged).
ξ = 1/6 is a premise of the history, inert for the Higgs items (DISPOSITIONS_XI S3).

**4.2 Items added for the light Higgs.** 7 hard (Audit AA-R, refereed; Scoping CPS for real couplings). Values at H_b.

| Item | At H_b | Status | Needed to (flags / standing) |
|---|---|---|---|
| λ_N, the overall quartic | 1 | hard | 0.3-3 / 0.3 to about 1.7 (K1 bands; not re-measured at H_b) |
| pF, the Φ norm weight | 0.3 | hard; the tight one | WR: about 0.14-0.44 / 0.18-0.33 (joint, at λ_N = 1) |
| q = pS/pF, the Σ norm weight | 3 (pS = 0.9) | hard | WR: pS 0.55-1.45 / 0.87-1.45 |
| The three portals | 1, 1, 1 | hard (one premise) | never varied |
| The up-down mixing E_ud(m_R) | −3.7 % from K1 (output of the unchanged rule) | hard; the Higgs lever | K1: −12 % to +16 % / about ±3 % |
| Real couplings | all CP-odd parts zero | hard; CP premise closed | effect on M_h not computed |
| Choice of neutrino fit | K1's (f₃ ≈ 0.40) | hard | not varied |
| Second PQ number | | closed by the third-family fit | |
| Rule setting, partner sign, b85, b93 | | no item / inert / negligible | |

**Does the sextet or WR change any item?** No.
- BS: no item beyond K1's; what moved (the amplitude +4.8 %, E_ud −3.7 %, Λ_b −8.3 %) are outputs of unchanged rules or the
  re-declared premise.
- WR: replaces K1's one-at-a-time bands for pF and pS by a measured joint region; both stay class C. The tie pS = λ_N now
  has the standing at H_b, but replacing q by that condition is a swap under Check ST's rule.
- Closures of 26-28 Nov (section 5): each states T_hard stays 7.
- If the author reversed the 25 Nov decision to fold the rule setting into the mixing, the count would be 8.

**4.3 The neutrino and cosmology side.** Unchanged from K1 at H_b (K1's Majorana couplings kept): three Majorana couplings,
the fit's flavour parameters, four numbers of the declared non-thermal history and a declared inflaton (H_K1 = 6.747×10⁹ GeV,
fixed by the stored fit's producer mass, the same at all points).

**4.4 The fit.** The third-family couplings and the PQ amplitude are re-solved from the top, bottom and tau masses (the
amplitude moved +4.8 % at H_b).

## 5. What a deeper theory must supply, and the closures of 25-28 Nov

**Entry spec S1-S10** (`../entry_spec_2026-11-27/`; refereed once, 3 MUST applied; the revision itself not re-read).
Necessary conditions to run before any scoping aimed at lowering the count. Scope: routes that supply the start, S1-S10;
routes on another hard item, S4, S5, S8-S10; Planck-scale metric/gauge frameworks, E1-E7 plus S1.
- S1 scale: bridge 5.1-7.5 e-folds below M̄_Pl from O(1) data. S2 sign and rank of an induced quartic. S3 shape:
  per-multiplet norm-only (nearest face 2.9×10⁻³); land in R-STANDING (or R-FLAGS with a stated re-fit); not the
  featureless norm. S4 weights by structure, not by new free numbers; hits judged against a look-elsewhere rate scaled to
  the list tried. S5 supply or leave room for the two PQ couplings. S6 Z₃ and sextet number. S7 no tied mass. S8 λ_N = O(1)
  near the pole; parity; real couplings; history conditions for routes keeping the history. S9 strict K2. S10 net count.
- **The sharp target:** the bidoublet weight, pF/λ_N ≈ 0.18-0.33 (with pS/λ_N ≈ 0.9-1.45). Nothing in the record fixes it.

**Closures** (each R5: no fall; T_hard stays 7).

| Route | Result | Grade | Status |
|---|---|---|---|
| Fibre-group start λQ₂² (FG) | β > 0 on the whole cone; no hierarchy; ghost; Φ's weight free | FIBRE-START-PARTIAL (fails in substance) | refereed |
| Rotated form (RF) | kills every shape term, but under the Z₃ fixes pF = 1 and forbids the PQ couplings | R5: 0 | refereed |
| From the Planck mass down (TD) | shape-blind Planck start does not survive the running | CLOSED | refereed |
| U(16) start | D5 first only where the scale is wrong | does not relax B1 | refereed |
| Non-conformal ξ (XI) | ξ = 1/6 has no source; small ξ helps the history only within its uncertainty | K3; count unchanged | refereed |
| Strong sector (SS) | the hyperquark loop is a positive single trace: D5 the worst direction | CLOSED / MB | refereed |
| Gravity's scale at the start (LG) | B1 only if gravity couples through the metric alone (B1 restated) | MB; flat n = 1 CLOSED; B1 CONDITIONAL | refereed |
| Weighted perfect square (SQ) | no mechanism gives a rank-one square with structural weights; Casimir hit chance-level | CLOSED | refereed |
| Bidoublet weight from geometry (HB) | pF = ratio of free kinetic constants; uniform counting gives pF = 1; 1/4 is a counting artefact | CLOSED | refereed |
| Composite start; one sector; emergent metric; contour; holography; null-cone read (26 Nov) | B1 not produced, or only by assumption; "born fair" emergence OPEN-GENERIC | MB / CLOSED | **unrefereed headlines** |

What the round establishes (start-origin NOTE, unrefereed summary of refereed and unrefereed items): the start must sit
near 10¹⁶ GeV, not at the Planck scale; B1 across the triplets and Φ stays declared, and Φ's weight relative to the triplets
is the hardest part; the sextet may be included. Test IRS (random starts around B1) is in progress.

## 6. The count in one place

- The construction: seven declared inputs and θ̄. Unchanged.
- The benchmark: trades (i) for the premises of 4.1 (the sextet premise swapped, not added), supplies (iv)'s sign at one
  point, and adds 11-13 items for the Higgs, of which 7 are hard, plus the neutrino side of 4.3. Unchanged by the sextet,
  by WR and by every closure of 25-28 Nov.
- Nothing is predicted by the geometry. The benchmark's one low-energy relation, the top-mass bound, is conditional on the
  benchmark and its declared history and lowers nothing.
- **Pending:** Test SP (`../strip_predictions_sp_2026-11-28/`, strip-wide outputs across R-STANDING) is running; its results
  will be added here.

## 7. Sources

- Sections 1-2: `big_paper/big.tex` (abstract; Table `led:tab:inputs`); `../vacuum_selection_audit_2026-11-24/REPORT.md` §0
  and `working/referee*.txt` (no dispositions file); `../vacuum_selection_note_2026-11-07/vacuum_selection.tex` (revised 25 Nov).
- Section 3: `../fibre_group_start_2026-11-25/DISPOSITIONS_FG_SX.txt`; `../benchmark_sextet_bs_2026-11-25/DISPOSITIONS_BS.txt`
  (stages 1-3); `../benchmark_sextet_riders_2026-11-26/DISPOSITIONS_RIDERS.txt`; `../weight_region_wr_2026-11-27/DISPOSITIONS_WR.txt`;
  `../test_thm_2026-11-26/REPORT_THM.txt` (unrefereed); `../test_thm_nnlo_2026-11-26/REFEREE_THM2.txt` (no dispositions file;
  uncommitted).
- Section 4: `../added_items_reaudit_aar_2026-11-24/DISPOSITIONS_AAR.txt` (with its 25 Nov decision and CPS rider);
  `../cp_premise_scoping_cps_2026-11-25/DISPOSITIONS_CPS.txt`; DISPOSITIONS_BS stage 2 ("Item count"); DISPOSITIONS_WR;
  `../curvature_coupling_xi_2026-11-26/DISPOSITIONS_XI.txt` S3.
- Section 5: `../entry_spec_2026-11-27/SPEC_ENTRY.md` with `DISPOSITIONS_ENTRY.txt` (incl. the two 28 Nov addenda);
  `../rotated_form_rf_2026-11-26/DISPOSITIONS_RF_TD.txt`; DISPOSITIONS_XI; `../strong_sector_ss_2026-11-27/DISPOSITIONS_SS.txt`;
  `../low_gravity_scale_lg_2026-11-27/DISPOSITIONS_LG.txt`; `../weighted_square_sq_2026-11-27/DISPOSITIONS_SQ.txt`;
  `../bidoublet_weight_hb_2026-11-28/DISPOSITIONS_HB.txt`; `../start_origin_round_2026-11-26/NOTE.md` (unrefereed summary);
  `../u16_start_test_2026-11-26/` (refereed); the 26 Nov notes named there (unrefereed).
- Known stale text in the record (not edited here): SPEC_ENTRY §4 still says the joint (pF, pS) region "has never been
  measured" (superseded by WR, as its own S3-b now says); REPORT_THM2 still carries 172.45 GeV (superseded by its referee).
