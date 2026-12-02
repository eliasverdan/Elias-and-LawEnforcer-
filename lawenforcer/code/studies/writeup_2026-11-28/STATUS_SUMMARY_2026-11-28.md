# State of the construction, the benchmark and its inputs (28 November 2026)

*A summary of the record, written at the author's request on 28 Nov (BRIEF_WU.txt). It supersedes
`../status_summary_2026-11-25/NOTE.md`. No new result; each line follows a source named in section 7. Dispositions files
take precedence over notes and reports; where none exists the line says so. "Refereed" means read by a separate model
instance with its own code, not peer review. Revised after refereeing (`working/REFEREE_WU.txt`; text as refereed in
`working/`; `DISPOSITIONS_WU.txt`). Lines resting on Tests THM/THM2 are marked **[THM2-DEPENDENT]**.*

## 1. The construction

Unchanged since 25 Nov (BIG, abstract and Table `led:tab:inputs`). Under its stated premises one condition fixes the
DeWitt metric up to scale, with signature (6,4); the signature selects one generation (Pati-Salam, not SO(10); sixteen
fermions with ν_R; the observed hypercharges); the simplest vacuum leaves exactly the SM symmetry; with exact parity and
one-step breaking m_R ≈ 4.5×10¹³ GeV, as in any such model. Not given: the gauge fields, a dynamics that selects the
vacuum, the numbers. "The geometry selects what a generation is, not how it behaves."

**Vacuum-selection audit** (24-25 Nov; REPORT.md §0 and the referee files in `working/`; no dispositions file). The SM
orbit is now proved the unique maximiser of tr M_V⁴ on the (10,1,3) for 0 < g_R²/g_4² < 6 (physical 0.91). D5 is first
flat at all 1134 grid points but deepest only at the 648 with λ_N ≥ 0.03; it survives two-loop running at the 24 points
tested (spot-checked, not fully refereed). The shape-neutral start is a repulsive ray: direction-dependent quartics must
stay below about 0.02-0.10 absolute (3.5-9 % of λ_N at λ_N = 1). "Loops pick the maximiser of tr M_V⁴" is no general
principle (134 representations: 37 provable wins, 45 numerical, 52 losses; the SO(10) 126 not proved). The vacuum-selection
note was revised on 25 Nov (fidelity referee MINOR REVISION, fixes applied).

## 2. The construction's declared inputs

Seven inputs and θ̄, unchanged (BIG, Table `led:tab:inputs`).

| | Input | Why it stays declared |
|---|---|---|
| (i) | The Majorana vacuum, one heavy right-handed neutrino per family | no dynamics tested sets it; gauge loops set its direction only from a declared start |
| (ii) | The splitting that makes the top doublet light | wrong sign from the spectral potential; at one loop right only in tuned windows |
| (iii) | Peccei-Quinn breaking for one family | implied by (vi) at three families |
| (iv) | The sign that puts the (15,2,2) above the (1,2,2) | none at tree level; scheme-dependent at one loop |
| (v) | The two scalar masses that set m_R and v | tunings, as in every spectral model |
| (vi) | The number of families and the Yukawa matrices | nothing counts families; declared matrices fit and predict nothing |
| (vii) | The reading: a separate gauge bundle, elementary gauge fields | not on the fibre; no geometric origin |
| θ̄ | The strong-CP angle | parity does not set it at tree level |

## 3. The benchmark

The benchmark is a model built on top of the construction, to see whether its content can hold a working vacuum and a
light Higgs. It is an accommodation: it adds inputs and predicts nothing on its own.

**What changed since 25 Nov.** The colour sextet (6,1,1) is included (premise B2 dropped), and the adopted point is
**H_b** (Test BS, refereed; on the referee's recommendation). K1 stays as the point without the sextet.

**Setting at H_b.**
- Content: Δ_R, Δ_L (10,1,3), Φ (1,2,2), Σ (15,2,2), and one sextet completing the 126, in the decuplets' norm.
- Start: classically scale-invariant at Λ_b = 1.375×10¹⁵ GeV. This is re-declared, 8.3 % below K1's 1.5×10¹⁵, to restore
  M_WR/m_R. Gauge and Yukawa loops then choose the vacuum.
- Boundary quartic: (√λ_N A + √pF F + √pS S)², with λ_N = 1, pF = 0.3, pS = 0.9. Four PQ-charged couplings come with
  parity partners. Parity is exact and fermion number conserved.
- **Sextet number is exact** (Test BS's convention: the sextet has X = 0 and its own number). It keeps the quartics
  linear in the sextet at zero, and every H_b result assumes it.

**The sextet is harmless** (Tests FG/V-6 and BS, refereed). D5 and its mirror stay the lowest pair found at every point
run (SEL-HOLDS). The Λ_b window moves down rigidly, ×0.79-0.81 with one sextet and ×0.65-0.67 with one per side (computed at
λ_N = 100; windows at λ_N = 1 not checked). At Λ_b = 1.5×10¹⁵ the sextet raises M_WR by 9.7 % (1.2556 m_R), no tachyon;
1.375×10¹⁵ restores 1.1445 m_R. Two sextets: +19.7 %, on a reduced set of starts.

**Numbers at H_b** (DISPOSITIONS_BS stages 2-3, DISPOSITIONS_RIDERS; window 122.2-128.2 GeV)

| Quantity | H_b | K1 |
|---|---|---|
| M_h, one loop with cubic correction | 124.95 GeV (V0-V7: 123.99-125.90) | 124.75 |
| Scale row, top end | 128.03 GeV, 0.17 inside | 0.37 inside |
| M_WR / m_R | 1.144 | 1.144 |
| Two-loop, tree direction (BV) | 123.33-125.15, BV-HOLDS, margin 1.13 | margin 1.03 |
| One-loop direction (LD; LD-RI) | 125.04 / 125.35 at m_R; LD-RI 125.50-126.29 | |
| RG-improved, aligned (RI) | 125.52 / 125.97 / 124.81, RI-HOLDS | |
| Light doublet in inflation (VC-H) | m²/H² = −0.410 | −0.442 |
| Inflation (IH, IH-R) | IH-MARGINAL; IHR-MARGINAL (k = ½ fails by 0.136 GeV; k = 1, 2 pass) | undecided |
| Vacuum; neutrino side | D5 + mirror lowest of 127 starts; joint with K1's Majorana couplings | |

- Not settled at H_b: VC-T-SAFE (D5 surviving after inflation up to T = 1.5×10¹³ GeV) is not verified at either sextet point.
- The H_b − K1 two-loop shifts are +0.10 to +0.22 GeV, but the sextet's own share of them was never isolated.
- Whether the declared history survives inflation stays undecided, as for K1. The fixed-Λ_b alternative H_a2 (M_h 123.62 GeV) is weaker: BV-SHIFTS (5.2 MeV below the edge) and IHR-FAILS on
  estimated inputs.

**The map of the robust region** (Test WR, refereed; λ_N = 1; mixing held under Rule S; fit re-solved; vacuum searched;
160 points). **With K1's neutrino inputs held, not joint with the neutrino side** (WR addendum of 29 Nov): with them held
the neutrino condition N6 fails at 7 of 9 strip points, and a joint re-fit could move M_h by more than the thinnest margins.
- **R-FLAGS:** about pF 0.14-0.44 (to 0.5 at pS 0.7) × pS 0.55-1.45, plus an open corner at pF > 0.45, pS 0.5-0.65.
- **R-STANDING:** a strip, pF about 0.18-0.33 for pS 0.95-1.45, narrowing to 0.27-0.33 at pS 0.9, with a floor near pS 0.87.
  At most about a quarter of the flag area (0.25-0.27, an upper bound).
- H_b sits at the strip's low-pS tip (margin +0.17 GeV). The bidoublet weight pF is the tight number. The tie
  pS = λ_N (0.3, 1.0) lies inside the strip.
- The diagonal (0.575, 0.575) passes the flags (M_h 123.19 GeV), misses the standing by 4.8 GeV; the featureless (1, 1)
  fails (111.6 GeV). Casimir (0.23, 0.85), GL-SQ (0.169, 0.90): flags only; HB's (0.25, 1.0): standing, without its T10.
- Not run: λ_N ≠ 1, the portals, joint neutrino re-fits on the grid, and the map at K1.

**Test SP: what stays put across the strip** (refereed, DISPOSITIONS_SP; 9 strip points; **K1's neutrino inputs held, not
joint with the neutrino side**; class statements hold only under that condition).
- STABLE: the two-loop labels (BV, LD, RI, LD-RI all HOLD); the spectrum's shape (M_Z'/M_WR 2.297-2.304, scalon
  0.657-0.663 M_WR, sextet 0.774-0.820 M_WR); the matched M_h that inflation survival requires, 125.09-125.64 GeV (only just).
- DEPENDENT: absolute scales (M_WR/m_R 1.14-1.63; monopole 2.1-3.0×10¹⁵ GeV); the second doublet; the next-orbit gap;
  the matched M_h (124.2-127.2 GeV); ξ_eff (−0.058 to +0.001); VC-H (−0.65 to +0.04; sign undetermined at (0.2, 1.0), so
  never "not tachyonic"); IH-R (HOLDS at pF ≤ 0.27, MARGINAL 0.30, FAILS 0.33); the neutrino side's joint consistency.
- Not predictions: the heavy Majorana masses, BR, T_RH, m_φ, m_ββ and Σm_ν are the stored fit's inputs.
- The stable items sit at 10¹³-10¹⁶ GeV and are not observable; nothing lowers the count.

**The top-mass condition [THM2-DEPENDENT].**
- Test THM (two loops; unrefereed): THM-UNDECIDED, M_t* = 172.34 GeV, σ_tot 0.67 GeV.
- Test THM2 (NNLO): the frozen label is PREDICTS. Its referee inserted the computed four-loop QCD term:
  M_t* = 172.63 + 0.368 (α_s − 0.1180)/0.001 GeV at the first point's ξ_eff, σ 0.16 GeV at fixed α_s (theory 0.15), 0.36
  with α_s. The history survives iff M_t ≤ M_t*.
- **Across the strip (Test SP; neutrino inputs held): a band, M_t ≤ M_t*(pF)**, 172.61-172.92 GeV (k = 1) over the
  sampled points, falling as pF rises; bounded above by the SM minimal-coupling value (~172.90 GeV) at H_K1. 172.92 is the
  sampled maximum, not a supremum (the low-pF edge is unsampled); never quote H_b's 172.63 alone. THM2's error budget was
  built at K1 and is larger near ξ = 0; M_t* uses the PDG M_h. IH-R and THM2 use different running.
- **Margins, provisional:** measured M_t lies below M_t* at every point. On PDG 2024 inputs (172.57), which THM2 used:
  0.06 GeV at the first point, 0.04 at the lowest sampled edge. Against BIG's PDG 2026 top mass (172.60): 0.03 and 0.01,
  before re-evaluation with PDG 2026's α_s and M_h (arithmetic). Compatible, which confirms nothing.
- Reading: a one-sided condition on declared inputs, not a prediction. It is in effect SM metastability during inflation
  on K1's declared history (H = 6.75×10⁹ GeV, N_e = 60). Any model with that history and coupling shares it; a small-field
  inflaton (m_φ/H ≥ 4.3) removes it. The referee did not check the three-loop RGE coefficients for λ and y_t.
- **Source status:** another session's work; REFEREE_THM2.txt only, **no dispositions file**; REPORT_THM2 still says
  172.45 GeV; **uncommitted**. Before it enters BIG, the owning session should write DISPOSITIONS_THM2.txt (referee WU, M2).
  Whether BIG carries it is the author's decision.

## 4. The benchmark's inputs

**4.1 Premises.** Declared, not derived: the shape-neutral start in its per-multiplet form; classical scale invariance;
conserved fermion number (gauged Z₃); exact parity; Λ_b = 1.375×10¹⁵ GeV; the light-doublet tuning (v); and **sextet
number**, which replaces "no sextet" (a swap: the premise count is unchanged). ξ = 1/6 is a premise of the history, inert
for the Higgs items (DISPOSITIONS_XI S3).

**4.2 Items added for the light Higgs.** Seven are hard (Audit AA-R, refereed; Scoping CPS for real couplings).

| Item | At H_b | Status | Needed to (flags / standing) |
|---|---|---|---|
| λ_N, overall quartic | 1 | hard | 0.3-3 / 0.3 to about 1.7 (K1 bands; not re-measured) |
| pF, Φ norm weight | 0.3 | hard; the tight one | WR at λ_N = 1, K1 neutrino inputs held: about 0.14-0.44 / 0.18-0.33 |
| q = pS/pF, Σ norm weight | 3 (pS 0.9) | hard | WR: pS 0.55-1.45 / 0.87-1.45 |
| The three portals | 1, 1, 1 | hard (one premise) | never varied |
| Up-down mixing E_ud(m_R) | −3.7 % from K1, an output of the unchanged rule | hard; the Higgs lever | K1: −12 % to +16 % / about ±3 % |
| Real couplings | CP-odd parts zero | hard; CP premise closed | effect on M_h not computed |
| Choice of neutrino fit | K1's (f₃ ≈ 0.40) | hard | not varied |
| Second PQ number; rule setting; partner sign; b85, b93 | | fit-closed / no item / inert / negligible | |

The −3.7 % in E_ud is not informative against K1's ±3 %. The M_h drop comes from the cubic correction, and E_ud's
change measured against K1's tolerances means nothing (DISPOSITIONS_BS SHOULD 4).

**Does the sextet or WR change any item?** No.
- BS adds no item. What moved (the PQ amplitude +4.8 %, E_ud −3.7 %, Λ_b −8.3 %) are outputs of unchanged rules or the
  re-declared premise.
- WR replaces K1's one-at-a-time bands for pF and pS by a joint region. Both stay class C.
- The tie pS = λ_N now has the standing at H_b, but swapping q for that condition is a swap under Check ST's rule.
- Every closure in section 5 states that T_hard stays 7. If the author reversed the 25 Nov decision on the rule setting,
  the count would be 8.

**4.3 Neutrino and cosmology side.** Unchanged at H_b: three Majorana couplings, the fit's flavour parameters, four numbers
of the declared non-thermal history and a declared inflaton (H_K1 = 6.747×10⁹ GeV, the same at every point). **4.4 The
fit.** The third-family couplings and the PQ amplitude are re-solved from m_t, m_b and m_τ.

## 5. What a deeper theory must supply; the closures of 25-28 Nov

**Entry spec S1-S10** (`../entry_spec_2026-11-27/`).
- Refereed once (3 MUST applied). The revision was not re-read, and SPEC_ENTRY.md has an uncommitted working-tree change.
- Necessary conditions, scoped by route class. Routes that supply the start: S1-S10. Routes aimed at another hard item:
  S4, S5, S8-S10. Planck-scale metric/gauge frameworks: E1-E7 plus S1.
- S1 bridge 5.1-7.5 e-folds below M̄_Pl from O(1) data; S2 sign and rank of an induced quartic; S3 per-multiplet
  norm-only (nearest face 2.9×10⁻³), land in R-STANDING, not the featureless norm; S4 weights by structure, against a
  look-elsewhere rate scaled to the list tried; S5 the two PQ couplings; S6 the Z₃ and sextet number; S7 no tied mass;
  S8 λ_N = O(1) near the pole, parity, real couplings, history conditions; S9 strict K2; S10 the net count.
- **Sharp target:** the bidoublet weight pF/λ_N ≈ 0.18-0.33 (pS/λ_N ≈ 0.9-1.45), measured at λ_N = 1 only and with K1's neutrino inputs held (not joint). Nothing in
  the record fixes it.

**Closures** (each states: R5 not met; T_hard stays 7)

| Route | Result | Grade | Status |
|---|---|---|---|
| Fibre-group start λQ₂² (FG) | β > 0 on the whole cone; no hierarchy; ghost; Φ's weight free | FIBRE-START-PARTIAL (frozen) | refereed |
| Rotated form (RF) | under the Z₃, with the sextets' Sym²(16) charges, fixes pF = 1; under BS's convention pF stays free (HB); PQ couplings forbidden either way | R5: 0 | refereed |
| From the Planck mass down (TD) | a shape-blind start does not survive the running | CLOSED | refereed |
| U(16) start | D5 first only where the scale is wrong | does not relax B1 | refereed (no dispositions file; uncommitted) |
| Non-conformal ξ (XI) | ξ = 1/6 has no source; small ξ helps the history only within its uncertainty | K3; count unchanged | refereed |
| Strong sector (SS) | hyperquark loop a positive single trace; D5 the worst direction | CLOSED / MB | refereed |
| Gravity's scale at the start (LG) | B1 only if gravity couples through the metric alone (B1 restated) | MB; flat n = 1 CLOSED; B1 CONDITIONAL | refereed |
| Weighted perfect square (SQ) | no rank-one square with structural weights; Casimir hit at chance level | CLOSED | refereed |
| Bidoublet weight from geometry (HB) | pF = a free ratio of kinetic constants; uniform counting gives 1; 1/4 a counting artefact | CLOSED | refereed |
| Composite; one sector; emergent metric; contour; holography; null-cone read (26 Nov) | B1 not produced, or only by assumption; "born fair" OPEN-GENERIC | MB / CLOSED | **unrefereed headlines; uncommitted** |

The start-origin NOTE (unrefereed, uncommitted): the start must sit near 10¹⁶ GeV, not at the Planck scale; B1 across the
triplets and Φ stays declared, Φ's relative weight the hardest part; the sextet may be included. Test IRS is in progress.

## 6. The count in one place

- **The construction:** seven declared inputs and θ̄. Unchanged.
- **The benchmark:** trades (i) for the premises of 4.1 (the sextet premise swapped, not added), supplies (iv)'s sign at
  one point, and adds 11-13 items for the Higgs, 7 hard, plus the neutrino side. Unchanged by the sextet, WR and every
  closure of 25-28 Nov.
- **Predictions:** none from the geometry. The top-mass condition [THM2-DEPENDENT] rests on declared inputs and lowers
  nothing.
- **Test SP** (folded in 29 Nov): with K1's neutrino inputs held, the shape ratios and two-loop labels are stable across
  the strip, the scales and inflation verdicts are not; the neutrino numbers are inputs. No count changes.

## 7. Sources

- **Sections 1-2:** `big_paper/big.tex`; `../vacuum_selection_audit_2026-11-24/REPORT.md` §0 and `working/referee*.txt`;
  `../vacuum_selection_note_2026-11-07/vacuum_selection.tex`.
- **Section 3:** DISPOSITIONS_FG_SX, DISPOSITIONS_BS, DISPOSITIONS_RIDERS, DISPOSITIONS_WR (with its 29 Nov addendum) and DISPOSITIONS_SP, each in its folder (fibre_group_start_2026-11-25,
  benchmark_sextet_bs_2026-11-25, benchmark_sextet_riders_2026-11-26, weight_region_wr_2026-11-27, strip_predictions_sp_2026-11-28).
  [THM2-DEPENDENT]: `../test_thm_2026-11-26/REPORT_THM.txt` (unrefereed);
  `../test_thm_nnlo_2026-11-26/REFEREE_THM2.txt` (no dispositions file; uncommitted); `big.tex` l.4448 (PDG 2026).
- **Section 4:** `../added_items_reaudit_aar_2026-11-24/DISPOSITIONS_AAR.txt` (with the 25 Nov decision and the CPS rider);
  `../cp_premise_scoping_cps_2026-11-25/DISPOSITIONS_CPS.txt`; DISPOSITIONS_BS; DISPOSITIONS_WR; DISPOSITIONS_XI S3.
- **Section 5:** SPEC_ENTRY.md with DISPOSITIONS_ENTRY.txt (both 28 Nov addenda); DISPOSITIONS_RF_TD, _XI, _SS, _LG, _SQ
  and _HB; `../u16_start_test_2026-11-26/REFEREE_U16.txt`; `../start_origin_round_2026-11-26/NOTE.md` and the 26 Nov notes it
  names.
- **Known stale text in the record** (not edited here): REPORT_THM2 still says 172.45 GeV, superseded by its referee.
