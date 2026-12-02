# Entry spec: what a route must deliver to lower the count (27 November 2026, revised after refereeing)

Author (27 Nov): "do 1 & 2" (1 = this spec; 2 = Scoping SQ, `../weighted_square_sq_2026-11-27/`).
Written by the main session from the record; nothing computed here. Referee: `REFEREE_ENTRY.txt` (SOUND WITH
CORRECTIONS, 3 MUST, 6 SHOULD, 9 MINOR, all applied below); `DISPOSITIONS_ENTRY.txt` takes precedence. The text as
refereed is kept in `working/SPEC_ENTRY_as_refereed_2026-11-27.md`. Labels: [R] record, [E] estimate, [I] my inference.
Paths are relative to `spectral_route_2026-09/notes/`.

## 0. Purpose, use and scope

A short screen to run **before** a new scoping aimed at lowering the count of declared items (rule R5). The conditions
are necessary, not sufficient. Failing a condition grades the candidate at once (CLOSED, or MODEL-BUILDING if it
passes only with new declared content), **except** where a condition says "re-fit": then the candidate needs the
benchmark's fit re-solved, not a verdict.

**Which conditions apply to which route** (referee M1):
- **(a) Routes that supply the boundary start** (B1, B3, Λ_b): S1–S10.
- **(b) Routes aimed at another hard item** (the up-down mixing, real couplings, the choice of neutrino fit) or at a
  construction input ((v), (vii)): S4, S5 where relevant, S8–S10.
- **(c) Frameworks that link the metric's emergence to the gauge sector at or above the Planck mass**: E1–E7, plus S1.
  E3 ("couples to the direction of the vacuum without declaring it") is met in the gauge-loop line by a
  direction-blind start plus the record's Pati–Salam loops below Λ_b, which choose D5
  [R: `start_origin_round_2026-11-26/NOTE.md` l.10-12]. It does not exclude a direction-blind start.
- Scale-free inputs (family number, hypercharge direction, θ̄) are screened by E6, J5, J8, not here.

## 1. Inherited conditions (pointers only)

- **E1–E7**: `planck_line_scoping_2026-11-17/NOTE.md` §4 l.134-149, as corrected by its `DISPOSITIONS_PL.txt` P1, P2.
- **SPEC** (`dynamics_blueprint_2026-10/SPEC.md`): K1–K4, J1–J9, rules R1–R6 (l.663-706).

## 2. New conditions (S1–S10)

**S1. Scale: bridge 5–7.5 e-folds from O(1) data.** The benchmark's start sits at Λ_b = 1.375×10¹⁵ GeV (adopted point
H_b, λ_N = 1, with the sextet) [R: `benchmark_sextet_bs_2026-11-25/DISPOSITIONS_BS.txt` l.49-52]; more generally near
10¹⁵–10¹⁶ GeV: Λ_b/M_WR saturates near 130–200 for any λ_N and the start must sit "near 10¹⁶ GeV" for large λ_N
[R: start_origin NOTE l.29; `fibre_group_start_2026-11-25/DISPOSITIONS_FG_SX.txt` l.37-41, windows 5.1×10¹⁵–1.5×10¹⁶
at λ_N = 100]. So ln(M̄_Pl/Λ_b) = 5.1–7.5 and (M̄_Pl/Λ_b)² = 2.6×10⁴–3.1×10⁶, depending on λ_N and on whether the light
Higgs is required [R: `low_gravity_scale_lg_2026-11-27/working/lg_geometry_output.txt` l.3, l.8 for H_b;
DISPOSITIONS_LG S5]. A route starting at the Planck mass must supply this from O(1) inputs: an exponential
(transmutation, a warp exponent 5.2–7.5), a volume factor, or a species/KK count of that size (the model has 144–412).
A shape-blind Planck start does not survive the running: the absolute-shape argument (GL-EB A1) and the two
PQ-charged Φ directions, which are not suppressed [R: `rotated_form_rf_2026-11-26/DISPOSITIONS_RF_TD.txt` SF-TD-1].

**S2. Sign and rank of an induced quartic** (an instance of SPEC R2, Pauli democracy). (i) The U(16)-flavour-blind
hyperquark (bubble / NJL) loop induces Σᵢ f(hᵢ) with f'' > 0: a positive single trace preferring maximal rank, D5 the
worst direction; proved near-critical; at strong coupling the corrections stay single-trace without a sign theorem
[R: `strong_sector_ss_2026-11-27/DISPOSITIONS_SS.txt` l.12-16]. Yukawa-type fermions give the right sign but are
shape-blind only with special structures [R: `b1_origin_scoping_2026-11-08/SCOPING_REPORT.txt` l.232-234]. (ii) A
bosonic sector coupled to the scalars only through the norm induces the norm squared with the wrong sign
[R: same report l.221-238; unrefereed scoping]. A start-supplying route must say which of these it evades and how.

**S3. Shape.** In the record's form the boundary quartic is (√λ_N A + √pF F + √pS S)², with A = |Δ_R|² + |Δ_L|²,
F = |Φ|², S = |Σ|² (squared norms) [R: `status_summary_2026-11-25/NOTE.md` l.48; `gl_mechanisms_2026-11-06/glhr/
glhr_lib.py` l.8-11]. Relative to the triplets the weights inside the square are w_F = √(pF/λ_N), w_S = √(pS/λ_N).
- **S3-a, per-multiplet norm-only form.** Within each multiplet the start depends only on its norm (B1's form). The
  record's tolerance: nearest face at M-distance 2.90×10⁻³ (content without Σ; with Σ the bidoublet face is
  2.37–3.16×10⁻³), a sufficient condition, not a necessary one: D5 is also first at M-distances 0.10–0.33 along one
  family [R: `b1_tolerance_2026-11-10/working/DISPOSITIONS_B1T.txt` l.9-10, l.20-25, l.95-100]. Test IRS
  (`test_irs_2026-11-26/`, in progress) bears on this.
- **S3-b, rank one, positive, unequal weights.** *Superseded by the measured joint region at H_b (Test WR,
  `weight_region_wr_2026-11-27/DISPOSITIONS_WR.txt`, refereed; λ_N = 1, mixing held, fit re-solved, vacuum searched):
  R-FLAGS about pF 0.14–0.44 × pS 0.55–1.45 (plus an unclosed corner at pF > 0.45, pS 0.5–0.65); R-STANDING a strip,
  pF about 0.18–0.33 for pS about 0.95–1.45, narrowing to 0.27–0.33 at pS 0.9, nothing below pS ≈ 0.87 (about a
  quarter of the flag area). A start-supplying route should land in R-STANDING, or in R-FLAGS with a stated re-fit.
  pF = pS < λ_N can pass R-FLAGS but not R-STANDING; the featureless pF = pS = λ_N fails (S3-c).* The earlier text:
  K1's one-at-a-time flag bands, others held, at λ_N = 1 and kept at
  fixed ratio along λ_N = 0.3–3: w_F ≈ 0.45–0.65, w_S ≈ 0.84–1.2 (the top an extrapolation [E]); same sign; portals
  those of a square, "under 1 %" [E, never varied] [R: status_summary l.94-97; `added_items_reaudit_aar_2026-11-24/`
  NOTE l.122-132, CLASSIFICATION_AAR l.69; `sigma_tie_st_2026-11-24/NOTE.md` l.127-128]. Not a joint region and not
  re-measured at H_b; the record has a window point outside it, GL-SQ's square at w_F = 0.41, pS = 0.90 with b86 free
  [R: gl_mechanisms NOTE l.708]; the robust feature is pS ≈ 0.9 (l.1209). **A candidate slightly outside the band:
  "re-fit", not CLOSED.**
- **S3-c, not the featureless norm.** w_F = w_S = 1 (the U(8,8) invariant (Tr X)², RF-b') fails the light Higgs
  (pF = 1 against 0.2–0.42) [R: DISPOSITIONS_RF_TD SF-RF-3]. A U(16) start λ[(tr SS†)² + r tr(SS†)²] keeps D5 first
  for −0.5 ≤ r ≲ 0.07 at λ = 1 (broader at λ = 0.1), and wherever M_WR is in band D5 sits at the edge of its selection
  [R: start_origin l.24; `u16_start_test_2026-11-26/REPORT_U16.txt` l.19-20, l.158-161].

**S4. Weights by structure, not by choice.** Weights carried by new free numbers are a swap: curvature couplings
(gravity's rank-one term has wᵢ = ξᵢ, or wᵢ = ξᵢ² on another branch) [R: DISPOSITIONS_LG S1, m4], declared charges, a
fitted portal; a number replaced by a condition is also a swap [R: `sigma_tie_st_2026-11-24/` DISPOSITIONS_ST F5(a)
l.51-53]. A weight "hit" counts only if the same structure fixes the portals and the overall sign, and only against
the coincidence scan's background rate: 0.37–0.42 chance hits per 1 % target, 0.17–0.58 with the choice of list
[R: `coincidence_scan_2026-11-19/` DISPOSITIONS_SCAN l.32-33; D1 there stays OPEN, l.9-12, l.42]. That rate belongs to
the scan's own list (~95 values): scale it to the density of the list actually tried (addendum, 28 Nov:
`bidoublet_weight_hb_2026-11-28/DISPOSITIONS_HB.txt` S1). Simple fractions built from n = 4, λ = −½ and self-duality
(1/4, 1/2, 1/3) are high-prior numbers and need a mechanism even more than others.

**S5. The Peccei–Quinn items.** The light Higgs needs b84 (the lever behind the up-down mixing) and b86 (closed by the
third-family fit) [R: SF-RF-1 l.12-15; status_summary l.98, l.101]. Every Spin(6,4) form forbids b86 [R: SF-RF-1].
Gravity-only couplings do not supply them [R: DISPOSITIONS_LG l.42-43; "PQ-blind" is I at source]. A route must
supply them or leave room for them without new items.

**S6. Discrete charges.** (i) The gauged Z₃ enforces baryon triality: ΔB = 1, 2 forbidden for every operator of any
dimension [R: `fermion_number_fix_2026-11-11/working/DISPOSITIONS_FNF.txt` l.12-13; fermion number itself is not
protected, X mod 12 is, l.17]. It does not commute with the Spin(6,4) boosts; under it the rotated form collapses to
the U(8,8) one and fails S3-c [R: SF-RF-3]. (ii) Sextet number, or Test BS's convention (sextet X = 0 with its own
number): all of H_b's results assume it exact; it sets the linear-in-sextet quartics to zero
[R: DISPOSITIONS_BS l.15-20, l.46]. A start-supplying route must respect both or state what replaces them.

**S7. No tied mass (B3).** A route that produces the square together with a mass term fails classical scale
invariance; for the Jordan-frame route the tied mass (2/3)λ_N M²/ξ ≳ 0.05 Λ_b² fails it by 10³–10⁴
[R: DISPOSITIONS_LG S2]. A D-term-like square with a Fayet–Iliopoulos-type constant carries the same problem [I].
A light-scalaron route also meets SPEC R6 (a standalone R² term spoils K4's minimal-gauge reading) [R: SPEC l.694-706;
DISPOSITIONS_LG S1].

**S8. Coupling and history conditions.**
- λ_N = O(1) (0.3–3) at a start only 0.295–0.308 e-fold below the one-loop pole: the start is near strong coupling
  [R: status_summary l.94; DISPOSITIONS_RF_TD l.36; DISPOSITIONS_LG S5]. Λ_b is fixed to the window's precision
  (×1.35 at H_b) by the M_WR band [R: `low_gravity_scale_lg_2026-11-27/working/REFEREE_LG.txt` l.75; status summary
  l.86].
- Exact left-right parity and real couplings at the start: a CP-symmetric start cannot give real couplings at the
  benchmark (Scoping CPS), and the mixing lever has no derivation (Scoping MD, MD-NONE) [R: memory index; files not
  re-opened here].
- **For routes that keep the declared history only** (status_summary §4.3: the history is declared input): no KK
  tower, modulus or radion below H_inf that would change the 4D inflation checks VC, IH, IH-R, XI (a flat single extra
  dimension has 1/R = 0.4–2.8×10⁹ GeV < H_K1 = 6.75×10⁹ GeV) [R: DISPOSITIONS_LG M1]; the light doublet's ξ_eff at or
  above ξ_req(matched M_h), which is −0.0132 at H_b's fixed-order M_h 125.347 GeV and moves from −0.048 to +0.003 across
  the matched-M_h columns (the record's declared −0.0398 fails the one-point value; the benchmark's history is
  undecided, IHR-MARGINAL) [R: `curvature_coupling_xi_2026-11-26/NOTE.md` l.21, l.145, l.150; DISPOSITIONS_XI l.9;
  `benchmark_sextet_riders_2026-11-26/DISPOSITIONS_RIDERS.txt` l.14-17]; generic UV terms in the Majorana sector need
  c ≲ 6×10⁻⁹ or flavour alignment [R: DISPOSITIONS_LG S3]. The boundary stage precedes inflation; inflation neither
  creates nor erases boundary couplings [R: `emergent_metric_scoping_2026-11-26/NOTE.md` l.15-16; unrefereed].
- Not a condition, but inherited: on K1's history, the light Higgs survives inflation only if
  M_t ≤ 172.63 ± 0.36 GeV (in effect SM metastability during inflation; a one-sided bound) [R: `test_thm_nnlo_2026-11-26/
  REFEREE_THM2.txt` l.6-7, m3 l.63-67; no dispositions file seen].

**S9. Ultraviolet honesty.** Strict K2 excludes every supersymmetric completion (caveat: a gauged discrete
R-symmetry) and every type II/I brane construction [R: `k2_uv_screen_2026-10-11/NOTE.md` §8 l.343-354]. A route that
claims S3-a from gravity or another UV sector must say what protects the global symmetry to ~1 %, since quantum gravity
is expected to break global symmetries [R: DISPOSITIONS_LG; I].

**S10. The count.** State what is removed and what is added. Progress means the net count falls, or the route predicts
something generic Pati–Salam does not (R5's two clauses), or a relation among independently measured quantities appears
(R3) [R: SPEC l.682-693]. A swap is graded as a swap.

## 3. Check against the 25–27 November candidates (in-sample: the conditions were drawn from these)

| Candidate | Fails | Grade in the record |
|---|---|---|
| Fibre-group start λQ₂² (FG) | S1 (β > 0 on the whole cone: no hierarchy, SU(2)_L broken); E5 / R1 (a ghost); S4 (Φ's weight left free) | frozen FIBRE-START-PARTIAL; fails in substance |
| U(16) start (U16) | S3-c | does not relax B1 |
| Rotated form, Spin(6,4) / U(8,8) (RF) | S3-c with S6, S5 | R5: 0 |
| Working down from the Planck mass (TD) | S1 | CLOSED |
| Non-conformal ξ (XI) | S10 (no count change) | K3; count unchanged |
| Strong sector, hypercolour (SS) | S2 (maximal rank); S5 [I] | CLOSED / MB |
| Gravity's scale at the start (LG) | S4, S5, S9; S7 (Jordan route); S8 (n = 1) | MB (n ≥ 2, warped); n = 1 CLOSED for the declared history; B1 premise CONDITIONAL / REFORMULATION |
| Null-cone quantisation, 2611.34924 | class (c): E3, S1–S3 (no matter, no scale) | CLOSED as a source of the positive norm |
| Composite start (26 Nov) | S2 / S10 | NJL MB; hypercolour CLOSED |
| One sector for vectors and scalars (26 Nov) | S10 | MB / CLOSED |
| Contour quartic check (26 Nov) | S3-c | CLOSED |
| Holographic emergence (26 Nov) | S10 | (a), (b), (d) CLOSED; (c) OPEN-GENERIC |
| "Born fair" emergence (26 Nov) | passes S1–S9 as an idea; fails S10 until a specific model fixes the quartic | OPEN-GENERIC |

The 26 Nov rows' grades rest on headlines of unrefereed notes [R: start_origin l.22-25; their NOTE files], not
re-read here; the "Fails" entries for those rows are my assignment [I].
What the screen shows has not been tried: one mechanism that meets S2, S3-b and S4 together. Scoping SQ asks whether
one exists.

## 4. Not covered

The joint (pF, pS) region at H_b was measured on 28 Nov (Test WR; S3-b). Still unmeasured: the portal variations,
λ_N ≠ 1, the same map at K1, and one open corner of the flag region (pF > 0.45, pS 0.5–0.65); the spec cannot be
sharper than they are.
