# Entry spec: what a route must deliver to lower the count (27 November 2026)

Author (27 Nov): "do 1 & 2" (1 = this spec; 2 = Scoping SQ, `../weighted_square_sq_2026-11-27/`).
Written by the main session from the record; nothing computed here. Unrefereed until `DISPOSITIONS_ENTRY.txt` exists;
that file will take precedence. Labels: [R] record file:line or file + section, [I] my inference.

## 0. Purpose and use

A five-minute screen to run **before** any new scoping aimed at lowering the count of declared items (rule R5). It
extends the Planck-line entry test E1–E7 (`../planck_line_scoping_2026-11-17/NOTE.md` §4, as corrected by its
`DISPOSITIONS_PL.txt` P1, P2) with what the work of 25–27 November established. A candidate that fails any condition
below is graded at once (CLOSED, or MODEL-BUILDING if it passes only with new declared content) and needs no scoping.
A candidate that passes every condition earns a full scoping. The conditions are necessary, not sufficient.

## 1. Inherited conditions (pointers only)

- **E1–E7** (Planck-line §4; DISPOSITIONS_PL): a weakly coupled spin-two regime with full diffeomorphism invariance;
  no gauge-neutral fermion (strict K2); coupling to the *direction* of the vacuum without declaring it; gauge fields
  elementary (or induced with declared content, MB) where the graviton is weakly coupled; no physical negative-norm
  directions and no fermions as metric fluctuations; room for rank minimality, hypercharge and families; at least one
  declared input fixed by the candidate's own consistency.
- **SPEC** (`../dynamics_blueprint_2026-10/SPEC.md`): K1–K4 (Pati–Salam type and parity as an elementary connection;
  strict spin-PS global form; one 16 per family; λ = −½), J1–J9, and the rules R1–R6 (indefiniteness, Pauli
  democracy, one object with two jobs, the SM calibration, the input count, ultraviolet closure).

## 2. New conditions (S1–S10)

**S1. Scale: bridge seven and a half e-folds from O(1) data.** The start sits near Λ_b = 1.375×10¹⁵ GeV (adopted point
H_b, with the sextet) and not at the Planck mass: Λ_b/M_WR saturates near 130–200 for any λ_N
[R: `../start_origin_round_2026-11-26/NOTE.md` l.29; `../benchmark_sextet_bs_2026-11-25/DISPOSITIONS_BS.txt`].
ln(M̄_Pl/Λ_b) ≈ 7.5, and (M̄_Pl/Λ_b)² ≈ 3.1×10⁶ [R: `../low_gravity_scale_lg_2026-11-27/DISPOSITIONS_LG.txt`]. A
candidate starting at the Planck mass must supply this from O(1) inputs: an exponential (transmutation, warp factor
5.2–7.5), a volume factor of ~3×10⁶ in M², or ~3×10⁶ species or KK states (the model has 144–412). Running from a
shape-blind Planck start fails (rank-2 directions grow, a pole 0.3 e-fold above Λ_b) [R: DISPOSITIONS_RF_TD.txt, TD].

**S2. Sign and rank of an induced quartic.** Any flavour-blind fermion loop induces Σᵢ f(hᵢ) over the eigenvalues of
SS† with f'' > 0: a positive single trace that prefers maximal rank, D5 being the worst direction
[R: `../strong_sector_ss_2026-11-27/DISPOSITIONS_SS.txt`]. Any propagating bosonic sector coupled to the norm induces
the norm squared with the wrong sign [R: `../b1_origin_scoping_2026-11-08/SCOPING_REPORT.txt` l.221-238]. A candidate
must say which of these it evades and how.

**S3. Shape: a positive, rank-one, weighted square — not the featureless norm.** The benchmark needs the
boundary quartic λ_N(A + √pF·F + √pS·S)² (A, F, S the triplet, bidoublet and Σ norms) with, in linear weights relative to the triplets,
w_F ≈ 0.45–0.65 and w_S ≈ 0.84–1.2, same sign, portals equal to those of a square to better than 1 %
[R: `../status_summary_2026-11-25/NOTE.md` §4.2]. The fully featureless norm (w_F = w_S = 1; the U(8,8) invariant
(Tr X)², RF-b') FAILS the light Higgs (pF = 1 against 0.2–0.42) [R: DISPOSITIONS_RF_TD SF-RF-3]. A U(16) start
λ[(tr SS†)² + r tr(SS†)²] keeps D5 only for −0.5 ≤ r ≲ 0.07 and only where M_WR sits at the edge
[R: start_origin_round NOTE l.24]. The record's tolerance around B1: nearest face at M-distance 2.90×10⁻³
[R: `../b1_tolerance_2026-11-10/working/DISPOSITIONS_B1T.txt`].

**S4. Weights by structure, not by choice.** Weights carried by new free numbers are a swap, not progress: curvature
couplings ξᵢ (gravity's rank-one term has wᵢ = ξᵢ) [R: DISPOSITIONS_LG], declared charges, or a fitted portal; a
number replaced by a condition is also a swap [R: Check ST rule, `../sigma_tie_st_2026-11-24/`]. A weight "hit" counts
only if the same structure fixes the portals and the overall sign, and only against a look-elsewhere count of the
structural sets tried (standard of `../coincidence_scan_2026-11-19/`: 51 candidates, all negative).

**S5. The Peccei–Quinn items.** The light Higgs needs b84 (the lever behind the up-down mixing) and b86 (closed by the
third-family fit) [R: DISPOSITIONS_RF_TD SF-RF-1; status summary §4.2]. Metric, stress-tensor and ξR couplings are
PQ-blind [R: DISPOSITIONS_LG]; every Spin(6,4) form forbids b86 [R: SF-RF-1]. A candidate must supply them or leave room
for them without new items.

**S6. The gauged Z₃.** It enforces baryon triality (ΔB = 1, 2 forbidden for every operator of any dimension)
[R: `../fermion_number_fix_2026-11-11/working/DISPOSITIONS_FNF.txt` l.12-13, via DISPOSITIONS_LG m8]. It does not commute with the
Spin(6,4) boosts; under it the rotated form collapses to the U(8,8) one and fails S3 [R: SF-RF-3]. Any "boosted",
"rotated" or non-compact construction must commute with the Z₃ or state the sextet convention it needs.

**S7. No tied mass (B3).** Routes that produce the square together with a mass term fail classical scale invariance
by 10³–10⁴: the Jordan-frame constant (tied mass (2/3)λ_N M²/ξ ≳ 0.05 Λ_b²), a D-term-like square with a
Fayet–Iliopoulos-type constant [R: DISPOSITIONS_LG S2; I for the D-term case].

**S8. Keep the record's history valid.** No new state lighter than the inflationary Hubble rate
H_K1 = 6.75×10⁹ GeV (a flat single extra dimension fails: 1/R = 0.4–2.8×10⁹ GeV) [R: DISPOSITIONS_LG M1]; new curvature
couplings must keep the light doublet's ξ_eff ≥ −0.0132 [R: `../curvature_coupling_xi_2026-11-26/DISPOSITIONS_XI.txt`];
generic UV terms in the Majorana sector need c ≲ 6×10⁻⁹ or flavour alignment [R: DISPOSITIONS_LG S3]. The candidate
inherits the benchmark's one falsifiable relation: with the declared history, the light Higgs survives inflation only
if M_t ≤ 172.63 ± 0.36 GeV [R: `../test_thm_nnlo_2026-11-26/REFEREE_THM2.txt` (referee's corrected label
THM2-PREDICTS; no dispositions file seen)].

**S9. Ultraviolet honesty.** Strict K2 excludes every supersymmetric completion and every type II/I brane construction
[R: `../k2_uv_screen_2026-10-11/NOTE.md` §8]. A candidate that claims universality (S3) from gravity or another UV
sector must say what protects the global symmetry to ~1 %, since quantum gravity is expected to break global
symmetries [R: DISPOSITIONS_LG; I].

**S10. The count.** State what is removed and what is added. Progress means the net count falls (R5), or a relation
among independently measured quantities appears (R3). A swap is graded as a swap.

## 3. Check: the spec against the last three days' candidates

| Candidate (record) | Fails | Grade in the record |
|---|---|---|
| Fibre-group start λQ₂² (FG) | S3 (boundary vacuum or ghost) | CLOSED |
| U(16) start (U16) | S3 (narrow window, scale at the edge) | does not relax B1 |
| Rotated form, Spin(6,4) / U(8,8) (RF) | S3 with S6 (collapses to w = 1), S5 | R5: 0 |
| Working down from the Planck mass (TD) | S1 | CLOSED |
| Non-conformal ξ (XI) | S10 (no count change); S8 constrains | K3 / unchanged |
| Strong sector, hypercolour (SS) | S2 (maximal rank), S5 | CLOSED / MB |
| Gravity's scale at the start (LG) | S4 (wᵢ = ξᵢ), S5, S9; S7 for one route; S8 for n = 1 | MB |
| Null-cone quantisation, 2611.34924 | E3 and S1–S3: no matter, no scale | not relevant |

Each would have been graded in minutes by this screen [I]. The screen also shows what has not been tried: a
mechanism that passes S2 (positive, not maximal rank), S3 (rank one with unequal weights) and S4 (weights from
structure) at once. Scoping SQ asks whether one exists.

## 4. Not covered

The construction's own inputs that have no scale (the family number, the hypercharge direction, θ̄) are screened by
E6, J5 and J8, not here. The spec is written from the record's dispositions as of 27 Nov; it has not been refereed.
