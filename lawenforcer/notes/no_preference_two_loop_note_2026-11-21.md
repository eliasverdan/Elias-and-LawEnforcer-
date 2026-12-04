# Scoping NP2: the no-preference start, stated cleanly and taken beyond one loop (21 November 2026)

*Author, 21 Nov, after Test MP-SC: "i think that as far as premises go, minimal premises of a sort (ie, nothing is
decided, and there is no preference) is quite elegant. if it turns out that using these premises things line up or
very nearly, it would indicate that there is something to [the] idea, and that we should attempt to make it work
cleanly - the premises can then be stated clearly, or we can attempt to derive them."*

- *Files:*
  - *`BRIEF_NP2.txt`: frozen 12:50:15Z, with my predictions N1–N6; witness `working/FREEZE_WITNESS_NP2.txt`, prefix
    sha256 b50c87bc…6b41.*
  - *`working/INVENTORY_NP2.txt`: a read-only inventory of the engine and the record.*
  - *`working/np2_estimates.py`, `np2_budget.py`, `np2_start_sensitivity.py`: closed-form estimates and a read-only
    engine run, each with its outputs.*
  - *`working/referee_np2/`: the referee's report and its own scripts and runs.*
- *Refereed 21 Nov: `working/referee_np2/REFEREE_NP2.txt`, MAJOR REVISION, and the verdict word changed.
  **`DISPOSITIONS_NP2.txt` takes precedence.** This note was revised after the referee's read to follow the
  dispositions; the revision has not been re-read. The first version (13:13:59Z) said GO-CONDITIONAL.*
- *Tags: [R] record, [C] computed, [A] short argument, [I] inference, [H] heuristic, [L] literature from memory.*

## 0. Result

**NO-GO, by the frozen labels, refereed.** The no-preference start can be stated cleanly, and it implies one
prediction. But the statement is not precise enough to make that prediction sharp at any loop order, so a two-loop
build cannot test the premise.

- **The statement** (section 1): *at one scale nothing is decided. The three gauge couplings are equal in MS-bar,
  with no threshold offsets. The scalar sector depends only on its total norm, and its MS-bar norm coupling, at
  leading order in 1/N, has its pole there. There are no masses.* The two schemes are a definition the author would
  have to adopt; the words "nothing is decided" do not choose them.
- **The prediction** (section 2): α_s(M_Z) from α_em and sin²θ_W. This is Test MP-SC's ρ′ = 1 read the other way;
  at one loop it is 0.122–0.125.
- **Why NO-GO: two independent grounds.**
  1. *The start is not fixed by the premise.* The premise ties the pole of the scalar norm coupling to the gauge
     meeting point. Which scheme or regulator defines "the pole" is free by O(1) e-fold at leading order in 1/N. The
     referee measured the effect with the engine: 0.003–0.018 in α_s, more than the whole one-loop discrepancy. The
     scheme of "equal" is also free: 0.0009 within dimensional regularisation, about 0.009 for a static-potential
     scheme.
  2. *The band.* Even with every scheme fixed by convention, a build including the two-loop effective potential
     projects 0.0042–0.0065 in α_s by the record's linear rule. With the declared spread included, as the brief asked,
     it is 0.0054–0.0077. Both exceed 0.004.
- **The near-alignment sits inside that freedom.** At a lattice reading of the pole (π/a) the referee finds ρ′ =
  1.01–1.13, i.e. self-consistency at α_s ≈ 0.115–0.118. Nothing prefers that regulator, so this is not evidence.
  Neither is MS-bar's ρ′ = 0.74–0.85 evidence against.
- **What would be needed:** a physical definition of the boundary — a sector at Λ_b that fixes the regulator
  constants. The record has none:
  - the boundary-sector scoping of 11 Nov (refereed) found nothing that survives;
  - the pole-crossing reading (Test PX) was closed at scoping;
  - the derivation routes for each part found nothing (section 5).
- **What a two-loop build would still do:** check the gauge-loop line's one-loop results at the next order. Its
  deciding piece would be the two-loop effective potential, not the two-loop running. It is not a test of the premise.
- **The favourable reading, for the record only.** GO-CONDITIONAL would need all four of: quadrature; the declared
  spread kept as a condition; the MS-bar pole adopted as part of the premise; and a factor of 3–5 from the two-loop
  potential, which has no argument behind it.
- The count is unchanged.

## 1. The premise set as one statement (Q1)

**(a) The boundary: exact, in a named scheme** [A, R].
- "Nothing is decided" can be read to cover the gauge couplings: equal, with no offsets. Test MP-SC assumed this (its
  S3: an offset of 0.35 in 1/α_L − 1/α_4 moves ρ′ across the band). It is a definition to adopt, not a consequence of
  the words.
- It is natural with respect to the scalar sector itself. States with the scalar content's own indices shift
  1/α_L − 1/α_4 by only 0.106 ln κ; offsets as large as 0.35 need states with different C_A, such as heavy vectors
  (DISPOSITIONS m11).
- The engine has no thresholds at Λ_b and works in MS-bar (inventory E). Nothing on the record derives the equal
  couplings (section 5).
- The scheme matters:
  - MS-bar against DR-bar moves 1/α_L − 1/α_4 by 0.053, lowering α_s^SC by 0.0008–0.0009 [C];
  - a static-potential scheme moves it by about 0.55, about 0.009 in α_s [L] (DISPOSITIONS m9).

**(b) The pole: defined only with a scheme, and only at leading order in 1/N** [R, C].
- *At one loop* the start is universal: from λ_N = 10⁴ the flow is the pole trajectory (GL-C C1). The engine
  normalises V = (λ_N/4)(φ·φ)², with b₁ = 3.2423.
- *At leading order in 1/N* the bubble chain is regular as the bare coupling goes to infinity (Check LN s.3.1).
- *The pole's scheme* (DISPOSITIONS R1). The MS-bar pole sits at Λ·exp(c_reg/2 − 1) relative to the scale where the
  coupling is infinite with another regulator. If that scale is placed at the meeting point Λ*, the MS-bar pole lies
  above or below it by:
  - +0.75 e-fold (lattice, π/a) or +1.90 (lattice, 1/a);
  - −0.5 (sharp cutoff) or −1 (momentum subtraction).

  The referee's engine runs (shape-blind start at Λ*, MS-bar pole t₀ above it) move α_s^SC by −0.003 at t₀ = 0.31,
  −0.0047 at 0.5, −0.0072 at 0.75, −0.0098 at 1.0 and −0.018 at 1.9. Extrapolated, the other direction gives about
  +0.005 at 0.5 and +0.010–0.013 at 1. Because the premise ties the pole to the meeting point, this choice is physics,
  not a relabelling.
- *Beyond leading order the series is not under control:*
  - the two-loop term is suppressed by 9/N (1.24 % of one loop at λ_N = 0.11);
  - but every higher term also enters at first order in 1/N, and the series shrinks term by term only up to
    λ_N ≈ 0.5, which is the edge: there the terms are −0.056, +0.047, −0.020, +0.019; at λ_N = 1 they are −0.11,
    +0.19, −0.16, +0.30 [C];
  - at N = 248 the four- and five-loop coefficients are dominated by formally O(1/N²) parts, so even the summed
    O(1/N) β function would not settle this region (DISPOSITIONS S1).
- So GL-C's refereed reading stands. Check LN s.3.2 ("ordered below λ_N ≈ 9") was too strong; a rider is in its
  report.
- *A handover* to explicit loops should sit at λ_N ≤ 0.5 (0.3 is better). The truncation envelope above it is ±0.0014
  in α_s (DISPOSITIONS S2). The sign of the net effect beyond leading order is undetermined (S10).
- *The a0 bound* [I]: at leading order in 1/N and for the singlet (norm) channel, the record's strict tree-unitarity
  bound is conservative for the norm coupling's running. This says nothing about the shape quartics, the other
  channels or the GW computation; GL-T's criterion is unchanged. The pure O(248) trajectory sits 13 % below the
  record's a0 at μ_m (DISPOSITIONS S3).

**(c) Declared start choices stay declared** [R].
- *The R3 cases* are Majorana couplings: D = (f, f, f) and S = (0, 0, f) with f = 0.5681, and H = (f/100, f/10, f)
  with f = 10⁻⁵. They are set at m_R and, in the rematch, at μ_m "as declared".
- *The fits* fix the light-Higgs composition, and with it y, s and tan β.
- *The statement* covers the start and fixes neither. The natural no-preference extensions to this sector are already
  on the record and fail or are weak (DISPOSITIONS S8):
  - family democracy contradicts the data;
  - a single coupling is dead;
  - Majorana equal to Dirac is unjustified or tested;
  - a family-blind Majorana coupling was taken up as Test PT-M.
- *The spread* in α_s^SC is 0.0025: 0.1229 / 0.1237 / 0.1254 in the consistent-2L column, 0.1222 / 0.1230 / 0.1247
  at one loop.

## 2. The one prediction (Q2)

- **Top-down** [A]. Start at Λ_b with one coupling g_b. Run down; D5 forms at M_WR; match there with the vacuum's own
  thresholds; run to M_Z. Two numbers give three couplings, so there is one prediction: α_s(M_Z) from α_em and
  sin²θ_W. At one loop (MP-SC) it is 0.1222–0.1254, against the measured 0.1180.
- **Conditional on** [R, A]:
  - the carrier, exact parity, the strict global form, and D5 as the vacuum;
  - the declared Majorana couplings and fit;
  - y_b and y_τ held at their m_R values in the rematch;
  - the Standard Model content below m_R with a light doublet (declared);
  - the GW evaluation convention, which at one loop fixes even the sign (MP-SC R2b) and at next-to-leading order is
    replaced by minimising V_eff;
  - **both schemes in the statement.**
- **What an agreement would do under R5** [A; the bookkeeping is the author's]. The count could drop by one only if
  all of the following held:
  - the boundary in a named scheme is read as part of P4, and the pole in a named scheme as part of P6;
  - the Majorana pattern and the fit were fixed before the run; otherwise choosing the agreeing combination is "a
    tuning of a declared input";
  - the agreement were sharp enough to count.

  Which crux input item α_s belongs to was not checked. R5's second clause is not met, since generic left-right
  Pati–Salam makes the same relation.
- **The post-hoc caveat** [A]. P4 was chosen after the one-loop near-coincidence (look-elsewhere 23 %). Writing α_s
  down before a run would protect the computation, not the choice of premise.

## 3. Machinery (Q3)

**In the record:**
- the one-loop functional for the 248-scalar content (83 invariants);
- two-loop gauge running;
- the one-loop Coleman–Weinberg potential;
- Hall's one-loop matching with the vacuum's own thresholds;
- two-loop Standard Model running;
- the O(248) series to five loops;
- **GL-C's `twoloop.py`**, the complete Luo–Wang–Xiao two-loop quartic functional, validated on the Standard Model
  (21 coefficients to 8e-13) and by its referee, but wired only to the 128-scalar content.

**For a next-to-leading-order check of the gauge-loop line** (not a test of the premise):

| | Piece | Status | Size |
|---|---|---|---|
| A | two-loop quartic β for the 248-scalar basis | extend `twoloop.py` (about 3 GB cache) | moderate |
| B | two-loop β for f, y, s | nowhere in the record | moderate |
| C | **two-loop effective potential along D5** | nowhere; GL-C used the scale variation as its stand-in; Goldstone infrared treatment needed (9 broken generators plus the scalon) | large |
| D | the start beyond leading order in 1/N | a handover at λ_N ≤ 0.5 plus its envelope; the summed O(1/N) β function would not suffice at N = 248 | small; not removable |
| E | three-loop quartic terms in the gauge β | negligible below the handover; above it, the same large-N problem as D | small |
| F | the definition of the pole | a statement, not code; this is the piece the premise does not supply | — |

Two-loop matching at m_R is not needed at this order. Running without C is not expected to narrow the band: on B2,
two-loop running alone moved u_d only from 0.099–0.101 to 0.090–0.097 (GLW_REPORT l.218).

## 4. Precision (Q4)

**Start sensitivity** [C; `np2_start_sensitivity.py`].
- Setting: MP-SC's 1L fixed points with fit F:0.5, Λ* held fixed. The λ₀ = 10⁴ run is a same-code control.
- Lowering the start coupling raises ρ′ monotonically. The slope is 0.44–0.47 per e-fold of pole shift for small
  shifts, falling to 0.37–0.40 at 0.31 e-fold — comparable to Check LN's response of 0.45–0.63.
- The referee extended this to the pole-scheme shifts of section 1(b).

**Budget** (DISPOSITIONS R2, R3; in α_s; the record's linear rule governs the verdict):

| Build | Linear | Quadrature |
|---|---|---|
| (a) two-loop running only | 0.0096–0.0120 | 0.0070–0.0087 |
| (b) plus the two-loop potential (reduction by 3–5) | 0.0042–0.0065 | 0.0023–0.0039 |
| (b) with the declared half-spread, as Q4 defines the band | 0.0054–0.0077 | 0.0026–0.0041 |
| (b) at a reduction of 2 | — | 0.0039–0.0049 |
| the pole's scheme, physically motivated range (not in the band) | 0.003–0.018 | |

The reduction factor is a heuristic: 2–2.5 by the referee's rough reading, so the range is widened to 2–5. The start's
envelope above the handover (±0.0014) is inside the (b) rows.

**Verdict:** NO-GO, on grounds (1) and (2) of section 0.

## 5. Derivation (Q5): pointers (inventory F)

- **The shape-blind start (B1):** the b1 scoping (8 Nov) found nothing that survives.
- **No scale (B3):** the b3 scoping (11 Nov, refereed) found nothing that survives.
- **Equal couplings (P4):** the gauge-origin re-screen (16 Nov) calls them "a consistency, not a derivation". The
  premise screen finds no carrier compatible with B1 and B2.
- **The start at the pole (P6):** model-building only; Test PX was closed at scoping.
- **The boundary sector:** the 11 Nov scoping (refereed) found nothing that survives.

## 6. Predictions (frozen in the brief; scored after the referee)

| | Prediction | Outcome |
|---|---|---|
| N1 | exact boundary part of the premise; scheme named; ambiguity below 0.001 (75 %) | held for MS-bar/DR-bar only; across physical schemes about ten times larger |
| N2 | pole defined at leading order in 1/N; two-loop terms suppressed by ~9x/N (65 %) | held only with a named scheme for the pole |
| N3 | declared choices stay declared; spread ~0.0025 persists (75 %) | held |
| N4 | no two-loop quartic code for 248 scalars (80 %) | held as written; missed GL-C's `twoloop.py` |
| N5 | band bins 20 / 50 / 30 % | > 0.004 by the record's rule (my 30 %); 0.002–0.004 only in quadrature |
| N6 | GO-CONDITIONAL 50 %, NO-GO 30 %, GO-DECISIVE 20 % | **failed**: NO-GO |

My first version also overclaimed in four places: that the strong stretch was largely under control; that the a0
bound was conservative without qualifiers; that the post-hoc caveat could be cured by writing α_s down first; and that
every part of the start was defined.

## 7. Limits

- All bands are projections. The reduction factor from a two-loop potential is a heuristic.
- The pole-scheme effects in the sharp-cutoff and momentum-subtraction direction are extrapolated.
- Engine runs: one-loop start, fit F:0.5, three points.
- The literature cited (Martin; Ford, Jack and Jones; the Goldstone papers; the V-scheme constant) is from memory.
- Not checked: crux.tex's input table and Test PT-M.

## 8. Record lines applied (after the referee)

- `../meeting_point_sc_2026-11-21/NOTE.md`: a dated rider pointing here.
- `../premise_inventory_2026-11-16/NOTE.md`: a second dated rider, with the statement, the verdict and its grounds.
- `../upstream_frameworks_check_2026-11-13/ln/REPORT_LN.txt`: a dated rider on s.3.2 and s.0(b), in the referee's
  wording.

## Rider, 21 Nov 2026 (Check SO; appended, the lines above are unchanged)

- The follow-up `../second_observable_2026-11-21/` (refereed; `DISPOSITIONS_SO.txt` takes precedence) asked whether a
  second measured observable could fix t0. Its verdict is NONE in substance.
- At the 12 MP-SC points with t0 = 0–0.8, in the record's form:
  - the fits' own Higgs doublets have no electroweak vacuum (λ(m_R) = −0.136 to −0.233);
  - the doublets that do have one are pure φ_d, φ_u or σ_d, so they are not the Higgs;
  - their M_h moves only 2.5–10 GeV per e-fold, less than the record's own one-loop spread.
- So the Higgs mass cannot fix t0, and the light-doublet obstruction holds at the meeting-point start.
