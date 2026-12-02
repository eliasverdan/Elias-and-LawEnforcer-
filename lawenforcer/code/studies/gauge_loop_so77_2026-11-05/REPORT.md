# Turning declared inputs into consequences: gauge-loop running and the SO(7,7) reading

*Final report, 5–6 November 2026. Task: the pasted research prompt on the crux paper (working draft of 5 Nov 2026).
Folder: `spectral_route_2026-09/notes/gauge_loop_so77_2026-11-05/`. Nothing in the record or the paper was edited, and
nothing is committed.* *14 Nov (record update): this report was committed in 102b47d (6 Nov), and the paper edits it proposes went into the crux paper the same day (2bb534d, "Add the gauge-loop exception ...", refereed).*

## 1. Verdicts

**Workstream 1 (the Majorana vacuum from gauge-loop running) — mechanism GW-PASS by the frozen rule, a formal
one-loop pass with no robust content; P1 and P2 FAIL (K2). Overall: (i) CONDITIONAL on B1 + B2 + B3, and the count of
declared inputs does not fall.**
- Gauge-loop running does select the right direction. At all 1296 grid points the minimiser of the running quartic is
  the D5 orbit (rank-one Δ_R, or its parity image Δ_L, with the other triplet and Φ zero and the SM algebra unbroken),
  with no tachyon: K1 and K4 do not fire. This is generic to left–right-symmetric Pati–Salam models with this carrier;
  Phase 0 shows it is representation theory.
- But the D5 quartic is already negative at m_R at every point, so there is no vacuum at the tuned scale m_R: K2 fires
  in both primary readings. (The RG-improved potential is bounded; its minimum is the radiative one.)
- Only the Gildener–Weinberg reading passes. Radiative breaking along D5 puts M_WR in the band [0.6, 1.7] m_R at 5 of
  the 1296 grid points, all at Λ_b = 10¹⁶ GeV (the grid's lowest) and λ_N = 1 (the top of the natural range), with
  f = 0.4–0.57 (the top of the Majorana range). M_WR never comes down to m_R itself.
- No in-band point survives the full one-loop uncertainty. The degenerate Majorana pattern survives two-loop gauge
  running (+6–7 %) or a factor-2 scale variation (+12 %) taken separately, but not both together, and not μ = eμ* ≈ v
  (+20 %); the other patterns fail either variant alone. The in-band boundary couplings λ_N ≥ 0.62 lie within an
  e-fold of the Landau pole of the 128-field norm coupling and 3–10 times above its tree-unitarity estimate
  (λ_N ≲ 0.1–0.2). The band is reached only through the strong-coupling asymptote of M_WR, where a one-loop treatment
  is least reliable.
- Inputs (ii) and (iv) come out with the wrong sign: the up-type doublet is the heavier one, and the coloured Σ
  components are lighter than the light doublet (tachyonic in Class B).

**Referee read (Workstream 1).** An independent referee with its own code (`working/referee_w1.txt`, scripts in
`working/referee_w1/`) reproduced the invariant count by a different method, the β functional to 10⁻¹³, the Yukawa
running, the matching, the grid results and the GW numbers. It confirmed the literal application of the frozen rule.
It raised no must-fix, 6 should-fix and 8 minor points, all accepted. The main ones:
- the robustness and perturbativity statements above (the earlier text kept the degenerate pattern as a survivor);
- at the 162 Class A points the GW flat-direction test is vacuous;
- the protocol's K4 also covers the GW flat direction, now tested;
- the band-interval scan covered 5 of the 27 Majorana patterns.

The corrections are below the marker of `working/W1_PROTOCOL.txt`.

**Workstream 2 (the SO(7,7) reading) — FAIL (K6) for block couplings that are not hierarchically small, with K5
open for a specialist.** The kinematics work cleanly:
- the identity component of the stabiliser of a Lorentzian 4-plane in Spin(7,7) is (Spin(1,3) × Spin(6,4))/Z₂, and its
  compact reduction is the paper's G_F (the full stabiliser has four components);
- every Spin(7,7) tensor or spinor field obeys the selection rule (−1)^{2s} = c, so the strict reading's tie of spin
  to B − L is automatic (statistics still comes from the spin–statistics theorem);
- the Majorana–Weyl 64 is one family with no mirror (K7 does not fire);
- the frame part of parity lies in Spin₀(7,7).

A field-dependent (Stelle–West-type) kinetic metric K_Φ = α tr XX + β tr XΦXΦ + γ tr XΦ²X + δ tr XΦX can make all 45
so(6,4) gauge fields healthy: the so(6), so(4) and boost blocks get κ₆, κ₄ and κ_b, and health needs κ₆, κ₄ and −κ_b
of one sign (with γ = δ = 0: Φ's eigenvalues on V₊ and V₋ of opposite signs, bc < 0). Equal couplings
g₄ = g_L = g_R need κ₆ = κ₄, a relation among the coefficients that no symmetry of the class protects.

The scales fail. With the Workstream 1 content the couplings unify at M_U = 8.63×10¹⁴ GeV (two loops), three orders
below any Planckian soldering scale. Whatever the boost coupling g_b, the cutoff is at most about
4πM_U/g_U ≈ 2×10¹⁶ GeV: the σ-model's own cutoff for g_b ≥ g_U, and for g_b < g_U the induced operator
(κ_b − κ₆) tr([π, F]²); naive dimensional analysis with 24 Goldstones gives 4×10¹⁵ GeV. Any linear completion of Φ
has an indefinite invariant form (49 negative-norm components; on so(6,4) alone, 30 positive and 24 negative). So the
class admits no consistent two-stage breaking; this step is ARGUED, not proved, and it assumes that the 40 mixed
generators have couplings of order one (soldering scale ≳ M̄_Pl/10). A compressed corner, with block coefficients
spread by 10⁵–10⁶, is not decided by K6 and is passed to K5. The torsion/Lorentz sector (K5) was not analysed, by
design: it is the human checkpoint, and the note for a specialist is ready (§7). Unless the class ties the image of e
to Φ's a-eigenspace, 40 misalignment modes stay physical, and their health is another K5 item.

**Referee read (Phase 0 and Workstream 2).** An independent referee with its own code (`working/referee_p0_w2.txt`)
reproduced every number and theorem and raised 1 must-fix, 3 should-fix and 8 minor points, all accepted. The must-fix:
the earlier "equal couplings need b² = c²" dropped the class's γ term and the allowed δ term; the corrected relation is
the unprotected κ₆ = κ₄ above. The corrections are recorded below the marker of `working/W2_PROTOCOL.txt` and applied
in `phase0/P0_RESULTS.md` and the specialist note.

**Workstream 3 (Spin(7,7) pushed further, 6 Nov; §9) — REFORMULATION, with health GHOST-BELOW-CUTOFF.** Acting as
the specialist for K5, as the author asked:
- At leading order the soldered Spin(7,7) theory with a majorant is healthy: GR plus an auxiliary gravitational
  connection, healthy Pati–Salam vectors, healthy massive boosts and healthy fermions.
- Exact parity removes every boost–fermion coupling, so the (6,2,2) vectors mediate no proton decay at tree level.
- It works naturally if everything breaks near the Planck scale. The measured couplings then need block coefficients
  in the ratio 1.18–1.31; all are O(1), and nothing is predicted.
- The equal-coupling version is not excluded by proton decay, given exact parity. But its majorant σ-model needs an
  unknown completion near 10¹⁶ GeV, 88× below the reduced Planck mass.
- Any Yang–Mills term for the Lorentz or mixed part of the connection brings ghosts at 0.38–0.75 M/√|κ|. So the
  gravitational connection must stay auxiliary, as in Einstein–Cartan gravity.
- Possible priority overlap: an unpublished June 2025 talk by Randono and Wise on non-compact GUTs with a dynamic
  Cartan involution.

**Workstream 4 (the naturality of the Spin(7,7) theory, 6 Nov; §10) — REFORMULATION. N1 NATURAL-CENTRAL, N2
LOCKED, N3 UNSTABLE (first reported STABLE; corrected).** The author asked to keep deriving the theory's naturality:
- *The gravitational connection.* The theory's own one-loop corrections regenerate kinetic terms only for the
  gravitational modes the fermions touch: the axial torsion vector, one scalar per V₊ direction, and six tensor
  components per V₋ direction. These modes are tachyons, apart from one healthy triplet.
  - With the leading logarithm and nothing more, none lies inside the effective theory unless a torsion-squared
    coefficient cancels the Palatini term to within 3–4.5 %.
  - With pessimistic allowances for higher loops and finite parts, the V₊ scalar reaches the theory's edge at a
    majorant scale f ≈ 1.4 M̄_Pl, with no tuning.
  - With a cutoff at the non-reduced Planck mass, the margin is gone.

  So the auxiliary connection is radiatively stable at central parameters, as GR with matter is, but only just. The
  fermion-induced torsion tachyon is new to the record.
- *Parity.* Exact parity is the statement that the laws use no spatial orientation. This reproduces Maiezza–Nesti
  (2022), which the record already had. The additions are small:
  - if the gauge group is declared to be the full two-component Spin(7,7), D-parity is a gauge element, so
    g_L = g_R follows from gauge invariance. That is a declared global form, so the parity reading is replaced, not
    removed;
  - parity forces θ_L + θ_R = 0, not θ_L = θ_R as W3 said;
  - after spontaneous breaking, the induced parity-odd boost coupling is about 2×10⁻⁵.
- *Equal couplings (corrected after Workstream 5's referee).* W4 first found the relation stable when imposed at the
  cutoff. That used SO(10)'s running for the boosts, which is wrong once the majorant heals them: they screen instead
  of anti-screening.
  - With the healed coefficients, imposing equal couplings at the cutoff has no self-consistent boost mass at all
    (verdict UNSTABLE).
  - So the relation survives only as a matching condition at the boost mass, W3's form.

**Referee read (Workstream 4).** An independent referee with its own code, in a different Clifford basis
(`working/referee_w4.txt`, scripts in `working/referee_w4/`), confirmed every frozen verdict. It raised 2 must-fix,
6 should-fix and 7 minor points, all accepted:
- a factor 2 in every induced coefficient, from applying a calibration meant for differently normalised generators.
  The margins above are the corrected ones;
- an overstatement about which time reversal the gauge group locks;
- the declared status of the full Spin(7,7);
- the novelty statements.

**Workstream 6 (where scenario A's boost sector becomes strongly coupled, 6 Nov; §11) — W5-EXCLUDED.**
- *Background.* Workstream 5, run by a side session (preliminary, `w5/W5_NOTE.md`), tested an idea: the strongly
  coupled sector that completes scenario A's majorant also makes the Majorana fields. Then Workstream 1's vacuum lands
  at the seesaw scale, but only if that sector sits at 1.0–2.4×10¹⁶ GeV.
- *The test.* Workstream 6 computed where the boost sector itself stops being perturbative.
  - Tree-level unitarity of the 24 longitudinal boosts fails at √(2π) f.
  - The referee found that the transverse modes fail earlier, at 1.36 f, because the majorant gives the boosts an
    anomalous moment.
  - At scenario A's points that is 1.7–3.2×10¹⁵ GeV, far below the window.
- *Consequences.*
  - Under Workstream 5's premises, the completion comes in too low for its mechanism. Its route to input (i), as
    Workstream 5 states it, closes.
  - The record's other routes to (i) are unrated or low prior.
  - Scenario A's gap below the Planck mass is several hundred.

**Referee read (Workstream 6).** An independent referee with its own code (`working/referee_w6.txt`) confirmed the
amplitudes in a third parametrisation, the normalisation, and the verdict, which it strengthened. It raised 3
must-fix, 4 should-fix and 8 minor points, all accepted below the protocol's marker:
- the transverse channels;
- the size of the gauge correction (5 %, not 1 %);
- the qualifier "as Workstream 5 states it".

**Correction to Workstream 4, from Workstream 5's referee.** W4's N3 assumed the boosts run as compact SO(10)'s X
bosons do. Majorant-healed boosts screen instead. With that fixed, imposing equal couplings at the cutoff has no
consistent solution (§10).

**Under the paper's rule R5 none of these workstreams lowers the count of declared inputs.** All are, at best,
reformulations whose new premises match or exceed what they remove.

## 2. What the record already had (checked before computing)

- **Planck-zero quartic tests (VA, 24 Sep; T2, 25 Sep).** These used the (4,1,2) carrier. On it the gauge part is
  nearly shape-blind, and the Majorana loop dominates.
- **X23 (QG-boundary scoping, 10 Oct).** This computed only the *scale* for the (10,1,3): the Coleman–Weinberg minimum
  sits at about Λ_b·e^{−1/4}, too high by about 10⁵. It did not compute which vacuum direction is selected on the
  decuplet. That question is new here.
- **The 27 Sep Chamseddine–Mukhanov SO(7,7) test.** Its verdict was GHOSTS / HEALTHY-BY-REDUCTION, with one family
  from the 64 and a majorant curing both the gauge and the fermion sectors. Doors H2 (CLOSED, theorem), H8(iii)
  (MODEL-BUILDING) and H9 (CLOSED, theorem) cover gauged so(6,4) and its reduction. Workstream 2 is door H8(iii) with
  an explicit action class.

Literature, all read in full text by a checking agent (`working/lit_report.txt`):
- Holthausen–Lindner–Schmidt treat doublets with a Z₄, not triplets, so their RGEs could not be reused.
- Nesti and Percacci set SO(7,7) aside in one sentence because of ghosts.
- Krasnov (1803.06160) builds one generation from SO(7,7) with global symmetry only.
- Maiezza and Nesti (2111.11076) obtain parity from spatial inversion times an internal rotation, and call
  noncompactness "potentially a serious problem".
- Citation fix: PRD 99 (2019) 064001 is arXiv:1812.02675.

## 3. Phase 0

Full write-up: `phase0/P0_RESULTS.md`; protocol: `working/P0_PROTOCOL.txt`.

| item | result | label |
|---|---|---|
| P0.1 | tr M⁴ = 33/23/21/17/15 and tr M² = 13 (decuplet) / 11 (E). Maxima 33, 38.420, 44.722, 54.384 on the D5 orbit, on both spheres, from 201 of 204 starts. Two implementations agree. tr M⁴(D5) = 15g₄⁴ + 12g₄²g_R² + 6g_R⁴ | REPRODUCED; closed form THEOREM |
| P0.2 | Lemma as stated **false**: for g_R² > 6g₄² the S-invertible decuplet beats D5, since tr M⁴(D5) − tr M⁴(S-inv) = 2g_R²(6g₄² − g_R²). Exact decomposition tr M⁴ = Σ_R k_R‖P_R(H⊗H)‖²; the Gram bound fails. Pure-tensor case and reduction to the decuplet proved. The spectral bound proves the corrected lemma on all of Sym²(C⁸) for g_R²/g₄² ≤ √3 − 1; for √3 − 1 < g_R²/g₄² < 6 the general case is NUMERICAL (physical ratio 0.90–1.28) | THEOREM (counterexample, decomposition, pure tensors for t < 6, all H for t ≤ √3 − 1, reduction, equality); NUMERICAL (general H, √3 − 1 < t < 6) |
| P0.3 | rank one in the decuplet ⇒ product (the minors) | THEOREM |
| P0.4 | 5.078×10¹³ (1 loop) and 4.401×10¹³ GeV (2 loops) from M_Z inputs; 4.5180×10¹³ (record 4.51799×10¹³) from M_t inputs; two integrators | REPRODUCED |
| P0.5 | only (7,7) admits MW spinors (Lorentzian base, λ < −¼; one configuration up to the overall sign); half-spinor → (3/2,½) ⊕ (½,3/2); frame P has block determinants (+1,+1); T and PT have (−1,−1) | THEOREM / COMPUTER-ASSISTED |

## 4. Workstream 1 in detail

Protocol: `working/W1_PROTOCOL.txt` (frozen prefix sha256 `0c14bb49…d75a`; witness in `working/W1_FREEZE_WITNESS.txt`).
Deviations D1–D3 (performance only, each verified) are recorded below its marker.

**Model.**
- Gauge group SU(4) × SU(2)_L × SU(2)_R with exact parity.
- Scalars Δ_R (10,1,3), Δ_L (10,3,1), Φ (1,2,2), all complex; three families.
- Majorana couplings f_i, family-diagonal; one Dirac coupling y on family 3.
- The Φ̃ coupling is set to zero, so a PQ U(1) is exact (stated approximation).
- Matching at m_R = 4.518×10¹³ GeV: g₄ = 0.568090, g_L = g_R = 0.540755, y = 0.458480.

**Steps 1–3 (machinery, all checked).**
- *Invariants:* 37 U(1)_X-neutral real quartic invariants, found by enumerating index contractions with numerical rank,
  and confirmed independently by exact Racah–Speiser counting (5/6/17/37 for Δ_R / Φ / Δ_R+Δ_L / all).
- *β-functional:* the one-loop functional form of Machacek–Vaughn,
  16π² dV/dt = ½tr V″² + (3/2)tr M_V⁴ − tr(M_F M_F†)² + Σ_X γ_X φ_X·∇V, fitted exactly onto the basis (residual ≤ 6×10⁻¹⁴).
- *Tests:* the SM test is exact (β_λ, β_{y_t}). The independent tensor check on the Δ_R sector, against verbatim copies
  of the record's refereed `pl_common.lam2`/`gauge_box`, agrees to all printed digits.
- *Step 3:* the gauge part along φ is exactly (3/2)tr M_V(φ)⁴, and the wave-function terms are shape-neutral on each
  irreducible field.
- *Deviation:* PyR@TE 3 was not installed (it would need a download); the two checks above replace it.

**Step 4–8 results (grid of 6 Λ_b × 8 classes × 27 Majorana patterns; tier-2 subset with 60 random starts).**
Full numbers below the marker of `working/W1_PROTOCOL.txt` (R1–R11); log `w1/logs/analyze_final.txt`.

| criterion | result | fires? |
|---|---|---|
| K1: the P1 minimiser is D5 somewhere | D5 at 1296/1296 points in P1 and in P2 (Δ_R condensed at 920, its parity image Δ_L at 376); tier 2 (60 random starts on 24 points) finds nothing lower (excess ≤ 1.3×10⁻¹⁵) | no |
| K4: tachyon at D5 | P1: smallest spherical-Hessian eigenvalue at D5 ≥ +0.091 at every point. GW flat direction (Class B): ≥ +4.1×10⁻⁴ (λ_N = 0.001), +0.077 at λ_N = 1, +0.082 to +0.084 at the in-band points | no |
| K2: no D5 vacuum at m_R (P1, P2) or B ≤ 0 (GW) | V₄(D5) < 0 at m_R at all 1296 points (−0.0057 to −344 per unit field; the 52 points beyond −10, at Λ_b ≥ 10¹⁸ GeV and λ_N ≤ 0.01, have left the perturbative regime). GW: D5 flat first and B > 0 at all 1134 Class B points; at the 162 Class A points V₄ vanishes identically at μ* = Λ_b, so the direction is not decided at tree level; B > 0 at all 1296 | P1, P2: yes; GW: no |
| K3: GW scale in the band at natural λ_N | 5 points, all at Λ_b = 10¹⁶ GeV and λ_N = 1: (f, pattern) = (0.4, D) 7.63, (0.5, D) 7.16, (0.5681, S) 7.52, (0.5681, H) 7.52, (0.5681, D) 6.62 × 10¹³ GeV. The band is entered at λ_N = 0.92 (0.5681 S, H), 0.62 (0.5681 D), and, from the referee's scan, 0.98 (0.4 D) and 0.78 (0.5 D). Band intervals were scanned for 5 of the 27 patterns at Λ_b = 10¹⁶ and 3×10¹⁶ GeV only; above 10¹⁶ GeV nothing enters for λ_N ≤ 30 | no |

- *GW scale against λ_N (figure F3).* At Λ_b = 10¹⁶ GeV, M_WR falls from 6.2–6.6×10¹⁵ GeV (Class A) to
  1.1–1.4×10¹⁴ (λ_N = 0.3) and 6.6–8.0×10¹³ GeV (λ_N = 1). At M̄_Pl it is still 1.6–1.8×10¹⁶ GeV at λ_N = 1. Beyond
  the natural range (λ_N = 30, Λ_b = 10¹⁶ GeV) it levels off at 5.1–6.2×10¹³ GeV and never reaches m_R.
- *Second method* (`w1/gw_check.py`). Along D5 the engine's β function equals the direct mass formula
  ½tr V″² + (3/2)tr M_V⁴ − tr(M_F M_F†)² + 4γ_R λ to 2×10⁻¹³ at 25 scales, and at μ* it equals 2B. The minimum sits at
  v ≈ 2.7 μ*. At the in-band points B is 54 % scalar loops, 47 % vectors and −1 % fermions (referee): the 128-scalar
  sector sets the GW scale as much as the gauge loops do.
- *Variants* (reported; they cannot change the verdict).
  - V-y (y₃ = 0.4847) moves M_WR by less than 0.1 %.
  - V-2L (two-loop gauge running) raises M_WR by 6–7 %; the band entry moves to λ_N = 1.20 (S) and 0.75 (D). The
    two-loop Majorana-Yukawa gauge term was left out; per the referee it lowers M_WR by 0.1–0.3 % and moves the D edge
    to 0.746.
  - Varying the scale of the one-loop potential changes M_WR by at most 1.5 % below μ* (0.3 % for μ ≥ 0.78 μ*). It
    raises M_WR by 12 % at μ ≈ 2μ* and by 20 % at μ = eμ* ≈ v.
- *Figures:* F2 (V₄(D5) at m_R), F3 (GW scale), F4 (doublet splitting) in `figures/`.

**Step 9: input (ii), the doublet splitting.**
- Gauge loops split nothing: at D5 the Φ block of the gauge quartic is fully degenerate, since tr(M_D² M_Φ²) treats
  both columns alike.
- The splitting comes from the Majorana–Dirac box ∝ f²y², and its sign makes the **up-type doublet the heavier one**
  at every grid point with f_max ≥ 10⁻³. The split grows as f², from 2×10⁻⁸ to 8×10⁻³ per unit field. At
  f_max = 10⁻⁵ the box itself, (1–3.5)×10⁻¹², sits at the numerical floor; only the 3 points of opposite sign there are
  noise (figure F4).
- That is the wrong sign, the same as the spectral potential's. Input (ii) is UNCHANGED.

**Step 9: input (iv), Σ ∈ (15,2,2).** Leading-log estimate (NUMERICAL-LL: gauge boxes only, with the couplings held at
their m_R values across the log; the full basis with Σ was not built):
- With Σ outside the λ_N norm (the task's Class B), its coloured components are **tachyonic** at D5: −0.07 v² at
  Λ_b = 10¹⁶ GeV and −0.14 v² at M̄_Pl, while Φ sits at +0.01 to +0.29 v².
- With Σ inside the norm, they still lie 0.06–0.13 v² below Φ.
- Casimir running of a common tachyonic mass makes Σ more tachyonic still (|m²| grows by ×1.43–2.05, against
  ×1.09–1.20 for Φ).
- So (iv) comes out wrong, as the paper's Casimir argument anticipated. Input (iv) is UNCHANGED.

**Step 10: robustness.**
- *The reading (added 6 Nov).* On this carrier the direction selected does not depend on the reading. Under a momentum
  cutoff the one-loop Λ² terms are proportional to tr M_V², tr V″ and tr(M_F M_F†). Each is a gauge-invariant quadratic
  form, so on an irreducible multiplet it is a multiple of the norm (Schur's lemma, THEOREM). Such terms cannot tell
  directions inside the decuplet apart. `phase0/p06_quadratic_schur.py` checks the vector term (COMPUTER-ASSISTED):
  at unit norm and g = 1, tr M_V² is 13 for every decuplet direction and 5 for every sextet direction. The log-level
  terms of the two readings agree to leading log. The crux paper's reading dependence on the orbit of rank one
  (Remark sign:loops) comes from E's sextet part: E is ¾ decuplet and ¼ sextet. So it would enter with the sextet
  (V-6, not run), that is, through premise B2.
- Three families: the grid's S/H/D patterns.
- The (6,1,1): by Phase 0's Theorem B the gauge quartic still prefers H₆ = 0; the full running with sextets was not
  computed.
- Two-loop running was not computed for the quartics. Two-loop gauge running (V-2L) and the scale variation above
  estimate what it would change. Where the answer is close (K3), the one-loop expansion for 128 real scalars is not
  under control:
  - the total-norm coupling runs at (n+8)λ_N/8π² ≈ 1.1–1.7 per e-fold for λ_N = 0.62–1;
  - its one-loop Landau pole is 0.6–0.9 e-folds above Λ_b (at 1.8–2.5 Λ_b);
  - tree unitarity in the O(128)-singlet channel, |M| = 2λ_N(n+2) with |a₀| ≤ ½, allows only λ_N ≲ 0.1–0.2;
  - the band is reached through the strong-coupling asymptote of M_WR (5.1–6.2×10¹³ GeV at λ_N = 30).

## 5. Ledger

| item | after this work | evidence |
|---|---|---|
| (i) the Majorana vacuum | CONDITIONAL on B1 + B2 + B3 (GW reading only), plus the declared values λ_N ≈ 0.6–1, Λ_b ≈ 10¹⁶ GeV and f ≈ 0.4–0.57. A formal one-loop pass: no in-band point survives the full one-loop uncertainty, and λ_N ≈ 0.6–1 lies near the Landau pole and above tree unitarity. P1 and P2: FAIL (K2: no vacuum at the tuned scale m_R, where the D5 quartic is already negative) | NUMERICAL (refereed) |
| (ii) doublet splitting | UNCHANGED (gauge loops give no split; the f²y² box makes the up doublet heavier) | NUMERICAL |
| (iii) PQ breaking | UNCHANGED (not addressed; the model keeps PQ exact) | — |
| (iv) (15,2,2) heavier than (1,2,2) | UNCHANGED (coloured Σ lighter, tachyonic at D5 in Class B) | NUMERICAL-LL |
| (v) m_R/Λ and v/Λ tunings | UNCHANGED. The GW reading would trade the m_R/Λ tuning for the declared λ_N and Λ_b: the hierarchy becomes dimensional transmutation, but the count does not fall. v/Λ is untouched | NUMERICAL |
| (vi) families and Yukawas | UNCHANGED (out of scope) | — |
| (vii) separate gauge bundle | UNCHANGED; Spin(7,7) would make it a gravi-GUT bundle, but K6 kills the class | §1 W2 |
| θ̄ | UNCHANGED; Spin(7,7) parity needs the θ-, Holst- and Nieh–Yan terms, and Φ-dependent parity-odd terms, set to zero by hand | ARGUED |
| exact parity (reading) | CONDITIONAL in W2: its frame part becomes a gauge rotation (THEOREM); exactness needs "no parity-odd terms" | THEOREM + ARGUED |
| strict reading (reading) | CONDITIONAL on the premise "all fields are Spin(7,7) tensors or spinors": then (−1)^{2s} = c is a selection rule (THEOREM given it); the premise fails with W2 | THEOREM |
| one-step breaking | UNCHANGED (W2 needs two stages and has none) | ARGUED |
| premise (S) | CONDITIONAL on "the gauge group is Spin(7,7) with a Lorentzian soldering", the frame group of the metric bundle along a section; replaced, not removed | THEOREM (kinematics) |
| g₄ = g_L = g_R at one scale | not obtained: needs κ₆ = κ₄ (a relation among the T1 coefficients that no symmetry protects) and a single scale; the data put it at 8.6×10¹⁴ GeV, below the cutoff bound only for block couplings that are not hierarchically small | NUMERICAL + ARGUED |

New premises that either workstream would add:
- Workstream 1: B1, quartics vanishing or shape-neutral at Λ_b; B2, decuplet-only scalar content (by Theorem B the
  sextet would not change the gauge preference); B3, classical scale invariance (GW reading).
- Workstream 2: the gauge group Spin(7,7); a soldering field with a Lorentzian image; a constrained Φ; a relation among
  the T1 coefficients (κ₆ = κ₄), unprotected; an action class with a coefficient window; image(e) tied to Φ's
  a-eigenspace, or 40 extra misalignment modes; two scales a factor 10³ apart.

## 6. Specific to the space of metrics, or generic?

- **Workstream 1 is generic.** Every step is a field-theory computation in a left–right-symmetric Pati–Salam model with
  this carrier; nothing uses the DeWitt metric. That the gauge-generated quartic prefers D5 holds for any such model
  (Phase 0 is pure representation theory).
- **Workstream 2 is specific in its kinematics only.** The (7,7) total signature, the one-family Majorana–Weyl 64, the
  G_F stabiliser and parity as a gauge rotation come from the metric bundle's frame group. (7,7) also appears in
  Krasnov and in Maiezza–Nesti, but there it is chosen, not derived. The dynamics and scales fail for reasons generic
  to non-compact gravi-GUTs.

## 7. Open questions for specialists

The note for a graviGUT or metric-affine specialist is `w2/W2_SPECIALIST_NOTE.md`, also published privately at
https://claude.ai/artifact/SrCKXJVAeqkRRr74Zvpv7y. Its five questions:
1. ghost/tachyon freedom of the Lorentz and mixed-40 sectors;
2. a healthy unbroken phase for the field-dependent kinetic metric between 10¹⁵ and 10¹⁸ GeV (with the O(1)-coupling
   assumption stated);
3. any dynamical or UV reason for κ₆ = κ₄, which no symmetry of the class protects;
4. mass signs of the mixed generators, and the health of the 40 misalignment modes if image(e) is not tied to Φ;
5. a principle forbidding parity-odd terms, including the Φ-dependent ones.

For Workstream 1, a question for a specialist in large-N scalar running. The leading logs, (n+8)²λ_N³ and higher, are
already resummed by the one-loop flow. Are the O(1/n) and genuine two-loop terms under control when 128 real scalars
share λ_N ≈ 1 at a boundary within an e-fold of the Landau pole? If not, the GW scale of §4 has no quantitative meaning
there.

## 8. Follow-ups (6 November)

- **The reading.** Workstream 1's choice of D5 does not depend on the reading on the decuplet-only carrier (§4,
  step 10). Every Λ² term of a momentum cutoff is a norm on each irreducible multiplet. The paper's reading dependence
  enters only through the sextet.
- **The crux paper.** Workstream 1 is a dynamics that picks the vacuum's direction without a ghost or a declared sign,
  though not its scale. That leaves four statements of `crux_paper/crux.tex` incomplete as worded:
  - the abstract's three branches;
  - the introduction's "in neither reading do the loops make one heavy state preferable to several";
  - §sign's "no dynamics tested sets both signs of the bit";
  - §rigid's "with one exception".

  `PAPER_EDITS_PROPOSED.md` gives exact old and new LaTeX for each: a new remark, two table rows, the H8 door, and the
  scoped summary sentences. Nothing in the paper is changed; that is the author's decision. *14 Nov (record update): applied to the crux paper on 6 Nov at the author's request (2bb534d).*
- **Not run, and why.**
  - V-6 (the sextet) and two-loop quartic running are long builds, and no outcome can lower the count under R5. Two-loop
    running would at best confirm that the pass is not robust.
  - Workstream 2's spectrum (step 3) waits for the specialist, as the task requires.

## 9. Workstream 3: the Spin(7,7) theory pushed further (6 November)

The author asked me to act as the specialist for Workstream 2 and to find out whether the theory can be made to work
naturally. Protocol: `working/W3_PROTOCOL.txt` (frozen prefix sha256 `17d2daec…4ae6`), with results R1–R7 below its
marker; scripts in `w3/`. The record already had the 27 Sep result that SO(7,7) is healthy only with a majorant, and
doors H8 and H9 against linear completions; those were not redone.

**The theory tested (class N).**
- Fields: a Spin(7,7) connection; a soldering form whose image is a Lorentzian plane; a majorant field on the internal
  complement V, i.e. a choice of positive 6-plane, a coset σ-model that the boosts eat; Majorana–Weyl fermions.
- Action: a Palatini term built from the full curvature, torsion-squared terms, an internal Yang–Mills term with one
  coefficient per block (so(6), so(4), boosts), and the fermion term with Γ₍₄₎ built from the majorant.
- At leading order there is no Yang–Mills term for the Lorentz or the mixed (spacetime–internal) part of the
  connection.

**What holds.**
- *Leading-order spectrum: healthy* (COMPUTER-ASSISTED, refereed).
  - The Lorentz connection solves to Levi-Civita. The graviton's form is M²/8 times the full Fierz–Pauli form, as in GR.
  - The mixed connection is purely algebraic, with no cross terms and full rank. Its form degenerates only on a line
    and a plane in the torsion and σ-model coefficients, never on an open set.
  - The 21 Pati–Salam vectors are massless and healthy, and the 24 boosts are healthy massive vectors; the coset
    metric is Riemannian. The fermions are healthy.
- *Exact parity keeps the boosts away from the fermions* (THEOREM + COMPUTER-ASSISTED, refereed in an independent
  Clifford basis).
  - The healthy fermion form needs Γ₍₄₎, and every boost generator anticommutes with Γ₍₄₎. The kinetic term's boost
    current is therefore a symmetric Grassmann bilinear and vanishes identically: 0 of 96 boost cases couple, while all
    21 compact generators do.
  - More generally, every parity-even dimension-4 boost current vanishes. The ones that couple are all parity-odd: a
    second kinetic structure without the majorant, and the axial-type term analogous to the pion–nucleon coupling. A
    field redefinition makes these one parameter.
  - So exact parity, which the ledger already needs for g_L = g_R, also removes boost-mediated proton decay at tree
    level. The (6,2,2) vectors are the X bosons that make proton decay fatal for a compact SO(10).
- *Scales, scenario B: natural but accommodating* (NUMERICAL, refereed). If the majorant and soldering scales both sit
  near the Planck mass, the couplings measured there need κ₆/κ₄ = 1.18–1.31 (breaking at 10¹⁷–2.4×10¹⁸ GeV), a
  10–15 % squashing of the majorant. Every coefficient is O(1) and nothing is tuned, but nothing is predicted.

**What fails or stays open.**
- *Equal couplings (scenario A) leave a gap below the Planck scale* (NUMERICAL + ARGUED).
  - The involutive majorant forces g₄ = g_L = g_R at the boost mass, which the data fix at 8.6×10¹⁴ GeV.
  - The majorant σ-model then becomes strongly coupled at 4πf = 2.8×10¹⁶ GeV (5.6×10¹⁵ GeV by naive dimensional
    analysis), 88× below the reduced Planck mass, and no linear completion is healthy (doors H8, H9).
  - With exact parity, proton decay does not exclude this scenario: the boosts decouple, and scalar exchange does not
    contribute. Without parity, an order-one axial coupling would give τ_p ~ 10³¹ yr and exclude it.
- *The gravitational connection must stay auxiliary* (NUMERICAL, with an analytic argument from the referee).
  - Once the mixed connection propagates, it is sick in every internal direction, for any internal signature: 0 of
    3000 random configurations are healthy.
  - The cause is its Lorentzian plane index, whose time component has the opposite kinetic sign, as in the Lorentz
    block. This is generic to gravi-GUTs of this kind, not specific to the (6,4) signature.
  - With Yang–Mills terms of natural size for the mixed or Lorentz block, ghosts and tachyons appear at
    0.38–0.75 M/√|κ|, up to 2.6 times below the protocol's cutoff proxy: the frozen health verdict is
    GHOST-BELOW-CUTOFF. This is the same situation as curvature-squared terms in ordinary gravity.
  - The theory is healthy if those terms are absent at tree level, as in Einstein–Cartan gravity, or only
    loop-suppressed.

**Literature** (`working/lit_w3.txt`; every source opened and checked).
- *Healing a non-compact gauge group with an internal-metric field is established*: Cahill, PRD 18 (1978) 2930;
  Julia–Luciani, PLB 90 (1980) 270; Cahill–Ozenli, PRD 27 (1983) 1396; Smolin, PRD 30 (1984) 2159. Gauged supergravity
  does the same (Hull, PLB 142 (1984) 39; Chiodaroli et al., arXiv:2312.17212): the vacuum breaks the group to a
  compact subgroup, and only the non-compact gauge fields get masses.
- *Fermion decoupling.* That non-compact gauge bosons decouple from fermions through the Cartan involution is not
  stated anywhere we found, nor is its tie to parity. The nearest is Chkareuli, PRD 114 (2026) 055038
  (arXiv:2511.19210): there the non-compact axial vectors of SL(2N,C) do not couple to fermions in the neutral-tetrad
  vacuum. In gauged supergravity the fermions carry only representations of the compact subgroup.
- *Possible priority overlap.* A. Randono and D. Wise gave a talk, "Non-Compact GUTs" (Perimeter Institute, June 2025),
  on Spin(4,6) → SU(2,3) → SM built with "a dynamic Cartan Involution". It claims a positive Hamiltonian and a
  mechanism that extends the proton lifetime, and may be the same effect as R4. Only the abstract exists; no paper was
  found.
- *Auxiliary fields.* Percacci, NPB 353 (1991) 271 (arXiv:0712.3545), notes that for an enlarged group torsion-squared
  terms alone leave part of the connection undetermined. In class N the Palatini term with the full curvature fixes
  every mixed component (rank 16 per direction, R2). Diakonov et al., PRD 84 (2011) 124042, warn that an indefinite
  quadratic form for an auxiliary field makes its Euclidean path integral ill-defined without a contour choice. The
  mixed fields here have signature (7,9), so the elimination holds at tree level.
- *UV caveats.* The majorant-type σ-model O(1,2)/O(2) has no 4D continuum limit on the lattice (de Lyra, DeWitt et
  al., PRD 46 (1992) 2527, 2538). One swampland-type paper (arXiv:2604.22656, resting on a charge-quantisation
  postulate) excludes non-compact gauge groups. Both bear on scenario A's gap.

**Verdict under R5: REFORMULATION, with health GHOST-BELOW-CUTOFF.** The Spin(7,7) theory can be made consistent and
natural as an effective theory below about 0.4–0.75 M/√|κ| (scenario B), or as a fully healthy one if the gravitational
blocks have no tree-level Yang–Mills terms. It then:
- replaces the separate gauge bundle, premise (S), the strict reading and the parity reading;
- reduces the parity reading to a single condition, no parity-odd term (none with an odd number of plane and V₋
  volume forms), which now does two jobs, g_L = g_R and boost decoupling;
- removes none of the declared inputs;
- predicts nothing a left–right-symmetric Pati–Salam model does not.

The elegant version with equal couplings is consistent with proton decay given exact parity, but needs an unknown
completion of the majorant near 10¹⁶ GeV.

**Referee read (Workstream 3).** An independent referee with its own code (`working/referee_w3.txt`, scripts in
`working/referee_w3/`) reproduced every computation and confirmed all frozen verdicts. It raised 5 must-fix,
5 should-fix and 6 minor points, all accepted:
- the stray pre-fix output of an orphaned first run, now set aside, with the outputs regenerated;
- the degeneracy locus;
- the reading of the mirror relation;
- the Lorentz-block ghost labels;
- the parity dependence of the boost decoupling.

The corrections are below the marker of `working/W3_PROTOCOL.txt`.

## 10. Workstream 4: the naturality of the Spin(7,7) theory (6 November)

The author asked to keep working on deriving the theory's naturality. Workstream 3 left three things declared or
unprotected:
- the absence of Yang–Mills terms for the gravitational connection;
- exact parity;
- in scenario A, the equal-coupling relation.

Protocol: `working/W4_PROTOCOL.txt` (frozen prefix sha256 `41f50c81…648f`), with results R1–R10 and deviations D1–D4
below its marker; scripts in `w4/`.

**N1. The theory's own loops leave the gravitational connection auxiliary (NATURAL-CENTRAL).**
- *The question.* Class N has no tree-level kinetic term for the Lorentz or mixed (spacetime–internal) part of the
  connection. Do its own quantum corrections regenerate one, with ghosts or tachyons below the cutoff?
- *Which loops.* At one loop only the fermions generate such terms. The mixed connection, and the contortion once the
  Levi-Civita part is split off, enter every bosonic vertex without derivatives. So bosonic loops, gravitons included,
  give them no momentum dependence (the referee's extension). The pessimistic factor 3 below is a two-loop and
  finite-part allowance.
- *Which modes.* The fermions couple to three kinds of component, and only those acquire kinetic terms:
  - the axial torsion vector, the totally antisymmetric part of the Lorentz connection, with three times a compact
    gauge field's coefficient;
  - one scalar per V₊ direction, the trace of the mixed connection, with six times that coefficient;
  - six components per V₋ direction, the part antisymmetric in the frame and form indices, with the same coefficient.
- *Poles.* Together with the Einstein–Cartan algebraic terms of W3, these give tachyons, apart from one healthy
  triplet. In units of M̄²_Pl per unit of the logarithm, they sit at:
  - −(4/3)π²(1 + 8(t₁ − t₂)) for the axial vector;
  - −π²(1 − f²/12) for the V₊ scalar;
  - ∓2π²(1 + 8t_V − f²/4) for the V₋ tensor.

  The sign has a simple origin. Integrating the axial torsion out of the Einstein–Cartan action gives the Hehl–Datta
  contact interaction, whose sign is that of tachyon exchange, not healthy-vector exchange; the referee confirmed this
  in Shapiro's conventions.
- *Inside the effective theory or not.* The induced coefficient grows logarithmically below the cutoff, from zero at the
  cutoff, so the self-consistent test is a threshold on these numbers (protocol N1c).
  - With the leading log and no further loops, a tachyon comes below the reduced Planck mass only if a coefficient
    cancels the Palatini term to within 2.8 % (axial), 3.7 % (V₋) or 4.5 % (V₊, which only f² moves).
  - With pessimistic allowances (three times the loops, a finite part of 2), the V₊ scalar is inside the theory once
    f² ≥ 2.1 M̄²_Pl, at the edge of W3's coefficient box, without tuning. That is why the frozen verdict is
    NATURAL-CENTRAL, not NATURAL-AUXILIARY.
  - At a cutoff at the non-reduced Planck mass (5 M̄_Pl), the central parameters fail too: the V₊ tachyon is inside for
    f² ≥ 0.76 M̄²_Pl.
- *Reading.* The auxiliary connection is radiatively stable at central parameters, in the same sense as GR with matter:
  the curvature-squared terms the theory generates have their poles at the edge of the effective theory. But only
  just. The danger sits on W3's degeneracy loci, now exact: t₁ − t₂ = −1/8 for the Lorentz block, and
  t_V = −1/8 + f²/32 and f² = 12 M̄²_Pl for the mixed one. A larger majorant scale f brings the V₊ scalar closer, so
  scenario B prefers f somewhat below the Planck mass.
- *Checks.*
  - The same code reproduces the transverse Yang–Mills form on every compact generator (to 10⁻¹⁶, equal for SU(4) and
    SU(2)) and gives zero for the boosts.
  - A 4×4 Dirac computation reproduces the textbook Z_S/Z_V = 3/2. This tests only the relative structure, not the
    absolute normalisation.
  - The poles are rational multiples of π², checked to 10⁻¹³.
- *Deviations.*
  - D1: the first run had the Palatini sign wrong, which the script's own graviton check flagged. It is kept and
    labelled; the sign is fixed by a healthy graviton, not chosen.
  - Referee M1: the absolute calibration was applied to generators normalised differently from the fields, which
    halved every induced coefficient and doubled every pole. Run 5 corrects it and reproduces the referee's numbers;
    the verdict word is unchanged.

**N2. Parity is spatial reflection, given the gauge group (LOCKED; mostly a reproduction).**
- In Spin₀(7,7), the identity component, a spatial reflection can be undone only by an internal reflection of V₋:
  P-type left–right parity. A term breaks parity exactly when it needs a spatial orientation. Exact parity is
  therefore the statement that the laws use no spatial orientation, which GR already satisfies. Every term of W3's
  action passes; every parity-odd term W3 listed fails.
- This reproduces Maiezza and Nesti, *Parity from gauge symmetry*, EPJC 82 (2022) 491. The record already had their
  paper (W2 literature check; crux l.731), and my record check missed it before freezing (D4).
- *Time reversal (corrected after the referee).* A time reflection undone by a gauge rotation must reflect V₊; that is
  the charge-preserving class, Maiezza–Nesti's T_col. But the theory is only guaranteed the time reversal that CPT and
  spatial-reflection invariance give together. That one reflects V₋ and is charge-conjugating, as in the paper's Sym²
  realisation. The charge-preserving one is a symmetry only if D-parity is.
- The additions are small:
  - *D-parity in the non-identity component.* D-parity is one reflection in V₊ and one in V₋, mapping (4,2,1)_L to
    (4̄,1,2)_L. It lies in the second component of Spin(7,7), and preserves the majorant, the soldering and the healthy
    fermion term. If the gauge group is declared to be the full, disconnected Spin(7,7), gauge invariance then forces
    g_L = g_R and the carrier's left–right partner, and removes the parity-odd kinetic structure K′.
    - It leaves the other parity-odd boost current, the θ terms of SU(4) and of SU(2)_L + SU(2)_R, and the Holst and
      Nieh–Yan terms. So in scenario A, boost decoupling still needs reflection invariance. In scenario B the boosts
      are heavy enough (≥ 10¹⁷ GeV) that an order-one coupling gives τ_p ≳ 10³⁹ yr anyway.
    - Gauged D-parity as such is already in the record (Test B7.1, crux Remark num:prop:b71), and choosing the
      disconnected group is a declaration of the global form. So it replaces the parity reading; it does not remove
      it.
  - *A correction to W3.* Parity forces θ_L + θ_R = 0, not θ_L = θ_R.
  - *After parity breaks at m_R,* the induced parity-odd boost coupling is about 2×10⁻⁵ of a gauge coupling, so
    τ_p ~ 10⁵⁰ yr.

**N3. The equal-coupling relation is not stable (first STABLE; corrected to UNSTABLE).**
- *As first run.* Imposing the involutive relation at the σ-model cutoff instead of at the boost mass lowered the boost
  mass by at most a factor 1.7, to 5.0×10¹⁴ GeV. That run assumed the gauge fields and boosts run as in SO(10) above
  the boost mass. W4's referee confirmed that assumption.
- *The correction.* Workstream 5's referee showed the premise is false for class N. The majorant-healed boosts have
  the opposite PS-boost-boost vertex and no spin coupling, so they screen like scalars: a boost step of (−2, −3, −3)
  instead of (14, 21, 21).
- *The rerun* (`w4/w4_scales_healed_check.py`): imposing the relation at the cutoff then has no self-consistent boost
  mass anywhere between m_R and 5×10¹⁷ GeV. Under the frozen rule that is UNSTABLE.
- *The full coefficient.* The side session's Workstream 5C has since computed the remaining term (refereed there three
  ways; `working/W5C_PROTOCOL.txt`). The full class-N boost step is (−10, −15, −15), five times more screening than the
  dimension-4 estimate: the boosts' gyromagnetic ratio is 0, and the Goldstone couplings add to the screening. Rechecked
  here (`w4/w4_scales_w5c_check.py`):
  - imposing the relation at 4πf again has no consistent boost mass;
  - at the large-N cutoff 4πf/√24 there is a single degenerate root, at M_b = 4.7×10¹³ GeV ≈ 1.04 m_R.
- *Meaning.* Above the boost mass the couplings separate quickly. Scenario A's equal couplings are therefore only a
  matching condition at the boost mass (W3's S1), not a relation set in the UV.
- If Planck-scale physics feeds f² at loop size, scenario A also needs a 10⁻⁴ tuning of f.

**Verdict under R5: REFORMULATION.** Two of W3's premises become natural rather than arbitrary:
- the auxiliary gravitational connection is radiatively stable at central parameters, with thin margins;
- exact parity becomes "no spatial orientation", or, with a declared disconnected Spin(7,7), partly gauge invariance.

Neither removes a counted input, and nothing new is predicted. The one result new to the record is the
fermion-induced torsion tachyon at the Planck scale.

**Referee read (Workstream 4).** An independent referee with its own code, in a different Clifford basis
(`working/referee_w4.txt`, scripts in `working/referee_w4/`), confirmed NATURAL-CENTRAL, LOCKED, STABLE and
REFORMULATION. It raised 2 must-fix, 6 should-fix and 7 minor points, all accepted and recorded below the marker of
`working/W4_PROTOCOL.txt`. The main ones:
- the factor-2 calibration error;
- the time-reversal overstatement;
- the declared status of the disconnected group;
- "technically natural", which overstates, since no symmetry protects the zero;
- the fixed-log masses, which are not self-consistent and are replaced by the threshold test;
- the novelty statements.

## 11. Workstream 6: where scenario A's boost sector becomes strongly coupled (6 November)

**The question.** Workstream 5, run by another session (preliminary, its referee pending; `w5/W5_NOTE.md`), tested
an idea: the strongly coupled sector that scenario A needs to complete its majorant is also where the Majorana fields
form. It found that Workstream 1's vacuum then lands at the seesaw scale only if that sector sits at Λ_* ≈
1.0–2.4×10¹⁶ GeV. That needs Λ_* near 4πf; at the large-N estimate 4πf/√24 the right-handed breaking never happens
above m_R. Scenario A's own estimates of Λ_* span a factor 6.5, so the identification was a fit. Workstream 6 removes
that freedom by computing where the boost sector itself stops being perturbative. Protocol: `working/W6_PROTOCOL.txt`
(frozen prefix sha256 `781fa9b1…0690`), results R1–R5 below its marker; script `w6/w6_unitarity.py`.

**The method.**
- Above the boost mass, the 24 longitudinal boosts scatter like the 24 Goldstones of SO(6,4)/(SO(6)×SO(4)), by the
  equivalence theorem.
- Their tree-level amplitudes follow from Workstream 3's σ-model term, which gives exactly L₂ = (f²/2)(∂π)², so the
  decay constant is the f of m_b = gf/√2.
- The partial waves are diagonalised over all two-boost channels. The bound is |Re a_J| ≤ ½, with |a_J| ≤ 1 as a
  softer variant.

**Results** (COMPUTER-ASSISTED, with controls).
- *Controls.* The code reproduces the textbook O(N) partial waves exactly at N = 3, 6 and 10, for the sphere and the
  hyperboloid.
- *The strongest channel* is the SO(6)×SO(4) singlet at J = 0, with a₀ = −s/(4πf²). The full J = 0 spectrum is
  −1/(4π), −1/(8π), ∓1/(16π) in units of s/f², with multiplicities 1, 9, 110 and 180. The singlet is the Ricci
  curvature, −8, over 32π; a sphere with 24 Goldstones would have −23.
- *Cross-checks.* A second parametrisation (the Cayley map) gives the same on-shell amplitudes to 10⁻¹⁶, and the
  compact dual gives the same spectrum with the opposite sign.
- *The scale.* Unitarity fails at Λ_U = √(2π) f ≈ 2.5 f (soft: 3.5 f), a factor 5 below 4πf. Its near-equality with
  4πf/√24 is a numerical coincidence: the coset's own large-N factor is 9, which gives 4πf/3.
- *Closed form (referee).* a_J(R) = −c_J [C₂(V) − C₂(R)/2] s/f², with c₀ = 1/(16π), c₁ = 1/(48π) and C₂(V) = 4.
  Every eigenvalue follows; the singlet has C₂(R) = 0.
- *The transverse modes (referee, MUST-FIX).* The protocol assumed that only the Goldstone contact term grows. In
  class N that is false. The majorant-dependent gauge kinetic term gives the boosts an anomalous moment of order 1/f,
  and transverse-boost scattering by Goldstone exchange grows faster. The full boost sector saturates unitarity at
  1.36 f (soft 1.92 f), about 3.5 M_b. √(2π) f is the scale of the longitudinal channels alone, and an upper bound.
- *In GeV,* at scenario A's self-consistent point (f = 1.28×10¹⁵ GeV), Λ_U = 3.2×10¹⁵ GeV (soft 4.6×10¹⁵) in the
  Goldstone channels and 1.74×10¹⁵ GeV (soft 2.46×10¹⁵) for the full boost sector. The window's lower edge is
  1.0×10¹⁶ GeV.
- *Neglected terms.* The M_b²/s terms are 2–8 %. The hard gauge-exchange term is 5 %, not the 1 % first stated. A
  Coulomb logarithm of the opposite sign is IR-sensitive and conventionally excluded; even kept in full, it raises
  Λ_U only to 4.4×10¹⁵ GeV.
- *Caveat.* That point came from W4's N3, which the correction above withdraws. The verdict does not depend on it.
  Λ_U ≥ 10¹⁶ GeV would need f ≥ 4.0×10¹⁵ GeV (soft 2.8×10¹⁵), above every value scenario A allows: the largest is
  2.2×10¹⁵, at W3's matching at the boost mass. Workstream 5's referee also put the unitarity scale near 2.5 f
  independently. Workstream 5C's class-N threshold (below) settles what that referee had left undetermined.

**Verdict, as frozen: W5-EXCLUDED, confirmed and strengthened by the referee.**
- The majorant's completion is expected by about 1.7–3.2×10¹⁵ GeV. That is the standard reading of tree unitarity,
  not a theorem. There, Workstream 5's mechanism gives no right-handed breaking above m_R: its own map at S3's boost
  mass shows no crossing from 3.0 to 9.5×10¹⁵ GeV, and the first crossing is at 1.27×10¹⁶ GeV.
- Readings checked:
  - The strongest Goldstone channel, the singlet, is repulsive.
  - Taking only the attractive channel with the soft criterion reaches the window's edge in the Goldstone-only
    scope, but with the transverse modes every reading stays at or below 5.4×10¹⁵ GeV.
  - A "self-healing" strongly coupled boost sector up to 10¹⁶ GeV (Aydemir–Anber–Donoghue) is not excluded by tree
    unitarity as such. But it contradicts Workstream 5's premise of perturbative boosts.
- Ways out, all outside Workstream 5's premises or model building:
  - two strong sectors, which frees the boundary scale again;
  - a self-healing boost sector;
  - weakly coupled non-singlet states below about 1.4–2.5 f, which amounts to two sectors again;
  - changing Workstream 5's own premises, which its map makes unlikely to gain the factor needed.

  Doors H8 and H9 close linear completions that carry SO(6,4) representations.
- Workstream 5's referee found that its window rests on the compact-parent (SO(10)) boost threshold. The side
  session's Workstream 5C then computed the class-N threshold, Δb = (−10, −15, −15) (refereed there).
  - With class-N running, Workstream 5's window edge drops to 6.5–7.9×10¹⁵ GeV (3.0–3.6 f). That is still at least
    1.5 times the full boost sector's unitarity scale (1.36 f; soft 1.92 f), so Workstream 5 stays excluded.
  - W5C also finds that the boosts' dimension-6 and -8 current–current terms dominate near the cutoff: one loop over
    tree is 0.39 at 1.36 f, 1.35 at 1.92 f and 3.9 at 2.5 f. That is independent support for the lower scale.
- Scenario A's gap below the reduced Planck mass is several hundred: 440–990, depending on the matching point and the
  channel. W4 first had 151, and W3 had 88.

**Ledger.** Workstream 5's route to input (i), as Workstream 5 states it, closes. Input (i) is back to Workstream 1's
status: conditional on B1–B3, with the boundary scale and coupling declared. The record's other routes to (i) are
unrated or low prior (input-routes check, 31 Oct–3 Nov). The count is unchanged.

## 12. Code, inputs, outputs

Python 3.11.9, NumPy 2.3.3, SciPy 1.16.2, SymPy 1.14.0, Matplotlib 3.10.6 (Windows 11). Every script writes its output beside itself.
- `phase0/`:
  - `pscore.py` (group theory), `p01_gauge_quartic.py`, `p02_lemma.py`, `p02_scan.py`,
    `p04_matching_scale.py`, `p05_kinematics.py`, `p06_quadratic_schur.py` (the reading check, 6 Nov);
  - outputs `*_output.json` and `*_run*_output.txt`.
- `w1/`:
  - basis and engine: `fields.py`, `invariants.py` (basis `basis_37.pkl`, sha256 in `basis_37.sha256`),
    `count_characters.py`, `betacore.py` (generic engine), `ps_model.py`;
  - tests and fits: `sm_test.py`, `tensor_check.py`, `w1_fit.py` (→ `w1_fit.npz`, `w1_dense.pkl`),
    `w1_controls.py`;
  - runs: `w1_rg.py`, `fastv2.py`, `w1_scan.py` (grid → `w1_scan_out/`, tier 2 → `w1_scan_out_tier2/`; the
    D3 verification in `w1_scan_verify_d3/`; the aborted, unread smoke run of D1 in `w1_scan_smoke/`),
    `w1_analyze.py` (→ `w1_analysis.json`, `logs/analyze_final.txt`), `k3_scan.py`, `iv_leading_log.py`,
    `w1_figures.py`;
  - second method and variants: `gw_check.py`, `v_y.py`, `v2l.py`, `v2l_largef.py`, each with its `*_output.json`
    and run log;
  - logs in `logs/`.
- `w2/`: `w2_kinematics.py`, `w2_scales.py`, `W2_SPECIALIST_NOTE.md` / `.html`.
- `w3/`: `w3_clifford.py` (fermion couplings), `w3_blocks.py` (block structure, internal signs), `w3_gravity.py`
  (linearised gravitational sector; runs 2 and 3 are identical; the orphaned pre-fix run 1 is kept as
  `w3_gravity_run1_PREFIX_BUGS_orphaned_output.*`), `w3_gravity_check_degeneracy.py`, `w3_scales.py` (scenarios A and B,
  the axial coupling); each with its output and log. Literature: `working/lit_w3.txt`.
- `w4/`:
  - `w4_induced.py` (N1: fermion-induced kinetic terms, poles, naturalness scan). Run 5 is the result, with the
    calibration corrected after the referee. Run 4, before the correction, is kept as `*_run4_PRE_REFEREE_M1_*`; the
    wrong-sign run 1 as `*_WRONG_PALATINI_SIGN_*`.
  - `w4_parity.py` (N2) and `w4_scales.py` (N3, and the N2d estimate).
  - Each script has its output and log.
- `w6/`: `w6_unitarity.py` (controls, the class-N partial waves, the Cayley and compact-dual checks, the scales), with
  its run log and json.
- `w5/`, `working/W5_*` and `working/referee_w5/` belong to Workstream 5, run by another session; this report only
  cites them.
- `figures/`: F1–F4.
- `working/`: protocols, freeze witnesses, deviations, results and referee corrections appended below the markers;
  referee reports `referee_p0_w2.txt` and `referee_w1.txt`, with each referee's own scripts and logs in
  `referee_p0w2/` and `referee_w1/`; the literature check `lit_report.txt`.
- `PAPER_EDITS_PROPOSED.md`: proposed wording for `crux_paper/crux.tex` (not applied).
