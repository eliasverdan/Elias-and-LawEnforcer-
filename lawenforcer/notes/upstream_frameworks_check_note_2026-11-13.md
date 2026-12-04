# Upstream frameworks: were four of them properly evaluated? (13 November 2026)

*Literature checks with one re-run, then two computed jobs. Refereed once on 13 Nov (referee A: §0–6, 4 MUST;
referee B: §7–10, 3 MUST), all MUST applied here. `DISPOSITIONS.txt` takes precedence over this note; the text before
the fixes is `working/NOTE_before_referee_fixes.md`. The record lines of §6 and §10 were applied on 13 Nov at the author's go-ahead, as 17 dated annotations in 8 record
files (no sentence deleted), in the wording DISPOSITIONS.txt supports.*
- *The author's question (13 Nov):* given that the dynamics must come from an outside or upstream theory, were these
  properly evaluated: (1) full quantum matrix models; (2) holographic and entanglement-driven emergence; (3) the
  functional renormalisation group; (4) statistical pre-geometry?
- *Files:* `BRIEF.txt` (kill conditions, written before any reading); `REPORT_M.txt`, `REPORT_H.txt`, `REPORT_D.txt`
  (the three agents' reports); `referee_d/` (scripts and outputs of Check D).
- *Tags:* [R] record; [L] literature; [C] computed; [I] inference; [M] checked by the main session.
- *Reading depth:* every paper was read by the agents through a fetch tool that returns a model-made digest, not the
  raw text. Section numbers and quotations are as the digest gave them. What I checked myself is marked [M] and is
  at abstract level only.

## 0. Result

No check finds a source for the dynamics. One grade of the record moves: the joint-emergence table's matrix-model row
goes from "look, low prior" to CLOSED under strict K2. Two sentences of the 27 October last-round note are wrong as
written; neither carries its conclusion.

| # | framework | state of the record before | check | verdict now |
|---|---|---|---|---|
| 1 | quantum matrix models | content match CLOSED (computed, kinematic); brane route OPEN-GENERIC; emergent-metric look specified, never run | M | **CLOSED** under strict K2 (K-M1, second clause: gauge-neutral fermions); MODEL-BUILDING without it (K-M2) |
| 2 | holography / entanglement | OPEN-GENERIC by screen and inference; no paper read | H | **OPEN-GENERIC stands** (K-H1), for the entanglement principles as a family too; the scalar-sector papers read are closed for the bit (K-H2) |
| 3 | functional RG | never used; its purpose covered by perturbative tests | none | not checked (a method; no target fixed point) |
| 4 | statistical pre-geometry | discrete QG CLOSED, one prototype, unrefereed; tensor models by name only | D | **CLOSED stands** (K-D1 as frozen), scope: the families read; by the obstruction audit's convention the same finding grades OPEN-GENERIC; 2 MUST on the prose |

## 1. What the record had (the answer to "properly evaluated?")

- **Matrix models.** The IKKT kill test [R: `../ikkt_2026-10/NOTE.md`] closed the content match for all 35 (signature, split) cases over eleven signatures:
  any four-dimensional split leaves an so(6)-type internal algebra (dimension 15, against 21). That is kinematic and
  holds for any dynamics. No effective potential was computed for any matrix model. Finite Dirac ensembles and the
  fuzzy induced action are closed elsewhere [R: B1-origin scoping; untested corners]. The look at the emergent metric
  [R: `../joint_emergence_scoping_2026-10-29/NOTE.md` §3.1, l.136] was not run.
- **Holography and entanglement.** Graded by the genericity screen and by [I] lines [R: BP l.451-460; OA l.85;
  LR l.183]. One part was computed: the vacuum bit is an entanglement bit on C⁴ ⊗ C², and neither standard
  "classicality" functional selects D5 without circularity [R: `../classicality_screen_2026-10-30/NOTE.md` §0].
- **Functional RG.** No hit in the spectral-route notes as a tool. Its stated purpose is covered: the tree-level top
  mass is bridged by two-loop running (Test M), and fixed-point boundary conditions were tested (P, P′, QG boundary,
  SPS-F, large N_F, QFP). Two verdicts rest on perturbation theory near its limit: the gauge-loop window at λ_N's
  one-loop Landau pole, and the large-N_F fixed point ("disfavoured, not refuted").
- **Statistical pre-geometry.** [R: `../dynamics_last_round_2026-10-27/NOTE.md` §2.1] one prototype and [A]/[I] lines,
  unrefereed. Tensor models appear only in the joint-emergence table.

## 2. Check M: the emergent metric of IKKT-type models. CLOSED under strict K2 (K-M1, second clause)

[L: `REPORT_M.txt`]
- **The induced gravity is finite and local only with maximal supersymmetry.** *(Referee A, MUST 1: the first
  version said the induced term itself needs it. It does not: Klammer–Steinacker, arXiv:0805.1157, induce the
  Einstein–Hilbert action by integrating out fermions in Yang–Mills matrix models without that assumption, with
  UV/IR mixing remaining except for N = 4 [M: abstract]. So K-M1's first clause is met only in the sense of
  finiteness and locality, and the verdict rests on the second clause.)* The Einstein–Hilbert term is a one-loop effect on a brane
  M^{3,1} × K with fuzzy extra dimensions K. arXiv:2110.03936's abstract says this requires fuzzy extra dimensions
  and maximal supersymmetry [M: abstract]. The agent's reading of the discussion: the mechanism works only in the
  maximally supersymmetric model; without it the term is cutoff-dominated (2303.08012 §2.2).
- **Gauge-neutral fermions are in the spectrum.** The general reason [A, referee A]: bosons and fermions are both
  in the adjoint of U(N), so on any background the fermions share the gauge bosons' representations, neutral ones
  included; the non-supersymmetric models have adjoint fermions or none. SPEC l.132-133 already implied this ("no
  type II/I brane construction, supersymmetric or not"). One instance: arXiv:1401.2020 (a standard-model-like
  background, not a Pati–Salam one): mirror fermions and further fields complete N = 4
  at higher energies [M: abstract]; neutral U(1) gauginos are stated in §4.4 [confirmed by referee A with a verbatim quote].
  A spin-3/2 state in the emergent theory was not found stated. So the record's 29 Oct reason ("the IIB gravitino")
  is better put as: neutral spin-½ gauginos. The conclusion is the same.
- **The internal vacuum is declared.** K is assumed in every paper read; the gauge group follows the chosen brane
  multiplicities; the computed one-loop potential fixes the radius of a given K only. So K-M2 is also met.
- **The emergent theory does not have full Diff.** Einstein–Hilbert plus axion and dilaton-type terms; the gauge
  symmetry is volume-preserving diffeomorphisms with a higher-spin extension (2110.03936 eq. 45; 2601.08031 §1, §4.1)
  [confirmed by referee A with verbatim quotes]. *(Referee A: the first version's "known, and not GR's" for the
  kinetic form falls. The kinetic form on the metric modes was not examined.)* Whether volume-preserving Diff
  changes the record's kinetic-form argument is a computation, not done.
- **Non-supersymmetric models** with an induced Einstein–Hilbert term exist (0805.1157; review 1003.4134), with
  UV/IR mixing. None was found with an emergent 3+1 metric of GR's kinetic form and full Diff, and none keeps
  strict K2.
- **A point on the record's IKKT note** [checked by referee A, verbatim quotes]: in the deformed Lorentzian runs
  the added fermion mass term itself breaks SO(9) to SO(6) × SO(3) (2604.25564 §4, one parameter set, N = 32). The
  record's own reference, 2604.19836, uses the same deformation family plus an anisotropic bosonic term (N = 128);
  the spontaneous step there is only SO(5) → SO(3). So the "six compact directions" of `ikkt_2026-10/NOTE.md`
  l.79-80, l.135-137 are largely imposed. The M1 closure rests on the algebra and is untouched.
- *Scope:* the IKKT model with its published deformations and backgrounds. Not a theorem on all Yang–Mills matrix
  models. Not reached: 2303.08012 §6.1, §7.4 and conclusion. The 14-matrix (7,7) model stays untested.

## 3. Check H: holography and entanglement. OPEN-GENERIC stands (K-H1)

[L: `REPORT_H.txt`]
- **(a) Dictionary, Harlow–Ooguri, codes.** Outputs: no global symmetries, completeness, compactness. Nothing on which
  subgroup is unbroken (1810.05338 §§1–3.1 read; §§4–9 not).
- **(b) Entanglement derivations of gravity.** Field equations for posited content (abstracts only). A gauge analogue
  exists for linearised vector fields (1905.10084). No derivation of a scalar potential or a quartic was found.
- **(c) Holographic composite Higgs.** The one family where an orbit-valued quantity is computed. The alignment
  follows from declared bulk embeddings, bulk masses and boundary terms (hep-ph/0412089; 2405.08714; 2404.14480). The
  only input-free piece is gauge-loop alignment toward the unbroken gauge group, which the record already scores.
  *This refines the record:* holography is not content-blind; its alignment is declared.
- **(d) Entanglement principles. The scalar-sector papers read: CLOSED for the bit (K-H2). The family:
  OPEN-GENERIC.** *(Referee A, MUST 3: the first version closed the family; the qualification below meets no kill
  condition, so the family is not closed.)*
  - Entanglement suppression in the two-doublet model gives a maximal SO(8) symmetry (2307.08112) [M: abstract]; no
    sign and no orientation. Other channels force all quartics to vanish (2409.13030). Maximal entanglement gives
    λ₁ = … = ±λ₅ with both signs allowed (2505.00873).
  - [I, the agent's] On the record's carrier the analogue is η_eff = 0, where D5 and E are degenerate: neither is
    favoured. No paper treats such a carrier.
  - *Qualification.* arXiv:2410.23343 minimises the entangling power of scattering and gets fermion mixing angles
    away from symmetric points [M: abstract, qualitative; Cabibbo about 6°, PMNS 29°, 29°, 16°, confirmed by referee A from the body]. So K-H2's clause "only symmetry-enhanced points" holds for the scalar-sector papers, not for the family.
    It does not reach the bit: it concerns fermion mixing through gauge exchange, is energy-dependent, and no scalar
    or vev version was found. Its later citations were not searched.
- **(e) Swampland through holography.** Filters only (abstracts and snippets).
- *Not searched:* holographic competing-order models; entanglement asymmetry.

## 4. Check D: discrete quantum gravity. CLOSED stands (K-D1); 2 MUST on the prose

[L, C: `REPORT_D.txt`, `referee_d/`]
- **MUST 1** [M: note l.76-77 against `proto_simplex_output.txt`]. "On generic (4,1) simplices … (5,1) and (1,3)" is
  contradicted by the note's own saved output: of nine rows, two give (4,2) on the spacelike-edge axes and one is
  not a (4,1) simplex (8 + 2 edges). The agent's statistics: (4,2) in 37 % of genuine cases at h = 2, falling to
  0.7 % at h = 100; the timelike class is (1,3) always; the exact equilateral CDT simplex gives (5,1)/(1,3). The
  conclusion "no split" stands and is stronger: none of the 210 partitions 6 + 4 gives (6,0) + (0,4).
- **MUST 2** [note l.84; not checked by me beyond the agent's reading of 1905.08669 §5]. "For gravity it is a
  continuum foliation, which is door H0b" states as fact what the CDT literature disputes: the layering is described
  as a lattice artefact, with a foliation-free variant in 2+1 dimensions. The H0b identification is conditional. On
  the other branch CDT regularises GR's own path integral and still supplies nothing for matter.
- **Re-run:** the unmodified prototype reproduces its saved output, all 19 lines; an independent script agrees on
  all 18 signatures. The (3,2) case is confirmed.
- **Literature additions.**
  - Tensor models: one model breaks U(N) → U(N₊) × U(N₋) from a declared quartic, with the choice among broken orbits
    left degenerate (1506.08542). The canonical tensor model's wave function peaks at Lie-group-symmetric
    configurations (1710.07449 [M: abstract]; the mechanism is from 1704.02113, which computes it for a randomly
    connected tensor network; referee A, MUST 2): a computed statistical preference among stabiliser types, the nearest thing to a
    counter-example. It fails OPEN-SPECIFIC: the representation is declared, the symmetry is read as spacetime, and
    there is no selection rule.
  - Group-field condensates, spin foams, CDT with gauge fields, causal sets: the internal group is an input or absent
    in everything read.
- *Convention [referee A; `REPORT_D.txt` l.302-306]:* under `obstruction_audit` l.85, "the group is an input"
  grades OPEN-GENERIC. CLOSED here is the frozen K-D1 word, with that scope.
- **SHOULD (7), left in the report:** the conformal-mode cure is entropic and conditional; in CDT edge lengths are
  fixed, so the fibre identification belongs to Regge calculus; the joint-emergence row l.50 cites the 27 Oct round
  for tensor models, which it never mentions.

## 5. Limits

- Refereed once; no second read. The agents and the referees read digests, not raw text; my own checks are five
  abstracts and the output files.
- The five flagged sentences (2110.03936 discussion; 2601.08031 §4.1; 1401.2020 §4.4; 2604.25564 §4; 1905.08669 §5,
  the last hedged: "several reasons to believe") were confirmed by referee A with short verbatim quotes through
  the same kind of tool. No PDF was opened: re-read before any use in a paper.
- Not done: any FRG computation; any matrix-model effective potential; the 14-matrix (7,7) model; the kinetic-form
  argument under volume-preserving Diff.
- The closures are of the literature read, not theorems.

## 6. Proposed record lines (applied 13 Nov as dated annotations; committed a0972bb)

1. `../joint_emergence_scoping_2026-10-29/NOTE.md` §3.1 and l.136: the IKKT-type look was run on 13 Nov: CLOSED under
   strict K2 (maximal supersymmetry required; neutral gauginos), MODEL-BUILDING otherwise; table row: no full Diff
   (volume-preserving, higher-spin); the kinetic form on the metric modes was not examined. Row l.50: tensor models were first read on 13 Nov.
2. `../dynamics_last_round_2026-10-27/NOTE.md` l.76-77: correction (the saved output has (4,2) in two rows and two
   mislabelled rows, one in each block; the exact CDT simplex gives (5,1)/(1,3); the conclusion stands). l.84: the H0b identification is
   conditional on the foliation being physical. Status line: §2.1 refereed 13 Nov, 2 MUST.
3. `../ikkt_2026-10/NOTE.md` l.79-80, l.135-137: the six small directions of the deformed Lorentzian runs are largely
   imposed by the added mass terms (2604.19836, 2604.25564); the closure is untouched.
4. `../gauge_bundle_mechanisms_2026-10-14/NOTE.md` l.87 and BP l.459-462 (not LR l.183, which is the Jacobson row): holographic composite-Higgs models do compute
   an alignment, from declared inputs.
5. `../dynamics_blueprint_2026-10/NOTE.md` §9.3: pointer to this note.

---

# Second round (13 Nov, later): Test M14 and Check LN

*The author, on §5's "not done" list: "we could try these?", then "Run both". Questions, kill conditions and words
were fixed in `BRIEF_M14_LN.txt` before any computation. Reports: `m14/REPORT_M14.txt`, `ln/REPORT_LN.txt`, each with
its protocol, scripts and saved outputs. The three items of §5 became two jobs: the 14-matrix model and
"a matrix-model effective potential" are one test; the functional RG was given a target and a cheaper check first.*

## 7. Test M14: a Yang–Mills matrix model in (7,7). CLOSED (computed), by K-14b; K-14c indicated at one loop, not decided; K-14a applies to the Yang–Mills term

[C: `m14/`; M: I read the decisive lines of the three output files]
- **The Yang–Mills (commutator) fermion term does not exist for one spinor (K-14a)** [confirmed by referee B
  with an independent construction of Cl(7,7)]. A real Majorana–Weyl 64 exists for (7,7), but C Γ_A is
  antisymmetric on a Weyl half, so Tr ψᵀ C Γ^A [X_A, ψ] vanishes identically [M: `m14_qa_output.txt` l.257; control
  (9,1) "S_F EXISTS", l.221-228]. The agent built the bilinear form directly from random non-commuting matrices,
  without assuming the structure constants' antisymmetry. The pattern depends on the dimension mod 8 only: it exists
  for n ≡ 2, vanishes for n ≡ 6 (so also (11,3) and (13,1)). A doubled spinor with an antisymmetric index gives a
  non-zero term: a declared extra structure, not pursued.
  - *This sharpens the record.* `../fourteen_directions_2026-10/NOTE.md` l.25 says "no supersymmetry beyond ten
    directions"; the computed statement is that the single-spinor model has no Yang–Mills fermion coupling.
  - *Not excluded [referee B, computed]:* the anticommutator coupling Tr ψᵀ C Γ^A {X_A, ψ}, non-zero for one 64 but
    not of Yang–Mills type (it breaks the shift X → X + c·1); three-form couplings (C Γ_ABC is symmetric on the
    half); a complex Weyl 64, which is the doubled spinor. No third invariant bilinear exists: the vector occurs
    once in 64 ⊗ 64, in the antisymmetric part.
- **The split (K-14b).** For spacetime (1,3) or (3,1) the centraliser is so(6,4) or so(4,6) (21 compact, 24
  non-compact generators); the 64 is (2,16) + (2′,16′), each 16 of (4,2,1) + (4̄,1,2) type. The ten internal scalars
  have kinetic terms η_ab K with one common K, exactly [M: `m14_qb_output.txt` l.31-37]: 6 of one sign, 4 of the other.
  The centraliser is a global symmetry; only U(N) is gauged. Nothing in the model removes the wrong-sign scalars.
  That nothing removes them, and that no background breaks the centraliser to so(6) + so(4) without a declared
  majorant, are argued, not computed (referee B, SHOULD 2).
  - *A count in the record is reversed.* With one η_AB and one time direction, the six internal directions sharing
    time's sign are the wrong-sign ones, not "the four negative directions" (same line of the record). The
    conclusion is unchanged.
- **One loop on commuting backgrounds (K-14c: indicated, not decided).** Exponent of |x_ij²| per pair: bosons and ghosts −12; no fermion
  factor for one 64, so net −12; with the doubled 64, +64, net +52 [M: `m14_qc_output.txt` l.93; IKKT control
  8 − 8 = 0 PASS, l.84]. *(Referee B, MUST 1: the first version named this as a ground of closure. It is not.)* The same −12 holds for
  Euclidean (14,0), where the bosonic model is believed to form a finite-size bound state [L, memory], not to
  collapse. The one-loop modulus fails exactly on the null cone, where the weight concentrates. So this shows that
  bosons and fermions do not cancel, and no more; the closure rests on K-14b alone.
- **The bit (K-14d): not done in general.** Nothing computed sees the orientation. But the model has a bosonic
  composite in the right representation, the five-form Tr X^[a … X^e], which contains a (10,1,3). It vanishes on
  commuting backgrounds and is non-zero only for N ≥ 3 (referee B), so K-14d is not established beyond them.
- *Not done:* non-commuting (fuzzy) backgrounds; the phase of the weight; the doubled-spinor model; any large-N
  numerics.

## 8. Check LN: the gauge-loop window's reach beyond one loop. REACH-UNCERTAIN; no functional-RG flow justified

[C: `ln/`; M: I read the reproduction in `ln_step1_run1_output.txt` and re-derived the coefficients by hand]
- **Reproduced by re-running the record's engine** at 4 of the 108 stored points; referee B's own re-integration
  agrees at three. Λ_b/M_WR = 28.85–33.74, as stored (GL-W, W-A). L₀ = ln of it = 3.36–3.52.
  Readmission needs 350–740, i.e. L larger by at least 66 %.
- **Normalisation** [M, by hand]: V = (λ_N/4)(φ·φ)², n = 248 real fields; b₁ = 2(n+8)/16π² = 3.2423;
  b₂ = −12(3n+14)/(16π²)²; the two-loop term equals the one-loop term at λ_N = 8.889. *(My message to the author
  said 128 fields; that is the B2 carrier. This window has 248.)*
- **A functional-RG flow is not justified by the frozen rule** (only REACH-OPEN would justify it). It is not
  shown to be useless: the piece it would compute is the unbounded one below.
- **Corrections to L** (the agent's table, `REPORT_LN.txt` l.211-236): two-loop norm term +0.5 to +6.8 %; three- and
  five-loop truncations −1.4 to −2.7 %; leading large-n rate +0.9 to +1.6 %; first 1/n term +11 to +12 % at the
  stand-in bare coupling 10⁴; the two-loop zero taken as real +14 %.
- *(Referee B, MUST 2.)* The 1/n estimate grows as ln λ₀: +21 % at 10⁸, 25 % at 10^9.5, 66 % at 10^26.8, and the
  window is defined at λ₀ → ∞. So "every estimate below 15 %" and "no correction approaches +66 %" are not
  established: the strong-coupling piece is not bounded by anything computed here, only by abstract-level
  literature (triviality).
- **Why the frozen word is UNCERTAIN and not ROBUST.** One class of estimate exceeds 25 %, downward: the constant
  relating the MS-bar pole to a physical cutoff at infinite bare coupling. At leading order in 1/n the pole sits at
  6.66/a on a hypercubic lattice: −21 % counted to π/a, −54 to −56 % counted to 1/a; +14 to +15 % for a sharp
  momentum cutoff. These say which scale is called the boundary, not how the couplings run. *(The first version said the word would otherwise be REACH-ROBUST; that falls with MUST 2.)* The literal ground is
  the 1/a convention alone (with π/a every row at 10⁴ is under 25 %); the substantive ground is the unbounded
  strong-coupling piece.
- **Not OPEN, as an inference only.** The expansion is not ordered at the start (λ_N = 10⁴ against 8.889), but the leading-order bubble
  chain is exact at any coupling, so the large-n control applies at leading order. Beyond it, above λ_N ≈ 9, it is
  not controlled; the summed O(1/n) beta function was not computed.
- **The finding.** The reach is set at weak coupling: 0.31 of the 3.4–3.5 e-folds are spent above λ_N = 1, and
  0.035 above 8.889. *(Referee B, MUST 3: the agent's 0.45–0.63 was computed for time lost only.)* For time lost the response is
  0.45–0.63; for time gained, referee B's engine runs give 0.5 rising to 0.85–1.0 for large gains (a balance
  argument gives ½ for small ones). At the one point run, reaching 350 (+73 %) needs 2.9 extra e-folds above
  λ_N = 1 or 2.4 above 8.889 [M: `working/referee_B/refB_ln_engine2_output.txt` l.7, l.13], about 8–9 times the
  0.31 that one loop spends above λ_N = 1; 740 was out of the engine's range. That several e-folds of walking at
  strong coupling are needed stands. The record states the maximal reach but not this factor.
- **Record points, no verdict moved:** GL-C's "factor about 1.4–1.5 either way" for the pole against a compositeness
  scale is wider on one side at leading order in 1/n (2.1× or 6.7× above a lattice cutoff; 1.65× below a sharp one).
- *Not done:* the full 248-scalar two-loop functional; two-loop Yukawa running; the summed O(1/n) beta function;
  any lattice or functional-RG computation; 5 of the 108 window points were run; literature at abstract level.

## 9. Where the four frameworks stand after both rounds

| framework | standard now | verdict |
|---|---|---|
| quantum matrix models | IKKT: computed (kinematic) + literature; (7,7): computed | CLOSED (IKKT under strict K2; (7,7) by wrong-sign scalars under a non-compact global symmetry) |
| holography / entanglement | literature | OPEN-GENERIC stands, for the entanglement principles too |
| functional RG | targeted check, computed | not justified by the frozen rule; the strong-coupling piece is unbounded here |
| statistical pre-geometry | re-run + literature | CLOSED for the families read |

Open ends, all low prior [I]: the five-form composite of §7 on non-commuting backgrounds (N ≥ 3); the doubled-spinor (7,7)
model (declared structure); the scalar version of the entanglement-minimisation papers (§3 d).

## 10. Further proposed record lines (applied 13 Nov as dated annotations; committed a0972bb)

6. `../fourteen_directions_2026-10/NOTE.md` l.25-26: tested 13 Nov (Test M14): CLOSED (computed); the single-spinor
   Yang–Mills fermion term vanishes identically; six wrong-sign internal scalars, not four.
7. `../ikkt_2026-10/NOTE.md` ("Untested" for the 14-direction version): pointer to Test M14, which tested (7,7) only; (13,1) has no Majorana
   spinor.
8. `../outside_search_2026-11-09/NOTE.md` l.41, l.150 and `../gl_mechanisms_2026-11-06/NOTE.md` §7: Check LN: the
   reach reproduces; computed corrections at a stand-in bare coupling 10⁴ at most +15 %, the 1/n piece growing as ln λ₀; response
   0.5–0.9; the pole-to-cutoff constant.

---

# Third round (13 Nov, later): Test EM, minimal entanglement in scattering

*The author, on §9's open ends: "lets try the 2nd one". `BRIEF_EM.txt` fixed the question, the declared variants and
the kill conditions before any computation. Report `em/REPORT_EM.txt` (protocol SHA-256 92c66afe…, frozen before the
controls). Refereed once (`working/referee_C.txt`, 3 MUST, 6 SHOULD, 4 MAY; own code in `working/referee_C/`). The
three MUST are against the agent's report, not its numbers; this section is written with them applied. No record
line is proposed or applied for this round yet.*

## 11. Test EM. K-E2: the sign follows the channel, so it is not a rule. EM-D5 excluded in every reading

**The question.** Exact suppression of entanglement in scattering gives the maximal symmetry or the free theory
(Check H; closed on paper in chat on 9 Nov). With the gauge couplings fixed and non-zero, gauge exchange entangles
whatever the quartics are, so the minimum over the quartics need not sit at the symmetric point. Does the minimiser
carry a definite sign of the coupling that decides D5 against E?

**Setting [frozen].** The complex (10,1,3), symmetric phase, massless, tree level. Channels: C1 = ΔΔ* → ΔΔ*
(primary), C2 = ΔΔ → ΔΔ (secondary). Measures: E1 (Thaler–Trifinopoulos, normalised final state; primary), E2
(Carena–Low–Wagner–Xiao; secondary). cos θ ∈ {0, ±0.3, ±0.6, ±0.9} and their average. Two gauge-coupling points.

**Result** [C: `em/em_post_output.txt` l.35-44, M; referee C re-minimised four entries with its own code, all
reproduce]:

| variant | sign of η at the minimiser |
|---|---|
| C1, E1 and E2, both coupling points | negative in 32 of 32 |
| C2, E2 | positive in 12; the 4 at cos θ = ±0.9 were "not decided" by the agent and are positive by the referee's solver (η_A +56 to +62): 16 of 16 |
| C2, E1 | flat at cos θ = 0; elsewhere the infimum is the pure-contact limit and is not attained |

- **Mechanism [C, A; confirmed by the referee].** The minimiser tunes the contact quartic to cancel the
  Bose-symmetric part of gauge exchange. What remains is the moment-map quartic Σ_A (Δ†T^AΔ)² with the sign of the
  force in the channel: opposite charges give +g² a_t (attractive in the Coulomb limit), like charges the opposite
  sign, and crossing one leg flips it. For C1 with E2 there is a closed form, η = −(3 + c²)/(1 − c)(g₄² + g_R²),
  c = cos θ, verified by the referee to 2e-14. For C2 without the bounded-below constraint the optimum is
  −¼(a_t + b_u) Σ g²|μ|² + γt², with η = +2(3 + c²)/(1 − c²)(g₄² + g_R²).
- **So the principle reduces to one the record has scored.** Its output is ±|μ_G|², the moment-map functional of the
  classicality screen (`../classicality_screen_2026-10-30/NOTE.md` §0), with the sign chosen by the channel. In a
  definition-free form [referee]: D5 is the global maximum of V₄ − γt² on the unit decuplet sphere at all 32 C1
  minimisers and the global minimum at all C2|E2 minimisers.
- **No amplitude sign error** [referee, re-derived from |DΔ|² − V₄ and compared with `em_lib.py` l.200-219 term by
  term; five gauge-only values reproduced to 7 digits]. The s-channel term does not carry the sign.
- **Controls:** 9 of 9 pass (the agent's; not re-run by the referee). The two-doublet control reproduces the
  4-dimensional solution space of arXiv:2307.08112.

**Kill conditions, literally.** K-E2 applies: the sign changes with the channel. On the declared primary channel alone
the word would be K-E3 (the principle selects E). Under Thaler–Trifinopoulos's own rule, which takes the minimum over
the two crossed channels [referee's reading of their eq. 16 through a summarising tool; to be confirmed by eye], E1
picks C2 (no sign) and E2 picks C1 (negative). No reading gives a robust positive sign. "Not decided" does not
apply: the E2 rows are exact and rest on no Monte Carlo entry, no added start and no choice of definition of η.

**Corrections to the agent's report** (referee C; accepted, numbers from the referee's report and outputs):
- *MUST 1.* "The minimisers lie where all definitions of η agree" is false for the C2|E2 rows: the values differ
  (at cos θ = 0: +9.08, +7.25, +8.43 to +12.00); only the signs agree, in 44 of 44 definite variants.
- *MUST 2.* The brief says "not decided" if the bounded-below region cannot be characterised; the agent applied that
  per variant, which the protocol allows and the report should have said. The four variants are decidable.
- *MUST 3.* "The post-hoc search changed no sign" is false for the table: under the frozen search C2|E1 at cos θ = 0
  was a definite "+" (depth about 3e-4), and the wider search made it "0". The change is conservative and touches
  no C1 sign.
- *SHOULD.* The averaged C1|E1 entry is marginal (negative is safe; "definite" rests on one noisy replicate).
  "C1 attractive, C2 repulsive" holds in the D5 ⊗ D5 state; as a general statement it is abelian. A sixth invariant
  of type Δ⁴ + h.c. exists; it does not enter either amplitude, and the phase U(1) of Δ is assumed.

**Errors in my brief** [found by the agent, confirmed by the referee]:
- E is not in the (10,1,3): its decuplet weight is ¾ and its sextet weight ¼. So η_eff on the decuplet alone is not
  canonical, and the record's c₁, c₃, c₁₃ are exchange channels on H = Δ + S, not a quartic basis. The decuplet has
  5 invariants of type (Δ†Δ)². The agent fixed two definitions and five alternatives before running.
- g_L never enters: the (10,1,3) is an SU(2)_L singlet.

**Limits.** Tree level, symmetric phase, the decuplet only. The search was changed after first results (added
starts, a wider box, some variants optimised on N = 256, processes stopped by hand); the referee re-ran four entries
and the averaged one. Not re-run by anyone but the agent: the controls, C2|E1, and the remaining single-angle E1
variants. The citing-paper search (titles of 117 records, five abstracts) found no scalar or vev version in the
literature.

**What it means for the record [I].** The entanglement family is no longer only "OPEN-GENERIC by literature": its
one concrete scalar version is computed, and it returns the moment-map functional with a channel-dependent sign.
The open end of §9 is closed. §9's other two ends stand.
