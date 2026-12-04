# Upstream frameworks: were four of them properly evaluated? (13 November 2026)

*Literature checks with one re-run; unrefereed. No record file is edited: §6 lists proposed record lines only.*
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

No check finds a source for the dynamics, and no verdict of the record moves. Two sentences of the 27 October
last-round note are wrong as written; neither carries its conclusion.

| # | framework | state of the record before | check | verdict now |
|---|---|---|---|---|
| 1 | quantum matrix models | content match CLOSED (computed, kinematic); brane route OPEN-GENERIC; emergent-metric look specified, never run | M | **CLOSED** under strict K2 (K-M1); MODEL-BUILDING without it (K-M2) |
| 2 | holography / entanglement | OPEN-GENERIC by screen and inference; no paper read | H | **OPEN-GENERIC stands** (K-H1); entanglement principles **CLOSED for the bit** (K-H2), with one qualification |
| 3 | functional RG | never used; its purpose covered by perturbative tests | none | not checked (a method; no target fixed point) |
| 4 | statistical pre-geometry | discrete QG CLOSED, one prototype, unrefereed; tensor models by name only | D | **CLOSED stands** (K-D1), scope: the families read; 2 MUST on the prose |

## 1. What the record had (the answer to "properly evaluated?")

- **Matrix models.** The IKKT kill test [R: `../ikkt_2026-10/NOTE.md`] closed the content match for all 35 real forms:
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

## 2. Check M: the emergent metric of IKKT-type models. CLOSED (K-M1)

[L: `REPORT_M.txt`]
- **The induced gravity needs maximal supersymmetry.** The Einstein–Hilbert term is a one-loop effect on a brane
  M^{3,1} × K with fuzzy extra dimensions K. arXiv:2110.03936's abstract says this requires fuzzy extra dimensions
  and maximal supersymmetry [M: abstract]. The agent's reading of the discussion: the mechanism works only in the
  maximally supersymmetric model; without it the term is cutoff-dominated (2303.08012 §2.2).
- **Gauge-neutral fermions are in the spectrum.** arXiv:1401.2020: mirror fermions and further fields complete N = 4
  at higher energies [M: abstract]; neutral U(1) gauginos are stated in §4.4 [agent's reading; not re-read by me].
  A spin-3/2 state in the emergent theory was not found stated. So the record's 29 Oct reason ("the IIB gravitino")
  is better put as: neutral spin-½ gauginos. The conclusion is the same.
- **The internal vacuum is declared.** K is assumed in every paper read; the gauge group follows the chosen brane
  multiplicities; the computed one-loop potential fixes the radius of a given K only. So K-M2 is also met.
- **The emergent metric is not GR's with full Diff.** Einstein–Hilbert plus axion and dilaton-type terms; the gauge
  symmetry is volume-preserving diffeomorphisms with a higher-spin extension (2110.03936 eq. 45; 2601.08031 §1, §4.1)
  [agent's reading]. The joint-emergence table's "not known to be DeWitt's" can be sharpened to "known, and not
  GR's". Whether volume-preserving Diff changes the record's kinetic-form argument is a computation, not done.
- **No non-supersymmetric model** with an emergent 3+1 metric was found.
- **A point on the record's IKKT note** [agent's reading of arXiv:2604.25564 §4, to be checked]: in the deformed
  Lorentzian runs the added fermion mass term itself breaks SO(9) to SO(6) × SO(3), at one parameter set and
  N = 32. If so, the "six compact directions" of `ikkt_2026-10/NOTE.md` l.135-137 are partly imposed. Whether the
  record's own reference (2604.19836) uses that deformation was not checked.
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
- **(d) Entanglement principles. CLOSED for the bit (K-H2), qualified.**
  - Entanglement suppression in the two-doublet model gives a maximal SO(8) symmetry (2307.08112) [M: abstract]; no
    sign and no orientation. Other channels force all quartics to vanish (2409.13030). Maximal entanglement gives
    λ₁ = … = ±λ₅ with both signs allowed (2505.00873).
  - [I, the agent's] On the record's carrier the analogue is η_eff = 0, where D5 and E are degenerate: neither is
    favoured. No paper treats such a carrier.
  - *Qualification.* arXiv:2410.23343 minimises the entangling power of scattering and gets fermion mixing angles
    away from symmetric points [M: abstract, qualitative; the agent's numbers ~6° for the Cabibbo angle are from the
    body]. So K-H2's clause "only symmetry-enhanced points" holds for the scalar-sector papers, not for the family.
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
    configurations (1704.02113): a computed statistical preference among stabiliser types, the nearest thing to a
    counter-example. It fails OPEN-SPECIFIC: the representation is declared, the symmetry is read as spacetime, and
    there is no selection rule.
  - Group-field condensates, spin foams, CDT with gauge fields, causal sets: the internal group is an input or absent
    in everything read.
- **SHOULD (7), left in the report:** the conformal-mode cure is entropic and conditional; in CDT edge lengths are
  fixed, so the fibre identification belongs to Regge calculus; the joint-emergence row l.50 cites the 27 Oct round
  for tensor models, which it never mentions.

## 5. Limits

- Unrefereed. The agents read digests, not raw text; my own checks are three abstracts and one output file.
- Sentences to re-read in the originals before any use in a paper: 2110.03936 discussion; 2601.08031 §4.1;
  1401.2020 §4.4; 2604.25564 §4; 1905.08669 §5.
- Not done: any FRG computation; any matrix-model effective potential; the 14-matrix (7,7) model; the kinetic-form
  argument under volume-preserving Diff.
- The closures are of the literature read, not theorems.

## 6. Proposed record lines (not applied)

1. `../joint_emergence_scoping_2026-10-29/NOTE.md` §3.1 and l.136: the IKKT-type look was run on 13 Nov: CLOSED under
   strict K2 (maximal supersymmetry required; neutral gauginos), MODEL-BUILDING otherwise; table row: the kinetic
   form is known and is not GR's with full Diff. Row l.50: tensor models were first read on 13 Nov.
2. `../dynamics_last_round_2026-10-27/NOTE.md` l.76-77: correction (the saved output has (4,2) in two rows and one
   mislabelled row; the exact CDT simplex gives (5,1)/(1,3); the conclusion stands). l.84: the H0b identification is
   conditional on the foliation being physical. Status line: §2.1 refereed 13 Nov, 2 MUST.
3. `../ikkt_2026-10/NOTE.md` l.135-137: pointer to the 2604.25564 point, marked "to be checked".
4. `../gauge_bundle_mechanisms_2026-10-14/NOTE.md` l.87 and LR l.183: holographic composite-Higgs models do compute
   an alignment, from declared inputs.
5. `../dynamics_blueprint_2026-10/NOTE.md` §9.3: pointer to this note.

---

# Second round (13 Nov, later): Test M14 and Check LN

*The author, on §5's "not done" list: "we could try these?", then "Run both". Questions, kill conditions and words
were fixed in `BRIEF_M14_LN.txt` before any computation. Reports: `m14/REPORT_M14.txt`, `ln/REPORT_LN.txt`, each with
its protocol, scripts and saved outputs. Unrefereed. The three items of §5 became two jobs: the 14-matrix model and
"a matrix-model effective potential" are one test; the functional RG was given a target and a cheaper check first.*

## 7. Test M14: a Yang–Mills matrix model in (7,7). CLOSED (computed), by K-14b and K-14c; K-14a also applies

[C: `m14/`; M: I read the decisive lines of the three output files]
- **The fermion term does not exist for one spinor (K-14a).** A real Majorana–Weyl 64 exists for (7,7), but C Γ_A is
  antisymmetric on a Weyl half, so Tr ψᵀ C Γ^A [X_A, ψ] vanishes identically [M: `m14_qa_output.txt` l.257; control
  (9,1) "S_F EXISTS", l.221-228]. The agent built the bilinear form directly from random non-commuting matrices,
  without assuming the structure constants' antisymmetry. The pattern depends on the dimension mod 8 only: it exists
  for n ≡ 2, vanishes for n ≡ 6 (so also (11,3) and (13,1)). A doubled spinor with an antisymmetric index gives a
  non-zero term: a declared extra structure, not pursued.
  - *This sharpens the record.* `../fourteen_directions_2026-10/NOTE.md` l.25 says "no supersymmetry beyond ten
    directions"; the computed statement is that the single-spinor model has no fermion coupling at all.
- **The split (K-14b).** For spacetime (1,3) or (3,1) the centraliser is so(6,4) or so(4,6) (21 compact, 24
  non-compact generators); the 64 is (2,16) + (2′,16′), each 16 of (4,2,1) + (4̄,1,2) type. The ten internal scalars
  have kinetic terms η_ab K with one common K, exactly [M: `m14_qb_output.txt` l.31-37]: 6 of one sign, 4 of the other.
  The centraliser is a global symmetry; only U(N) is gauged. Nothing in the model removes the wrong-sign scalars.
  That no background breaks the centraliser to so(6) + so(4) without a declared majorant is algebra, not a search.
  - *A count in the record is reversed.* With one η_AB and one time direction, the six internal directions sharing
    time's sign are the wrong-sign ones, not "the four negative directions" (same line of the record). The
    conclusion is unchanged.
- **One loop on commuting backgrounds (K-14c).** Exponent of |x_ij²| per pair: bosons and ghosts −12; no fermion
  factor for one 64, so net −12; with the doubled 64, +64, net +52 [M: `m14_qc_output.txt` l.93; IKKT control
  8 − 8 = 0 PASS, l.84]. At −12 the weight is non-integrable on the whole null cone: collapse in the interval and a
  coordinate runaway, with no scale. At +52: repulsion and unbounded growth. No extended bound configuration at this
  order. *Limit:* the one-loop formula fails exactly on the null cone, where the weight concentrates; only the
  modulus was computed. So K-14c holds "at this order".
- **The bit (K-14d): not done in general.** Nothing computed sees the orientation. But the model has a bosonic
  composite in the right representation, the five-form Tr X^[a … X^e], which contains a (10,1,3). It vanishes on
  commuting backgrounds, so K-14d is not established beyond them.
- *Not done:* non-commuting (fuzzy) backgrounds; the phase of the weight; the doubled-spinor model; any large-N
  numerics.

## 8. Check LN: the gauge-loop window's reach beyond one loop. REACH-UNCERTAIN; no functional-RG flow justified

[C: `ln/`; M: I read the reproduction in `ln_step1_run1_output.txt` and re-derived the coefficients by hand]
- **Reproduced.** Λ_b/M_WR = 28.85–33.74 from the record's engine, as stored (GL-W, W-A). L₀ = ln of it = 3.36–3.52.
  Readmission needs 350–740, i.e. L larger by at least 66 %.
- **Normalisation** [M, by hand]: V = (λ_N/4)(φ·φ)², n = 248 real fields; b₁ = 2(n+8)/16π² = 3.2423;
  b₂ = −12(3n+14)/(16π²)²; the two-loop term equals the one-loop term at λ_N = 8.889. *(My message to the author
  said 128 fields; that is the B2 carrier. This window has 248.)*
- **Corrections to L** (the agent's table, `REPORT_LN.txt` l.211-236): two-loop norm term +0.5 to +6.8 %; three- and
  five-loop truncations −1.4 to −2.7 %; leading large-n rate +0.9 to +1.6 %; first 1/n term +11 to +12 %; the
  two-loop zero taken as real +14 %. The largest increase from any source is +14 to +15 %.
- **Why the frozen word is UNCERTAIN and not ROBUST.** One class of estimate exceeds 25 %, downward: the constant
  relating the MS-bar pole to a physical cutoff at infinite bare coupling. At leading order in 1/n the pole sits at
  6.66/a on a hypercubic lattice: −21 % counted to π/a, −54 to −56 % counted to 1/a; +14 to +15 % for a sharp
  momentum cutoff. These say which scale is called the boundary, not how the couplings run. Without them every
  estimate is below 15 % and the word would be REACH-ROBUST. The agent counted them because the rule says "every
  estimate"; I keep the frozen word and state this.
- **Not OPEN.** The expansion is not ordered at the start (λ_N = 10⁴ against 8.889), but the leading-order bubble
  chain is exact at any coupling, so the large-n control applies at leading order. Beyond it, above λ_N ≈ 9, it is
  not controlled; the summed O(1/n) beta function was not computed.
- **The finding.** The reach is set at weak coupling: 0.31 of the 3.4–3.5 e-folds are spent above λ_N = 1, and
  0.035 above 8.889. Time gained at strong coupling feeds into L with a factor 0.45–0.63 (a balance argument gives
  ½: the D5 quartic vanishes where the falling norm coupling meets the shape part built by the gauge loops). So
  +66 % needs 3.7–4.9 extra e-folds at strong coupling, 12–16 times what one loop spends above λ_N = 1. The record
  states the maximal reach but not this factor.
- **Record points, no verdict moved:** GL-C's "factor about 1.4–1.5 either way" for the pole against a compositeness
  scale is wider on one side at leading order in 1/n (2.1× or 6.7× above a lattice cutoff; 1.65× below a sharp one).
- *Not done:* the full 248-scalar two-loop functional; two-loop Yukawa running; the summed O(1/n) beta function;
  any lattice or functional-RG computation; 5 of the 108 window points were run; literature at abstract level.

## 9. Where the four frameworks stand after both rounds

| framework | standard now | verdict |
|---|---|---|
| quantum matrix models | IKKT: computed (kinematic) + literature; (7,7): computed | CLOSED (IKKT under strict K2; (7,7) by ghost scalars and no bound configuration at one loop) |
| holography / entanglement | literature | OPEN-GENERIC stands; entanglement principles closed for the bit |
| functional RG | targeted check, computed | not justified: no correction approaches the +66 % needed |
| statistical pre-geometry | re-run + literature | CLOSED for the families read |

Open ends, all low prior [I]: the five-form composite of §7 on non-commuting backgrounds; the doubled-spinor (7,7)
model (declared structure); the scalar version of the entanglement-minimisation papers (§3 d).

## 10. Further proposed record lines (not applied)

6. `../fourteen_directions_2026-10/NOTE.md` l.25-26: tested 13 Nov (Test M14): CLOSED (computed); the single-spinor
   fermion term vanishes identically; six wrong-sign internal scalars, not four.
7. `../ikkt_2026-10/NOTE.md` ("Untested" for the 14-direction version): pointer to Test M14; (13,1) has no Majorana
   spinor.
8. `../outside_search_2026-11-09/NOTE.md` l.41, l.150 and `../gl_mechanisms_2026-11-06/NOTE.md` §7: Check LN: the
   reach reproduces; corrections at most +15 %; response factor about ½; the pole-to-cutoff constant.
