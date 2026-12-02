# Austermann's Gauss-equation dynamics and our model (26 September 2026)

*Non-canonical research note. Nothing in `canon/`, `gates/`, `paper/`, `paper_reading_A/`, `restatement_paper/`,
the ledgers or the index files was changed. The sources were downloaded with the user's approval to
`literature/austermann_2026/` (see its `README.md`). The checks are `austermann_gauss_checks.py` in this folder.
Its first run is `austermann_gauss_checks_run1_output.txt`: 33 PASS, 0 FAIL. The expectations E1–E9 were written into
the script's docstring from hand derivations before that run. All nine held. This is an exploratory review, not a
frozen protocol.*

Labels: **[E]** established (in a cited source or the corpus). **[C]** computed here. **[I]** inference.
**[S]** speculation.

## 0. Bottom line

1. **What he did** [E]. PLB 877 (2026) 140447 §4, eq. (6), and Zenodo Paper 3 evaluate the scalar curvature of the
   14-dimensional total space on a metric section and split it with the Gauss–Codazzi–Ricci equations:
   R_Y = R_X + |H|² − (h/4)|F|² − |II|² + R_F. He reads +R_X as Einstein–Hilbert and −|II|² as a bounded-below
   "extrinsic curvature/torsion" term. He reads R^⊥ ⊃ −(h/4)|F|² as Yang–Mills, with a kinetic metric h_ab he computes
   from the DeWitt norm of isotropy orbits. He then declares "three sign tests passed".
2. **He has withdrawn the gauge content himself** [E]. The 15 Sep 2026 correction notice on Paper 1 (v6,
   doi:10.5281/zenodo.20447801) and his pre-registered no-go (doi:10.5281/zenodo.22779766, public 16 Sep,
   internal date 6–8 Sep) conclude:
   - fibre isometries give gl(4) only, so there is **no Kaluza–Klein F² term for Pati–Salam** (K4);
   - the canonical normal curvature is ρ(Riem), whose "F²" is a curvature-squared gravity term (G);
   - Paper 3's Yang–Mills term "must be added by hand";
   - "branch A" (gauge from the fibre) is dead. What remains is an unsoldered internal bundle with an independent
     connection. That is our separated reading.

   The same notice withdraws the K3 three-generation argument (the index is 2, and K3 admits no Lorentzian metric). A
   PLB corrigendum is in preparation.
3. **The computation itself has two more defects that his no-go does not list** [C].
   - The extrinsic signs in eq. (6) are reversed. On the metric his own numbers imply, the section gives
     R_Y = R_X **+ |II|² − |H|²** + 2Ric_mixed + R_F, checked as 3 = 2 − (−1) and −10 = 0 + 3 − 4 − 9.
   - The Killing vectors of his o(4) vanish at the section. So under the section condition he adopts, his Yang–Mills
     coefficient is **zero**. His h_L = h_R = 6 is the σ² coefficient of a fibre-spread average, the Gaussian
     localisation he explicitly did not adopt.

   A third defect he has since corrected himself: his fibre curvature −36 is off by the orbit-map factor 4, and his
   Lorentzian −30 has no basis. The value is −9 in both signatures, which his no-go now lists.
4. **Fit with our model** [E + C]. It adds no dynamics we lack. Each ingredient is already in our kinematic core in
   corrected form: R_F = −9, the O'Neill table, the reach and holonomy obstruction, the support-versus-dimension
   remark, and `prop:flat-potential`. His no-go is external public support for three of our results:
   - the centraliser-zero result;
   - the charged-graviton / Coleman–Mandula argument;
   - the separated reading.

   We should cite it.
5. **Citation flag** [E]. The E5 identity in his Siegel note (same record, public 16 Sep) says that at λ = 1/2 in his
   convention (our −1/2), the frame-adapted Pati–Salam algebra is the joint stabiliser O(G) ∩ O(tr). That is in
   substance Reading A's `prop:euclid` (our QG test Q1, 18 Sep). Reading A should cite it.
6. **One lead worth keeping** [S, with C identities]. The Gauss block has the form (trace)² − trace(square):
   |H|² − |II|² = Σ_α ε_α 2σ₂(A_α).
   - With the corrected sign it enters the energy positively on positive-norm normals.
   - That is exactly Li's sign, which the lock theorem says no healthy spectral action supplies. *(30 Oct, spectral-action audit: for admissible cutoffs, in flat space with constant fields and the bidoublet off.)*
   - Reading A's declared vacuum term κ(t² − q) = 2κσ₂(HH†) has precisely this form.
   - A Gauss-type term κ_G(t² − q) added to the spectral quartic 2c₄q reproduces Reading A's EFT with λ_H = 2c₄ and
     κ = κ_G − 2c₄. It selects the Standard Model orbit iff **κ_G > 2c₄**.

   Nothing in the construction yet has G_H = HH† as a shape operator: the metric section's normal bundle is
   (6,1,1) ⊕ (1,2,2), with no (10,1,3). So this is a structural match and a well-posed question, not a mechanism
   (§6).

## 1. Sources (local copies in `literature/austermann_2026/`)

| paper | title (short) | version read | DOI | local file |
|---|---|---|---|---|
| PLB | Pati–Salam gauge unification from the Lorentzian DeWitt metric | published 13 Apr 2026 | 10.1016/j.physletb.2026.140447 | `PLB_2026_140447_main.pdf`, `.xml` |
| 1 | The Lorentzian DeWitt metric and the Pati–Salam gauge group | v6, 29 May (15 Sep correction notice in the record) | 10.5281/zenodo.20447801 | `Paper_1_v6.tex` |
| 2 | Fermion representations from the metric bundle | v4, 11 Mar | 10.5281/zenodo.18946559 | `Paper_2_v4.tex` |
| 3 | Gauge fields from the Gauss equation of the metric bundle (the PLB's ref. [9]) | v1, 4 Mar | 10.5281/zenodo.18860691 | `Paper_3_v1_Paper3.tex` |
| 3 | The four-dimensional gauge theory of the metric bundle: dynamics and anomaly cancellation | v8, 30 May | 10.5281/zenodo.20451939 | `Paper_3_v8_Gauge_Theory.tex` |
| 4 | Anomaly cancellation in the metric bundle Pati–Salam theory (folded into Paper 3 v8) | v10, 29 May | 10.5281/zenodo.20440027 | `Paper_4_v10_Anomaly_Cancellation.tex` |
| 5 | The three-generation problem in the metric bundle framework | v8, 30 May | 10.5281/zenodo.20451940 | `Paper_5_v8_Three_Generations.tex` |
| 6 (cited as "Paper 7") | Quantum mechanics from finite observation (Born rule from Markov blankets) | v3, 11 Mar | 10.5281/zenodo.18946571 | `Paper_6_v3.tex` |
| no-go | No covariant reduction of O(6,4) to Pati–Salam: the pre-registered kill test | 16 Sep (dated 15 Sep) | 10.5281/zenodo.22779766 | not downloaded; its two result notes were read in full through the web reader |
| "Paper 8" | FEP localisation on the metric bundle (Gaussian width, α_PS) | cited by Paper 3 v8, no DOI | — | not public |

Paper 6 derives the Born rule as the unique power law with state-independent total Fisher information over mutually
unbiased bases. It does not touch the dynamics and is not discussed further. Paper 2 is the Cl(6) ⊗ ℂ, Cl(4) ⊗ ℂ
construction of one 16; our KO-6/Cl(7,7) derivation is the more careful version. Paper 4's anomaly check is standard.

## 2. What the Gauss-equation dynamics is

**Setting.** His papers never write down the metric on Y¹⁴; his own no-go says so ("Paper 3 calls it chimeric once").
His Prop. 3.1 numbers (|II|² = 2, |H|² = −1) are reproduced by the tautological metric over a flat base with trivial
horizontal distribution [C, E1]:

  G_Y(x, S) = S_{μν} dx^μ dx^ν + G_λ(S)(dS, dS),  G_λ(S)(h,k) = tr(S⁻¹hS⁻¹k) + λ tr(S⁻¹h) tr(S⁻¹k),  λ = −1/2.

The trivial section is x ↦ (x, S₀). Its second fundamental form is II^m_{μν} = Γ^m_{μν} = −½ G^{mk} ∂_k S_{μν}. This
is a fixed algebraic tensor, not a field: the section is flat and parallel, and II comes only from the horizontal
metric depending on the fibre point.

**Claims** (Paper 3 v8 §§3–7 and §9; PLB §4).
- The scalar decomposition R_Y|_g = R_X + |H|² − |II|² + 2Ric_mixed + R^⊥, with all coefficients "fixed" by
  submanifold geometry.
- R_fibre = −36 (Euclidean fibre, from R(X,Y)Z = −[[X,Y],Z]); −30 on the Lorentzian fibre, quoted from "Paper 8".
- Shape operators A_m = Γ_m: 24 of 45 pairs do not commute, with Σ|[A_m, A_n]|² = 9/8. He calls this the non-abelian
  field strength via the Ricci equation.
- A Yang–Mills term −(h/4)|F|² for "gauge perturbations along the Killing directions of o(4)", with
  h_ab = tr(ad_aᵀ G ad_b). This gives h_L = h_R = 6·I₃, which he reads as left–right symmetry and no ghosts.
- An SU(4) block h = 2δ, asserted "by the same procedure" and not computed.
- The four-dimensional action S_eff = (16πG₄)⁻¹∫_X [R_X + |H|² − |II|² + 2Ric_mixed + R^⊥]. It is obtained from
  ∫_Y R_Y under a "section condition" (fields independent of the fibre). The fibre volume problem is flagged as open.

## 3. The checks

| # | claim | his value | ours | status |
|---|---|---|---|---|
| E1 | II invariants at the Euclidean trivial section | 2, −1 | 2, −1 (the Lorentzian section gives the same) | reproduced |
| E2 | tangential block R_Y^tan (the leaf is flat, R_X = 0) | −3 (implied by his eq. (6)) | **+3 = \|II\|² − \|H\|²** | **his sign is wrong** |
| E3 | fibre scalar curvature | −36 (E), −30 (L) | **−9** in both signatures, fibres totally geodesic | wrong by the factor 4 |
| E4 | shape-operator commutators | 24 of 45 pairs, 9/8 | reproduced, but they are exactly ambient curvature: **R^⊥ = 0**, Ricci-equation residual 0, span = o(4) (rank 6) | no field strength |
| E5 | KK kinetic metric on the gauge algebra at the section | 6·I₃ on o(4) | **0 on the isotropy algebra** (its Killing vectors vanish at S₀); on the other 10 gl(4) directions it has DeWitt inertia (9,1) Euclidean, (6,4) Lorentzian | coefficient zero at the section |
| E6 | his second-order form tr(adᵀ G ad) | 6·I₃ (Euclidean) | reproduced; the invariant analogue on the Lorentzian isotropy so(1,3) has inertia **(3,3)** | indefinite on the physical fibre |
| E7 | which SU(2)s | "SU(2)_L × SU(2)_R" | the Lorentz rotations act on V₋ as the **diagonal** su(2); boosts mix V₊ and V₋ | not Pati–Salam's L, R |
| E8 | σ₂ structure (§6) | — | identities verified; rank one preferred iff κ_G > 2c₄ | lead |
| E9 | direction of the mean curvature | — | H = ½S₀ (the conformal mode), of negative norm | used in §7 |

**3.1 The sign** [C]. The Gauss equation for X ⊂ Y reads R_X = R_Y^tan + |H|² − |II|². This is the convention-free
statement: it gives a round sphere in ℝ³ positive curvature, and the script's own sign anchor checks the sphere. At the
trivial section R_X = 0 and R_Y^tan = +3 = |II|² − |H|². The complete decomposition, in both base signatures, is

  R_Y|_g = R_X + (|II|² − |H|²) + 2Ric_mixed + R_F = 0 + 3 − 4 − 9 = −10.

PLB eq. (6), Paper 3's `eq:scalar_decomp` and `eq:full_decomp`, and Paper 1's `eq:gauss` all carry +|H|² − |II|²
instead. So in his S_eff the
extrinsic term is +|II|² − |H|², and the sign test he calls "−|II|², bounded below" is inverted. Nothing in his later
record corrects this.

A related gap [I]. For a non-constant section S(x) of this metric the induced metric on X is S + G(∂S, ∂S), not S. So
his "R_X" is not the curvature of the physical metric. If instead the horizontal distribution is built from a
connection, our universal first-jet theorem (kinematic core `thm:universal-first-jet`) pulls it back to the
Levi-Civita connection of the section. The ∂S terms then vanish, and the extrinsic block reduces to the constants above.

**3.2 Fibre curvature** [C, E]. R(X,Y)Z = −[[X,Y],Z] holds in generator coordinates. The orbit map sends a generator S
to the tangent vector h = 2qS, so on actual metric variations the curvature carries a factor ¼. The result is
R_F = −n(n−1)(n+2)/8 = −9 at n = 4, independent of signature and λ. See kinematic core `prop:fibre-R` and scripts 515
and S06. Our own Phase II made the same slip and corrected it on 7 Sep ("R = −9, not −36"). His Lorentzian −30 has no
basis. His no-go now lists R_F = −9, so everything downstream of −30 is affected: Paper 8's localisation width
σ² = n/|R_F| = 1/3 and the α_PS "soldering" estimate.

**3.3 The 24 commutators** [C, E]. At his trivial section the normal connection coefficients Γ^n_{μm} vanish, so
R^⊥ = 0. The Ricci equation ⟨R^⊥(u,v)ξ, η⟩ = ⟨R_Y(u,v)ξ, η⟩ + ⟨[A_ξ, A_η]u, v⟩ then holds with the ambient
curvature cancelling every commutator: the residual is exactly 0. The 24 non-vanishing pairs are ambient curvature of
Y. They span only o(4), which is 6-dimensional, and the same count results with his raw Γ_m or with metric shape
operators. Our kinematic core already makes the support-versus-dimension point (`series/paper1_kinematic_core.tex`
l.196–199), and script 514 checks it for ρ(so(1,3)) (10/10: support over 30 of 45 pairs, dimension 6).

**3.4 The Yang–Mills coefficient** [C].
- A Kaluza–Klein gauge field along a fibre Killing vector K_a has kinetic weight G(K_a, K_b) at the point where the
  fields live. The isotropy generators fix S₀, so K_a(S₀) = 0 and the weight at the section is 0.
- Expanding to second order, G(K_a, K_b)(S₀ + δS) = δSᵀ M_aᵀ G M_b δS. Averaging this over a unit-covariance Gaussian
  in his trace basis gives σ² tr(M_aᵀ G M_b), which is exactly his h_ab. So his coefficient is a fibre-spread average.
  It needs his localisation option (a), which he rejected in favour of the section condition (c), and it is
  proportional to an undetermined σ².
- On the physical Lorentzian fibre the isotropy is so(1,3). These gauge fields are Lorentz-connection modes, and their
  invariant kinetic form has inertia (3,3): the boosts have the wrong sign. That is curvature-squared gravity with its
  usual ghost structure, as his own item G says.
- The remaining 10 gl(4) directions are the non-metricity part of a general linear connection. Their weight at the
  section is the DeWitt form itself, with inertia (6,4), so four modes have the wrong sign. That is metric-affine
  gravity with non-metricity Q = −∇g valued in V. The corpus has already treated exactly this case:
  `RESULTS_2026-09-18_mag_dewitt_sign.md`, M4, finds the Weyl vector tachyonic for λ < −1/4 whenever its kinetic term
  is healthy.

**3.5 The two SO(4)s** [C].
- Paper 3's "SU(2)_L × SU(2)_R" is the isotropy SO(4) of the *Euclidean* fibre, acting on Sym² as (3,3) ⊕ (1,1). It is
  the Euclidean Lorentz group.
- Paper 1's is the SO(4) of the negative 4-plane V₋ inside SO(6,4), acting as (2,2) ⊕ 6·(1,1).
- On the physical fibre the Lorentz rotations reach V₋ only through the diagonal su(2) (E7), and the boosts are
  non-compact.
- So "h_L = h_R ⇒ g_L = g_R" is a parity statement about the Euclidean Lorentz group. Also, Paper 3's positivity
  argument ("traceless ⇒ positive") is Euclidean-only: on the Lorentzian fibre the traceless 9 has signature (6,3), a
  point his no-go also makes (its item 3).

**3.6 Smaller items** [E].
- **Tree-level flatness.** Paper 1 `prop:flat` argues from "a constant bilinear form on a vector space". The fibre is
  curved (R_F = −9). The correct reason invariant potentials are constant is homogeneity: our `prop:flat-potential`,
  kinematic core l.1041–1050, with its scope remark.
- **λ(M_PS) = g²/4.** The claim that the quartic comes "from a D-term" is asserted, not derived. On our field space the
  D-term prefers the spread vacuum (`SYNTHESIS.md` §4, η/α = −3.2).
- **K3.** Withdrawn by him. Our monolith removed the import in June (`kinematic_core/README.md`); the label
  `thm:austermann-k3-index` survives only as history.

## 4. His no-go beside ours

| his (doi:10.5281/zenodo.22779766) | ours | where |
|---|---|---|
| K1: centraliser of ρ(so(3,1)) in so(6,4) is 0 | the same | `SYNTHESIS.md` §2.4; referee R1-9 |
| K2/Q1a: no covariant 6-plane; reductions are a 24-parameter, frame-dependent field; the "bidoublet" is h₀ᵢ ⊕ conformal mode | the observer carries every direction and no dynamics; `rem:euclid` (the conformal mode lies on the weak side) | `SYNTHESIS.md` §2.4; Reading A `sec2_fibre.tex` |
| K3: no Pati–Salam generator commutes with rotations; "quarks" of spin 3/2 | the charged-graviton argument, with Weinberg–Witten and Coleman–Mandula | design critique Fact 2; restatement citations |
| K4 + G: fibre isometries = gl(4); normal curvature = ρ(Riem); no KK F² | C2-ACTION; `prop:holonomy-obstruction`; `thm:universal-first-jet` | kinematic core `sec:oneill`, `sec:reach` |
| S1–S3: a soldered SO(6,4) GraviGUT cannot contain Pati–Salam; only an unsoldered internal bundle remains | the separated reading; "soldering is Lorentz-breaking or Pati–Salam-destroying" | `SYNTHESIS.md` §0 item 4, §2.4 |
| Siegel E5: at λ = 1/2 (his), PS(n) = O(G) ∩ O(H_n) | `prop:euclid`: R_n = G_η⁻¹\|G_δ\| is a polarisation only at λ = −1/2, with Pati–Salam stabiliser | Reading A `sec2_fibre.tex` l.40–80 |

One slip in his "honest wording" [E]. It calls Pati–Salam "the maximal compact subgroup of the fibre's isometry
group". But the fibre's isometry group is GL⁺(4), with maximal compact SO(4), as his own K4 shows. Pati–Salam is the
maximal compact of the orthogonal group of the fibre *tangent space*, the frame group. Our correction C2-ACTION draws
exactly this distinction.

## 5. How it fits into our model

At the kinematic level it is the same model: the metric bundle, the DeWitt fibre at λ = −1/2 in our convention,
inertia (6,4), Pati–Salam type and one 16. At the dynamical level the Gauss route supplies nothing our construction
lacks, and both programmes now agree that the Pati–Salam connection is an independent input.
- **Gravity.** +R_X. Shared and trivial.
- **Gauge fields.** Absent in both. Our Yang–Mills term lives on the separate K-bundle. His is to be "added by hand".
- **Higgs.** His bidoublet is V₋ = shifts ⊕ conformal mode. That is the identified reading we excluded, and by his K2
  it is frame-dependent. In Reading A the Higgs is "an independent fibre-valued field" (the remark in `sec:join`),
  entering through D_F. It is not the metric's own h₀ᵢ and conformal components, and the opposite quadratic signs on
  V₋ are cited there as support for the distinction. Treated as sigma-model fields, the V₋ modes have negative DeWitt
  norm, which is design report test 4B. He never addresses their kinetic sign.
- **Potential and vacuum.** The potential is flat by homogeneity in both. His vacuum question is ours, pushed to
  Coleman–Weinberg and gauge–Higgs unification. Our topology review found that Hosotani dynamics never picks W_B.
- **Fermions.** His Paper 2 is the elementary version of our KO-6/Cl(7,7) result.
- **Localisation.** His open problem (a non-compact fibre with no finite volume) is our kinematic core `rem:CC`.
- **Total-space signature.** His implicit metric is g ⊕ (+G), which gives (9,5). Ours is (1,3) ⊕ (6,4) = (7,7), that
  is g ⊕ (−G) in his base convention. The Gauss identity is the same in both, but which half of V enters with which
  sign (ε_α below) swaps.

## 6. The lead: the Gauss block is Li's term

> **Tested 27 Sep: LEAD CLOSED** (frozen protocol `../../RESULTS_2026-09-27_sigma2_gauss_lead.md`, 10/10 parts pass).
> - No submanifold of the construction carries the Majorana data. The metric bundle's normal data have no B−L = ±2
>   below degree 5.
> - Lorentz invariance makes spacetime shape operators umbilic, hence shape-blind.
> - Orbits and cones in field space give degree −2 and favour generic shapes. Principal U(n)-orbits are
>   scalar-flat.
> - The σ₂ form survives only as an identity: κ(t² − q) = 2κ‖Λ²H‖² is the squared violation of the rank-one
>   equations, i.e. D5 in quadratic form.

**Identities** [C, E8].
- (a) |H|² − |II|² = Σ_α ε_α [(tr A_α)² − tr A_α²] = Σ_α ε_α 2σ₂(A_α), with ε_α = ±1 the norm sign of the normal
  direction α.
- (b) For the Majorana precursor H ∈ Sym²(ℂ⁴ ⊗ ℂ²_R), with t = tr HH† and q = tr(HH†)²:
  t² − q = 2σ₂(HH†) = 2Σ|2×2 minors of H|² (Cauchy–Binet).

**Sign** [C]. The energy density of an ambient-curvature action on the section is −R_Y|_g (the same in Euclidean and
static Lorentzian form). With the corrected Gauss sign it contains −(|II|² − |H|²) = +Σ_α ε_α 2σ₂(A_α). On a
positive-norm normal with a positive-semidefinite shape operator, this is ≥ 0 and vanishes exactly at rank ≤ 1. That
is the Li sign: a negative purity coefficient held up by a positive double trace, at unit ratio. With his printed sign
it would be the anti-Li sign.

**Match** [E + C].
- Reading A's declared potential (`sec9_dynamics.tex` eq:positive-potential, l.156–161) contains
  κ(t² − q) = 2κσ₂(HH†). This is the term `thm:eft-vacuum` needs and the lock theorem says no healthy spectral action
  supplies (`SYNTHESIS.md` §2.1–2.2, M1a).
- Add a Gauss-type term κ_G(t² − q) to the spectral quartic 2c₄q. The quartic becomes κ_G t² + (2c₄ − κ_G)q.
- That is Reading A's form (λ_H + κ)t² − κq with λ_H = 2c₄ and κ = κ_G − 2c₄.
- Rank one is the fixed-t minimum iff **κ_G > 2c₄** (E8c tests two values of κ_G on each side of the threshold,
  2000 random spreads each).
- The rank-one direction stays bounded by the spectral term itself.

**Why the sign is hard, in this language** [I]. σ₂ is bounded below only on positive-semidefinite shape operators. On
traceless, indefinite shape operators (minimal-surface directions) the block is −tr A², unbounded below. The Gauss
route is therefore healthy on the composite cone (G_H ≥ 0) and sick on a linear arena. That is the split the lock
theorem and M1a already exhibit: rank-one preference needs a gauge ghost below 2m_R for single traces, and the linear
arena needs an extra sign.

**What is missing** [S]. We need an object natural to the construction whose shape operator along a positive-norm
normal is G_H (or the precursor Gram matrix XX†). Here "positive-norm" is in the (7,7) convention of §5, where the
roles of V₊ and V₋ swap.
- The metric section cannot supply it: its normal bundle is V = (6,1,1) ⊕ (1,2,2), with no (10,1,3).
- Candidates worth one look: the gauge orbit of the condensate in Sym²(ℂ⁸), whose rank-one orbit is the Veronese cone,
  and the observer's rest-space slices. For the slices, the congruence dictionary already puts the colour quantum in
  the shear, and the Gauss block of a spacelike slice is (2/3)θ² − |σ|².
- If such an object is found, the test is a single number, κ_G/(2c₄) against Reading A's spectral c₄. It passes iff
  the ratio exceeds 1.

## 7. Other small items

- **Spinorial Gauss formula** [I, not computed]. Austermann's open problem 3 is "the Dirac operator on Y restricted to
  the section". By the standard spinorial Gauss formula, the restriction carries a Clifford term in the mean curvature.
  By E9 that is H = ½S₀, the conformal direction, of fibre-scale size. It would be a universal bidoublet mass of
  conformal-direction type: the corpus's "conformal-direction Yukawa gives m_u = m_d, no CKM" (spectral step 2), at the
  fibre scale. This is a reason not to take restricted Y-spinors as the matter sector, and our construction does not.

## 8. What this suggests for our documents (not applied)

1. Wherever PLB 140447 is cited for the kinematic identification, add the 15 Sep correction notice and the no-go
   record doi:10.5281/zenodo.22779766. The author has withdrawn "requires no assumed gauge group", the frame-free
   bidoublet reading and the Gauss-equation Yang–Mills term. The places are:
   - `restatement_paper/restatement.tex` l.239–241;
   - `spectral_route_2026-09/paper_reading_A/sec1_intro.tex` l.29–30;
   - `series/paper1_kinematic_core.tex` l.163–169, which still credits him with "the identification of the four
     negative-norm modes as the (1,2,2) bidoublet and a tree-level flatness argument".
2. Reading A `prop:euclid`: cite his Siegel E5 as an equivalent statement made public two days earlier.
3. No result of ours changes. The no-go is external support for Fact 2, the centraliser result and the separated
   reading.

## 9. Caveats

- The sign check uses the tautological metric. It is the only candidate that reproduces his published invariants, but
  he never states a metric. Any other choice would also change his numbers.
- His no-go record's scripts were not run. Its two result notes were read in full; its README was not.
- "Paper 8" is not public.
- §6 is a structural match. No mechanism is claimed.

## Files

- `austermann_gauss_checks.py`: the checks E1–E9 (numpy only, about 2 s; runs under the Codex 3.12 runtime and the
  system Python).
- `austermann_gauss_checks_run1_output.txt`: first run, 33 PASS, 0 FAIL.
- `../../../literature/austermann_2026/`: the sources, with their own README.
