# The IHC papers (Peacock and Hall) against the record — 2 Dec 2026

Status: exploratory read, one agent, **UNREFEREED**. No record or paper file edited.
Grades: [R] the record says so (pointer given); [C] computed here (`working/rp4_y14_check.py`, output saved);
[I] my inference, not checked further.

## 0. What was read

Four of the five papers in the "Inverted Hypersphere Cosmology" series (author's copies in `Downloads/IHC/`):

| # | Paper | Main claim |
|---|---|---|
| 1 | Elliptic de Sitter space as the dominant non-orientable no-boundary geometry | Principle O (the ground state carries no orientation) restricts the no-boundary sum to non-orientable saddles; then RP⁴ is the unique dominant one (Bishop on the orientation double cover). Lorentzian section = elliptic dS₄/Z₂: not time-orientable, Pin⁺ only, matter needs a reflection symmetry (CP for the SM), w = −1. |
| 2 | Gauged scale invariance and the induced Planck mass on elliptic dS | Principle N (no choice among symmetry-related alternatives); scale instance S (no dimensionful constant). Weyl-gauged R̃² gravity: M_Pl a gauge choice, Λ/M_Pl² = 1/(16α), Weyl vector eats the dilaton. A twisted scalar gets the Einstein-gauge potential (M² − ξφ²)²/(16α), a perfect square. |
| 3 | Inflation from the twisted sector | The twisted scalar starts at the hilltop (it must vanish on the throat); Starobinsky plateau; Higgs at conformal coupling; reheating through N₁; n_s = 0.9615, r = 4.3e-3; Weyl-vector dark matter at ~7e13 GeV. |
| 5 | Vacuum energy and data | Weyl-invariant Henneaux–Teitelboim term makes Λ an integration constant; flat prior (the twist removes Hawking's peak) + causal-patch measure gives log₁₀ Λ ≈ −121.2 given Λ > 0; data: fits Planck, 2.6–2.9σ against Planck+ACT, 4.1σ with DESI. |

Paper 4 (fermions and CP) is cited throughout but was not supplied.

## 1. Usable: the metric bundle lives on elliptic de Sitter space without an added reflection symmetry

**1a. Y¹⁴ over RP⁴ is orientable and spin.** [R + C]
- The record already has the general formula (`scripts/503_spin_structure_of_Y14.py`, run today: 13 PASS):
  w₁(TY) = 0 for every base, w₂(TY) = w₂(TX).
- For RP⁴: w(T) = 1 + a + a⁴, w(Sym²T) = 1 + a + a² + a³, product = 1. So Y over RP⁴ has w₁ = w₂ = 0. [C]
- Stated cleanly: **Y¹⁴ is spin iff w₂(TX) = 0, i.e. iff the base is Pin⁺.** Paper 1's Pin⁺ condition on RP⁴ is
  exactly the metric bundle's spin condition. (Sym²T on its own is Pin⁻ only, the opposite of TRP⁴.) [C]
- So the record's fermions (spinors on Y, input I2) exist on the elliptic geometry with an ordinary spin structure.
  No Pin choice is needed at the 14-dimensional level.

**1b. The reflection the papers must add is already in the geometry.** [R + I]
- Paper 1 and paper 2 require a matter theory on RP⁴ to have a reflection symmetry. For the SM they take CP, which
  forces a CP-invariant action with CP broken spontaneously (Nelson–Barr; paper 4).
- In the metric bundle an orientation-reversing element of GL(4) reverses the fibre orientation too
  (w₁(Sym²T) = w₁(T)). Its lift to Spin(6,4) reflects three of the four negative DeWitt directions: an improper element
  of the O(4) block, which swaps su(2)_L and su(2)_R with SU(4) fixed. That is the record's P-type parity
  (Test B7.1; parity-gauging scoping 11 Nov, DISPOSITIONS_PG: gaugeable, Z₃ × Z₂, no anomaly). [R for P; I for the
  identification with the antipodal lift]
- So in this framework the reflection is **P (left–right exchange), not CP**, and the benchmark already breaks it
  spontaneously through D5. The papers' costliest requirement is met by structure the record has. This matters
  because the record shows that the CP route fails at the benchmark (Scoping CPS: a CP-symmetric start leaves no CP
  violation; do not offer spontaneous CP).
- Caveat [R]: the benchmark's P-invariance is the "parity" premise (premise inventory: RESTATEMENT), and Check PP
  flagged M_h ≈ 117 GeV once the parity partners of b84, b85, b86, b93 are included. Read DISPOSITIONS_PG and the
  Check PP note before relying on P at the benchmark.

**1c. Consequences worth stating.** [I]
- *Premise swap.* With elliptic dS as the arena, the base's non-orientability *requires* the 4D theory to be
  P-invariant. Principle O would then replace the declared parity premise. That is a swap of one premise for another
  (count-neutral by R5), but by the author's criterion (elegant, physically justified premises) possibly a better one.
- *Twist from parity.* A field's twist on RP⁴ (even or odd under the identification) is fixed by its P-parity. Paper 3
  needs a Chern–Simons coupling f(φ)RR̃ and the observation that the universe inflated to make its scalar twisted;
  here it would be group theory.
- *A P-symmetric start.* P-odd order parameters must vanish on the throat RP³, so the universe begins
  left–right-symmetric, which the record's no-preference start assumes anyway.
- *Hilltop start for free.* K1's history needs a small-field (hilltop) inflaton (Check VC; Check IH rescue
  m_φ/H ≥ 4.3). A P-odd inflaton would start at its hilltop by paper 3's argument (no odd saddle while |V''(0)| < 4H²).
  That gives an initial condition, not an inflaton: the sector is still added, so no input falls.
- *Principle O cannot apply to Y itself*, because Y is orientable over every base. It has to be stated on the base.
- *Euclideanisation.* UNQ's datum is an observer's Wick slice plus a line even under that observer's time reflection.
  It depends on an unoriented time axis, so it should descend to a non-time-orientable spacetime. Not checked.

## 2. Restates the record (no input falls)

- **The perfect square (paper 2, Prop. 8; paper 3, Prop. 4).** Weyl R̃² with an auxiliary field gives
  (M² − Σξᵢφᵢ²)²/(16α). This is the record's scalaron/auxiliary channel (SQO row l; LG S1; SQ C6): the weights become
  the ξᵢ, which is a swap and model-building. [R] Two further mismatches [I]:
  - A common conformal ξ gives the featureless norm, which Test WR fails.
  - The square's zero sits at ξφ² = M_Pl², a Planckian vev. Its quartic is ξ²/(16α), about 1e-10 ξ² if the same α
    drives inflation (α ≈ 4.6e8). The record's start square must sit near 1e16 GeV with λ_N ~ 1 (start-origin round).
- **Principle S / induced Planck mass.** The record lists gauged Weyl symmetry as model-building for the Planck scale
  (planck_line_scoping NOTE row 23; dynamics_blueprint SPEC l.125–127). The papers' Λ/M_Pl² = 1/(16α) moves the
  hierarchy into α, so nothing is gained. Their rule "the renormalisation scale must be a field" (paper 2, Prop. 6)
  leaves the scheme constants z, c₁, c₂ free, so it does not cure NP2's NO-GO ground (1) (the scheme is free). [R + I]
- **θ terms without an orientation.** On a non-orientable base a constant θ is allowed only at 0 or π. This restates
  P's tree-level θ̄ = 0 in the record's setting. MSC's one-loop θ̄ ~ 5e-5 is untouched. [R + I]
- **Λ as an integration constant.** Henneaux–Teitelboim is already in the record (cosmology brainstorm, 10 Oct:
  untouched). Paper 5's size estimate is anthropic (flat prior plus causal-patch measure). It needs elliptic dS and a
  twisted inflaton, and it yields a distribution, not a value.
- **Pin⁺ / Z₁₆.** The record says Z₁₆ is the wrong group for 4D anomalies (DISPOSITIONS_PG). Paper 1 uses it for the
  phase of the RP⁴ saddle weight, which is a different question, so the two do not conflict. In the metric bundle the
  fermions are Y-spinors (1a), so that phase computation would have to be redone on Y. Not done.

## 3. Conflicts: what cannot be imported into the benchmark

- **Inflation sector (paper 3).** [R]
  - It is Starobinsky-class with H_inf ≈ 1.6e13 GeV.
  - Test QG-I (R² scalaron): data EXCLUDED on P-ACT-LB-BK18 (3.25–3.40σ with the exact spectrum). Paper 3 finds the
    same tension (4.1σ with P-ACT + DESI; 2.6σ without DESI).
  - K1's light Higgs survives only for H_inf ≲ 3e9 GeV (Check IH; IH-R undecided at the RG-improved matching), about
    5000 times below paper 3's scale.
  - Paper 3's Higgs safety at conformal coupling (m² = +2H²) is the "+2H²" that Check VC shows fails at K1: D5 mixing
    gives m² ≈ −0.44 H² to −0.50 H².
  - Its reheating (inflaton mass 3.3e13 GeV, M₁ ~ 1e12 GeV) does not match K1's history, where m_φ = 1.35e10 GeV is
    tied to the leptogenesis producer.
- **Weyl vector / dark matter.** [R]
  - Weyl gauging and S8's fourth negative direction exclude each other in the symmetric phase (gauge_sector NOTE
    l.305–316).
  - In the metric-affine reading the DeWitt-form Weyl vector has mass coefficient 4(1+4λ) = −4 at λ = −½, a tachyon
    whenever it propagates (tie-mechanism ROUTE_B; conditional on a DeWitt-form Q Lagrangian).
  - The papers' Weyl vector gets its mass from R̃ instead, so the conflict is conditional. The Weyl-vector dark matter
    is not free for us in either case: the DM job is costed at +3..+5 in the record.
- **Principle O as stated** excludes S⁴ only by adoption: paper 1 says so plainly. The record's standards would grade
  it as a declared premise.

## 4. Suggested next step (if wanted)

Scoping EDS, "the metric bundle on elliptic de Sitter space". Pre-register and referee in the record's usual way.
1. Spin structures on Y over RP⁴ (count them via H¹(Y; Z₂)), and the lift of the deck transformation to S(Y): is it P,
   P(−1)^F, or P times an SU(4) element? This connects to DISPOSITIONS_PG's "no invariant answer".
2. Whether Principle O (on the base) makes the parity premise a consequence: which benchmark couplings must be
   P-even, and do the Check PP partners become mandatory?
3. The twist of each benchmark scalar (Φ, Σ, D5 and mirror, sextet) and what P-odd vanishing on the throat implies for
   the start.
4. Whether UNQ's Euclideanisation datum descends to the quotient.

Expected outcome: a clean structural statement (1a–1b) plus a premise swap. No ledger entry is expected to fall.

## 5. Addendum (2 Dec, later): the fermion and CP paper

Paper 4 of the series, *Fermions and CP on elliptic de Sitter space* (Zenodo 10.5281/zenodo.23300857, v1, 11 Oct 2026),
read from the author's link; text in the session scratchpad only.
- Its results: RP⁴ has two Pin⁺ structures differing by the twist; η = ∓1/4; the weight is the equal sum,
  ∝ cos(πν/16) for light Majoranas (corrects paper 1); with SM content cos(π(ν − 2K)/16), ν = 45 + ℓ, so RP⁴ survives
  unless an odd number of right-handed neutrinos is light. Prop. 7: Principle O ⇒ CP-invariant action ⇒ spontaneous CP;
  Prop. 8: CP must break during inflation at 5e14–2e16 GeV (walls). The Higgs needs ξ_H = −1/6 (minimal coupling fails).
- Against the record [I]: Prop. 7's proof ("a chiral theory's reflection must be CP") holds for SM content only.
  With left–right content the reflection can be P, which is what the metric bundle induces (§1b). Then the Yukawas are
  Hermitian (explicit CKM phase allowed; matches CPS: the benchmark needs complex couplings), θ ∈ {0, π}, tree-level
  θ̄ = 0, and the loop-level θ̄ is still a problem (MSC, TB). Walls: a P-odd order parameter vanishes on the throat; with
  v_R ≫ H_inf it should break at once (not computed). The gauge bundle round the loop is twisted by the SU(2)_L ↔ SU(2)_R
  exchange; the weight phase with that twist is not computed. Their s± lift freedom looks like DISPOSITIONS_PG's
  P² = (−1)^F or +1.
- Added to the shared doc as §2.5 and joint question 5; NOTE_FOR_AUTHORS.md synced.

---
**Correction (4 Dec 2026; Audit POC, refereed, ../principle_o_count_poc_2026-12-04/DISPOSITIONS_POC.txt).** The θ lines
above (l.75-76, l.129-130) are loose: a non-orientable base (and exact P) fixes the bare θ_QCD to {0, π}; the ledger's
θ̄ is O(1) at tree level under exact P in this framework (big.tex l.4834-4842). The tree-level θ̄ zero at the benchmark
comes from the declared real couplings (D1), not from P. NOTE_FOR_AUTHORS.md l.209-210 and the shared doc repeat the
loose wording; left for the author's decision.
