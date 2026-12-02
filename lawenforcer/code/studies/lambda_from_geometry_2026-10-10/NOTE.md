# Can λ be derived from the geometry itself? (10 October 2026)

*Exploratory, at the author's request: "can we derive lambda from the geometry itself? if we were able to do that, it
would make the result quite a bit more important!" Not a frozen protocol. Scripts and logs are in this folder.*

*Revised the same day after a referee pass (§6). The first version answered "yes", called the result a derivation, and
said it replaced two inputs by one. All three claims were too strong. The mathematics stands.*

Tags: **[C]** computed here, **[R]** record, **[I]** inference, **[L]** literature.

## 0. Answer

**Not from the bundle alone. But λ = −½ is characterised by one structural premise, and the Pati–Salam type follows
from it.**
- **What the bundle supplies.** The metric bundle is a natural bundle, so diffeomorphisms act on it. At each covector k
  their principal symbol is a canonical n-plane N_k = {k⊙ξ} of pure-gauge deformations: the pure-diffeomorphism modes
  of a wave with wave covector k.
- **The theorem.** Among all bilinear forms on V = Sym²T*, with no invariance assumed, the ones that vanish on N_k for
  every null k are exactly the multiples of the DeWitt metric G₋½ (Lorentzian g, n ≥ 3). Equivalently, in any
  signature, G₋½ is the unique form whose gauge-orbit (ghost) operator is minimal.
- **What follows.** Given positive norm for the graviton polarisations, the signature is
  (6,4) = (2 + 4, 4), and the maximal compact algebra is su(4) ⊕ su(2) ⊕ su(2).
- **What the bundle does not supply.** The bundle does not require the fibre metric to annihilate N_k. That requirement
  identifies the fibre metric with the graviton's field-space metric, with isotropic on-shell gauge modes: the
  minimal-gauge, or Vilkovisky, choice. It is a physical input. So λ is *characterised*, not derived.
  - Under Gate 588 the change is a one-for-one exchange, AX-LAMBDA ⇝ AX-GAUGE-ISO, with no ledger reduction.
- **Prior art [L].** Within the DeWitt family, (b) is known:
  - Giacchini–de Paula Netto–Shapiro (PRD 102 (2020) 106006, eqs. 50–53): the ghost operator
    δ□ + (1 + 2a)∇∇ + R is minimal exactly at a = −½, in any dimension; their a is our λ;
  - Vilkovisky's 1984 prescription fixes the same value.

  New here: uniqueness among *all* bilinear forms, the null-cone form (a), and the signature and type consequences
  obtained through gauge isotropy. The referee found none of these in the literature.
- **The photon.** For the photon, Lorentz invariance alone already fixes the field-space metric, and the null condition
  only characterises it. For the metric the condition does real work: it selects one member of the DeWitt family.

## 1. The theorem

Let g be a nondegenerate quadratic form on an n-dimensional space, with n ≥ 3, and let V = Sym²(T*). For a covector k
put N_k = {k⊙ξ : ξ ∈ T*}, where k⊙ξ = k⊗ξ + ξ⊗k.

- **Theorem (a gauge characterisation of the fibre metric).** B is a symmetric bilinear form on V; nothing is assumed
  about invariance.
  - (a) If g is indefinite, B vanishes on N_k for every g-null covector k if and only if B = c·G₋½ for a constant c.
  - (b) In any signature, B(k⊙ξ, k⊙η) = Φ(k) g(ξ,η) for all k, ξ, η, for some function Φ, if and only if B = c·G₋½.
    Then Φ(k) = 2c·g(k,k).
  - The referee checked exactly that symmetry of B is not needed: n = 3 and 4 Lorentzian and (2,2), 100 unknowns,
    solution space of dimension 1.
- **Meaning of N_k.** For a plane wave ξ = ε e^{ik·x}, the Lie derivative is L_ξ g = i (k⊙ε) e^{ik·x} [C]. So N_k is the
  space of pure-diffeomorphism modes of a wave with wave covector k: the principal symbol of the diffeomorphism action,
  on any background.
- **Meaning of the conditions.**
  - (a) is the *isotropy of the on-shell gauge modes*. In covariant quantisation, gauge modes have zero norm in every
    gauge, because they are BRST-exact. What (a) adds is that one ultralocal form does this for all null k at once. That
    is the property of the minimal (Feynman–de Donder) gauge, which is a gauge-fixing choice. The field-space metric is
    known to affect off-shell results (Odintsov 1991; Giacchini–de Paula Netto–Shapiro 2020, §4).
  - (b) says that the gauge symbol is homothetic, i.e. that the orbit operator L*BL is of Laplace type, □ + Ric. It is
    the Faddeev–Popov operator only in the background gauge χ = L*Bh.

**Proof (elementary).** The full proof, including case (b) with Φ unknown, is in
`gauge_metric_paper/gauge_metric.tex` (Lemma 3.1, Theorem 3.2). Write β(a,b,c,d) = B(a⊙b, c⊙d). It is symmetric under
a↔b, under c↔d and under the pair swap.

1. **Quadric lemma.** For fixed ξ, η the quadratic form q(k) = β(k,ξ,k,η) vanishes on the null cone of g.
   - In an orthonormal frame write k = (x,y), so the null cone is |x| = |y|.
   - Comparing q at (x,y) and at (x,−y) kills the cross block.
   - Then xᵀAx = −yᵀDy for all unit x and y, which forces A = aI and D = −aI.
   - So q = a·g, i.e. β(k,ξ,k,η) = γ(ξ,η) g(k,k) with γ symmetric.
   - This works for any indefinite g. n ≥ 3 is needed for the nondegeneracy of G₋½ (at n = 2, −½ = −1/n), not for
     irreducibility of the cone.
2. **Polarise in k:**
   β(a,b,c,d) + β(c,b,a,d) = 2γ(b,d) g(a,c).   (∗)
   Write P₁ = β(a,b,c,d), P₂ = β(a,c,b,d), P₃ = β(a,d,b,c) for the three pairings of four labels.
   - (∗) at (b,a,c,d) gives P₁ + P₂ = 2γ(a,d) g(b,c), by the a↔b symmetry.
   - (∗) at (a,b,d,c) gives P₁ + P₂ = 2γ(b,c) g(a,d), by the c↔d and pair-swap symmetries.

   So γ(a,d) g(b,c) = γ(b,c) g(a,d) for all labels. Taking b = c a unit frame vector forces γ = μg.
3. **Solve.** Then

   P₁ + P₂ = 2μ g_ad g_bc,  P₁ + P₃ = 2μ g_ac g_bd,  P₂ + P₃ = 2μ g_ab g_cd,

   so P₁ = μ(g_ac g_bd + g_ad g_bc − g_ab g_cd).
4. **Conclude.** This last expression is (μ/2)·G₋½(a⊙b, c⊙d). The a⊙b span V, so B = (μ/2)G₋½. ∎

The converse direction comes from the identity

G_λ(k⊙ξ, k⊙η) = 2 g(k,k) g(ξ,η) + (2 + 4λ) g(k,ξ) g(k,η)   [C, exact].

**Checks.**
- `lambda_gauge_checks.py`: 27/27 PASS. It covers:
  - the identity and the plane-wave Lie derivative;
  - N_k totally null only at λ = −½, for n = 3–6;
  - the harmonic condition, the graviton quotient and the inertia;
  - uniqueness among all 55 forms;
  - the ghost-operator symbol.
- `lambda_gauge_exact.py` [C, exact rational arithmetic]:
  - (a) with 16 rational null covectors: rank 54 of 55, solution space spanned by G₋½;
  - (b) a unique solution, G₋½.
- The referee reran both (logs identical to run 1). Independent exact checks:
  - the identity holds in signatures (1,2), (1,3), (2,2), (1,4) and (1,5);
  - (b) holds for arbitrary B in Lorentzian, split and Euclidean signature;
  - any open cap of null directions suffices for (a): 12 covectors from a small cap, and 9 generic null directions in
    n = 4, give a solution space of dimension 1.
- The restatement's check A28 (`restatement_paper/checks/gauge_metric_2026-10-10/`, 11/11) repeats the core exactly.

## 2. What comes with it [C]

At λ = −½, for **Lorentzian** g and each null k, in every dimension n ≥ 3:

| structure | statement |
|---|---|
| gauge directions | N_k is a maximal totally null n-plane |
| gauge condition | N_k^⊥ is exactly the harmonic (de Donder) condition k^μ(Th)_μν = 0 (T the trace reversal), and contains N_k. This part holds in every signature |
| physical modes | N_k^⊥/N_k is positive definite of dimension n(n−3)/2, the graviton polarisations (0, 2, 5, 9 for n = 3–6) |
| signature | G₋½ has inertia (n(n−1)/2, n) = (n(n−3)/2 + n, n): physical plus gauge, against gauge. For λ > −1/n the inertia is (n(n−1)/2 + 1, n − 1), which has no n-dimensional null subspace, so the condition cannot hold there |
| photon analogue | on T* the same condition (vanishing on every null k) gives the multiples of g⁻¹, by the quadric lemma alone. There Lorentz invariance already fixes the metric |

**Other signatures.** The table is Lorentzian only.
- In (2,2), G₋½ has inertia (5,5), N_k is not maximal, and N_k^⊥/N_k has signature (1,1).
- In (2,3) the quotient has signature (3,2).
- For a Euclidean base, (a) is vacuous and (b) gives G₋½ of inertia (9,1), with compact type so(9).

For n = 4, (6,4) = (2 + 4, 4), and the maximal compact algebra is so(6) ⊕ so(4) ≅ su(4) ⊕ su(2) ⊕ su(2).
- The gauge vectors are null. Relative to any positive majorant, each has positive and negative parts of equal norm (the
  referee checked ±3 and ±2).
- The (4,4) block is N_k ⊕ R·N_k (R the majorant involution).
- So the negative directions are not themselves diffeomorphism directions. Speaking of so(6) ⊕ so(4) as rotating
  "diffeomorphism directions" presupposes a choice of majorant.

**The observer.** The record's observer polarisation R = τ∘T makes G(h, Rh) = Σ h_μν² in the observer's frame
([C] `restatement_paper/checks/volume_principle_2026-10-10/`).
- Every positive majorant of a (6,4) form has stabiliser so(6) ⊕ so(4). So this is Reading A Prop. 2.1 (Q1), not a new
  selection.
- What is new is only that, in four dimensions, the volume element produces this particular majorant from a time
  reflection: R² = 1, R ∈ O(G₋½) and G(h,Rh) = Σh² hold exactly for n = 4 and fail for n = 3 and 5.
- The first version called Σh² "the graviton's Gupta–Bleuler majorant". The referee found no source for that. In a
  Krein space a majorant fixes only the topology, and the physical norm is the indefinite form on the subsidiary
  subspace. The claim is withdrawn.

## 3. Status and relation to the record

- **Already in the record** [R]: F2 is the theorem's computational core in 4D at fixed invariance ("N_v totally null only
  at λ = −1/2; N_v^⊥/N_v of signature (2,0)").
  - Sources: RESULTS_2026-09-16_tests.md l.94; Reading A A.7; HANDOFF_PROMPT F2.
  - It was recorded as a coincidence ("λ = −1/2 singled out twice"), with no gauge reading.
  - Also on record:
    - G₋½ as the de Donder kinetic metric (restatement rem:lambda; Reading A sec7c_join; the cosmology brainstorm);
    - the (2,0) quotient (F2 itself);
    - the signature at λ = −½ (F1-SIG).
- **New here:**
  1. N_v is the diffeomorphism symbol, i.e. the pure-gauge modes of null waves. So F2 becomes a gauge condition.
  2. Uniqueness among *all* bilinear forms, so neither Lorentz invariance nor λ is assumed.
  3. The signature, and with it the Pati–Salam type, follows from the gauge condition and positive graviton norm.
  4. The n-dimensional statement.
- **Against Gate 588's ledger rule** ("a numerical match cannot delete AX-LAMBDA"):
  - Gate 588 allows deleting AX-LAMBDA only if the replacement is derived from F0-Y/F1-G. F0-Y supplies N_k canonically,
    but not the requirement that the fibre metric annihilate it.
  - So this is an exchange, AX-LAMBDA ⇝ AX-GAUGE-ISO, not a reduction. It is not "two inputs replaced by one":
    - F1-G's isotropy invariance is a [THM/DEF] naturality condition, not an [AX] row;
    - the new hypothesis quantifies over the O(g)-invariant null cone, so invariance is built in;
    - λ < −¼ is implied by λ = −½.
  - Like F1-L's trace reversal, it is "a named selector".
  - It improves on the HKT route: it acts on the four-dimensional spacetime fibre, needs no ADM bridge, holds in every
    dimension, and is structural. It still needs the fibre metric to be identified with the graviton's field-space
    metric, which is a first-order, field-theoretic premise.
- **Relation to the volume principle** (`restatement_paper/checks/volume_principle_2026-10-10/`).
  - The volume principle is a second characterisation, the Hessian of the volume element, and gives the same metric.
  - The two agree: the volume is affine along every N_k (A3 there).
  - Neither is stronger. The Hessian of the volume element is −½·vol·G₋½, with the same signature, and its sign is fixed
    too.
- **What does not change:**
  - this is kinematics;
  - the separated reading stands (it is a selection rule for the type of the separate gauge bundle);
  - no dynamics or vacuum follows;
  - the charged-graviton argument still forbids identifying the bundles. Read as a gauge group, a "stabiliser of the
    graviton norm" would collide with it.

## 4. Caveats

- **Literature [L].** Checked by the referee (§6):
  - Giacchini–de Paula Netto–Shapiro 2020: equations checked;
  - Vilkovisky 1984 and Odintsov 1991: through GPS 2020;
  - Barvinsky–Vilkovisky 1985: the minimal-operator machinery, passage not verified;
  - Gupta 1952 and Nakanishi: bibliographic only.

  Not found anywhere: uniqueness among non-invariant forms; the null-cone form (a) as a selector; the Pati–Salam
  consequence through gauge isotropy.
- **Why the fibre metric should respect the gauge structure** is a premise, not a theorem (§0).
- **Signs.** The overall sign of c is fixed by requiring the graviton polarisations to have positive norm. That is the
  record's a > 0 convention, now with a physical reason.

## 5. Use (as applied, 10 Oct)

- **Restatement.** Main Theorem A keeps "λ < −1/4, the sign of the conformal mode in general relativity" as its
  hypothesis: it is weaker, and every selection result holds on the whole ray. Within that range the gauge condition
  characterises −½. Section 2 carries the theorem (`thm:gauge`), the structure (`prop:gaugestructure`), the corollary
  (`cor:psgauge`) and the volume element (`prop:volume`).
  - Applied by `restatement_paper/checks/gauge_metric_2026-10-10_apply.py`.
  - Checks A27–A28.
  - QA `restatement_delivery_2026-10-10_gauge.py`, 12/12.
- **Standalone paper:** `gauge_metric_paper/gauge_metric.tex`, *Which metric on the space of metrics? Null gauge
  modes, the conformal sign and the volume element* (11 pp, no author line in this version).
  - It is the second version, after an outside review, recast around the gravity side.
  - The theorem is generalised to arbitrary B, any indefinite signature and an open set of null directions, and (b)
    is metric-free.
  - New: a conformal-sign corollary and the weight-one mechanism for the volume Hessian.
  - Ancillary checks: 64/64.

## 6. Referee record (10 Oct)

The referee was an independent agent pass with exact rational re-checks. The scripts were kept in the session scratch
folder, not in the record.

**Verdict on the mathematics: correct.** The theorem and proof are right; the five probed points all hold:
- (i) the quadric lemma, with the elementary proof now in §1;
- (ii) the polarisation and relabellings;
- (iii) the final solve;
- (iv) symmetry of B is not needed;
- (v) one sheet of the null cone, or any open cap, suffices; n ≥ 3 is for nondegeneracy.

| # | finding | severity | disposition |
|---|---|---|---|
| 1 | "Yes", "no longer needs λ as an input", "one condition yields…" contradict Gate 588 | must-fix | §0 rewritten: characterised, not derived; exchange AX-LAMBDA ⇝ AX-GAUGE-ISO |
| 2 | "Replaces two items by one" is not a fair count | must-fix | §3: one-for-one exchange, reasons given |
| 3 | "Gupta–Bleuler majorant" and "Pati–Salam is the stabiliser of the graviton's majorant" overclaim | must-fix | withdrawn (§2, "The observer"); every majorant has that stabiliser |
| 4 | (b) within the DeWitt family is in the literature (GPS 2020, eq. 53; Vilkovisky 1984) | must-fix | cited in §0, §1, the restatement and the paper; novelty narrowed |
| 5 | Gauge modes are null in every gauge; (a) is the minimal-gauge property | should-fix | §1, "Meaning of the conditions": (a) renamed "isotropy of the on-shell gauge modes" |
| 6 | Gauge vectors are null and split equally across a majorant; "rotating diffeomorphism directions" presupposes one | should-fix | §2 |
| 7 | The table holds only for Lorentzian g | should-fix | §2, "Other signatures" |
| 8 | Photon: Lorentz invariance alone fixes its metric; the null condition only characterises it | should-fix | §0, §2 table |
| 9 | New items "de Donder metric" and "(2,0) quotient" were already on record | should-fix | §3: moved to "already in the record" |
| 10 | "Stronger because it forces the signature" is wrong: the volume Hessian has the same signature | should-fix | §3, volume bullet |
| 11 | "Needs none" (no bridge) still needs the field-space identification | should-fix | §3 |
| 12 | Keep λ < −¼ as Main Theorem A's hypothesis; add the characterisation separately | should-fix | done in the restatement (§5) |
| 13 | Drop "symmetric", give the relabellings, correct the n ≥ 3 reason, add the elementary lemma | optional | done in §1; the paper states the theorem for symmetric B, which is what the proof uses |
