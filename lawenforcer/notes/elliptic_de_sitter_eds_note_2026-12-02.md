# Scoping EDS — the metric bundle on elliptic de Sitter space (2 Dec 2026)

Status: protocol frozen (`EDS_FREEZE_WITNESS.txt`: prefix sha256 0c6b9bcc…888e, script 96a0c928…4059), run once
(`eds_run1_output.txt`, 35 PASS / 0 FAIL; numbers in `eds_output.json`). **Refereed post-run: ACCEPT WITH
CORRECTIONS (3 MUST, 6 SHOULD, 7 MINOR; `referee_eds.txt`); `DISPOSITIONS_EDS.txt` takes precedence. Corrections below
are applied.**
No pre-freeze referee (disclosed). Nothing outside this folder edited; nothing committed.
Grades as in the protocol: [C] script, [D] by hand here, [R] record, [A] argued.

*Principle O* (Peacock–Hall): the no-boundary ground state carries no orientation, so the sum runs over
non-orientable geometries; RP⁴ dominates. Asked by the author ("Yes, set it up") after the read of the Peacock–Hall series
(`../ihc_papers_overlap_2026-12-02/NOTE.md`).

## 1. Results against the registered predictions

| Item | Prediction | Outcome |
|---|---|---|
| PR1 | Y over RP⁴ has w₁ = w₂ = 0; H¹(Y_L) = ℤ₂², H¹(Y_E) = ℤ₂; 4 and 2 spin structures | **As registered** [C for the classes; D for H¹ via Leray–Hirsch; the w(TY) part was not blind] |
| PR2 | In the O(5)-equivariant trivialisation TY ⊕ ℝ ≅ Y × Sym²ℝ⁵ over S⁴, the deck map acts as the identity; the two lifts are ±1 | **As registered** [C, max deviation 5e-16] |
| PR3 | t invisible on any section | **FAILS as worded; corrected in §2.3** [D] |
| PR4a–c | P₁, P, T: block determinants (+1, −1); lifts flip fibre chirality, keep spin(6), swap SD ↔ ASD; lift² = +1 / −1 in the two conventions; PT trivial | **As registered** (reproduces CRUX Prop. why:prop:reflect) [C] |
| PR5 | Parity becomes required; no conflict with K1 | **Argued, §2.4** [A] |
| PR6 | Twist table R+L 60/60, Φ 4/4, Σ 60/60, X 12/0; parity² = 1 | **As registered** [C] |
| PR7 | P breaks within about one e-fold of the throat | **Not computed** (ESTIMATE only); wording corrected in §2.5 |
| PR8 | The Euclideanisation datum descends | **Holds** [D, §2.6] |

Label (confirmed by the referee): **EDS-PARTIAL** — every computed item as registered, but the argued
item S3 failed as worded (its corrected form stands), so EDS-HOLDS is not available under the protocol's own words.
No ledger entry falls. S5 is a premise swap (Principle O for the parity premise), count-neutral by R5.

## 2. Derivations

### 2.1 Homotopy type and spin structures (S1) [D + C]
- Y_E(X): fibre GL(4)/O(4) is contractible, so Y_E ≃ X and H¹(Y_E; ℤ₂) = H¹(X; ℤ₂).
- Y_L(X): fibre GL(4)/O(3,1) = GL⁺(4)/SO(3,1). The Cartan decomposition retracts it onto
  O(4)/(O(3) × O(1)) = RP³ (lines in ℝ⁴). Fibrewise, after a reduction of TX to O(4) (always possible), Y_L ≃ P(TX):
  a Lorentzian metric up to homotopy is its unoriented time axis.
- Leray–Hirsch over ℤ₂: H*(P(E)) = H*(X)[t]/(t⁴ + w₁t³ + w₂t² + w₃t + w₄), t = w₁ of the tautological line.
  So H¹(P(E)) = H¹(X) ⊕ ℤ₂·t.
- RP⁴: w(T) = 1 + a + a⁴; w(Sym²T) = 1 + a + a² + a³; w(TY) = 1 [C]. Relation: t⁴ + a t³ + a⁴ = 0.
  Y_L(RP⁴): H¹ = ⟨a, t⟩, 4 spin structures. Y_E(RP⁴): H¹ = ⟨a⟩, 2 spin structures.
- Controls: S⁴ gives 1 (Y_E) and 2 (Y_L); CP² gives w₂(TY) = x ≠ 0, not spin, as script 503 says [C].
- The H¹ counts are from Leray–Hirsch, not computed by the script (it reports them); the referee is asked to check.

### 2.2 The canonical lift (S2) [D + C]
Over S⁴ ⊂ ℝ⁵, TS⁴ ⊕ ν = ℝ⁵ (ν the outward normal), so
TY ⊕ ℝ = π*(TS⁴ ⊕ Sym²TS⁴ ⊕ ℝ) = π*Sym²(TS⁴ ⊕ ν) = Y × Sym²(ℝ⁵), equivariantly under O(5).
The antipodal map is −1 on ℝ⁵ and Sym²(−1) = +1: in this trivialisation the deck map is the identity on the
fibre ℝ¹⁵ [D; the script's 20-point check is tautological, referee S-a]. TY is in fact stably trivial over RP⁴
(referee). id ⊕ Sym² lifts Pin⁺(4) → Spin(14) and admits no Pin⁻ lift, which identifies Peacock–Hall's s± with the
two spin structures of Y_E(RP⁴) up to a sign choice (referee S-b). Its lifts to the (trivial) spin bundle are ±1, both of square +1. These give the
two spin structures of Y_E(RP⁴), and they differ by (−1)^F, the lift of a 2π rotation: a gauge transformation in
gravity. So the gauge-invariant weight is their equal sum, the same structure as Peacock–Hall's s± and their Prop. 3.
Unlike RP⁴'s Pin⁺ structures, one is singled out relative to the equivariant trivialisation, which is physically
immaterial once (−1)^F is gauged.

### 2.3 The class t, corrected (S3) [D]
- π₁(Y_L fibre): from π₁(SO(3,1)) → π₁(GL⁺(4)) → π₁(F) → π₀(SO(3,1)) → 0. The first map is an isomorphism
  (both are π₁(SO(3)) = ℤ₂, by SO(3) ⊂ SO(4)), so π₁(F) = π₀(SO(3,1)) = ℤ₂. The fibre loop is
  g(θ) = R(θ) η R(θ)ᵀ, θ ∈ [0, π], with R(θ) a rotation in the (0,1) plane. It ends at
  diag(−1, −1, 1, 1) ∈ SO(3,1), which lies in the time-reversing (PT) component.
- Spin structures differing by t differ in the sign with which that component's element acts on fermions
  (equivalently, a full π rotation of the time axis).
- **Correction to PR3.** Pulled back along a section σ (a Lorentzian metric), t becomes w₁ of the time line
  bundle of (X, σ), the obstruction to time orientability. It is not invisible.
  - On dS₄/ℤ₂ (homotopy RP³), space is orientable, so w₁(time line) = w₁(TX) = a.
  - Hence σ*t = σ*a, and the four spin structures of Y_L restrict to two on the Lorentzian section, matching the
    two of Y_E on the Euclidean saddle.
  - This is the consistency one wants across the continuation.
  - t matters on its own only for fibre (off-section) modes.

### 2.4 Parity as a consequence (S5) [A]
Round an orientation-reversing loop of RP⁴ (or dS₄/ℤ₂), the transition on V is Sym²(dA) of an improper frame map.
By S4 (CRUX Prop. why:prop:reflect, reproduced) its block class on the polarisation is (+1, −1), P-type, for P and T
alike. Any gauge freedom along the loop lies in G_PS, which is inner and has block class (+1, +1).

**Assumptions (DISPOSITIONS M1):** fields are associated to V through the soldering, and the gauge group is the
connected one (the record's H_min). Under H_D (D-parity gauged too) the conclusion weakens to "P required; a C-type
reflection neither required nor excluded". At a positive form the DeWitt metric is (9,1), so on RP⁴ the argument
goes through UNQ's datum on RP⁴ minus a point (π₁ unchanged). Bundle-level form: on a non-orientable base the chiral
16-bundle does not exist, only the 32. **Precedent (M2):** the record already adopted this structure (B7.1, counting
route s.5.1 "ℤ₂^LR holonomy = w₁", parity-gauging REPORT); new here is only the derivation from the Sym² transition.

Under these assumptions, a 4D theory obtained by restriction of Y-covariant structure lives on RP⁴ only if it has an
exact P-type symmetry, up to inner automorphisms. A C-type (−1, −1) or colour-conjugating (−1, +1) reflection is not what the
geometry supplies. Consequences:
- Hermitian Yukawas, which allow explicit CP phases.
- A P-complete potential.
- θ₄ ∈ {0, π}; θ_L and θ_R are exchanged with a sign round the loop.

No conflict with the record: K1 is parity-complete [R, RK]. (Corrected: K1 as declared has real couplings and no CP
phase; CPS shows parity-complete imaginary couplings would supply one, and M_h with complex couplings is open.) Count: Principle O (on the base) replaces the parity premise. That is one premise for another,
count-neutral.

Peacock–Hall's Prop. 7 is not contradicted: the outcomes differ by content (left–right content admits P) and by the
soldering (which fixes P).

### 2.5 Twists and the throat (S6 [C], S7 [A])
Under the engine's parity map, the untwisted (P-even) and twisted (P-odd) parts are:
- D_R ± D_L: 60 / 60;
- Φ: Hermitian / anti-Hermitian, 4 / 4;
- Σ: 60 / 60;
- sextet: all 12 untwisted.

**Flat-sector dependence (DISPOSITIONS M3).** This table is the P sector's. The holonomy P·(i·1₄, 1, −1_R) is also
allowed on RP⁴ and inequivalent (its square is the identity of G_PS; the central SU(4) part cannot be conjugated
away). In it the sextet is entirely twisted (0/12), D_R ↦ −D_L, and Φ is anti-Hermitian. The sector (i·1₄, 1, 1)
is excluded (it needs Pin⁻).

**Wording correction to S7.** On the Lorentzian section only the *homogeneous* part of a twisted field must vanish
on the throat, as in Peacock–Hall paper 3 Prop. 3(iii); odd harmonics on S³ need not. On the Euclidean saddle a
twisted field has no constant mode at all. So the homogeneous P-odd parts vanish where the history begins:
- D_L = D_R;
- Φ Hermitian;
- Σ at its P-symmetric value.

The universe starts left–right symmetric. K1's vacuum (D5 in D_R) is P-odd, so P breaks after the throat. Walls are
absent from our horizon if the breaking is classical more than N + 10 e-folds before the end of inflation. PR7's
"about one e-fold" is an estimate from the left–right scale against H_inf; K1's potential at the P-symmetric point
was not computed.

### 2.6 The Euclideanisation datum descends (S8) [D]
E_{−n} = iℝ(−n) + (−n)^⊥ = E_n, and the time reflection of −n equals that of n. So UNQ's datum (observer slice plus
time-reflection-even negative line) depends only on the line ℝn. It is defined on a spacetime with no time
orientation given a line field: on dS₄/ℤ₂, not on RP⁴ (χ = 1).

### 2.7 CP (S9) [A]
With P as the reflection, all of the following hold:
- The CKM phase may sit in the couplings.
- There are no CP walls.
- θ̄ is 0 at tree level for Hermitian Yukawas and real bidoublet vevs.
- The loop-level θ̄ is as in MSC/TB, unchanged and not solved.

## 3. Not done
- The weight phase of RP⁴ with the H_min structure and left–right content (the analogue of Peacock–Hall Prop. 5).
- Instanton sectors.
- K1's potential at the P-symmetric point.
- How the t-class acts on fibre modes.
