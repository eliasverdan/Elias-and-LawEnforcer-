# Door H3, non-local rules: the light-cone loophole is real, but it is not a gauge field

*20 Oct 2026. Brief (the author): "Scope door H3's two open questions while the bidoublet test runs: does any
non-linear natural rule have the light-cone linearisation of blueprint section 2.1, and does a field with no initial
data of its own count as a propagating gauge boson?"*

**Status: scoping, frozen before any check (`working/H3_FROZEN.txt`, prefix sha256 d7227024…06f2, witnessed at
14:23:22 in the session scratchpad). Checks L0–L5 (run 2, 8/8) and the post-run check L6 (3/3) are in §5.
Refereed once (`working/referee.txt`: 3 MUST-FIX, 6 SHOULD-FIX, 9 MINOR, all accepted; §8). Committed in 33fb29d;
the record updates of §7 were applied on 24 Oct.**

- **Files** (all in `working/`):
  - `H3_FROZEN.txt`: the questions, decision rules and check list, with post-run notes N1–N3;
  - `h3_checks.py` (L0–L5) and `h3_checks_L6.py` (L6);
  - logs: `h3_checks_run1_PARTIAL_stopped_slow_L4_output.txt` (run 1, stopped in L4; N1),
    `h3_checks_run2_output.txt`, `h3_checks_L6_run1_output.txt`;
  - `dev/h3_checks_run1.py` and `dev/l4_speed_fix_diff.txt` (N1);
  - `referee.txt`, with the referee's own scripts and logs in `referee_checks/`.
- **Tags:** [R] record, [C] computed here, [C, ref] computed by the referee, [A] derived here, [I] inference.
- **Abbreviations:** BP = `../dynamics_blueprint_2026-10/NOTE.md`; BPR = its `working/referee.txt`; LN =
  `../lorentzian_naturality_2026-10-12/NOTE.md`; 𝒦 = the record's kinematic layer.

## 0. Result

**In plain words.** The naturality theorem (LN) says the metric cannot build a Pati–Salam gauge field by any local
rule. The blueprint's referee found one loophole for non-local rules: a field built from the metric with the
light-cone (Pauli–Jordan) kernel. This note settles that loophole.
- **The loophole is real.** Its non-linear form is the displacement between two sets of harmonic coordinates, one fixed
  in the far past and one in the far future. It is defined only on spacetimes that are flat outside a bounded region,
  and it needs a fundamental length.
- **But it is not a force carrier.** No rule of this kind, local or not, gives a field with a static (Coulomb-type)
  field or particles of its own. And at linear order it reaches at most two fixed directions of the Lie algebra, while
  each non-abelian Pati–Salam factor needs at least three.
- **What closes.** All three H3 sub-doors are now closed or generic: no four-dimensional rule built from the metric,
  local or not, that is differentiable at flat space gives a Pati–Salam factor.
  - What stays outside: non-regular rules (H4, untested), and the other ontologies, namely higher-dimensional geometry
    (H11†), hidden symmetries (H10) and matrix models (door 0). *3 Nov: H4 is graded CLOSED (data), given 𝒦 (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*
  - The record's answer remains the separated reading.

**Q1. Does a non-linear natural rule have the light-cone linearisation? YES on a restricted domain (built from the
metric alone, but not universal).** The frozen decision rule did not anticipate restricted domains (post-run note N3).
- **Proposition 2 (§3)** [A; C, L4; C, ref R2].
  - Let C be the class of globally hyperbolic spacetimes that are isometric, outside a compact set, to Minkowski space
    minus a ball.
  - On C, let y_ret and y_adv be the harmonic coordinates that agree with the exterior's flat coordinates before and
    after the compact set.
  - Their difference ζ = y_ret − y_adv = −E_g(□_g x) is a non-local functional of the metric. Its linearisation is
    exactly the §2.1 kernel, E ∗ V.
  - The exterior's flat chart is fixed by g up to Poincaré, so on C the rule uses only the metric and the time
    orientation. It is equivariant under every diffeomorphism between members of C.
- **What it lacks is universality.** LN's natural rules are defined for every Lorentzian metric (LN §1).
  - The rule has no canonical extension to cosmological spacetimes.
  - It has none to radiating asymptotically flat ones either, where the past–future identification is BMS-ambiguous.
  - A universal rule with this linearisation is neither exhibited nor excluded.
- **A fundamental length is unavoidable** [A, ref M2]. The light-cone multiplier θ(±k⁰)δ(k²)·P(k) is homogeneous of
  degree 0 in k, but a connection's field strength needs degree 2. So every rule with this linearisation carries a
  constant ℓ⁻², and a scale-free rule satisfying (P1)–(P3) has F⁽¹⁾ = 0.

**The general linear result (Proposition 1, §2)** [A; C, L2, L3, L6; C, ref].
- **Statement.** Take any rule that is differentiable at the flat metric, Poincaré-equivariant, and invariant under
  linearised diffeomorphisms up to gauge. It may be local or not, frame-associated or not, and regular in LN's (R)
  sense or not. G must have finitely many components or a continuous lift (LN Theorem A's hypothesis), and the kernel
  of F⁽¹⁾ must be tempered. Then its linear field strength around Minkowski is exactly
  F⁽¹⁾ = X_E d(E ∗ V) + X_H d(E₁ ∗ V), where E₁ is the Hadamard function and X_E, X_H are two fixed real elements of
  the Lie algebra. There are no other terms, including none supported at k = 0.
- **Consequences:**
  - At linear order the metric reaches at most two fixed directions of the Lie algebra.
  - F⁽¹⁾ vanishes on vacuum gravitational waves and for static sources.
  - Gauge and cocycle terms drop out of F⁽¹⁾, so BPR finding 2(b) closes without Whitehead's lemma.
  - For continuous multipliers it recovers LN Theorem D's conclusion F⁽¹⁾ = 0, without (R) or class B. This also
    excludes mass-shell kernels δ(k² + m²) and every retarded kernel.

**Q2. Does a field with no initial data of its own count as a propagating gauge boson? NO.** Of the three frozen
conditions:
- **C2 (own quanta)** fails by definition, for every functional of the metric, local or not. That alone decides Q2
  under the frozen rule.
- The physically informative failures are C1 and C3. They hold for every rule, through Proposition 1.
  - **C1 (static field).** Static sources give F⁽¹⁾ = 0: no Coulomb law and no colour-Coulomb term.
  - **C3 (full algebra).** Each of su(4), su(2)_L and su(2)_R needs at least three directions, and Proposition 1
    allows two. That is LN Corollary F extended to non-local rules.
- The one abelian direction a rule can reach (it could be B−L or T3R) is excluded by C1 and C2, where H5 is a premise
  of 𝒦.
- So the sub-door reduces to H5. **Proposed status for "H3, non-local rules": CLOSED (data), given 𝒦** (§7; applied
  24 Oct).

## 1. Setting

- **Natural rules** (LN §1). A metric-natural connection assigns a principal G-bundle with connection ω_g to each
  oriented, time-oriented Lorentzian manifold, functorially under isometric open embeddings. Lie G is of compact type,
  and the rule must be defined for every Lorentzian metric (universality, LN l.54-55) [R].
  - The open-embedding clause forces locality (BPR 2(c)) [R].
  - The non-local sub-door drops that clause and keeps equivariance under global isometries or diffeomorphisms.
  - Theorem A still holds on Minkowski, de Sitter and universal anti-de Sitter space themselves, but not its "locally
    isometric" extension [R + I, BP l.441-444].
- **The §2.1 kernel** [R, BP l.445-455; BPR 2(a)].
  - V_a = ∂ᵇh_ab − ½∂_a h is the harmonic-gauge (de Donder) vector, and A = E ∗ V, with E the Pauli–Jordan function.
  - It is translation- and Lorentz-equivariant.
  - It is invariant under linearised diffeomorphisms: V shifts by □ξ, which E annihilates (L1).
  - Its field strength is nonzero but vanishes on Ricci-flat perturbations, and it has no initial data of its own.
- **H5** [R, LN Corollary F premise, LN l.111-112; BP l.464-467, row H5].
  - The premise: each factor of the Pati–Salam algebra (su(4), su(2)_L, su(2)_R, and u(1)_{B−L} inside su(4)) has
    propagating gauge bosons with a nonzero linear field strength around Minkowski.
  - ~~It is data for SU(3)_c and SU(2)_L.~~ [Corrected 13 Nov 2026 after the S5 referee read: the corollary needs a
    no-composites premise. For SU(3)_c and SU(2)_L the premise is a reading of data plus the assumption that the gauge
    bosons are not composites or bound states of metric fluctuations (a metric-built connection whose field strength
    starts at second order in h could carry them only as such), not data alone; LN Corollary F also needs the
    structure-group hypothesis of LN Theorem A or H4/H7 Lemma W. See
    standalone_papers/S5_naturality/REFEREE_S5_2026-11-13.txt, M1.] It holds for SU(2)_R through LR parity. For the leptoquark and B−L directions it
    is the premise of a Pati–Salam phase.
  - BP grades the door that drops it CLOSED (data), given 𝒦.

## 2. Proposition 1: every linear field strength a rule can have

**Hypotheses.**
- (P1) On Minkowski space the conclusion of LN Theorem A holds: P_η = M × G with the product connection, and the
  isometries act trivially on the fibres. This inherits Theorem A's hypothesis: G has finitely many components, or the
  lifted isometries act continuously.
- (P2) Along compactly supported perturbations the bundles are identified with P_η, and
  ω_{η+εh} = d + εA⁽¹⁾(h) + o(ε). The map h ↦ F⁽¹⁾(h) = dA⁽¹⁾(h) is linear and continuous into 𝔤-valued two-form
  distributions, with a tempered kernel. (A⁽¹⁾ itself is only equivariant up to gauge, so its kernel is a two-point
  kernel.)
- (P3) The first-order rule is Poincaré-equivariant and invariant under linearised diffeomorphisms h → h + L_ξη, each
  up to a first-order gauge transformation A⁽¹⁾ → A⁽¹⁾ − dλ.

**Statement.** In Fourier space (with the factors of i dropped),
F̂⁽¹⁾(k)[h] = (X₊ θ(k⁰) + X₋ θ(−k⁰)) δ(k²) · k ∧ v(k),
with v(k) the Fourier de Donder vector. X± are complex combinations, fixed by the rule, with X₋ = ±X̄₊ by reality.
Equivalently, F⁽¹⁾ = X_E d(E ∗ V) + X_H d(E₁ ∗ V), with X_E and X_H the corresponding real elements of 𝔤. There are no
other terms.

**Proof** [A; checks cited]:
1. **Gauge terms drop out.** Since A_η = 0, a first-order gauge transformation acts as A⁽¹⁾ → A⁽¹⁾ − dλ, which leaves
   F⁽¹⁾ = dA⁽¹⁾ unchanged. So F⁽¹⁾ is strictly Poincaré-equivariant and strictly invariant under linearised
   diffeomorphisms.
   - This holds whatever the lift of the isometries to the bundle. BPR 2(b)'s first-order cocycle acts on A⁽¹⁾ as such
     a λ, position-dependent through the jet [C, ref].
   - The Lorentz group acts trivially on 𝔤 (LN Lemma 1).
2. **Convolution form.** F⁽¹⁾ is translation-equivariant, so it is a convolution, with Fourier multiplier F̂(k), a
   Lorentz-covariant tempered distribution valued in Hom(Sym², Λ²) ⊗ 𝔤. Taking components in a basis of 𝔤 reduces to
   real-valued multipliers.
3. **Off the light cone nothing survives.**
   - On k² ≠ 0 the stabiliser of k is SO(3) or SO(1,2). At each such k the stabiliser-equivariant maps Sym² → Λ² are
     exactly the restrictions of P = k ∧ (hk) and Q = ε(k, hk) (L6b; R-L6b).
   - So the multiplier there is aP + bQ. By transitivity a and b are smooth along each orbit. Transversally they are
     arbitrary distributions in k², such as δ(k² + m²) [A, ref S1].
   - Under h → h + k⊙ξ, P and Q shift by k²(k ∧ ξ) and k² ε(k, ξ), which are independent at each point (L3b). On the
     open set k² ≠ 0, k² is smooth and nonzero, so a = b = 0 there.
4. **On the cone, by induction from the top transversal order.**
   - A distribution supported on {k² = 0} minus the origin is Σⱼ uⱼ δ⁽ʲ⁾(k²), with uⱼ distributions along the cone.
   - The top coefficient u_m is canonical and covariant. Transitivity on each half-cone makes it smooth. Pointwise
     E(2)-equivariance makes it a_m P + b_m Q, with a constant on each half-cone (L6a: the E(2)-equivariant maps at a
     null k are exactly span{P, Q}; R-L6a at four null vectors).
   - (a_m P + b_m Q) θ(±k⁰) δ⁽ᵐ⁾(k²) is covariant on R⁴ minus the origin. Subtract it and repeat.
   - Once every uⱼ lies in span{P, Q}, the gauge variation is Σ_{j≥1} (−j)(a_j k ∧ ξ + b_j ε(k, ξ)) δ⁽ʲ⁻¹⁾(k²), and
     each term must vanish separately. So only j = 0 survives.
   - At j = 0, closure kills Q: on the cone k ∧ Q = −(k·h·k) ∗k ≠ 0 for generic h (L3c; R-L3c). P is closed
     identically.
5. **No terms at k = 0** [A; C, ref R-Z, R-Z2, R-X, R5].
   - The cone part (X₊θ(k⁰) + X₋θ(−k⁰))δ(k²)P is exactly gauge-invariant (k²δ(k²) = 0 as a measure), closed and
     covariant. So a remainder supported at k = 0 would have to be all three by itself.
   - Such a remainder is a polynomial x-space kernel K(z). Every covariant polynomial map Sym² → Λ² is
     Σᵢ uⁱ(aᵢ P(z) + bᵢ Q(z)), with u = z². The counts by degree, 0 to 8, are 0, 0, 2, 0, 2, 0, 2, 0, 2 (R5, Weyl
     integration; only the harmonic piece H₂ of Sym^d maps Sym² into Λ²).
   - The gauge divergence of uⁿP + u^mQ is c_P(n+3)uⁿS_P + c_Q(m+3)u^mS_Q, with S_P and S_Q independent. So only
     n = m = −3 survives. Those are the light-cone kernels themselves (P(∂)(1/z²) = 8 z∧(hz)/u³, R-X), not polynomials.
   - So no k = 0 term exists.
6. **Collecting terms.** P = k ∧ (hk) = k ∧ v, since v = hk − ½k tr h. The combinations sgn(k⁰)δ(k²) and δ(k²) are
   the Fourier transforms of E and E₁, up to normalisation. ∎

**Consequences.**
- **(a) At most two directions.** F⁽¹⁾ ∈ span{X_E, X_H}. Each non-abelian Pati–Salam factor needs at least three
  directions: su(4) has 15, and su(2)_L and su(2)_R have 3 each. So none of them can get its field from a rule of this
  kind. Proposition 1 constrains only F⁽¹⁾: a non-linear rule can be non-abelian beyond first order, but that does not
  help H5, which concerns the linear field strength.
- **(b) No response to vacuum waves or static sources.**
  - On the cone the linearised Ricci tensor is (k⊗v + v⊗k)/2. A Ricci-flat h gives k ∧ v = 0, and k ∧ v = 0 leaves only
    Ricci ∝ k⊗k (L5; R3).
  - For static sources, which lie outside (P2)'s compactly supported domain, the x-space statement settles it. The
    time integral of E vanishes, and PV ∫ dt/(r² − t²) = 0, so E ∗ V = E₁ ∗ V = 0 for a static V [C, ref R-S].
- **(c) LN Theorem D's conclusion recovered.**
  - For continuous multipliers (polynomial ones are the local rules), a·k² = 0 forces a = 0, so F⁽¹⁾ = 0. This needs
    neither (R) nor class B, so local non-regular rules that are differentiable at η are covered too, which is H4's
    clause (a).
  - Mass-shell kernels δ(k² + m²) and every retarded kernel are excluded. A kernel supported on the cone in k is not
    causal, which answers BP l.446-447.
- **(d) The cocycle gap closed.** Non-frame-associated rules have the same F⁽¹⁾ (step 1), so BPR 2(b)'s gap closes
  without Whitehead's lemma.
- **(e) A length scale.** The multiplier is homogeneous of degree 0 in k, while a connection's field strength needs
  degree 2. So any rule with F⁽¹⁾ ≠ 0 carries a constant of dimension length⁻², and a scale-free rule satisfying
  (P1)–(P3) has F⁽¹⁾ = 0 [A, ref M2].

## 3. Proposition 2: a non-linear rule with the light-cone linearisation

**Domain** [A]. C: globally hyperbolic spacetimes that are isometric, outside a compact set K, to Minkowski space minus
a ball (small compactly supported perturbations of η are in C). The exterior is connected, and an isometry between
connected flat domains is the restriction of a Poincaré map, so the exterior's flat chart x^a is fixed by g up to
Poincaré [C, ref M2].

**Construction.**
- □_g x^a vanishes outside K, so it is compactly supported. Hence
  y^a_ret = x^a − G^g_ret(□_g x^a) and y^a_adv = x^a − G^g_adv(□_g x^a)
  are harmonic (□_g y = 0).
- They are the unique harmonic functions that equal x^a outside J⁺(K) (resp. J⁻(K)). Each agrees with x^a on a whole
  Cauchy surface in the past (resp. future) of K, which is what fixes it.
- Their difference is ζ^a = y^a_ret − y^a_adv = −E_g(□_g x^a), with E_g = G^g_ret − G^g_adv the causal propagator of
  □_g. The rule is the one-form A[g] = η_ab ζ^a dy^b_ret. As a connection, ω = d + X ℓ⁻² A for a fixed X ∈ 𝔤 and a
  length ℓ (§2(e); A has components of dimension length).

**Linearisation.** To first order, □_g x^a = −V^a (L4 at a sample point; R2 identically in all first derivatives).
So ζ⁽¹⁾ = (G_ret − G_adv) ∗ V = E ∗ V, and A⁽¹⁾_b = (E ∗ V)_b: the §2.1 kernel.

**Naturality.**
- For any diffeomorphism φ between members of C, y_ret ∘ φ is harmonic for φ*g and equals the exterior chart (moved by
  φ, up to Poincaré) before K. So y_ret[φ*g] = y_ret[g] ∘ φ up to Poincaré, likewise for y_adv.
- A is Poincaré-invariant (ζ → Λζ and y → Λy + c leave η_ab ζ^a dy^b unchanged). So A[φ*g] = φ*A[g].
- On C the rule uses only the metric and the time orientation [C, ref M2].

**Where it stops** [I].
- **Not universal.** The rule is defined only on C.
  - On asymptotically flat but radiating spacetimes the harmonic coordinates carry log r terms at null infinity, so
    the definition needs decay conditions.
  - It also needs an identification of the past and future frames, which radiation makes ambiguous (BMS
    supertranslations).
  - On cosmological spacetimes there is no exterior chart at all.
- **What it is.** ζ compares the coordinate frames that the far past and the far future induce through the harmonic
  condition. It is a radiative, asymptotic quantity, close in spirit to gravitational memory. It fits BP §4's "set at a
  boundary" pattern, not a local field.
- **Its class.** Whatever its class, the rule satisfies (P1)–(P3), obeys Proposition 1 and fails Q2 (§4). It is not
  the independent connection of BP's "H3, second way", since it is built from the metric.

**Q1's answer.** YES on a restricted domain: built from the metric alone on C, but not universal (post-run note N3). A
universal rule with this linearisation is neither exhibited nor excluded. That does not affect the door, because
Proposition 1 and Q2 hold for every rule.

## 4. Q2: the light-cone field is not a propagating gauge boson

The frozen conditions, each a necessary property of an observed Standard Model gauge boson:
- **C2 (own quanta): fails by definition** [ref S4].
  - A functional of the metric has no Cauchy data of its own, local or not. This would equally have failed for the
    local rules LN already excludes.
  - So under the frozen rule, C2 alone gives Q2 = NO.
  - The physical content: F⁽¹⁾ vanishes on free gravitons (§2(b)). On shell it is fixed by the matter stress tensor at
    null momenta (its part not of the form k⊗k). So it has no independent spin-one excitations: no real photons, gluon
    jets, or W and Z resonances.
  - It is also acausal: at a point it depends on the metric in its future (E and E₁ are not retarded).
- **C1 (static field): fails, for every rule** (§2(b)).
  - A static charge (an electron, or a quark pair at fixed separation) produces no field through it.
  - There is no Coulomb law, no colour-Coulomb term, and no Yukawa field of a massive Pati–Salam boson. Massive kernels
    are excluded anyway (§2(c)).
- **C3 (full algebra): fails for each non-abelian factor, for every rule.**
  - Proposition 1 allows at most two fixed directions. su(4), su(2)_L and su(2)_R need 15, 3 and 3. The measured colour
    factors (C_A = 3, C_F = 4/3) and the SU(2) structure of the W and Z couplings need all their generators.
  - For the u(1)_{B−L} entry, one direction can suffice, so C3 does not fail there. That direction is excluded by C1
    and C2, and for B−L, H5 is a premise of 𝒦 [ref S3].
- **Coupling matter to it does not help** [I; C, ref R6].
  - If matter couples through ω = d + X ℓ⁻² A[g], the projected current j_X sources the metric with a free-wave term,
    of the form E ∗ j_X, which is conserved because □(E ∗ j_X) = 0.
  - The field's own response to that source then contains E ∗ E (δ(k²)²), which is ill-defined, so the coupled theory
    is not well posed.
  - The strength is set by ℓ, not by Newton's constant.
- **Hybrids.** An independent connection with a light-cone add-on along X is the separated reading with a composite
  added (LN l.117), not this door.

Decision (frozen rule): it does not count. The sub-door reduces to H5: CLOSED (data), given 𝒦.

## 5. Checks

Run 2 (`h3_checks_run2_output.txt`): 8/8 PASS. L6 (`h3_checks_L6_run1_output.txt`, post-run, N2): 3/3 PASS. Run 1
passed L0–L3 identically before it was stopped in L4 (N1). The referee reproduced both logs byte for byte, and ran 32
independent checks of its own, all passing (`referee_checks/`).

| check | what | result |
|---|---|---|
| L0 | frozen prefix verifies | PASS |
| L1 | V shifts by □ξ under linearised diffeomorphisms (exact) | PASS |
| L2 | one-form ansatz: gauge variation c₃k²ξ modulo k; F depends on c₃ only (exact) | PASS |
| L3a | equivariant maps (h, k^d) → Λ²: dimensions 0, 0, 2, 0 for d = 0..3 (numerical SVD, not exact; smallest kept singular values 1.92, 1.64, 1.88, 1.58; the referee's R5 extends the count to degree 8 by Weyl integration) | PASS |
| L3b | P and Q independent; gauge shifts k²(k∧ξ) and k²ε(k,ξ) (exact) | PASS |
| L3c | k∧P = 0 identically; k∧Q ≠ 0 on a null k for generic h (k·h·k = 133; 3 nonzero components) | PASS |
| L4 | □_g x^a = −V^a to first order: exact at one sample point, random quadratic h, residuals 0, 0, 0, 0 (the referee's R2 proves it identically) | PASS |
| L5 | exact Ricci of η + e·½H(k·x)² at the origin = e(k⊗v + v⊗k)/2 for null k; Ricci-flat ⇒ k∧v = 0; generic ⇒ k∧v ≠ 0; k∧v = 0 ⇒ Ricci ∝ k⊗k. The static clause is stated in words only; the referee's R-S checks it | PASS |
| L6a (post-run) | null k: E(2)-equivariant maps 2, gauge-invariant 2, closed 1, spanned by P (exact). The script counts dimensions; the identification with span{P, Q} is the referee's R-L6a | PASS |
| L6b (post-run) | timelike and spacelike k: equivariant 2, gauge-invariant 0, closed 0 (exact) | PASS |

## 6. Scope and caveats

- **Proposition 1** assumes differentiability at η, a tempered kernel for F⁽¹⁾, and LN Theorem A's hypothesis on G.
  Rules that are not differentiable at the flat metric, and wild groups acting discontinuously, belong to H4, which
  stays UNTESTED. *3 Nov: H4 is graded CLOSED (data), given 𝒦 (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*
- **Linear order around Minkowski.** Everything here concerns the linear field strength around Minkowski, which is H5's
  premise as LN states it. Around FRW the linear statement fails for composites (LN l.213-215). Non-linear composites
  (field strength quadratic in curvature, LN §4) carry no vector waves.
- **Proposition 2** is rigorous on C. The asymptotically flat extension is a sketch [I].
- **Other doors.** Nothing here touches the separated reading (H3, second way), H11†, H12†, door 0, or the doors H4,
  H7, H10, H17.

## 7. Proposed record updates (applied 24 Oct)

- **BP door table**, row "H3, non-local rules" (l.792): UNTESTED → CLOSED (data), given 𝒦, citing this note. Update its
  verdict cell too.
- **BP §2.1** "third way":
  - add the two answers;
  - change "**Status: UNTESTED.**" (l.459) accordingly.
- **BP counts.** With the 20 Oct H8 split (32 rows), the counts become 16 / 8 / 4 / 4: closed 16 (theorem 5, data 4,
  tested 7), MODEL-BUILDING 8, OPEN-GENERIC 4, UNTESTED 4 (H4, H7, H10, H17). Update them in:
  - the counts paragraph (l.819-834);
  - §0 item 3's running count (l.87: "15, 8 + 4 and 5" → "16, 8 + 4 and 4");
  - §6's list of untested doors (l.1079).
- **BP §3.2** item 1: answered.
- **BP §3.2's list** "Closed only by an argument, an unrefereed lemma, or a premise" (l.866-870): add this door. Its
  closure goes through Proposition 1 [A], refereed only here, and through H5, a premise for SU(2)_R (via LR parity)
  and B−L.
- **BP §3.3** (closed by observation, l.874 on): add the row.
- **LN §4** scope list: a pointer at "nonlocal ... rules".
- **START_HERE**: one entry.

## 8. Referee

One pass (`working/referee.txt`), all 18 items accepted. The verdict: the mathematics is right and the door closes;
the note claimed more than it showed in three places.

| item | disposition |
|---|---|
| M1 k = 0 terms ignored, but consequences claimed for every rule | Accepted: §2 step 5 (the referee's three-step argument, with its checks R-Z, R-Z2, R-X and R5); (P2) now asks for a tempered kernel of F⁽¹⁾ |
| M2 Proposition 2's "extra structure" is fixed by the metric; the real limit is the domain | Accepted: Q1 regraded to "YES on a restricted domain (not universal)" (N3); the length scale added (§0, §2(e), §3) |
| M3 the "last door" sentence contradicts the scope | Accepted: §0 rewritten (all three H3 sub-doors closed or generic; H4 untested; other ontologies listed); the hypotheses qualified |
| S1 the induction behind step 4 | Accepted: §2 steps 3–4 |
| S2 "gravitational strength" unsupported | Accepted: §4 "Coupling matter to it" (E ∗ E ill-defined; the strength is set by ℓ) |
| S3 B−L and "given 𝒦" | Accepted: §0, §1, §4 C3 |
| S4 C2 is definitional; the "quanta" sentence | Accepted: §0, §4 C2 |
| S5 incomplete propagation list | Accepted: §7 |
| S6 do not file Proposition 2 under the independent-connection row | Accepted: §3 "Its class" |
| m1 X± complex | Accepted: §2 statement |
| m2 cite L6b for the pointwise statement | Accepted: §2 step 3 |
| m3 continuous multipliers; Theorem D's conclusion; H4(a); retarded and massive kernels | Accepted: §2(c) |
| m4 uniqueness wording | Accepted: §3 construction |
| m5 the static clause | Accepted: §2(b) (R-S); §5 L5 row |
| m6 non-abelian beyond first order | Accepted: §2(a) |
| m7 Theorem A tag | Accepted: §1 ([R + I]) |
| m8 script and table details | Accepted in §5. The scripts are unchanged, since they are cited as run. Their docstring errata: `h3_checks_L6.py` l.1 should point to N2, not N1, and `h3_checks.py` l.10 names the run-1 log by its old name |
| m9 log r terms; the "set at a boundary" pattern | Accepted: §3 "Where it stops" |
