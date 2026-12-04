# Research handoff: finite geometry, dynamical failures, and an independent reassessment

Prepared 21 September 2026. Non-canonical working summary for an agent that has not seen the conversation. Read this together with `FOLLOW_ON_PROMPT_2026-09-21_independent_audit.md`.

Workspace: `<repo>\workplans\spectral_route_2026-09\`.

## 1. The research question and present position

We are investigating whether the geometry of the space of Lorentzian metrics can explain the finite geometry underlying Pati–Salam and Standard Model particle representations, and eventually their dynamics.

There is a substantial **conditional mathematical reconstruction**: the metric-bundle tangent, an observer-dependent polarisation, Clifford representations, a finite algebra, and a framed-observer/pure-spinor construction reproduce important particle-algebra structures. There are explicit proofs and exact matrix certificates for many narrow statements. This is more than an analogy, but it is not a derivation of all the framework choices or of observed physics.

The main unresolved issue is dynamical. The most directly adopted spectral action does not select a stable vacuum with the desired symmetry. An independently enlarged effective field theory can be given a proved classical vacuum, but its extra interactions are inputs and tested parameter points fail important quantum or phenomenological checks. Correcting an earlier misunderstanding of the actual fluctuation space preserved a Higgs–Majorana interaction, but did not cure the vacuum. A recent, independently motivated minimal twisted extension also failed necessary tests under its specified action and approximation.

**There is no demonstrated fully viable parameter point, naturally stabilised desired vacuum, or completed dynamical/quantum theory.** We want a fresh audit of both the positive claims and the negative results, followed by a disciplined search for a natural physical mechanism. Do not assume our implementation, interpretation of the axioms, or choice of dynamical variables is beyond correction. Equally, do not treat a fitted stabilising interaction as a derivation.

No result has been promoted into the canonical programme. This handoff adds no new scientific calculation.

## 2. The geometric construction, with its inputs exposed

At a spacetime point, the metric-bundle fibre is the space of oriented Lorentzian metrics, locally `GL+(4)/SO_0(1,3)`. Its tangent is the ten-dimensional space `V = Sym^2(T*X)`. The undensitized DeWitt family is

```text
G_lambda(h,k) = tr(g^-1 h g^-1 k)
                + lambda tr(g^-1 h) tr(g^-1 k).
```

For `lambda < -1/4` its inertia is `(6,4)`. The observer construction singles out `lambda=-1/2` within its stated Euclideanisation requirements. An observer `n` provides a polarisation into six positive and four negative directions. In an adapted frame:

- Positive block: five spatial traceless shear modes and one lapse-like mode.
- Negative block: three time-space shift modes and the conformal mode.

The associated compact block symmetry has Pati–Salam Lie algebra `su(4)+su(2)_L+su(2)_R`. The Clifford module and chosen real structure support the finite real algebra

```text
A_F = M4(C) + H_L + H_R.
```

The adopted bimodule is the Chamseddine–Connes representation. A finite pure spinor/neutral Majorana line supplies the Standard Model stabiliser. A framed observer `(n,u)`, together with helicity and orientation/sector conventions, supplies a compatible complex structure and the associated pure-spinor line. This is a conditional kinematic identification; it does not explain why nature chooses a particular physical observer, axis, or vacuum.

The working charge dictionary gives `Y = T3R + (B-L)/2` and `Q = T3L + Y`. Charge normalisations in early notes were corrected later. Use the current manuscript and `core_exact_followup.py`, not the older observer-rotation formula in isolation. Distinguish stabilisers of a line, of a vector, and the unimodular gauge algebra; do not silently identify their dimensions or global group quotients.

The proved narrow core includes order-zero checks, specified first-order equalizers, Clifford/menu identities, an exact local-rigidity result modulo stated scalings, and the undensitized fibre-curvature formula. **Local rigidity is not global uniqueness.** Some compound stabiliser claims retain narrower numerical or conditional scope; the promotion memos classify them.

For the specified one-family menu, the symmetric channel is `Sym^2(16)=10+126`; the antisymmetric channel includes `120`. Multiple families can pair matrix symmetry with family symmetry. The one-family analysis does not exclude every additional multi-family channel.

The corrected classical fermionic prescription is the **unrestricted positive-Weyl Grassmann bilinear with independent particle/antiparticle coordinates**. Earlier claims that a reconstructed sesquilinear action was equivalently complete failed a statistics check. The selected prescription has nonzero kinetic, Dirac and Majorana terms under the stated conventions; this is not a proof of an interacting quantum theory or universal ghost freedom.

Explicit inputs still include:

- The almost-commutative framework, direct-sum algebra construction, fluctuation rules and unimodularity.
- The framed observer and its helicity/orientation conventions.
- The chosen Chamseddine–Connes seed form, including its allowed and excluded operator slots.
- Family multiplicity, Yukawa matrices, cutoff moments and renormalisation boundary data.
- The chosen Euclidean bosonic action, or separately the independent EFT action and its coefficients/scales.

The gauge connection has **not** been derived from the metric. The existing naturality and charged-graviton objections stand unless a new argument actually addresses their hypotheses. Neither a family count nor the Higgs mass is predicted by the existing work.

Core evidence: `SUMMARY_2026-09-18_core_and_shear_followup.md`, `RESULTS_2026-09-18_core_and_shear_followup.md`, `SUMMARY_2026-09-18_core_proofs_II.md`, `PROMOTION_MEMO_2026-09-18_core_proofs_II.md`, and the relevant manuscript sections. Examples of certificates are `core_exact_followup.py` (local-rigidity differential rank 15, kernel 5, exact minor 486; curvature checked on 1000 basis triples) and `core_blocks_II.py` / `core_actions_II.py` / `core_exterior_II.py` (algebra, menu, fermion-action and statistics checks). These are supporting certificates, not substitutes for reviewing the proofs.

## 3. The most important correction: three different scalar theories

Do not transfer spectra, minima or beta functions between these theories.

| Theory | Independent coordinates before gauge quotient | What is actually claimed |
|---|---|---|
| Enlarged independent-field EFT | 80 real: arbitrary complex bidoublet plus arbitrary complex symmetric 8x8 Majorana block | An explicitly chosen EFT with canonical scalar kinetic terms; not the exact fluctuation image of the special seed |
| Original quaternionic/Segre seed, actual correlated fluctuations | 20 real away from the singular vertex: quaternionic Higgs `phi` and complex 4x2 precursor `X` | Exact nonlinear perturbation image with a pulled-back, curved kinetic metric |
| Standard charge-preserving family seed, actual correlated fluctuations | Generically 40 real: `F` complex 2x2, `S_c` Hermitian 4x4, and `X` complex 4x2 | Generic count under explicit family-independence and nonzero-field hypotheses; rank drops on exceptional strata |

An earlier linear-span/projection calculation giving 80 dimensions remains valid as a span calculation. It did **not** establish 80 independent physical fields in the exact nonlinear image. Conversely an early rank-two first-order counterexample did **not** disprove the correlated composite image. These two mistakes must not be reintroduced.

### 3.1 The exact 20-coordinate image

In the particle/antiparticle basis,

```text
pi(m,qL,qR) = diag(I4 tensor diag(qL,qR), m tensor I4),
J = particle/antiparticle exchange followed by conjugation.
```

Use a normalized selfadjoint perturbation tensor over the **real** algebra:

```text
P = sum_i a_i tensor b_i^op,
sum_i a_i b_i = 1,
P = sum_i b_i^dagger tensor (a_i^dagger)^op.

D_P = sum_ij a_i hat(a_j) D hat(b_j) b_i,
hat(a) = J a J^-1.
```

The first and second fluctuation terms must come from the same tensor. Taking independent spans of them loses the correlation.

For the colour-universal quaternionic Dirac seed and neutral rank-one Majorana seed, the exact image is

```text
phi in H,
X in M_(4x2)(C),
H(X)_(Ia,Jb) = X_(Ja) X_(Ib).
```

`H` is a quadratic composite with crossed indices, not an arbitrary symmetric matrix. Reshuffling the colour indices gives `vec(X) vec(X)^T`, of rank at most one. Ordinary matrix rank is different: rank-two `X` can give rank-four `H`. Nonzero `X` and `-X` are the discrete duplication. The differential is injective away from `X=0`, where the parametrisation is singular.

Let `u=tr(phi^dagger phi)/2`, `Q=X^dagger X`, `z=tr Q`, `p2=tr Q^2`. With the fixed seed magnitudes absorbed into coordinates,

```text
Tr D^2 = 32u + 2z^2,
Tr D^4 = 32u^2 + 8u z^2 + 2p2^2,

K = (1/2) Tr(dD)^2
  = 8 tr(dphi^dagger dphi)
    + 2z tr(dX^dagger dX) + 2|tr(X^dagger dX)|^2,

V = c4 Tr D^4 - c2 Tr D^2,  c2,c4 > 0.
```

Gauge-covariant derivatives replace ordinary derivatives. `X` is not an elementary canonically normalised dimension-one field; in this parametrisation its mass dimension is one-half when `H` has dimension one. The metric is positive on this image for nonzero `X`, curved, and degenerates at the vertex. A singular metric is not a collection of ordinary massless particles.

The Higgs portal `8 c4 u z^2` **survives**. The earlier claim that the surviving Higgs necessarily loses its singlet interaction does not apply to this corrected branch.

The strict potential nevertheless fails. A sum-of-squares identity proves its global minimum has `X=0`, `u=c2/(2c4)`, leaving `SU(4) x SU(2)_diag`, rather than the desired Standard Model intermediate symmetry. At the proposed high-scale rank-one condensate, the unit trace-kinetic convention gives mass-squared multiplicities

```text
4 x (-7 c2/4),  6 x (-2 c2),  9 x 0 (gauge),  1 x (4 c2).
```

Evidence: `CORRELATED_FLUCTUATIONS_2026-09-21.md`; `correlated_exact.py` run 3, `correlated_vacuum.py` run 3, `correlated_quantum.py` run 4. The successful runs contain 65 named exact checks. The old 56-negative-direction result belonged to the unrestricted Majorana theory and must not be substituted here.

### 3.2 The general-family image and the robust obstruction

For fixed arbitrary family matrices `Yu,Yd,Ynu,Ye` and a nonzero symmetric right-Majorana family matrix `R`, with no additional seed slots,

```text
F in M2(C), S_c=S_c^dagger in M4(C), X in M_(4x2)(C),
Ftilde = epsilon conjugate(F) epsilon^-1,
epsilon = [[0,1],[-1,0]],

B = I4 tensor [F tensor Yu + Ftilde tensor Yd]
    + S_c tensor [F tensor (Ynu-Yu) + Ftilde tensor (Ye-Yd)],
Hcal = H(X) tensor R.
```

These coordinates are independently constructible by disjoint central tensor sectors. The generic count `8+16+16=40` requires the four family coefficient matrices to be linearly independent over `C`, and nonzero `F,X`. At `F=0`, `S_c` disappears from `B`; it is not a free propagating GUT adjoint at that background. Special equal-Yukawa degeneracies recover the 20-coordinate branch.

Put `K_B=B^dagger B`. The leading action is fixed by

```text
Tr D^2 = 4 tr K_B + 2 tr(Hcal^dagger Hcal),
Tr D^4 = 4 tr K_B^2 + 8 tr(K_B Hcal Hcal^dagger)
         + 2 tr[(Hcal^dagger Hcal)^2],
K = 2 tr(dB^dagger dB) + tr(dHcal^dagger dHcal).
```

An exactly Standard-Model-preserving high-scale background has `B=0` and the Majorana condensate on the right-neutrino line. Define

```text
a = tr(R^dagger R) > 0,
b = tr[(R^dagger R)^2] > 0,
X = r e_lepton e_0^T.
```

For any quark colour `i`, the allowed complex shape variation

```text
X -> r e_lepton e_0^T + epsilon e_i e_1^T
```

has

```text
V(epsilon) = 2 c4 b (r^4+|epsilon|^4)^2
             - 2 c2 a (r^2+|epsilon|^2)^2,
V''(0) = -8 c2 a r^2,
G_epsilon,epsilon = 4 a r^2,
m_shape^2 = -2 c2.
```

There are six real physical directions. They change both occupied colour and weak indices and are not gauge tangents. The radial stationary equation `r^4=c2 a/(2c4 b)` does not change their sign. The construction of this slice makes the result independent of all four Dirac Yukawa matrices.

This is a theorem in the stated seed/action class, not a failed finite scan. It does **not** exclude simultaneous electroweak breaking, additional left-Majorana or other seed slots, a different action, or a different quantum vacuum prescription. The full 40-coordinate quantum effective theory has not been completed.

Evidence: `VACUUM_PRIORITIES_2026-09-21.md`, `vacuum_general_seed.py` run 2. A complex three-family certificate uses `a=18,b=194`; the full Dirac traces are `46368` and `63195696`. These are algebraic controls, not fitted particle data.

## 4. Natural mechanisms already tested, and their exact limits

| Mechanism | Finding | Scope that must be retained |
|---|---|---|
| Restore ordinary general-family Yukawas | Does not remove six shape instabilities | Fixed standard charge-preserving seed, exact SM intermediate phase, leading positive trace action |
| Impose rank-one `X` alone | Does not give the desired joint vacuum; formal squared radial coordinate is negative | Tested quaternionic model; not a derived joint observer action |
| Universal dilaton/scale field | Negative fixed-dilaton shape direction remains | Positive rescalings of the existing coefficients plus a dilaton-only potential; no new non-universal shape interaction |
| Use the exact positive-cutoff spectral density | Still has the wrong rank-one shape preference | Flat continuum density, homogeneous pure-Majorana background, fixed nonnegative cutoff with convergent moments |
| Gauge quantum corrections | Generate missing invariant interactions | Divergence/log coefficient does not determine a finite stabilising coupling or a physical vacuum |
| Twist the unchanged faithful product representation | Nontrivial flip is incompatible with bounded twisted commutators | Does not forbid an enlarged representation |
| Algebra doubling with full twisted first order | Diagonal PS seed retains its first-order obstruction | Relaxed-first-order extensions are a different possibility |
| Minimal full-grading twist with the specified positive bosonic action | Fails kinetic and vacuum tests through the two-derivative a4 action | Detailed below; not every twisted action or non-selfadjoint phase |

### 4.1 Exact cutoff theorem and the missing interaction

For the untwisted pure-Majorana background, the flat spectral density involves

```text
F(s) = integral_s^infinity (v-s) f(v) dv,  F''=f >= 0.
```

Let `lambda_j` be the eigenvalues of `R^dagger R`. At fixed `z=x^2+y^2`, set `y^2=q` and `x^2=z-q`, where `x,y` are singular values of `X`. In cutoff units and after dropping a common positive density factor, the derivative at rank one is

```text
V'(0) = -4 z sum_j lambda_j integral_0^(lambda_j z^2) f(v) dv <= 0.
```

It is strictly negative for the usual cutoff positive near zero. This is stronger than adding a few heat-kernel terms and checking a polynomial. Curved backgrounds, renormalised determinants and different matter operators are outside the theorem.

A useful diagnostic target, not a derived interaction, is `Delta V = eta z^2 d`, with `d=det(X^dagger X)`. Then

```text
V(z,d)-V(z,0) = (eta-8 c4 b) z^2 d + 8 c4 b d^2.
```

Strictly positive shape curvature requires `eta>8 c4 b`; equality leaves a flat quadratic direction. This alone does not establish a viable Higgs sector or a natural hierarchy.

Evidence: `vacuum_twist_and_alternatives.py` run 2 and the proof in `VACUUM_PRIORITIES_2026-09-21.md`. That research round has 54 exact checks across its four final scripts; their passing certifies several negative physical conclusions.

### 4.2 What quantum work actually exists on the correlated space

The scalar target is curved; renormalisation needs its derivative operators, measure and counterterms. The 80-field EFT beta functions cannot simply be imported.

The corrected gauge determinant has been derived for the 20-coordinate special-seed model in its recorded normalisation, not for the full generic 40-coordinate theory. With `L_g=5g4^4+4g4^2 gR^2+2gR^4`, it gives

```text
Tr M_V^4 = 192 u^2 (gL^2+gR^2)^2
           + 64 u gR^4 (z^2-d)
           + 3 L_g z^4 - 8 L_g z^2 d
           + 16 (g4^2+gR^2)^2 d^2.
```

The tree potential is not closed under these corrections. In particular the `x^6 y^2` coefficient is `4L_g`, absent from the original pure-Majorana polynomial. This is evidence for new allowed counterterms, not evidence that their finite values stabilise the vacuum. The computed determinant at the unstable saddle has an imaginary part and is not a Higgs pole-mass calculation. A full constrained quantum vacuum with fixed boundary data remains open.

### 4.3 The latest test: a minimal grading twist

This was chosen for independent geometric motivation, not by fitting the missing coefficient. Double the algebra on the eigenspaces of `Gamma=gamma5 tensor gammaF`, flip the copies, retain the original fermion representation and seed, and relax first order. Adopt the explicitly assumed positive action

```text
S_B = Tr f(D_A^dagger D_A/Lambda^2).
```

It is invariant under `D_A -> rho(U) D_A U^dagger`; this motivates but does not uniquely determine it. On the selfadjoint slice it is the usual `Tr f(D_A^2/Lambda^2)`.

A constructive 14-term normalized twisted perturbation generates independent `X_+,X_-` with zero induced spacetime connection on the exhibited local section:

```text
D_A = -i gamma^mu partial_mu + diag_spin(A,B),
A = D_M(X_+), B = -D_M(X_-),
S_t=(A+B)/2, P_t=(A-B)/2.
```

The first-order differential term in `D_A^2` must be retained. The derived Laplace data are

```text
omega_mu = i gamma_mu S_t,
E = 3 S_t^2 - P_t^2 - gamma5{S_t,P_t}
    + i gamma^mu gamma5 partial_mu P_t.
```

Through a4, with positive coefficients normalised to the old potential,

```text
V = (c2/2) tr(A^2+B^2+4AB) + c4 tr(ABAB),
K = c4 tr[(partial P_t)^2-(partial S_t)^2].
```

At the aligned neutral condensate, six common shape directions have positive kinetic coefficients and six relative shape directions have negative ones. With `K=(1/2)G_ij partial xi_i partial xi_j`, the shape block is `G=8 c4 a r^2 diag(I6,-I6)`. All 528 complex pairings against the full 44-generator doubled unitary gauge algebra vanish. These are not gauge modes. This is a Euclidean two-derivative obstruction; a completed Lorentzian ghost theorem is not claimed.

For selfadjoint, Lorentz-invariant, exactly SM-preserving scalar backgrounds, the only neutral Majorana entry in each spin block is `nu_R nu_R`. With amplitudes `alpha R,-beta R`,

```text
V = c2 a(|alpha|^2+|beta|^2-4 Re(alpha beta*))
    +2 c4 b Re((alpha beta*)^2).
```

The only nonzero stationary branch is `alpha=beta`, `|alpha|^2=c2 a/(2c4 b)`. Its six common shape curvatures remain `-8 c2 a r^2`. The allowed relative-phase ray also has a negative quartic in the truncation; this does not imply the exact nonnegative spectral trace is unbounded.

Result: physical kinetic test FAIL; neutral-vacuum test FAIL; Higgs matching/quantum tests NOT REACHED. No further repair was silently appended.

Evidence: `TWISTED_EXTENSION_2026-09-21.md`, `RESULTS_2026-09-21_twisted_extension.md`, `twisted_extension.py` run 1 (26 checks), `twisted_extension_scope.py` run 2 (7 checks). Audit and hashes: `results/twisted_extension_manifest.json`. One scope-script assertion was repaired from structural symbolic equality to a zero-polynomial comparison; failed source/log/JSON are retained.

The literature needs careful reading: [the later critical survey](https://arxiv.org/html/2301.08346v2) corrects an older grand-symmetry claim because its reduced algebra was not twist-invariant. It retains a relaxed-first-order interpretation and explicitly notes uncertainty about the general twisted bosonic action. Do not import the older vacuum theorem without checking the corrected hypotheses.

## 5. What the separate EFT and Higgs studies achieved

The 80-field EFT demonstrates that a stable classical vacuum retaining a singlet interaction can be built. Positive invariant terms can select rank-one/decomposable Majorana structure and align a surviving Higgs doublet. A theorem establishes a single gauge orbit of global minima and a positive Hessian modulo gauge under stated inequalities. In the later portal model the exact count is 68 positive and 12 gauge-zero directions (`ps_portal_vacuum.py`).

This is useful model building, not an independently derived stabiliser. Its rank penalties, orientation interaction, scales and coupling values are extra inputs. The simple fitted flavour sector also leaves down quarks/charged leptons or other family Yukawas absent; it is not a realistic complete flavour solution.

The canonical spectral Higgs–singlet remedy was examined rather than dismissed on the basis of the old 171–178 GeV Higgs estimate. A Standard-Model-plus-singlet control reproduces Higgs mass accommodation. A simultaneous Higgs/neutrino proxy fit in the tested Majorana extension develops a negative matched quartic. These are declared one-loop/running or tree proxies, not precision pole predictions. See `CANONICAL_HIGGS_TABLES_2026-09-21.md` and the three `canonical_higgs_*` scripts/logs.

The later portal study derived a complete one-loop system **only in its specified CP/phase sector, with one family carrying nonzero Yukawas**. All three chiral families enter gauge running. There are 16 quartics and 25 coupled equations in that sector. It is not the unrestricted general-flavour action. See `PS_PORTAL_RESULTS_2026-09-21.md` and `results/ps_portal_beta_equations.md`.

Two decisive failures at the tested points:

- A fitted high-scale PS vacuum with a light radial singlet has a heavy-loop/tree radial mass-squared ratio `2.746981016e18` in the specified tadpole-subtracted Landau-gauge/MSbar calculation (`ps_portal_followup.py`, run 2). Keeping the state light requires an enormous cancellation in that prescription. This is a sensitivity diagnostic, not an all-schemes theorem or a computed pole mass.
- Finite gauge matching for the tested spectrum requires a formal Majorana Yukawa `fD=260.4303523` to hit the chosen neutrino target (`ps_portal_gauge_thresholds.py`). This is nonperturbative and inconsistent with the matching assumptions, not an accepted fit. Other spectra and protected family structures are not excluded.

Earlier low-scale neutrino textures evade one simple proportional-Dirac bound but lack the proposed exact full-model family protection. All 77 saved flavour candidates fail the corrected screens; eleven earlier apparent meson acceptances were withdrawn. This is a finite-set result, not a no-go for all flavour textures. Current `paper_reading_A/sec8_status.tex` records these limitations and points to the detailed flavour/matching notes.

**Do not transfer the `2.75e18` ratio, 80-field spectra or 16-quartic beta functions to the 20/40-coordinate nonlinear theory.** They describe a different action and field space.

## 6. Gravity, observer dynamics and the separate volume hypothesis

The fibre-curvature calculation gives Lorentz holonomy, with a flat conformal direction. Quadratic gravitational and chosen finite Krein trace forms have complementary signs on the two blocks. These are representation-level and gauge-fixed-form facts. They do not count physical graviton degrees of freedom, prove a ghost-free gravitational theory, or identify the Higgs literally with a propagating metric component. A coupled metric/observer/Higgs action has not been derived from these correspondences.

The Chamseddine–Connes–Mukhanov volume identity has been studied in the product construction. A Clifford-degree argument protects the volume-form coefficient from arbitrary finite matter insertions. **The stronger claim that freezing the weak sphere map eliminates every matter correction is false for general split Yukawas.** An admissible exact counterexample gives `(gamma^1-gamma^3)/18` (`core_matter_exact_counterexample.py`, run 4). The original colour-universal example remains a special case.

Identifying the colour sphere map with the normalised shear direction of an observer congruence is an additional hypothesis with an additional frame/transport prescription. Its main findings are:

- Homogeneous nonzero shear has rank at most one as a spacetime-to-sphere map and cannot carry the required four-volume Jacobian; shear-free FRW does not have a normalised shear direction.
- Local inhomogeneous kinematic solutions exist. A later analytic local solution of the full proposed constrained action exists on flat spacetime with zero multipliers.
- This flat branch leaves two observer functions freely specifiable; it does not force curvature or a dark-matter source. The local analytic existence theorem is not a physical-time well-posedness/stability theorem.
- The normalised map has no continuous zero-shear extension. Ordinary perturbation theory around an exactly isotropic observer is unavailable in the unmodified ansatz.
- General constraint stress can be anisotropic and can violate the NEC in examples; there is no proof all solutions violate it. No general dust interpretation or automatic cosmological-constant integration-constant theorem transfers from an independent sphere map to this composite map.
- No minimum volume for arbitrary subregions, singularity replacement or cosmological solution is established.

See `RESULTS_2026-09-18_quanta_on_the_metric.md`, `RESULTS_2026-09-18_core_and_shear_followup.md`, and its return summary. This branch is relevant to whether observer dynamics or constraints were omitted, but its equations cannot be used as an already proved vacuum-selection mechanism.

## 7. Productive places to challenge the construction

These are audit questions, not established errors or instructions to force a rescue:

1. **Axioms versus choices:** does the metric fibre really select the representation, real structure, direct sum, seed slots and physical projection used? Is a conditional reconstruction being described too strongly?
2. **Observer status:** is a framed observer a gauge choice, compensator, physical field, or external structure? Does varying it introduce constraints or couplings that were consistently included? Is selecting the neutrino sector hidden in a convention?
3. **Actual fluctuation space:** recheck the real tensor product, normalization, selfadjointness, second-order correlation, singular strata and gauge quotient. Are there allowed seed channels, especially with families, that were excluded without a physical reason?
4. **Action and fermions:** audit Grassmann signs, charge conjugation, doubling, Wick/Krein prescriptions and bosonic trace choices together. A Euclidean sign result must not be promoted into an unproved Lorentzian statement.
5. **Latest twist:** independently rederive the differential operator and heat-kernel terms, the existence of the scalar section, and the gauge-orthogonality test. Determine whether the tested selfadjoint sector is the correct physical sector; if proposing a different one, supply its action and reality/positivity justification.
6. **Vacuum hypotheses:** separate a theorem excluding an exact SM intermediate phase from exclusion of every possible staged or simultaneous symmetry-breaking history. Check whether other seed support or constraints genuinely evade its hypotheses.
7. **Quantum interpretation:** are spectral relations boundary conditions rather than RG-invariant identities? Can a fully specified, controlled quantum action generate a positive shape term without an arbitrary finite counterterm or a hidden large cancellation?
8. **Naturalness:** can a symmetry or independent principle protect small masses and hierarchy once heavy fields and thresholds are included? A successful tree-level fit is insufficient.

Any correction should identify the exact failed step, produce a counterexample or replacement proof, and state which downstream conclusions survive. Negative results deserve the same independent scrutiny as attractive positive claims.

## 8. Evidence map and reading order

All paths below are relative to the workspace at the top. Read current result notes before historical prompts, which contain superseded claims.

| Priority | File(s) | Purpose |
|---|---|---|
| 1 | This summary; `FOLLOW_ON_PROMPT_2026-09-21_independent_audit.md` | Scope, current distinctions and task |
| 2 | `CORRELATED_FLUCTUATIONS_2026-09-21.md` | Corrected special-seed image, kinetic metric, potential and quantum diagnostic |
| 3 | `VACUUM_PRIORITIES_2026-09-21.md` | General-family image, uniform instability, exact-cutoff theorem, limited alternatives |
| 4 | `TWISTED_EXTENSION_2026-09-21.md` | Most recent concrete extension, full differential calculation and failures |
| 5 | Corresponding `RESULTS_2026-09-21_*.md`, scripts and successful logs | Frozen criteria, actual evidence, repairs and limitations |
| 6 | `paper_reading_A/main.tex` and included sections; `finite_geometry_reading_A_draft.pdf` | Coherent working manuscript and input inventory |
| 7 | Core summaries and promotion memos listed in section 2 | Proof classifications, fermion/statistics corrections |
| 8 | `PS_PORTAL_RESULTS_2026-09-21.md`; `CANONICAL_HIGGS_TABLES_2026-09-21.md` | Separate EFT and canonical Higgs controls |
| 9 | Volume/shear notes listed in section 6 | Secondary gravitational hypothesis and its limits |

The last explicit manuscript integration was the correlated-fluctuation revision. The later general-family/vacuum-priority and full twisted-extension notes are supplements; do not assume their results are already in the PDF. Older statements can be correct within an older model and still inapplicable to the current geometric branch.

Useful reusable code:

- `correlated_model.py`: exact real algebra, quaternion basis, 4x2 matrix units, crossed composite, nine-term ordinary perturbation section, two-sided map, tensor checks and serialization.
- `dynamics_model_III.py`: finite Dirac embedding, particle/antiparticle exchange, finite grading and matrix utilities. Some older analysis modules run calculations on import; inspect before importing.
- `vacuum_general_seed.py`: constructive family image and trace certificates; copy/reuse its mathematics carefully rather than blindly executing on import.
- `twisted_extension.py`: explicit twisted section, universal noncommutative Clifford-word heat-kernel computation, full doubled gauge tangent check and neutral stationary analysis.
- `core_*`, `framed_observer.py`, `join_fibre.py`, and `qg_q3*`: upstream geometric evidence, with corrections in later notes.

Primary mathematical references already used include [ordinary perturbation semigroup](https://arxiv.org/abs/1304.7583), [spectral Pati–Salam composite fields](https://arxiv.org/html/1304.8050v4), [twisted fluctuations without first order](https://arxiv.org/html/2103.15643v1), [critical survey and correction](https://arxiv.org/html/2301.08346v2), and [heat-kernel coefficients, equations 4.27–4.28](https://arxiv.org/html/hep-th/0306138). Consult primary sources and their corrections directly; a citation is not evidence that its theorem applies to this model.

## 9. Workspace and reproducibility rules

Work only inside the stated non-canonical workplan. New scripts go in `scripts/`, complete printed output and intermediate data in `results/`, dated proof/status notes at the workplan top level.

Do not edit `canon/`, `gates/`, root `paper/` or the predictions ledger; do not open a numbered gate or promote results. Do not read `_archive/`, `archive/` or `tmp/`. The non-canonical `paper_reading_A/` is distinct from root `paper/`; manuscript revision is not the first deliverable of the next audit.

Before new scientific computation, write a frozen protocol with assumptions, expected outcomes, PASS/FAIL criteria and conditional stopping rules. Separate mathematical identity checks from physical viability checks and INFORMATIVE observations. End the frozen block with:

```text
(Results follow below; nothing above this line was edited after the run.)
```

Never edit above that marker after running. Freeze additional stages separately. Preserve failed/interrupted logs, intermediate data and source snapshots before repairs. Every numerical claim should name the script, successful run and printed quantity. A passing check that verifies a tachyon is a physical failure, not a physical pass.

Known working Windows runtime:

```powershell
Set-Location -LiteralPath '<repo>\workplans\spectral_route_2026-09\scripts' -ErrorAction Stop
$env:PYTHONIOENCODING='utf-8'
& '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' -u new_script.py > '..\results\new_script_run1_output.txt' 2>&1
```

Run in the foreground. The existing modules prepend the local `_deps` directory for SymPy/NumPy/SciPy. Check the actual runtime rather than relying on early handoff version numbers. Use exact algebra where feasible and independent checks appropriate to the claim; finite scans do not prove universal nonexistence.

Common traps: do not complexify the real algebra silently; use true rectangular matrix units for `X`; do not compare unexpanded symbolic expressions structurally; separate physical inequalities from symbolic stationary-equation solving; do not multiply a J-real operator by a phase as if reality were unchanged; keep charge, particle/antiparticle and kinetic normalisations explicit; do not claim a complete physical spectrum at a singular coordinate stratum.

The desired outcome is either a justified correction plus a demonstrably better theory, or a sharper, bounded explanation of why a proposed natural completion fails. Finding no viable mechanism is a legitimate result. The construction's mathematical value and its physical naturalness must be assessed separately.
