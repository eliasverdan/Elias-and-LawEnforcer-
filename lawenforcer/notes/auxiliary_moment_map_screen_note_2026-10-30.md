# A reversed-sign moment-map term from so(6,4)'s non-compact directions, carried by a non-propagating field: a screen (30 October 2026)

*Exploratory screen, not pre-registered, not refereed. Nothing here edits the record.*
- *The question: so(6,4)'s Killing form is positive on the 24 non-compact directions p and negative on the 21 compact
  directions k. Can a Killing-weighted |μ|² term, which carries the reversed (D5-favouring) sign on p, be carried by a
  non-propagating field (auxiliary, multiplier, BF/topological, kinetic-free), so that no ghost appears?*
- *Tags: [R] record (file, line), [L] literature, [A] short algebra, [C] computed here (`working/aux_check.py`,
  output `working/aux_check_output.txt`), [I] inference. Every statement concerns the constructions tested, never
  nature. Strict K2 throughout. No λ, window, contour or matter-window test is proposed.*
- *Abbreviations: CL = `../classicality_screen_2026-10-30/NOTE.md`; BP/SPEC = `../dynamics_blueprint_2026-10/NOTE.md`
  /`SPEC.md`; H9 = `../door_h9_redundancy_2026-10-15/NOTE.md`; CS = `../constraint_sector_2026-10-27/NOTE.md`;
  NC = `../necessary_conditions_2026-10-28/NOTE.md`; I5 = `../vacuum_bit_loop_2026-10/iterations/ITER_05.md`;
  MI = `../missing_ingredients_2026-09-22/SYNTHESIS.md`.*

## 0. Short answer

- **Grade: CLOSED** (for the constructions tested) [C + A]. The decisive fact is representation-theoretic, not about
  ghosts: **the non-compact generators of so(6,4) map the carrier C⁸ = (4,2,1) into the other half-spinor (4̄,1,2).**
  Hence μ_p ≡ 0 identically on C⁸ and on Sym²(C⁸) [C: max |P₈ X_p P₈| = 0, max |μ_p| = 0 on 200 random Sym²
  states]. The reversed-sign piece −|μ_p|² is zero on the whole carrier, cone included, whatever field carries it.
- **What survives elimination on the carrier** is the compact part only, +|μ_k|²/2 g² with the ordinary D-term sign
  [A]. That is Kempf–Ness: it prefers the polystable (entangled) orbit, i.e. anti-D5 (NC l.53, N5; CL l.28) [R].
- **Bounded below?** On the carrier yes (it is +|μ_k|² ≥ 0). Off the carrier, on the full 16, the Killing-signed
  form reaches −0.75 on unit vectors [C]: a pure −|φ|⁴ direction, unbounded below unless another quartic is
  declared. So extending the carrier to reach μ_p ≠ 0 trades the sign problem for a stability problem.
- **Ghosts.** An auxiliary or multiplier is indeed ghost-free (no kinetic term, no states) [A]; but making the p
  directions non-propagating is H9 §5(b)/(c) (deletion of the block), already filed (H9 l.193–199; CS l.84) [R], and
  it has nothing to delete on the carrier here because μ_p vanishes there. It is not a way round Trap 1; Trap 1 is
  simply never reached.
- **R5:** no input removed; the D5 sign would still need the declared adjoint exchange (CL 5a, l.150–155) [R].
- **Cheap test worth proposing: none.** The one computation that could have been decisive (does the reversed-sign
  p-part act on the carrier at all?) is done (§2) and the answer is no.

## 1. Record check

| Item | What the record says | Bearing here |
|---|---|---|
| ITER_05 C5 | "Compact SO(10) can select D5; the (6,4) signature forbids it" (I5 l.331); θ-odd components (6,2,2), (10,2,2) are ghosts with SO(6,4)-invariant kinetic terms (I5 l.327–329) | the ghost argument is for propagating multiplets; here the field is auxiliary, so the question is new in form [R] |
| NG-G3 / Trap 1 | Killing form negative definite on k (21), positive on the 24 coset directions; on spinors only k acts anti-Hermitian (BP l.536–537); theorem for finite multiplets (SPEC l.376–379) | p acts Hermitian on the 16, consistent with [C] check (1) [R] |
| H9 door | CLOSED by theorem (CS l.60); §5(b) auxiliary A_ρ "the block is deleted"; §5(c) multiplier removes the block's dynamics and its breaking (H9 l.195–199) | an auxiliary on p is §5(b)/(c) [R] |
| Constraint sector | gauging V₋ translations with auxiliary vectors = H9 §5(b), "i.e. deletion" (CS l.84) | same [R] |
| N5 | "D-terms and moment maps prefer the polystable (entangled) orbit (Kempf–Ness)" (NC l.53) | the surviving compact part [R] |
| N6 | history cannot rescue a saddle (NC l.54) | applies to any non-energetic reading [R] |
| D-term in the record | supertrace D-term prefers spread, η/α = −3.2 (MI l.233; BP l.686, l.1259) | same sign as here [R] |
| Schur wall | positive single-trace functionals are Schur-convex, SM needs a gauge ghost below 2m_R (MI l.20, l.86) | an auxiliary is not a propagating gauge ghost, so it cannot be the wall's escape [I] |
| CL 5a | max |μ_G|² is the unique D5 selector; as energy it is −c|μ_G|², the declared ferromagnetic exchange (CL l.142–155) | the target sign [R] |

Grep for "auxiliary", "Lagrange multiplier", "non-propagating", "BF", "D-term" over the listed notes finds no prior
test of a *p-valued* auxiliary D-term on the carrier [R: grep, 30 Oct]. H9's auxiliary is a gauge vector, not a
D-term auxiliary; the question is therefore not literally closed by the record, which is why §2 computes.

## 2. Eliminating an auxiliary with an indefinite metric [A + C]

**Algebra.** Take auxiliary fields D^a, a running over so(6,4), with the Killing metric η_ab (sign convention: η > 0
on k after the overall sign is fixed so that the compact part is the ordinary D-term), and

  L_aux = ½ η_ab D^a D^b − g D^a μ_a(φ),   μ_a(φ) = φ† T_a φ (Hermitian T_a).

The field equation is algebraic, D^a = g η^{ab} μ_b, and substituting gives

  V = −L_aux|_{D} = (g²/2) μ_a η^{ab} μ_b = (g²/2) ( |μ_k|² − |μ_p|² ).

So the compact part has the ordinary (Kempf–Ness) sign and the non-compact part the reversed sign, as the idea
proposed [A]. The overall sign is a convention; the *relative* sign between k and p is fixed by the Killing form.

**Remark on the path integral.** For the p components the Gaussian in D has the wrong sign; it must be defined by a
contour rotation D_p → iD_p. Tree-level elimination is unaffected (the stationary point is the same, V as above), so
nothing below depends on this [A]. No contour test is proposed (strict rules).

**The carrier.** In Cl(10), with Σ_ij = ¼[γ_i, γ_j], k = {Σ_ij : i,j both in 1..6 or both in 7..10} (anti-Hermitian)
and p = {iΣ_ij : i ≤ 6 < j} (Hermitian). On one chirality, 16 = (4,2,1) ⊕ (4̄,1,2) under Spin(6)×Spin(4), with C⁸ =
(4,2,1) the +1 eigenspace of γ₇γ₈γ₉γ₁₀ [C]. Each p generator contains exactly one γ_j with j ∈ 7..10, which
anticommutes with γ₇γ₈γ₉γ₁₀, so it flips the Spin(4) chirality [A]. Therefore

  P₈ X_p P₈ = 0  for all 24 X_p,

and for any state supported on C⁸ (vector) or on Sym²(C⁸) (acting as X H + H Xᵀ), ⟨·|X_p|·⟩ = 0 [A].

**Numerics** (`working/aux_check.py`) [C]:

| check | result |
|---|---|
| dim k, dim p; k anti-Hermitian, p Hermitian | 21, 24; True, True |
| max over X_p of |P₈† X_p P₈| | 0.0 |
| k preserves C⁸ (max |P₈† X_k Q₈|) | 0.0 |
| max |μ_p| over 200 random unit states in Sym²(C⁸) | 0 |
| Killing-signed V on a C⁸ vector (k-part only) | +1.25 |
| min of Killing-signed V over unit vectors of the full 16 | −0.75 |

## 3. Does the reversed sign survive as a D5 preference? [C + A + R]

- **On the carrier, no.** μ_p = 0 on all of Sym²(C⁸) = (10,1,3) ⊕ (6,1,1), D5, E, the sextet highest weight and the
  cone alike [C]. The eliminated potential restricted to the carrier is (g²/2)|μ_k|², with μ_k the su(4)⊕su(2)
  moment map (the su(2)_R factor acts trivially on (4,2,1)). That is the ordinary D-term: the classicality screen's
  numbers apply with the sign reversed, i.e. it is *minimised* by the polystable states (global min ≈ 0) and
  *maximised* at D5 (CL working output: D5 |μ|² = 1.7–6.5 vs E 0.5 across weights) [R + C]. So the auxiliary
  construction favours the entangled rival, exactly N5 [R].
- **Rival orbits.** E and the (6,1,1) highest weight have smaller |μ_k|² than D5 for every positive weight tested
  in CL; with +|μ_k|² they are energetically preferred to D5 [R].
- **Choosing the opposite overall sign** (making k reversed instead) is the ghost/negative-norm assignment for the
  compact gauge sector, or equivalently just declaring −c|μ_k|²; that is CL 5a's declared ferromagnetic exchange,
  MODEL-BUILDING there, and needs no auxiliary [R + I].

## 4. Bounded below? [C + A]

- On the carrier: V = (g²/2)|μ_k|² ≥ 0, bounded below [A].
- On the full 16 (or any carrier where p acts diagonally), the Killing-signed form is indefinite: −0.75 at its
  minimum over unit vectors [C], so V contains a −|φ|⁴ direction along mixed (4,2,1) ⊕ (4̄,1,2) states. Without a
  further declared positive quartic it is unbounded below [A]. Such a quartic is an extra input (R5) [I].
- Hence the only way to make μ_p act (enlarge the carrier into the other half-spinor) leaves strict-K2's carrier and
  brings an instability, not a D5 preference. Whether it would prefer D5 there is moot: D5 lives in C⁸ where
  μ_p = 0, so D5's energy is unchanged by the p-term, while mixed states are lowered [A].

## 5. Unitarity and the record [A + R + I]

- **Unitarity.** An auxiliary D^a, a multiplier, or a BF pair has no propagating states, so no negative-norm states
  arise at tree level [A]. A BF-type field B ∧ F_p needs a p-valued connection; making it flat/topological removes
  its local degrees of freedom (the H9 §5(b) "block deleted" outcome, H9 l.195) [R]. A kinetic-free field is the
  auxiliary case [A].
- **H9's theorem.** Not evaded and not contradicted: the H9 door concerns deleting matter's V₋ with a GR-type
  constraint (CS l.60). Here nothing is deleted; the auxiliary only induces a potential. But the structural reading
  is the same as H9 §5(c): a constraint/multiplier that breaks so(6,4) to k, which "Pati–Salam loops regenerate
  independent terms" for (H9 l.199–201) [R]. Since the p-term vanishes on the carrier, the regenerated k-invariant
  quartics are all that remain [I].
- **Constraint-sector closure.** Same deletion as CS l.84 when the auxiliary is a vector; as a scalar D-term
  auxiliary it is new in form but empty on the carrier [I].
- **Trap 1 / NG-G3.** Trap 1 needs a propagating p-multiplet; none here. The evasion is real but idle, because
  the obstruction to a D5 preference was never the ghost: on C⁸ the bundle's own signature does not reach the
  carrier's moment map at all [A].
- **Schur wall.** The wall's escape requires a *propagating* gauge ghost below 2m_R (MI l.20, l.86); an auxiliary
  supplies no pole, so it is not that escape [I].

## 6. Rules and grade

| rule | verdict |
|---|---|
| R1 (Trap 1) | not triggered (non-propagating) [A] |
| R2 (fermion-induced Schur walls) | not triggered; the term is bosonic [I] |
| R3 | not engaged [I] |
| R4 (SM calibration) | fails: on the carrier it prefers the entangled orbit (§3) [C + R] |
| R5 (input count) | no input removed; the D5 sign still needs the declared exchange (CL 5a) or an extra quartic (§4); predicts nothing generic PS does not [I] |
| R6 | not engaged [I] |
| strict K2 | respected; no supercharges are used, the "D-term" is an auxiliary only [A] |
| N6 | not relevant to the energetic reading; as a selector it would be circular (CL l.147–149) [R] |

**Grade: CLOSED** (for the constructions tested). Decisive reason: so(6,4)'s non-compact generators are
off-diagonal between the two half-spinors, so the reversed-sign Killing-weighted moment map vanishes identically on
the strict-K2 carrier Sym²(C⁸) [C + A]; what remains after eliminating any non-propagating carrier is the ordinary
compact D-term, which prefers the rival (N5) [R]. Extending the carrier to make μ_p act leaves strict K2 and gives an
unbounded −|φ|⁴ direction [C].

**Cheap test:** none proposed.

## 7. Scope and caveats

- The check uses the record's identification C⁸ = (4,2,1) ⊂ 16 of Spin(6,4). If a different embedding put C⁸
  across both half-spinors, the conclusion of §3 would change; no such embedding is in the record [I].
- Only tree-level elimination is analysed; loop effects of the wrong-sign Gaussian are not [A].
- Scripts: `working/aux_check.py` (runs in ~2 s, python 3.11, numpy/scipy), output `working/aux_check_output.txt`.
