# RESEARCH PROMPT — the modular/gauge-covariance obstruction on the noncompact fibre

**For a fresh session, 2026-07-14+. Project root: `<toe>`,
working dir `v94/`. Next free script number: 238** (check `v94/scripts/` first — two
sessions have collided twice today; 22x/234/235/236 = (7,7) session, 221/230–233/237 =
topology session).

## 0. Standing context and norms

You are continuing a long-running research programme (metric-bundle Standard Model
derivation; monolith `v94/sm_from_lorentzian_metrics_standalone_clean.tex`, ~394 pp,
builds with `pdflatex` ×2, currently 0 errors / 0 undefined refs). Working norms:
rigorous theorem-proof style with numbered verification scripts (exact
rationals/Fractions wherever possible, house `check()`/PASS-count pattern — imitate any
recent script in `v94/scripts/23*.py`); honest gap acknowledgment is a first-class
output; corrections are first-class results; ground truth = scripts, then
`v94/CURRENT_STATE_LEDGER.md`, then the monolith prose (in that order). Do not edit the
monolith without a timestamped `.bak_*` backup and a clean ×2 rebuild. Write a proof
note/report `.md` per result and add a dated entry at the TOP of
`CURRENT_STATE_LEDGER.md`.

**Read first, in this order:**
1. `CURRENT_STATE_LEDGER.md` — top ~15 entries (all of 2026-07-14).
2. `SEVEN_SEVEN_MODULAR_WEIGHT_COMPATIBILITY_v94.md` (sc.236 — THE obstruction).
3. `SEVEN_SEVEN_NONLINEAR_WEYL_SUBSECTOR_v94.md` (sc.235),
   `SEVEN_SEVEN_ACTUAL_KERNEL_RELATIVE_IDEAL_v94.md` (sc.234 — the (7,7) one),
   `SEVEN_SEVEN_KNAPP_STEIN_AFFILIATION_OBSTRUCTION_v94.md` (sc.229),
   `SEVEN_SEVEN_M_CHARACTER_TRANSITION_GRAPH_v94.md` (sc.228),
   plus the sc.224–227 notes (Plancherel obstruction, semifinite promotion, spinor
   K-type lift, physical spinor moments).
4. For the sibling arc that this may weld to:
   `TOPOLOGICAL_SELECTION_ORIENTATION_DEANCHOR_v94.md` (sc.233) and
   `TOPOLOGICAL_SELECTION_QUOTIENT_HESSIAN_v94.md` (sc.237), and the monolith remarks
   `rem:orientation-status`, `rem:internal-selection-arc`.
5. Scripts `226_spinor_ktype_plancherel_lift.py` and `227_physical_spinor_moments.py`
   for the EXACT four-channel density formulas (three-coth/three-tanh structures).

## 1. The obstruction, precisely (sc.224 → 236)

Setting: the absolute (7,7) spectral action's fibre sector lives on the noncompact
symmetric space F₀ = SL(4,ℝ)/SO(4) (rank 3; Plancherel parameter λ ∈ 𝔞* ≅ ℝ³; |λ|⁹-type
growth). The spinor lift produces FOUR physical channels (the four odd M-characters),
each with its own Plancherel density ρ_a(λ) (explicit coth/tanh products; sc.226/227:
moments f₅ = 2.13955(8), f₆ = 2.7729915(20), f₇ = 9.5457351(30), convergence iff
k > 9/2). The chain of results:

- **sc.224:** ordinary compact resolvent fails (continuous fibre spectrum); the
  committed sc.213–223 results survive on an *additionally imposed*
  compact-quotient/compact-resolvent branch; the unquotiented geometry needs a
  semifinite (Breuer–Fredholm) framework.
- **sc.225/226:** the semifinite Plancherel trace exists for the scalar-spherical and
  spinor-lifted vacuum (τ-compact resolvent, Re z > 7 thresholds preserved).
- **sc.228:** the transition algebra of the four channels is formally M₄(ℂ), BUT the
  four ρ_a are pointwise unequal ⟹ the trace does not extend to naive matrix units.
  Trace-compatible candidate: the crossed product N_grp = (⊕₄ channels) ⋊ H,
  H = (ℤ₂)² acting by the three Weyl double-transpositions (K₄ perfect matchings),
  since ρ_{w(a)}(wλ) = ρ_a(λ).
- **sc.229:** only normalized Weyl intertwiners are affiliated with N_grp. The
  committed Dirac terms (a),(c),(d) of `eq:Dirac-5terms` (channel-changing, local) are
  NOT; enlarging the algebra to contain them collapses it to type-I∞ with only the
  ordinary trace (infinite on vacuum heat). No absolute common-trace enlargement.
- **sc.234 (7,7):** the actual committed coefficients are fibre-constant multipliers
  B(x)δ(λ−λ′) — never ordinarily compact — so the ordinary *relative* route fails too.
  Positive residue: for channel-diagonal/normalized-Weyl terms,
  R_s − R₀ ∈ L^p(τ) for p > 3 (9D fibre) and p > 13/3 (full 13D); first trace-class
  resolvent-power differences m = 5 and m = 7 (m = 4, 6 logarithmic).
- **sc.235:** truncation to the good (Weyl/diagonal) subsector is algebraically
  consistent but physically fatal: the local trace-compatible intersection removes the
  so(4) gauge factor; generic fermion/Shiab/Yukawa sources regenerate forbidden terms;
  only the source-free A = 0 vacuum survives.
- **sc.236 (the wall):** the canonical n.f.s. weight Φ_h(T) = Tr(h^{1/2}Th^{1/2}),
  h = diag(ρ₁..ρ₄), exists and reproduces the L^p thresholds. Its modular flow is
  σ_t(E_ab) = (ρ_a/ρ_b)^{it}E_ab. Diagonal + normalized-Weyl operators centralize it;
  the local transitions do NOT ([h, E_ab] ≠ 0 a.e.). At a Weyl wall u = λ₁−λ₂ → 0 an
  incident/nonincident pair has ρ_a/ρ_b ~ C|u|⁻² (coth-side → 1/π, tanh-side ~ πu²/4),
  so σ_{−i}(E_ab) and the raw weighted amplitude (ρ_a/ρ_b)^{1/2} ~ |u|⁻¹ are unbounded:
  transitions are not analytic elements of the Tomita algebra. Consequently
  δ_K Φ_h(X) = Tr([h,K]X) ≠ 0 generically: **the weighted Yang–Mills action is not
  invariant under the existing local gauge law, and ordinary BRST descent does not
  close.** The modular charge δ_ab = log ρ_a − log ρ_b satisfies the exact cocycle
  identity δ_ab + δ_bc = δ_ac. Verdict as recorded: a modular rescue needs twisted
  gauge transformations/currents/anomaly descent ("a new theory"); otherwise the
  compact-quotient/discrete-spectrum branch is the surviving route.

## 2. What we think this is related to (hypotheses to test)

**(A) Type-III/Tomita–Takesaki structure entering the programme for the first time.**
Unequal channel densities ⟺ the physical functional is a *weight*, not a trace, with
non-trivial modular flow. δ_K Φ_h = Tr([h,K]X) is precisely "gauge transformations do
not preserve the weight" — the textbook setting for Connes' Radon–Nikodym cocycle
[DΦ∘α : DΦ]_t and for Takesaki-duality crossed products. Note the structural rhyme with
the recent quantum-gravity crossed-product literature (Witten; Chandrasekaran–Longo–
Penington–Witten: type III observable algebras ⋊ modular flow → type II with an honest
trace and finite entropies). sc.228's N_grp = channels ⋊ (ℤ₂)² is already half of this
move; the missing half is crossing with the *modular* ℝ-flow.

**(B) The orientation/causal-measure question (the sibling arc's one open item).**
sc.233/237 established the statistics orientation (fermion +, gauge −) of the committed
one-loop functional is stability-selected — with the microscopic origin left open
("which power of the fermionic modulus enters the physical measure"). KMS/modular
theory is exactly the mathematics of such sign/weight choices: Φ_h(AB) = Φ_h(Bσ_{−i}A)
is a graded-cyclicity relation. Plausible unification: **the committed orientation is
the KMS boundary condition of the physical weight**; the modular obstruction and the
orientation question are two faces of one object. If so, one framework closes both.

**(C) The selector reading (the programme's signature move).** If the twisted-dynamics
branch is genuinely a different theory, then *within the committed five-term dynamics*
the chain 224→236 is a theorem: **gauge-covariant quantizability forces the
compact-quotient/discrete-spectrum branch.** That converts sc.224's "additionally
imposed" into a *derived selector* — the same logical shape as the topology arc
(definability ⟹ selection, sc.221/230–232) — and welds the two tracks: gauge-covariant
quantizability ⟹ compactness ⟹ (topology arc) the SU(3)/E₆/Z₃/T*/SM fixed point.
This is the guaranteed-value fallback deliverable if all rescues fail.

**(D) Wall-measure cancellation (check before anything else — cheap).** The scary
|u|⁻² lives in a RATIO. Physical pairings carry the measure: schematically an
amplitude out of channel b carries ρ_b, and ρ_b·|ρ_a/ρ_b| = ρ_a ~ O(1) at the wall
(coth side), while ρ_b^{1/2}·(ρ_a/ρ_b)^{1/2} = (ρ_aρ_b)^{1/2} ~ |u| → 0. I.e. the
divergence may be an artifact of the unweighted matrix-unit presentation, with all
*measure-weighted* bilinear quantities finite (tanh-side zeros suppress walls). If the
gauge-variation integrand Tr([h,K]X) is likewise wall-finite when written with the
correct physical density weights, the "unboundedness" half of sc.236 may soften to a
quadratic-form statement, leaving only the (cohomologically trivial?) cocycle.

**(E) The cocycle is EXACT — counterterm/anomaly-descent test.** δ_ab = δ_a − δ_b with
δ_a = log ρ_a: a coboundary in channel space. Formally, a "chemical-potential"
counterterm generated by log h could cancel the gauge variation (Wess–Zumino pattern).
The known objection is wall divergence and λ-dependence of log ρ_a — but combined with
(D) and with the m = 5/m = 7 smoothing (higher regularized determinants det₅/det₇ for
L^p ideals — Carleman–Hilbert theory; gauge variations of det_p differ from det by
LOCAL polynomial counterterms), the modular anomaly may be cancellable *within the
committed theory*, i.e. "new theory" may be too pessimistic.

**(F) The twist may already be present in the committed structure.** The candidate
twisted commutator [K,X]_σ = KX − Xσ_{−i}(K) is Connes-cocycle-shaped. The committed
theory already carries: the sesquilinear Krein pairing (reading (i),
`rem:fermionic-pairing-convention`), the GHP rotation with FORCED phases (sc.206), the
J-structure, and the causal-determinant modulus theorem. Test whether the Krein/GHP
data implements precisely the required modular twist on the four-channel algebra — if
yes, the "new modular gauge theory" is the committed theory correctly read, not a
replacement.

## 3. Work plan (prioritized; each with success/failure criteria)

**Task 1 (cheap, do first) — wall-finiteness audit of the weighted objects.**
Using the exact sc.226/227 densities: compute, near a wall u → 0, the behavior of
(i) the physically-weighted transition kernel (ρ_a ρ_b)^{1/2}·(coefficient), (ii) the
gauge-variation integrand [h,K]X under the trace with its measure, (iii) the m = 5
resolvent-power differences' wall contributions. Exact leading-order expansions
(coth/tanh series), then numeric confirmation. SUCCESS: all measure-weighted bilinears
finite ⟹ sc.236's unboundedness is presentation-dependent; reframe the obstruction as
cocycle-only. FAILURE: genuine divergence in a physical pairing ⟹ hypothesis (D) dead,
record exactly which object diverges.

**Task 2 — the counterterm/descent computation (E).** Construct Γ_ct generated by
log h; compute δ_K(Γ + Γ_ct) on the committed channels (a),(c),(d) explicitly (model
level: the 4-channel algebra over 𝔞* with the exact densities). Check whether the
residual variation is (i) zero, (ii) a wall-supported distribution (then combine with
Task 1), or (iii) a genuine nontrivial class. Use det₅/det₇ regularized determinants
where trace-class fails; their gauge anomalies are local polynomials — compute them.
SUCCESS: residual = 0 or removable ⟹ the modular anomaly cancels within the committed
theory; the ordinary BRST closes after a computable modular counterterm. This would be
the headline result.

**Task 3 — the Takesaki crossed product (A).** Build N̂ = N ⋊_σ ℝ on the four-channel
model (group-measure-space construction over 𝔞* × ℝ with the (ρ_a/ρ_b)^{it} action);
exhibit the dual trace τ̂; test (i) affiliation of the committed transitions, (ii)
whether τ̂'s gauge variation vanishes (trace property restores cyclicity), (iii) what
the physical interpretation of the dual parameter is (compare the QG crossed-product
pattern; also compare the programme's own thermal-time-flavored structures if any).
SUCCESS: transitions affiliated + gauge-invariant dual trace ⟹ the "new covariant
averaging calculus" of sc.235 exists canonically. Then confront sc.236's "new theory"
verdict: is the ⋊ℝ dynamics equivalent to the committed one on the centralizer?

**Task 4 — twisted-BRST closure and the Krein connection (F).** Define the twisted
variation with [K,X]_σ; check nilpotency/closure on the five channels using the sc.206
phase table and the sesquilinear pairing; test whether σ_{−i}-twisting is implemented
by the committed J/GHP data (e.g. does JXJ⁻¹ relate to σ_{−i/2}-type conjugation on
the four-channel algebra — a Tomita-like relation the (7,7) Krein structure might
literally satisfy). SUCCESS: the twist is the committed structure ⟹ merge with Task 2.

**Task 5 — KMS ⟹ orientation (B).** On the compact-branch analogue (where everything
is finite): impose the KMS/cyclicity condition of the physical weight on the one-loop
functional and derive the relative statistics sign of the fermionic vs gauge towers.
Compare with the (S)-selected committed orientation (sc.233: windows 2/11 vs 1/11,
derived r = 25/106; sc.237: physical-level discriminator). SUCCESS: KMS reproduces the
committed orientation ⟹ the microscopic origin item in `rem:orientation-status`(a)
closes, unified with the modular story.

**Task 6 (fallback, always deliverable) — the selector theorem (C).** If Tasks 1–4
fail or only partially succeed: formalize "the committed five-term dynamics admits a
gauge-covariant quantization only on the compact-quotient/discrete-spectrum branch" as
a theorem with the 224–236 chain as proof; propagate: upgrade sc.224's "additionally
imposed" language, add the weld to `rem:internal-selection-arc` (gauge-covariant
quantizability ⟹ compactness ⟹ the SM fixed point), and record the CC-magnitude
corollary (the absolute cosmological term stays unnormalized on the noncompact branch
— reinforcing the σ-boundary-datum verdict; note: if Task 3's dual trace ever
normalizes the identity, the CC question would reopen THERE — flag, don't pursue).

## 4. Guardrails

- Walls that stand regardless: sc.155/118 (I3 geometrisation face), CC no-go chain
  (sc.181/185/187 as corrected by sc.234-(7,7)), the committed V_CW magnitude
  (`rem:vcw-exact-status` Layer-B item). Do not relitigate.
- sc.227 retracted the scalar phenomenology — use the FOUR-CHANNEL spinor densities
  only; the 29.6% shift is already recorded.
- Everything at model level first (the 4-channel algebra over 𝔞*), exactly where
  possible; operator-level promotion caveats in the sc.216–223 style.
- The two-session numbering collisions today (220, 234): CHECK `scripts/` before
  claiming a number; announce your block in the ledger entry.
- Monolith edits: backup + pdflatex ×2 + 0-errors/0-undef check, and keep new remarks
  in the house bracket/remark idiom. The four accumulated erratum flags of
  `TOPOLOGICAL_SELECTION_ORIENTATION_DEANCHOR_v94.md` §5 are already propagated.
- Report naming: `SEVEN_SEVEN_MODULAR_*.md` for (7,7)-side results; update
  `CURRENT_STATE_LEDGER.md` top; update the relevant `project_*` memory topic files.

## 5. One-paragraph orientation for the fresh session

The programme has hit its first genuinely type-III/modular phenomenon: the absolute
(7,7) gauge dynamics on the noncompact fibre has no gauge-covariant trace because its
four spinor Plancherel channels carry unequal densities, and the canonical weight's
modular flow fails to commute with the local gauge law (sc.236). Decide which of the
following the obstruction actually is: (i) a presentation artifact (measure-weighted
objects finite, cocycle exact, counterterm cancels — Tasks 1–2), (ii) a canonical
crossed-product/twisted structure the committed theory already contains (Tasks 3–4,
with the KMS-orientation unification of Task 5 as the prize), or (iii) a true selector
forcing the compact branch (Task 6 — the guaranteed deliverable, which welds this track
to the completed topological-selection arc and upgrades the whole Layer-B architecture
from "assumed compact" to "compact because gauge-covariantly quantizable").
