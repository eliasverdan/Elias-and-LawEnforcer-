# Two-region boundary calculation: frozen protocol with results appended (23 September 2026)

Context:
- `notes/missing_ingredients_2026-09-22/ADDENDUM_2026-09-23_other_side.md` §5 and
  `notes/missing_ingredients_2026-09-22/working/R3_referee.md` R4-2.
- Stage 3 found that the boundary part of the spectral action, with a J-compatible chiral-bag condition, is the
  Schur-concave mirror of the bulk and carries both missing signs (Li-shaped Majorana quartic; lighter up-type
  doublet).
- But that chiral bag exists only on the doubled Hilbert space: its "outside" is a Γ-even infinite mass, which
  physical Weyl fermions do not see.
- This protocol replaces the bag by a physical outside phase and asks whether the effect survives.

## 1. Question

Does a physical outside phase make the spectral-action interface term select the Standard-Model-preserving Majorana
vacuum inside? The inside vacuum in question is rank one and product (the ν_R line), and the selection must meet
three conditions:
- (i) it holds at fixed norm;
- (ii) it is independent of the orientation of the outside condensate (not merely "aligned with it");
- (iii) it holds without a negative wall-localised gauge kinetic term.

A physical outside phase means a large, Γ-odd, J-real, self-adjoint finite mass M·P beyond a flat interface.

## 2. Model (fixed before any computation)

**Finite space.** Conventions of `notes/missing_ingredients_2026-09-22/working/stage3/b_common.py`:
- H_F = particle (16) ⊕ antiparticle (16); particle = colour (4) ⊗ weak (L1, L2, R1, R2);
- D_E(φ, H) = [[A, M], [M†, A*]], with A = 1₄ ⊗ [[0, φ], [φ†, 0]] and M = T H Tᵀ (Majorana, R slots only);
- J_F = PSWAP ∘ K; γ_F = (+, −, −, +) on (pL, pR, aL, aR).

A legitimate finite Dirac operator is self-adjoint, γ_F-odd and commutes with J_F.

**Transverse reduction.** Flat interface at x = 0; tangential directions flat, all fields constant along them.
- The operator is D = −iσ_x ∂_x ⊗ 1₃₂ + σ_y ⊗ D_F(x).
- Inside, D_F(x) = D_in for x < 0, with D_in = D_E(0, H_in).
- Outside, for x > 0, two variants:
  - variant O1: D_out = D_in + M·P;
  - variant O2: D_out = M·P.
- The 4D heat trace factorises into the tangential free factor and the 1D trace. The interface term per unit area
  is (4πt)^(−3/2) × (spinor multiplicity, derived and stated) × I(t).
- The finite interface potential W(H_in) is obtained with two cutoffs: f(x) = e^(−x) (heat kernel) and one smooth
  step. The scale is inside masses O(1), Λ = 1/√t, with t ∈ {0.3, 1, 3}.

**Interface extraction.** On [−L, L], with the same outer boundary condition in all three runs:

  I(t) = Tr e^(−tD_step²) − ½ Tr e^(−tD_in-uniform²) − ½ Tr e^(−tD_out-uniform²).

L-independence must be demonstrated.

**Outside options** (each a legitimate finite Dirac operator):

| label | P | what it does |
|---|---|---|
| P_a | D_E(0, 1₈) | full-rank Majorana unit: gaps the whole R sector; maximally spread |
| P_a(U) | D_E(0, U Uᵀ) | same, for random U ∈ U(8): the orientation test |
| P_b | D_E(1₂, 0) | custodial bidoublet unit: gaps all 32 states by Dirac masses; stabiliser SU(4) × SU(2)_diag |
| P_c | P_a + P_b | both |

**Inside configurations**, all at fixed Tr D_in²:
- on the composite cone H(X):
  - X = x e₄e₀ᵀ + y e₁e₁ᵀ, spanning δ from 0 (rank one) to maximally spread;
  - random X;
- on the linear arena Sym²(ℂ⁸):
  - rank-one product ν_Rν_R;
  - the same line rotated by PS;
  - rank-one entangled w wᵀ;
  - maximally spread 1₈/√8;
  - random H.

**Outside mass and limits.** M ∈ {3, 10, 30} in inside units, plus an extrapolation M → ∞ checked against an
analytic limit if one is derived.

**Gauge form factor at the wall.** Use tangential factorisation: the 3D spinor F² coefficient times the 1D interface
trace, weighted by each generator's action on the finite modes. Treat unbroken and broken generators of PS
separately.

## 3. Controls (engine validation; must pass before any physics statement)

- **C1.** The chiral-bag half-line boundary trace with χ_F = 1 reproduces 1 − e^(−tλ²) per active pair (stage-3 B and
  referee result).
- **C2.** For commuting 2 × 2 mass steps m₁ → m₂, including m₁m₂ < 0 (the Jackiw–Rebbi zero mode), the numerical
  interface trace agrees with an exact scattering/bound-state evaluation to at least 1e-4 relative.
- **C3.** With no step (M = 0 in variant O1), I(t) = 0 to numerical precision; I(t) is independent of L.
- **C4.** Two independent engines agree on at least three non-commuting configurations to 1e-3 relative.
- Failed or interrupted runs are kept: `_runN` numbering, never overwritten.

## 4. Criteria

- **T1 (shape).** At fixed norm, W(H_in) has its minimum on the rank-one stratum (δ = 0) on the composite cone.
  On the linear arena the minimum must be the square of a Segre (product) vector.
- **T2 (orientation independence).** The minimiser is the product (SM) orientation for each physical P in
  {P_a, P_a(U), P_b, P_c} separately. It must NOT be a configuration determined by P, i.e. "aligned with P".
  - For P_b, whose stabiliser acts transitively on product lines, T2 reduces to "product beats entangled at equal
    spectrum".
  - For P_a and P_a(U), the SM product line must win for every U. A dependence of the winner on U is a T2 FAIL
    (vacuum transfer).
- **T3 (no wall ghost).** The wall-localised tangential gauge kinetic coefficient is ≥ 0 for every PS generator,
  unbroken and broken.

**Decision.**
- **KEEP** iff T1, T2 and T3 all pass for at least one physical P, with both cutoffs, at M ≥ 10 and in the M → ∞
  limit.
- **FAIL** otherwise. The boundary line then closes, and the vacuum is declared through the hard-constraint axiom of
  `notes/missing_ingredients_2026-09-22/ADDENDUM_2026-09-23b_D5.md`.

**Informative, not decisive:**
- the Γ-even (chiral-bag) control's shape result;
- the magnitude of W relative to the bulk potential (the Vol/Area needed for W to matter);
- the Andreev / Josephson reading of the interface, i.e. the dependence on the relative phase of the inside and outside
  Majorana condensates;
- whether the result depends on variant O1 or O2.

**Stop rules.**
- If C1–C4 do not pass, fix the engine and re-run before interpreting.
- A passing check that verifies a tachyon or ghost is a physical failure.

**Expected outcome (orchestrator's prior, stated before running).** FAIL, most likely by T2 (vacuum transfer: an
interface term favours continuity, so the inside copies the outside) and possibly by T1 for P_a (a full-rank outside
favours a full-rank inside). The stage-3 referee's prior for KEEP is about 10%.

**Scope limits.** One family; flat interface; constant tangential fields; Euclidean signature; heat-kernel and one
smooth-step cutoff; φ_in = 0 inside.

**File rules.**
- Scripts: `scripts/two_region_*.py`. Logs: `results/two_region_*_runN_output.txt`. Agent reports:
  `results/two_region_report_*.md`.
- No existing file is edited.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended 23 September 2026, after the runs)

### Provenance
- The protocol above was frozen with sha256 `cf95e1b1ea8024281223d6889967f438d83df539fea9c6b9074bc7338e49aea2`
  before any computation, and it was unchanged when these results were appended.
- Three compute agents built independent engines:

  | agent | report | engine |
  |---|---|---|
  | `modes` | `results/two_region_report_modes.md` | exact per-mode scattering formula; exact matrix Krein/Dirichlet-decoupling engine; own two-element Galerkin; M → ∞ bag; T3 |
  | `galerkin` | `results/two_region_report_galerkin.md` (draft; its sections 3.3–7 were not finished) | multi-element p-Galerkin; independent Jost-determinant/Talbot engine |
  | `xcheck` | `results/two_region_report_xcheck.md` | exact full-line resolvent on a parabolic contour; interpretation |

- All scripts are `scripts/two_region_*.py` and all logs `results/two_region_*_runN_output.txt`. Failed and superseded
  runs are kept.
- The workflow's referee agent, and the three agents' final return step, were lost to an account usage cut-off; their
  reports and logs were already on disk. The orchestrator therefore did the referee step:
  - it read all three reports;
  - it compared the engines;
  - it ran `scripts/two_region_orchestrator_check.py`: run1 failed in part (B) because the bag routine needs an
    invertible P, and is kept; run2 is valid for part (A); run3 is the valid run for part (B).

### Controls (protocol §3): all PASS

| control | galerkin | modes | xcheck |
|---|---|---|---|
| C1: chiral bag, χ_F = 1, gives 1 − e^(−tλ²) | 1.1e-10 | exact special case of the derived M → ∞ formula | 2e-15 |
| C2: commuting steps, including Jackiw–Rebbi | ≤ 2.5e-6 (1.2e-5 on a step with I ≈ 1e-5 absolute) | ≤ 2.2e-7 | ≤ 2e-14 |
| C3: M = 0 gives 0; L-independence | 5.8e-9; L = 8, 12, 16 | exact; the matrix engine gives 2e-17 | 8e-16 (L = ∞ engine) |
| C4: independent engines agree | Galerkin vs Jost ≤ 8e-7 | own Galerkin vs matrix engine 1e-9 | see below |

- Cross-agent C4: xcheck agrees with galerkin to ≤ 1.5e-5 relative (galerkin's printed precision) on every protocol
  configuration, and with modes to 10–12 digits. Examples:
  - P_b at the SM vacuum, M = 10, O1: I = 1.147270842717;
  - P_c, rank one, M = ∞: 0.011643085296;
  - P_a, cone rank one, O1, M = 10: 0.205203716991.
- The T3 minimal eigenvalues agree between modes and xcheck to four digits.
- Cutoff caveat: smooth-step box traces need L ≳ 12 (galerkin's Q(4, 4x) step) or L ≳ 60 (the Fermi step).
  Line-based engines are exact.

### The M → ∞ limit (derived independently by all three agents)
- An outside mass M·P induces the inside boundary condition ψ(0) ∈ {σ_z ⊗ sign P = −1}. This is the stage-3 chiral
  bag with χ_F replaced by sign P, with O(1/M) convergence; O1 and O2 share the limit.
- A physical P is Γ-odd, so sign P anticommutes with γ_F. The stage-3 Γ-even bag (χ_F = 1) is exactly the average of an
  aligned (0-junction) and an anti-aligned (π-junction) physical interface.
- Per commuting mode: I_∞ = ½[erfc(pλ√t) − e^(−tλ²)].
- The physical interface therefore carries an odd, Josephson-type term, linear in the inside condensate:
  −(2/√π)√t Re Tr(S̄ H_in) for P = D_E(0, S). It is absent for P_b.

### Criteria (protocol §4)

| P | T1 cone | T1 linear arena | T2 | T3 (both cutoffs) |
|---|---|---|---|---|
| P_a | FAIL: spread wins at t = 0.3, and at every t once the phases of X are included | FAIL: the minimum is P's own condensate 1₈/√8 | FAIL | FAIL: broken generators < 0 in the W-preferred aligned phase; at the minimiser 1₈/√8 every R-sector generator is < 0 |
| P_a(U) | FAIL (P_a transported) | FAIL: minimum U Uᵀ/√8 | FAIL: the winner moves with U; the SM line loses by 0.065–0.59 | FAIL |
| P_b | PASS: rank one for all t, M ≥ 10 and ∞, both cutoffs | degenerate: every rank-one line ties, so not a Segre square (strict FAIL) | FAIL: product and entangled tie exactly | heat PASS; smooth step FAIL (broken min eigenvalue −0.073 at M = 10, −0.167 at M = ∞, t = 1) |
| P_c | FAIL (t = 0.3) | FAIL: aligned spread | FAIL | FAIL |

**The T2 failure is a theorem, not a numerical margin** [P + C].
- Let U ∈ U(8) act on colour ⊗ slot identically on the L and R slots, and by Ū on antiparticles.
- It commutes with J_F and γ_F and with the kinetic term, and maps D_E(0, H) to D_E(0, U H Uᵀ).
- It fixes P_b for every U ∈ U(8), and P_a and P_c for U ∈ O(8). So W(U H Uᵀ) = W(H) for those U.
- U(8) is transitive on unit vectors, and O(8) on real unit vectors. So the SM product line ν_Rν_R ties with
  entangled rank-one lines: all of them for P_b, the real ones for P_a and P_c.
- For P_a(U₀) the symmetry is U₀ O(8) U₀†, and the minimiser is transported by U₀.
- Checked algebraically by the orchestrator: residuals ≤ 2e-15; the non-symmetry control is O(1)
  (`two_region_orchestrator_check_run2_output.txt` (A)).
- Checked numerically by all three agents: ties to 10–13 digits.

### Decision: **FAIL**
- T2 fails for every physical outside P, at every M, in both variants and for both cutoffs.
- T3 also fails for every P under the both-cutoffs rule, and T1 fails for P_a, P_a(U) and P_c.
- By the protocol's rule the boundary line closes. The vacuum is to be declared through the hard-constraint axiom of
  `notes/missing_ingredients_2026-09-22/ADDENDUM_2026-09-23b_D5.md`.
- The orchestrator's stated prior (FAIL by T2 through vacuum transfer) is confirmed and sharpened. The Majorana
  outsides transfer their orientation through the linear Josephson term. The one outside without that term (P_b) is
  exactly blind to the product/entangled distinction.

### Informative (not part of the decision)
- **Γ-even control.** It reproduces the stage-3 Schur-concave result: rank one wins on the cone at every t, with both
  cutoffs.
- **P_b keeps the stage-3 Li shape on the Takagi spectrum.**
  - W(H) − W(0) = Σ_j φ(tσ_j²) exactly (heat, O2, every M), with φ(m) = e^(−m/2) I₀(m/2) − e^(−m). φ is subadditive.
  - So a physical wall (a pairing phase against a Dirac-massive, "insulating" phase) can supply the rank bit, but not
    the orientation bit that D5 carries.
  - It matters only for regions with Vol/Area ≲ 0.5/Λ (xcheck: ℓ* = |ΔW/ΔV| = 0.53/Λ at t = 1). For P_a and P_c wall
    and bulk agree: both prefer spread.
- **Josephson / Andreev reading** (verified against Beenakker 1991 and the domain-wall literature, xcheck §6).
  - For one Majorana mode against P_a at relative phase φ, I(φ) = e^(−tμ² sin²φ) erfc(√t μ cos φ) − e^(−tμ²).
  - It is minimal at φ = 0.
  - An Andreev bound state at E = μ|sin φ| reaches zero at φ = π (the Jackiw–Rebbi pair).
  - Midgap and zero modes raise W, so an inside vacuum relaxes to align with the outside.
- **T3 cutoff dependence.** For smooth steps the wall F² weight Ψ_f is positive but not monotone. So even the stage-3
  Γ-even bag has a negative wall F² weight for tλ² ≲ 1.2. The stage-3 statement "the boundary F² has the bulk's
  sign" holds for completely monotone f only.
- **O1 vs O2.** The same M → ∞ limit. At M ≥ 10 the difference is ≤ 3–4% of I; no argmin or verdict changes.
- **Discrepancy between agents (does not affect the decision).** Galerkin's printed cone minimisation for P_a at t = 1
  omitted the global phase of X. With the phase, spread wins at every t (xcheck conephase; modes 4.1).
- **Orchestrator check (B), beyond the protocol:** a generic full-rank Majorana outside with distinct Takagi values,
  so no enlarged symmetry.
  - Runs:
    - run1 failed (the bag routine needs an invertible P) and is kept;
    - run2's "aligned" candidate was mis-conjugated (w = conj(Q₀) instead of Q₀) and is kept;
    - run3 (`two_region_orchestrator_check_run3_output.txt`) is the valid run: three generic H_out, M = 10 and 30, O1,
      heat, t = 1.
  - At M = 30 the outside-aligned line (the leading Takagi vector of H_out) is the lowest configuration tested in all
    three trials: W = 0.467, 0.722, 0.536, against the best of 12 random product lines, 0.569, 0.845, 0.709. The
    aligned vector is generically entangled, with Schmidt values about (0.85–0.89, 0.46–0.53).
  - At M = 10 it is lowest or tied among the sampled lines.
  - A local Powell search (150 evaluations, not converged), started from the best random product line, descends away
    from product structure to a still lower entangled line that depends on H_out: W = 1.011 against 1.163 aligned in
    trial 0, 0.924 against 1.051 in trial 1; Schmidt values (0.86, 0.52) and (0.94, 0.34).
  - So product lines are not even local minima.
  - The SM line in a fixed frame is an ordinary line with no special status.
  - Reading: with no enlarged symmetry the interface transfers the outside's orientation (generically to an
    entangled, colour- and charge-breaking inside line). It does not select product lines.
- **General reading** [I]:
  - a Γ-odd outside cannot be PS-invariant, since PS admits no Γ-odd invariant on H_F;
  - a PS-breaking outside either has a symmetry larger than PS that ties product and entangled lines (outsides built
    from unit matrices), or it imprints its own orientation (Josephson transfer);
  - in neither case does the interface select the SM orientation by itself. Distinguishing product from entangled
    needs structure that sees the colour ⊗ weak split, i.e. D5 itself.

### Scope
As frozen: one family; flat interface; constant tangential fields; Euclidean; φ_in = 0; heat kernel plus the Q(4, 4x)
and Fermi smooth steps. T3 uses the protocol's factorised prescription for broken generators (the [T, D_F]
mass-mixing vertex is dropped), so only the commuting subspace is exact.
