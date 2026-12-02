# The Gauss–Bonnet coercivity check — REGISTRATION BEFORE EVALUATION

**Gate 529 — 2026-08-09**
**Certificate:** `scripts/529_gauss_bonnet_coercivity.py`
**Consumes:** `lem:grav-quadratic-positivity` (the conversion formulas and the
coercivity criterion), `rem:coercivity-hypothesis-open` (the committed
`(a,b,g)`), `prop:a4-starobinsky` (the spinor triple), `thm:action-to-ade`
(the chain that consumes the criterion).

---

## 0. Why this gate exists

Layer 4 of the chain is **branch-local**: proved inside the determinant-active
APS/Feynman bounded-sublevel class rather than for arbitrary Lorentzian metric
histories. The reason is coercivity. `lem:grav-quadratic-positivity` yields
$\mathrm{Riem}\in L^2$ from finite action when $a,b,g>0$, and
`rem:coercivity-hypothesis-open` reports that the committed content gives

$$(a,b,g)=\left(\tfrac{11}{24},\,-\tfrac{11}{2},\,-\tfrac74\right),$$

with the Weyl and traceless-Ricci directions **negative**. No coercivity ⟹ no
compactness ⟹ the branch restriction.

In four dimensions there is exactly one dynamics-preserving freedom in this
space: adding a multiple of the Gauss–Bonnet (Euler) density
$(\alpha,\beta,\gamma)=(1,-4,1)$, which is topological and does not change the
equations of motion. **The monolith mentions Gauss–Bonnet only to say it is
not required when the form is already definite. It never checks whether the
shift rescues the indefinite case.**

This gate performs that check. It is a thirty-line exact computation whose
two possible outcomes are both material.

## 1. Declared question

> Does there exist $\lambda\in\R$ such that adding $\lambda\cdot$(Gauss–Bonnet)
> to the committed gravitational quadratic form makes it definite — and
> therefore makes `lem:grav-quadratic-positivity` applicable unconditionally?

## 2. Frozen method

1. **Anchor.** Recompute $(a,b,g)$ from the committed spinor triple
   $(t_1,t_2,t_3)=(\tfrac54,-2,-\tfrac74)$ via the lemma's conversion
   $a=\alpha+\tfrac\beta4+\tfrac\gamma6$, $b=\beta+2\gamma$, $g=\gamma$, and
   require agreement with the published $(\tfrac{11}{24},-\tfrac{11}{2},
   -\tfrac74)$ before proceeding.
2. **Shift.** Compute the Gauss–Bonnet combination's own $(a,b,g)$ and the
   shifted triple $(a,b,g)(\lambda)$.
3. **Solve.** Determine the $\lambda$-region on which each of $a,b,g$ is
   positive, and intersect. Exact rational endpoints only.
4. **Both sign conventions.** Repeat for all-negative, since coercivity of
   $-Q$ serves equally well.
5. **Partial rescue.** Determine the maximum number of simultaneously positive
   coefficients and which direction is the obstruction.

## 3. Pre-registered kills

- **K1 (voids the run).** If the conversion does not reproduce the published
  $(a,b,g)$, the formulas or the triple are misread and nothing may be
  reported.
- **K2 (the good outcome).** If a $\lambda$ exists making the form definite,
  the coercivity hypothesis closes, `lem:grav-quadratic-positivity` applies
  unconditionally, and **Layer 4's branch-locality is substantially reduced.**
  This would be the largest structural upgrade available anywhere in the
  programme.
- **K3 (the honest outcome).** If no such $\lambda$ exists, the coercivity
  failure is **irreducible against the only dynamics-preserving freedom**, and
  the branch restriction is forced by the derived $a_4$ coefficients rather
  than being an unattempted gap.
- **K4 (circularity guard).** If a partial rescue exists only on the Ricci-flat
  locus, it must be checked against the *order* of the chain in
  `thm:action-to-ade`: $\mathrm{Riem}\in L^2$ is established **before**
  Ricci-flatness. A rescue that presupposes $\mathrm{Ric}=0$ is circular and
  may not be reported as a rescue.

## 4. Declared exits

- **Exit 1 — coercivity closes.** K2 fires; propagate to Layer 4.
- **Exit 2 — irreducible obstruction.** K3 fires; record as a no-go and
  strengthen the branch-locality wording from "restriction" to "forced".
- **Exit 3 — partial, non-circular rescue.** Some directions close and the
  chain survives K4.
- **Exit 4 — partial, circular.** K4 fires; report as *not* a rescue.

## 5. Predictions recorded in advance

- **P1.** K1 holds.
- **P2.** **K3 fires.** $g>0$ requires $\lambda>\tfrac74$ while $b>0$ requires
  $\lambda<-\tfrac{11}{4}$: the region is empty. All-negative is likewise
  empty, since $a<0$ and $b<0$ are separated by the same point.
- **P3.** The maximum simultaneously positive count is **2** ($a$ and $g$, for
  $\lambda>\tfrac74$), and the irreducible obstruction is the
  **traceless-Ricci direction $b$**.
- **P4.** K4 fires against the partial rescue: on the Ricci-flat locus only
  the Weyl term survives and $g>0$ is reachable, but `thm:action-to-ade`
  establishes $\mathrm{Riem}\in L^2$ *before* Ricci-flatness, so invoking it
  there is circular. → **Exit 2**, with the partial result recorded and
  explicitly disqualified.

## 6. What this gate does NOT do

- It does not attempt unconditional Lorentzian compactness.
- The Pontryagin density is the other four-dimensional topological invariant,
  but it is parity-odd and does not lie in the
  $\alpha R^2+\beta|\mathrm{Ric}|^2+\gamma|\mathrm{Riem}|^2$ space; it is
  recorded as a control, not a candidate.
- It changes no result and promotes no prediction. Exit 2 *strengthens* an
  existing caveat rather than removing it.

---

*(Everything above this line is fixed before evaluation.)*

---

## 7. Results (run of 2026-08-09; script 529, **9/9 computed + 1 asserted**)

**EXIT 2 — IRREDUCIBLE OBSTRUCTION.** K1 held; K2 did **not** fire; **K3 and K4
fired.** All four predictions confirmed exactly.

### 7.1 The computation

Conversion anchored: $(t_1,t_2,t_3)=(\tfrac54,-2,-\tfrac74)\mapsto
(a,b,g)=(\tfrac{11}{24},-\tfrac{11}{2},-\tfrac74)$, reproducing the published
values. Gauss–Bonnet $(1,-4,1)$ maps to the shift direction
$(\tfrac16,-2,1)$.

| condition | region |
|---|---|
| $a(\lambda)>0$ | $\lambda>-\tfrac{11}{4}$ |
| $b(\lambda)>0$ | $\lambda<-\tfrac{11}{4}$ |
| $g(\lambda)>0$ | $\lambda>\tfrac74$ |

**The intersection is empty**, and so is the all-negative intersection: $a<0$
and $b<0$ are separated by the *same* breakpoint $-\tfrac{11}{4}$, so neither
sign convention is reachable. There is no topological shift that makes the
gravitational quadratic form definite.

### 7.2 The obstruction localises

Sign patterns across the two breakpoints $\{-\tfrac{11}{4},\tfrac74\}$:

| $\lambda$ | $(a,b,g)$ signs | positive |
|---|---|---|
| $<-\tfrac{11}{4}$ | $-\,+\,-$ | 1 |
| $(-\tfrac{11}{4},\tfrac74)$ | $+\,-\,-$ | 1 |
| $>\tfrac74$ | $+\,-\,+$ | **2** |

The best attainable is **two of three** — the scalar and Weyl directions can be
made positive together — and **$b$, the traceless-Ricci direction, is never
positive.** The coercivity failure is not diffuse; it sits in one direction and
Gauss–Bonnet cannot move it.

### 7.3 The partial rescue is circular (K4)

On the Ricci-flat locus $E=0$ and $R=0$, so only the Weyl term survives and
$g>0$ *is* reachable for $\lambda>\tfrac74$. That looks like a rescue and is
not one: `thm:action-to-ade` chains *finite action* $\Rightarrow$
$\mathrm{Riem}\in L^2$ (the lemma) **and only then** (H1) $\Rightarrow$
Ricci-flatness. Invoking coercivity on a locus the chain has not yet
established is circular. Recorded as **not** a rescue.

### 7.4 What this changes

Nothing computational, and one thing rhetorical that matters. The
branch-locality of Layer 4 currently reads as a *restriction* — a class chosen
for convenience, with the implication that a more careful argument might remove
it. It is not that. It is **forced by the derived $a_4$ coefficients**, against
the only dynamics-preserving freedom four dimensions provides.

`rem:coercivity-hypothesis-open` already established that definiteness would
require $c>-\tfrac1{30}$ in the committed content. This gate closes the
complementary question: the one move that changes $(a,b,g)$ without changing
the equations of motion **cannot** reach the definite region either. Together
those two exhaust the available freedom at this level.

Recommended wording change wherever Layer 4's branch-locality is described:
*restriction* → *forced*, citing this gate.

### 7.5 Scope

This is a statement about `lem:grav-quadratic-positivity`'s **sufficient**
criterion. It does not prove that no coercivity estimate exists by some other
route — only that the standard one is unreachable by the standard freedom. A
genuinely different route (a Bochner-type argument, a spinorial estimate, or a
Lorentzian-specific method) is not excluded and is not attempted here.

Next free script: 530.
