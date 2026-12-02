# The Chern–Simons level / relative-θ gate — REGISTRATION BEFORE EVALUATION

**Gate 525 — 2026-08-09**
**Certificate:** `scripts/525_cs_level_relative_theta.py` (to be written)
**Executes:** gate 524's named successor **(1)** — exhibit a committed
functional coupling to $\mathrm{Im}\,\chi_{\mathbf{16}}$.
**Consumes:** `thm:Wilson`, `thm:LR-exact`, `rem:LR-resolution` Candidate 2,
`rem:strong-CP`, `thm:theta-phys`, `prop:theta-zero`, `rem:discrete`,
`lem:exact-eta-ledger`; gates 522, 523, 524.

---

## 0. Why this gate exists

Gate 524 left A5 open with a sharp target and, crucially, established the
precondition: the $L\!\leftrightarrow\!R$ degeneracy is **accidental, not
symmetry-protected** by any internal automorphism, so a non-perturbative
operator sensitive to $\mathrm{Im}\,\chi_{\mathbf{16}}$ is not forbidden.

`rem:LR-resolution` Candidate 2 names two such operators: a 3d Chern–Simons
term on the boundary, and a relative $\theta$-term
$\delta\theta\int(\Tr_LF\wedge F-\Tr_RF\wedge F)$.

There is an obvious hazard, and this gate must confront it rather than route
around it: the framework already derives $\bar\theta_{\rm tree}=0$ from a
**left–right parity** (`rem:strong-CP`, prediction row 5). If turning on a
relative $\theta$ to break L–R also switches on the total $\theta$, gate 525
would buy A5 at the cost of strong CP — the programme's cleanest forward
result. That trade must be computed, not assumed either way.

## 1. Declared questions

> **Q1.** Do the induced Chern–Simons levels $k_L,k_R$ from the committed
> content differ? If not, can a CS term discriminate at all?
> **Q2.** Under the geometric involution $\sigma$ of `rem:strong-CP` — which
> implements $\su(2)_L\!\leftrightarrow\!\su(2)_R$ — is the relative
> $\theta$-term even or odd? Is the total $\theta$-term even or odd?
> **Q3.** Does $\sigma$ relate the SM vacuum to its physical mirror *at fixed
> spacetime orientation*?
> **Q4.** What single number, if any, does A5 now reduce to?

## 2. Frozen computation

1. **Levels.** Compute $k_4,k_L,k_R$ as Dynkin-index sums
   $k_G=\sum_i T(R_i)$ over the committed content
   $3\times\mathbf{16}\oplus2\times\mathbf{45}$, from the Pati–Salam
   branchings.
2. **Factorisation.** Establish whether the CS functional on a product group
   factorises, and evaluate any factorised functional on the frozen
   configuration pair (SM $=B\text{-}I\text{-}\omega$, mirror
   $=B\text{-}\omega\text{-}I$) inherited from gate 524.
3. **$\sigma$-parity bookkeeping.** $\sigma$ = (internal $L\!\leftrightarrow\!R$
   swap) $\circ$ (spacetime orientation reversal). Compute the sign of
   $\Tr_LF\wedge F+\Tr_RF\wedge F$ and of $\Tr_LF\wedge F-\Tr_RF\wedge F$
   under each factor separately and under $\sigma$.
4. **Orbit at fixed orientation.** Determine what $\sigma$ maps the SM vacuum
   to, tracking the orientation label explicitly.

## 3. Pre-registered kills (FROZEN)

- **K1 (voids the run).** The level computation must give $k_L=k_R$ for the
  committed content — this is forced by the Pati–Salam structure
  ($\mathbf{16}\supset(\mathbf4,\mathbf2,\mathbf1)\oplus
  (\bar{\mathbf4},\mathbf1,\mathbf2)$, four doublets each side). If the
  arithmetic gives $k_L\neq k_R$ the branchings or the index table are wrong.
- **K2 (kills the symmetric CS route).** If the CS functional factorises and
  $k_L=k_R$, the symmetric CS term takes equal values on the SM and the
  mirror, and cannot discriminate.
- **K3 (STRONG-CP COLLISION — the gate's hazard).** If the relative
  $\theta$-term is $\sigma$-**odd**, then $\sigma$-invariance forbids it on the
  same grounds that forbid the total $\theta$; A5 gains nothing. If instead it
  is $\sigma$-**even** while the total is $\sigma$-odd, the two are decoupled
  and strong CP is untouched. **Either outcome is reportable; neither may be
  assumed.**
- **K4 (kills A5's fillability).** If $\sigma$ relates the SM to its physical
  mirror *at fixed spacetime orientation*, the degeneracy is
  symmetry-protected after all, gate 524's Exit 3 is overturned, and no
  operator can lift it.
- **K5 (scope guard).** The absolute normalisation of the boundary CS
  invariant $c=\mathrm{CS}_{S^3/T^*}(\rho_R)$ is a separate computation
  (Auckly/Nishi-type, on a Seifert-fibred spherical space form). This gate may
  establish the *structure* $\delta\theta\propto\mp c$ and constrain the class
  of $c$, but **must not fabricate its value**. If A5 reduces to $c\neq0$, that
  is the honest deliverable and $c$ must be named as the residual.

## 4. Declared exits

- **Exit 1 — A5 RESOLVED.** A committed functional is exhibited, it
  discriminates, and its coefficient is non-zero.
- **Exit 2 — A5 REDUCED TO ONE NUMBER.** The mechanism is exhibited and shown
  to discriminate, with strong CP verified untouched, but the coefficient is
  not evaluated here. A5's status changes from "no mechanism identified" to
  "one named number".
- **Exit 3 — MECHANISM BLOCKED.** K3 fires against the relative $\theta$, or
  K4 fires. A5 closes or reverts.
- **Exit 4 — NO DISCRIMINATOR.** Both the CS and $\theta$ routes are blind.

## 5. Predictions recorded in advance

- **P1.** K1 holds: $k_L=k_R$ exactly, per generation and in total, because
  each of $(\mathbf4,\mathbf2,\mathbf1)$ and $(\bar{\mathbf4},\mathbf1,
  \mathbf2)$ supplies four doublets.
- **P2.** K2 **fires**: CS on a product group factorises, so a symmetric
  factorised functional is blind to a pair that merely *permutes*
  $\{W_L,W_R\}=\{I,\omega\}$. The discrimination in
  $\mathrm{Im}\,\chi_{\mathbf{16}}$ is a **correlation** between the $SU(4)$
  conjugation and the $L/R$ slot, and no factorised functional can see a
  correlation.
- **P3.** K3 does **NOT** fire, and this is the gate's substantive content:
  $\Tr F\wedge F$ is a spacetime pseudoscalar (one sign flip under
  orientation reversal) and the relative combination is odd under the internal
  swap (a second flip), so the relative $\theta$-term is $\sigma$-**even** and
  therefore *permitted*, while the total is $\sigma$-**odd** and therefore
  *forbidden* — which is exactly `rem:strong-CP`'s own argument for
  $\theta_{\rm gauge}=0$. **The operator that could fill A5 is the one
  operator the strong-CP theorem does not forbid.**
- **P4.** K4 does **NOT** fire: $\sigma$ carries the spacetime orientation
  with it, so it maps (SM, orientation $+$) to (mirror, orientation $-$), not
  to (mirror, $+$). At fixed orientation $\sigma$ does not relate the two
  vacua. This matches `rem:discrete`: "$P$, $T$, $CP$ are fibre gauge
  symmetries, broken to physical symmetries **only by the choice of spacetime
  orientation**."
- **P5.** → **Exit 2**, with A5 reducing to $c=\mathrm{CS}_{S^3/T^*}(\rho_R)$.

## 6. What this gate does NOT do

- It does not evaluate $c$ (K5).
- It does not promote a prediction or alter row 5. If P3 holds, strong CP is
  *unchanged*, not strengthened.
- It does not merge A5 into the orientation entry. Even under Exit 2 the
  merge needs $c\neq0$; gate 522 CTRL-3 stands until then.

---

*(Everything above this line is fixed before evaluation.)*

---

## 7. Results (run of 2026-08-09; script 525, **20/20 computed + 3 asserted**)

**EXIT 2 — A5 REDUCED TO ONE NUMBER.** K1 held. K2 fired as predicted. **K3 and
K4 did not fire**, and that is the gate's content. All five predictions
confirmed. No prior result is altered; **prediction row 5 (strong CP) is
untouched**.

### 7.1 K1 — the levels are exactly L–R symmetric

$k_G=\sum_i T(R_i)$ over the Pati–Salam branchings:

| content | $k_L$ | $k_R$ |
|---|---|---|
| $\mathbf{16}\supset(\mathbf4,\mathbf2,\mathbf1)$ / $(\bar{\mathbf4},\mathbf1,\mathbf2)$ | $4\cdot\tfrac12=2$ | $4\cdot\tfrac12=2$ |
| $\mathbf{45}\supset(\mathbf1,\mathbf3,\mathbf1)+(\mathbf6,\mathbf2,\mathbf2)$ | $2+12\cdot\tfrac12=8$ | $8$ |
| **$3\times\mathbf{16}\oplus2\times\mathbf{45}$** | $\mathbf{22}$ | $\mathbf{22}$ |

($k_4=18$, not L–R relevant.) The equality is structural, not numerical
coincidence: each of $(\mathbf4,\mathbf2,\mathbf1)$ and
$(\bar{\mathbf4},\mathbf1,\mathbf2)$ supplies exactly four doublets.

### 7.2 K2 FIRED — the symmetric CS term is blind, and why

Chern–Simons on a product group factorises,
$F(W)=f_4(W_4)+k_Lg(W_L)+k_Rg(W_R)$. The SM and its mirror merely **permute**
$\{W_L,W_R\}=\{I,\omega\}$, so with $k_L=k_R$ any factorised sum is invariant.
Verified at two independent rational samples of the boundary invariant $c$
(equality at two points certifies equality as a degree-$\le1$ polynomial in
$c$).

The structural reading: $\mathrm{Im}\,\chi_{\mathbf{16}}=
\mathrm{Im}[\tr(W_4)\tr(W_L)+\tr(\bar W_4)\tr(W_R)]$ is a **correlation**
between the $SU(4)$ conjugation and the $L/R$ slot. **No factorised functional
can represent a correlation.** Only the *antisymmetric* combination
$k_Lg(W_L)-k_Rg(W_R)$ escapes — and it discriminates, taking $\mp22c$ on the
two vacua.

### 7.3 K3 did NOT fire — and the near-miss is the result

The $\sigma$-parity table, with $\sigma$ = (internal $L\!\leftrightarrow\!R$
swap) $\circ$ (spacetime orientation reversal), and $\Tr F\wedge F$ a spacetime
pseudoscalar:

| operator | swap | orientation | $\sigma$ | status |
|---|---|---|---|---|
| $\Tr_LF\wedge F+\Tr_RF\wedge F$ (**total**) | $+1$ | $-1$ | $\mathbf{-1}$ | **ODD → forbidden** |
| $\Tr_LF\wedge F-\Tr_RF\wedge F$ (**relative**) | $-1$ | $-1$ | $\mathbf{+1}$ | **EVEN → allowed** |

The first row *is* `rem:strong-CP`'s own argument for
$\theta_{\rm gauge}=0$, reproduced here as a control. The second row is new:
the relative $\theta$-term is $\sigma$-**even** and therefore **permitted by
the very symmetry that kills the total**.

**The two have opposite $\sigma$-parity, hence are decoupled.** The operator
that can fill A5 is precisely the one the strong-CP theorem does *not* forbid.
Row 5 is untouched — this gate switches nothing on, it establishes that
switching the relative term on would not switch the total term on.

### 7.4 K4 did NOT fire — the orientation is what breaks $\sigma$

Tracking the orientation label explicitly:

$$\sigma:(\,B,I,\omega;+\,)\longmapsto(\,B,\omega,I;\mathbf{-}\,)$$

$\sigma$ maps the SM vacuum to the mirror **with the opposite orientation**,
not to the mirror at fixed orientation. So $\sigma$ is a symmetry relating the
two vacua only while the orientation is free; **fixing the spacetime
orientation breaks that relation and the degeneracy is liftable.** This is
`rem:discrete` verbatim — "$P$, $T$, $CP$ are fibre gauge symmetries, broken to
physical symmetries only by the choice of spacetime orientation."

Gate 524's Exit 3 stands and is now explained: the degeneracy is accidental at
fixed orientation *because* the protecting involution carries the orientation
with it.

### 7.5 The finding: Candidates 1 and 2 are ONE mechanism

`rem:LR-resolution` presents two *alternative* candidate resolutions —
(1) spacetime orientation as a topological input, (2) a non-perturbative
phase-sensitive mechanism. §§7.3–7.4 show they are **the same mechanism seen
from two sides**:

- the **orientation** (Candidate 1) is what breaks $\sigma$;
- the **relative $\theta$-term** (Candidate 2) is the operator that transmits
  that breaking to the vacuum energy;
- neither works alone: without fixing the orientation $\sigma$ protects the
  degeneracy; without a $\sigma$-even swap-odd operator the orientation has
  nothing to couple to.

The remark should say so. Recorded as successor (2).

### 7.6 Q4 — what A5 now rests on

$$\delta\theta(\text{SM})=-22\,c,\qquad
\delta\theta(\text{mirror})=+22\,c,\qquad
\text{splitting}=44\,c,$$

with $c=\mathrm{CS}_{S^3/T^*}(\rho_R)$ the boundary Chern–Simons invariant of
the order-three flat $SU(2)_R$ holonomy. **A5 is lifted iff $c\neq0$.**

Class constraint (not a value): the $E_6$ cap bounds $S^3/T^*$ and
$\mathrm{disc}(E_6)=\Z_3$, so the boundary flat-connection CS invariants lie in
$\tfrac13\Z/\Z$ up to level normalisation. Per **K5** the absolute value is an
Auckly/Nishi-type computation on a Seifert-fibred spherical space form and is
**not performed or fabricated here**.

A5's status therefore moves from *"no specific framework-internal mechanism is
identified"* to *"one named number"*. The ledger entry is **not** changed and
**not** merged: gate 522's CTRL-3 stands until $c\neq0$ is shown.

### 7.7 Named successors (each needs its own registration)

1. **Evaluate $c=\mathrm{CS}_{S^3/T^*}(\rho_R)$.** This is now the whole
   question. If $c\neq0$: A5 is filled by {orientation, $c$}, the entry merges
   into the orientation bit, and **the input ledger shrinks by one**. If $c=0$:
   A5 closes negative and the entry stands permanently.
2. **Repair `rem:LR-resolution`** to state that Candidates 1 and 2 are one
   mechanism, not alternatives (§7.5), and `thm:LR-exact`'s "two equivalent
   statements" framing (gate 524 §8.4).
3. **Record in `rem:strong-CP`** that the $\sigma$-parity argument forbids the
   total $\theta$ but *permits* the relative one — currently the remark states
   only the first half, and the second half is what makes A5 tractable.

Next free script: 526.
