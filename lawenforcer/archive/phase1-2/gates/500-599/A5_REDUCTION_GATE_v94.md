# The A5 reduction step — REGISTRATION BEFORE EVALUATION

**Gate 532 — 2026-08-09**
**Certificate:** `scripts/532_a5_reduction_step.py`
**Consumes:** gates 524, 525, 526; `rem:LR-one-mechanism`, `rem:strong-CP`,
`thm:LR-exact`, `rem:LR-resolution`; `lem:colour-cap-index-three`.

---

## 0. The step under attempt

Gate 526 closed with one named residual. `rem:LR-one-mechanism` states it:

> *"the bulk-to-boundary reduction of $\int F\wedge F$ to the boundary
> invariant … is the load-bearing physical step and is not derived here."*

Deriving it would let ledger entry **A5** merge into the orientation bit and
take the input ledger **down by one**.

## 1. Declared questions

> **Q1.** Is the reduction $\int_X\Tr F\wedge F \to \mathrm{CS}(\alpha)$
> mathematically standard, and is gate 526's $c=\tfrac13$ independent of the
> chosen extension?
>
> **Q2 — the one that matters.** A $\theta$-term is *topological*. On a flat
> connection $F=0$ pointwise, so the bulk density vanishes and the whole
> content is a **phase**. Does the relative $\theta$-term therefore lift a
> degeneracy in the vacuum **energy**, or does it only assign the two vacua
> different phases?

Q2 is registered because it was not asked at gates 525 or 526, and the A5
chain fails without a positive answer regardless of Q1.

## 2. Frozen tests

1. **T1 — Stokes.** $\Tr F\wedge F = d\,\mathrm{CS}(A)$, so the bulk integral
   over $X$ with $\partial X=M$ is the boundary CS form. Record as standard.
2. **T2 — extension independence.** Two extensions of the same boundary class
   differ by $v\mapsto v+Cw$. Compute
   $(v+Cw)^{\mathsf T}C^{-1}(v+Cw)-v^{\mathsf T}C^{-1}v$ exactly on $E_6$ and
   check integrality. This certifies gate 526's $c$ as extension-independent.
3. **T3 — energy or phase.** Determine how $\delta\theta$ enters the vacuum
   energy. If the dependence is through $\cos(\delta\theta)$ or any even
   function, then $\delta\theta(\text{SM})=-\delta\theta(\text{mirror})$ gives
   **equal** energies and the degeneracy survives.
4. **T4 — second phase.** If T3 shows evenness, determine whether the
   committed content supplies an independent CP-odd phase $\varphi$ such that
   $E\sim-K\cos(\delta\theta+\varphi)$ is **not** even, which is what a lifting
   would require.

## 3. Pre-registered kills

- **K1 (voids the run).** If T2 shows $c$ is extension-dependent, gate 526's
  value is not an invariant and everything downstream falls.
- **K2 (kills the A5 chain).** If the vacuum energy is even in $\delta\theta$
  and the committed content supplies no second phase, then the relative
  $\theta$-term **cannot** lift the degeneracy however non-zero $c$ is. A5
  stays open and gates 525/526 must be rescoped from "mechanism exhibited" to
  "discriminating invariant exhibited, mechanism absent".
- **K3 (the good outcome).** If a second phase exists in the committed
  content, the chain closes and A5 merges.

## 4. Declared exits

- **Exit 1 — A5 CLOSES.** Reduction derived, lifting demonstrated; merge.
- **Exit 2 — PHASE-ONLY.** K2 fires. The invariant discriminates but produces
  no energy splitting. **Gates 525/526 require a correction notice**, and A5
  stays in the ledger.
- **Exit 3 — extension failure** (K1).

## 5. Predictions recorded in advance

- **P1.** T1 and T2 pass. The reduction is Stokes and $c$ is
  extension-independent, because $E_6$ is an **even** lattice: the difference
  is $2v^{\mathsf T}w+w^{\mathsf T}Cw\in2\Z$.
- **P2.** **K2 fires.** On a flat connection the $\theta$-term is a pure
  phase. Instanton-induced vacuum energy depends on $\theta$ through
  $\cos$, which is even, so $\pm\delta\theta$ give equal energies. The
  strong-CP sector is the tell: the framework's own $\bar\theta$ enters
  physics only through such a combination.
- **P3.** T4 comes out negative. The committed content's other CP-odd object
  is the boundary $\eta$-ledger, and gate 523 proved it **real** — a real
  quantity supplies no phase. → **Exit 2.**

**If P2/P3 hold, this gate produces a correction to my own gates 525 and 526.**
That is the registered outcome, not a failure of the attempt: the point of
attempting a derivation is to find out whether it exists.

## 6. What this gate does NOT do

- It does not withdraw $c=\tfrac13$. That number is an invariant either way.
- It does not reopen A4 or the strong-CP result.
- It does not claim no mechanism exists — only that the *committed* content
  supplies none, at census strength.

---

*(Everything above this line is fixed before evaluation.)*

---

## 7. Results

*(to be written after execution)*
