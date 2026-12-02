# Route A as a positive result — what does one declared connection buy?

**Gate 539 — 2026-08-10**
**Certificate:** `scripts/539_route_a_positive.py`
**Consumes:** sc.510 (Route A not blocked; $\gamma=0$ is the $R^2$ channel
only); sc.512 (the kinetic term is at $a_4$ via $\mathrm{tr}\,\Omega^2$, and
its coefficient); sc.517 (induced-coupling machinery, $T(\mathbf{16})=2$);
gate 426/446 (row 11, the refuted unification); gate 538 (the naturality bound).

**Disclosure:** sc.512 and sc.517 were re-run as reconnaissance *before* this
registration was written, to recover their exact outputs. No new computation
was performed before freezing §§1–4.

---

## 0. Why this gate exists

The programme's Layer 2 currently reads as a pure negative: the metric does not
generate the Pati–Salam connection, closed on five premise-disjoint routes, now
generalised at gate 538. That is accurate but incomplete. sc.510 records
**Route A** — posit an independent $\mathfrak k$-connection, first-order /
Palatini style — as *not blocked* and *the live one*, and sc.512 then computed
its kinetic term exactly. sc.517 computed the induced-coupling machinery and
found it healthy.

Those results are scattered across three certificates and have never been
assembled. Assembled, they would say something the paper does not currently
say: **the connection is one declared field, and once declared, its dynamics is
derived rather than posited.**

Before claiming that, one thing must be checked, and it is why this gate is a
gate rather than an edit.

## 1. Declared question

> Given the $\mathfrak k$-connection as **one declared field**, how much of its
> dynamics does the framework actually derive — and does that derivation
> collide with row 11, the gauge-coupling relation already **refuted at
> ~460σ**?

## 2. Frozen method

1. **Regress the inputs.** Re-run sc.512 and sc.517; require their committed
   determinations to reproduce exactly.
2. **Assemble the positive.** State precisely what is derived given the field:
   existence of the kinetic term, its location in the heat-kernel expansion,
   its sign, its coefficient, and the uniformity of that coefficient over the
   21 directions.
3. **Price the input.** State what "one declared field" costs, in the same
   currency sc.519 used (component count), and compare with the alternatives
   the corpus priced (second $\nu$: sc.509; parton fields: sc.516;
   non-natural $V$: sc.519).
4. **The collision test.** Determine whether the uniform $a_4$ coefficient
   *is* the $g_4=g_L=g_R$ boundary condition of row 11, or is logically
   separable from it.
5. **Scope the claim** to whatever survives step 4.

## 3. Pre-registered kills

- **K1 (voids the run).** sc.512's $\mathrm{tr}_{16}(\Sigma_A\Sigma_B) =
  -4\,\delta_{AB}$ and its $a_4|_{\rm gauge}$ coefficient $-1/3$ must
  reproduce, as must sc.517's charge-1 control $1/(12\pi^2)$ and per-direction
  factor 4. If the inputs do not regress, nothing downstream is assemblable.
- **K2 — THE COLLISION.** If the derived uniform coefficient *is* the
  refuted unification boundary condition, then Route A's "positive" delivers a
  prediction the corpus has already falsified at ~460σ, and the result must be
  scoped down to normalisation-and-sign with the unification consequence
  explicitly disclaimed. *(I expect this kill to FIRE. It is registered because
  the honest outcome is a narrowed claim, not a suppressed one.)*
- **K3 — the input is not cheaper than the alternatives.** If declaring the
  connection costs more than the second-$\nu$ / parton / non-natural-$V$
  escapes already priced and rejected, then Route A is not preferable and
  should not be promoted.
- **K4 — $\gamma=0$ reaches the gauge channel.** sc.510 says $\gamma=0$
  empties only the $R^2$ channel. If it also empties $\mathrm{tr}\,\Omega^2$,
  the kinetic term vanishes and Route A is dead.
- **K5 — the naturality bound applies to the declared field.** Gate 538 bounds
  *natural* connections. If a declared, non-natural connection were still
  caught by that bound, Route A would be blocked by gate 538 and the two
  results would contradict.
- **K6 — sign error.** The coefficient must have the screening sign; a wrong
  sign means a ghost, not a gauge field.

## 4. Declared exits

- **EXIT 1 — unqualified positive.** Dynamics derived, no collision. Promote as
  a co-equal claim.
- **EXIT 2 — qualified positive (narrowed).** Dynamics derived but the
  unification consequence is refuted; claim scoped to existence, location,
  sign, coefficient and uniformity, with the phenomenological consequence
  explicitly disclaimed.
- **EXIT 3 — no positive.** K3, K4 or K6 fires; Route A is not promotable and
  Layer 2 stays a pure negative.

---

## RESULT — EXIT 2, QUALIFIED POSITIVE. 19/19 computed, 2 asserted. K2 fired, as registered.

### What is derived, given the field

| | |
|---|---|
| existence | the kinetic term **is there** for a declared $\mathfrak k$-connection |
| location | at $a_4$ via Gilkey's $30\,\mathrm{tr}\,\Omega^2$ — **not** at $a_2$ via O'Neill |
| sign | Yang–Mills / screening, by **two independent routes** (heat kernel, dispersion) |
| coefficient | $a_4|_{\rm gauge} = -(4\pi)^{-d/2}\tfrac13 F^A_{\mu\nu}F^{A\mu\nu}$ per the $\mathbf{16}$ |
| uniformity | identical over all 21 directions; $\mathrm{tr}_{16}(\Sigma_A\Sigma_B) = -4\,\delta_{AB}$ |
| robustness | $\gamma=0$ does not touch it (that is the $R^2$ channel only) |

So the framework does **not** merely fail to produce a connection. It produces
the group, the representations, and — *given the field's existence* — the
complete normalisation of its dynamics. Only existence is input.

### K2 FIRED — and this is the gate's real content

The uniform coefficient across the three Pati–Salam factors **is** the
statement $g_4=g_L=g_R$ at the matching scale. That is row 11, **refuted at
~460σ** as a running-coupling condition ($\alpha_s(M_t)$: 0.0240 predicted,
0.1083 measured).

They are the same object, not two results. Route A therefore **inherits a
falsified prediction**, and the claim must be stated with the consequence
disclaimed. Gate 446 had already named the only surviving reading — a
**boundary-normalisation identity**, retired as physics, retained as
bookkeeping — and that is precisely what Route A derives.

**Explicitly disclaimed wherever this result is stated:**

- a viable gauge-coupling unification (refuted, ~460σ);
- the *existence* of the connection, which remains one declared input;
- any weakening of gate 538 — the field cannot be metric-built.

### K3 — the price, and a coincidence worth recording

| escape | cost |
|---|---|
| **Route A: declared $\mathfrak k$-connection on $X^4$** | **84 components** |
| non-natural $V$ of rank 10 (sc.519) | 84 components |
| second Lorentz-scalar $\mathbf{16}$ (sc.509) | 32 components |
| parton content $b$ (sc.516) | open-ended new sector |

Route A and sc.519's non-natural-$V$ escape are priced **identically at 84** —
which is not a coincidence but a consistency check: both amount to positing an
independent $\mathfrak k$-connection, and they had better cost the same.
sc.509's second $\mathbf{16}$ is cheaper in raw components but does not by
itself deliver a connection. Route A is the only escape that is a **single
field of known type**.

### K5 — no contradiction with gate 538

Gate 538 bounds connections satisfying **(N1) locality** and **(N2)
Diff-equivariance in the metric**. A declared independent field satisfies
neither hypothesis. The two results divide cleanly: **538 forbids *deriving*
the field; 539 supplies the dynamics of a *declared* one.**

### What this changes for the programme

Layer 2 stops being a pure negative. The honest headline becomes:

> The geometry determines the gauge group and the matter representations, and
> determines the connection's dynamics once the connection is declared. What it
> provably cannot do is generate the connection itself — and that impossibility
> is an instance of a general theorem (gate 538), not a defect of this
> construction.

### Process note

Run 1 came out 7/8 with K1 fired. **The probe was wrong, not the content** —
a single loose regex for `tr_16(Sigma_A Sigma_B)` matched the *off-diagonal*
line (`max |off-diagonal| = 0.00e+00`, correctly zero) and read `0.00` as the
trace. Repaired by splitting it into two probes — off-diagonals vanish **and**
the diagonal is uniformly $-4$ — which is a stricter test than the original.
This is the sixth instance of the documented probe-defect class, and it again
resolved in favour of the content.
