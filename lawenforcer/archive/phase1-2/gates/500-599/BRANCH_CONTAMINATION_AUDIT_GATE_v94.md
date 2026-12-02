> # ⚠ VOID — superseded by gate 531
>
> **This run's criteria failed their own controls (§8). Its K3 finding must not
> be quoted.** The criterion classified by *citation*, but this manuscript
> states analytic hypotheses in *prose*, so it detected no analysis anywhere and
> cleared `thm:finite-action-crepant-ade-closure`, the analytic core.
>
> Re-registered as **gate 531** (§9) with content-based classification and the
> same two controls unchanged. That run's result stands; this one's does not.

# The branch-contamination audit — REGISTRATION BEFORE CLASSIFICATION

**Gate 530 — 2026-08-09**
**Certificate:** `scripts/530_branch_contamination_audit.py`
**Consumes:** `sec:theorem-map` (the status ladder), `sec:k3-ade-closure`,
`pr:relative-topological-closure`, and the Layer-4 theorem chain; gates 502,
522, 528, 529.

---

## 0. Why this gate exists

The reader guide labels the whole "K3/ADE Wilson selection" block, and the
whole "global spectral-action moduli" block, as **branch-local** — derived
inside the determinant-active APS/Feynman class. Gate 529 has just shown that
restriction is *forced* rather than removable, which makes it much more
important to know **how far it actually reaches**.

The suspicion this gate tests: most of Layer 4 does not depend on the branch at
all. It inherits the label from one upstream step and is otherwise lattice,
finite-group and spectral theory.

## 1. Declared question

> For each conclusion in the Layer-4 chain: does its **proof** invoke the
> determinant-active / stable-saddle machinery, or does the branch enter only
> through a **hypothesis** that some other source could supply?

The statement/proof distinction is the entire point and may not be blurred.

## 2. Frozen classification

| code | meaning |
|---|---|
| **A-proof** | the proof body cites analytic branch machinery — genuinely branch-local |
| **A-hyp** | the *statement* cites it, the proof does not — contamination is inherited, and the hypothesis is replaceable by any other source of the same fact |
| **CLEAN** | neither; unconditional given its stated non-analytic inputs |
| **OTHER** | conditional on something that is *not* the branch (recorded separately, not counted as branch contamination) |

## 3. Frozen object list

**Analytic machinery (the "branch" set).** `thm:action-to-ade`,
`thm:bubble-inputs-derived`, `thm:bubble-ale`, `thm:bubble-bps-hyperkahler`,
`prop:bubble-ricci-flat`, `lem:grav-quadratic-positivity`,
`thm:gauge-fixed-SA-coercivity`, `thm:SA-lower-semicontinuity`,
`thm:global-SA-stable-saddle-existence`, `thm:stable-saddle-isolation-mod-sym`,
`thm:global-stable-saddle-selection`, `pr:relative-topological-closure`.

**Chain under audit.** `thm:k3-ade-wilson-link`, `lem:colour-cap-index-three`,
`thm:no-hidden-root-forces-e6-regular`, `thm:boundary-character-glue`,
`thm:regular-z3-k3`, `thm:cover-family`, `thm:finite-action-crepant-ade-closure`.

No object may be added or removed after this registration.

## 4. Pre-registered kills

- **K1 (voids the run).** At least one object must classify **A-proof** — the
  branch has to bite *somewhere*, or the criterion is not detecting analysis at
  all.
- **K2 (voids the run).** `thm:finite-action-crepant-ade-closure` and
  `thm:action-to-ade` must **not** classify CLEAN. They are the analytic core;
  if the criterion clears them it is too permissive.
- **K3 (the finding).** If the majority of the chain classifies **A-hyp** or
  **CLEAN**, the reader guide's block-level label over-states the contamination
  and should be narrowed to the specific steps that carry it.

## 5. Declared exits

- **Exit 1 — label is accurate.** Contamination is pervasive; no change.
- **Exit 2 — label over-states.** Contamination is localised; narrow it, and
  state explicitly which single step carries it.
- **Exit 3 — criterion failure** (K1 or K2).

## 6. Prediction recorded in advance

**P1.** **Exit 2.** The branch enters Layer 4 at exactly one place — the step
supplying "the boundary bubbles are crepant ADE"
(`thm:action-to-ade` / `pr:relative-topological-closure`). Everything
downstream is lattice theory (`A_2^\perp=E_6` in `E_8`, Nikulin gluing),
finite-group theory (McKay; `[T^*,T^*]=Q_8`) and spectral theory
(APS/η), none of which mentions the functional.
`thm:k3-ade-wilson-link` in particular should classify **A-hyp**: its
hypothesis cites `pr:relative-topological-closure`, but its proof is
lattice-only.

**P2.** The practical consequence, if P1 holds: a reader may either accept the
branch-local analytic derivation of ADE-ness, **or** take "the bubbles are
crepant ADE" as a declared input — and the entire discrete sector downstream is
unconditional either way. The branch-locality becomes a statement about *one
replaceable step*, not about the sector.

## 7. What this gate does NOT do

- It does not re-derive anything or change any result.
- It does not remove the branch-local label from the step that genuinely
  carries it.
- **A-hyp is not a weakening.** It is a statement about *where* a dependency
  enters, not about whether it holds.

---

*(Everything above this line is fixed before classification.)*

---

## 8. Results (run of 2026-08-09; script 530) — **EXIT 3, RUN VOID**

**Both K1 and K2 fired. The criterion failed and the run is void.** Its K3
finding is **not** reported and must not be quoted.

| control | requirement | actual |
|---|---|---|
| **K1** | ≥1 object classifies A-proof | **0** — the criterion detected no analysis anywhere |
| **K2** | `thm:finite-action-crepant-ade-closure` ≠ CLEAN | **CLEAN** — the analytic core was cleared |

### 8.1 Diagnosis

The criterion classified by **citation**: whether a statement or proof contains
`\ref{}` to a label in the frozen analytic set. That is blind to the way this
manuscript actually expresses analytic hypotheses.

`thm:finite-action-crepant-ade-closure` states its hypotheses in **prose** —
"*local Euclidean boundary bubbles are Ricci-flat Kähler,
finite-total-curvature, maximal-volume-growth, crepant ALE four-manifolds*" —
and cites nothing. A citation probe cannot see that, so the most analytic
object in the chain came back CLEAN. The controls existed precisely to catch
this and did.

**The prediction P1 may still be right; this run simply cannot establish it.**
`thm:k3-ade-wilson-link` did classify A-hyp with a lattice-only proof, and its
five lattice/finite-group markers were all found — but a criterion that clears
the analytic core cannot be trusted to have classified anything correctly, and
partial credit is not available to a void run.

### 8.2 Disposition

Per the programme's convention for a fired criterion control (gate 502,
Exit E): **revise the criterion and re-register under a new script number.**
The successor is **gate 531**, which classifies by analytic *content* — prose
markers as well as citations — and carries the same two controls unchanged,
so that the same failure would fire again if the revision is still too
permissive.

Gate 530 is retained on the record as a void run. No result, no label change,
and no propagation follows from it.

---

## 9. Gate 531 — the re-registered successor (script 531, **6/7 + 1 asserted**)

Criterion revised to classify by analytic **content** (prose markers as well as
citations), with gate 530's two controls carried over **unchanged**.

**Both controls now pass.** K1 does not fire — 2 objects classify A-proof. K2
does not fire — `thm:finite-action-crepant-ade-closure` classifies **A-proof**,
detected through its prose hypotheses (Ricci-flat, ALE, crepant, finite action,
volume growth). The criterion is adequate.

### 9.1 The classification

| object | class | analytic content found |
|---|---|---|
| `thm:finite-action-crepant-ade-closure` | **A-proof** | stmt: Ricci-flat, ALE, crepant, finite action, volume growth; proof: ALE, crepant, hyper-Kähler |
| `thm:regular-z3-k3` | **A-proof** | "crepant" in statement and in a rigour bracket |
| `thm:k3-ade-wilson-link` | **A-hyp** | statement cites `pr:relative-topological-closure`; proof cites nothing analytic |
| `lem:colour-cap-index-three` | CLEAN | — |
| `thm:no-hidden-root-forces-e6-regular` | CLEAN | — |
| `thm:boundary-character-glue` | CLEAN | — |
| `thm:cover-family` | CLEAN | — |

**K3 fires: 5 of 7 carry no analytic content in their proofs.**

`thm:k3-ade-wilson-link` is the sharpest case and confirms P1: its statement
assumes `pr:relative-topological-closure`, but its proof is lattice and
finite-group theory end to end — all five markers found ($A_2^\perp=E_6$,
discriminant groups, Nikulin gluing, McKay, $T^*/Q_8=\Z_3$).

### 9.2 P1c FAILED, and is recorded as failed

P1c predicted the analytic content would be confined to the ADE-supply step.
`thm:regular-z3-k3` also classified A-proof, so the prediction is wrong **as
registered**.

Diagnosis: both its "crepant" hits are in its *hypothesis* ("Assume
finite-action crepant-ADE completion…") and in a *rigour bracket* ("the
selection is itself derived under the crepant-cap period condition"). Neither
is a proof step — the proof body is a counting identity. On the substance the
object is A-hyp, and the probe over-counted because rigour brackets sit inside
the proof environment.

**The criterion was not revised again to make P1c pass.** Two criterion
revisions have already occurred; a third, tuned until the author's own
prediction succeeds, is precisely the failure mode the controls exist to
prevent. P1c stands as failed, with the diagnosis on the record.

**The conclusion does not depend on it.** K3 fires on the 5-of-7 count, and
that count is unaffected by whether `thm:regular-z3-k3` is A-proof or A-hyp.

### 9.3 Exit 2 — the finding

The block-level branch-local label **over-states the contamination**. Analytic
content is concentrated in the supply of "the boundary bubbles are crepant
ADE". Downstream of that the chain is lattice theory ($A_2^\perp=E_6$, Nikulin
gluing), finite-group theory (McKay, $[T^*,T^*]=Q_8$) and spectral theory
(APS/η) — none of which mentions the functional.

**Consequence, and this is the useful part.** A reader may either accept the
branch-local analytic derivation of ADE-ness, **or** take "the boundary bubbles
are crepant ADE" as a declared input. The discrete sector downstream —
$E_6$, $S^3/T^*$, $\Z_3$, $n_{\rm gen}=3$, the η-ledger, $c=1/3$ — is
unconditional **either way**. Branch-locality is a statement about one
replaceable step, not about the sector.

Combined with gate 529: the branch restriction is *forced* where it applies,
and it applies in one place.

Next free script: 532.

---

## 10. Scouting note — Route 2 ("the branch is the domain of definition")

**Not a gate. A scouting judgement, recorded so the weeks it would cost are
spent knowingly.** Same function as gate 480, which was sent ahead to decide
whether a calculation should be commissioned and returned "no".

**The proposal.** Rather than proving the branch condition holds, argue that
outside it the theory has no definition — the relative determinant does not
exist, so there is no action to extremise. That would convert "branch-local"
from a chosen restriction into a scoping statement.

**What the corpus already supplies.** `sec:spectral-nonpert` is further along
than expected. `prop:spectral-effective` already identifies the one-loop
Euclidean object with $\det(D\!\!\!\!/\,_Y)$, so the determinant *is* the
theory's definition at that order; `thm:krein-jtrace` supplies well-definedness
of the $J$-regularised trace despite $D\!\!\!\!/\,_Y$ being non-elliptic in the
Wick-rotated sector; and the section already asserts UV finiteness in the
spectral sense. The foundation for the argument exists.

**Why it nonetheless does not reach the goal.** The branch condition has
**two** parts:

1. **determinant-active** — the relative determinant exists and is
   non-degenerate;
2. **bounded-sublevel** — the variational problem is well-posed, which is what
   the direct method needs to produce compactness, lower semicontinuity and the
   stable saddle.

Route 2 plausibly reaches (1). **It cannot reach (2).** Bounded sublevel sets
are a *coercivity* statement, and gate 529 has just shown coercivity fails and
cannot be repaired by the only dynamics-preserving freedom available. Existence
of a determinant is not boundedness of an action's sublevel sets; no argument
about the first delivers the second.

**Verdict.** Route 2, even if fully successful, would **not** make Layer 4
unconditional. It would convert half the branch condition from a choice into a
domain and leave the other half — the half gate 529 proved is forced — exactly
where it is. It should be costed as a **presentation improvement**, not as
closing the gap, and it should not be commissioned in the expectation of an
unconditional Layer 4.

**What to do instead.** Gate 531's finding supplies the practical resolution:
offer the reader the input-trade explicitly. Either accept the branch-local
analytic derivation of ADE-ness, or take "the boundary bubbles are crepant
ADE" as a declared input — and the entire discrete sector downstream is
unconditional either way. That is a one-paragraph editorial change and it
delivers, honestly, what weeks on Route 2 would not.
