> # ⚠ RETRACTED 2026-08-10
>
> **This gate's Exit 1 is withdrawn. Its premise fails.**
>
> The one-parameter sector constructed here presupposed that `M_eff` is free.
> It is not: clause **(D5)** declares a fixed local counterterm scheme, which
> fixes `b''` and hence `M_eff`. Gate 533, on which this gate rested, is
> retracted; gate 486's kill stands; **row 22 reverts to `r = 0`, status U,
> both branches**, and gate 484's "zero adjustable parameters" stands as
> originally written.
>
> **Two corrections from this gate survive and are kept:**
> 1. `f₆/f₅ = 1.29606(10)` **is** computed and rigid
>    (`prop:physical-spinor-moments`, insertion-independent, whole convex
>    family in `[1.12244, 1.29606]`), so the "not yet derived" wording of
>    `sec:scope-params` is stale as to its *value*.
> 2. `f₆/f₅` belongs to the **Plancherel** route, not the tower route.
>    Identifying it with the `R²` counterterm — as §Q1 of this gate did — was
>    an error, and the Q1 sweep therefore checked the wrong object.

# The sector with M_eff free — REGISTRATION BEFORE EVALUATION

**Gate 534 — 2026-08-09**
**Certificate:** `scripts/534_free_meff_sector.py`
**Consumes:** gates 471, 479, 481, 483, 484, 485, 486, 533; `sec:scope-params`
("Cutoff function shape"); `prop:a4-starobinsky`; row 22.

---

## 0. Why this gate exists

Gate 533 established that $b''$ is scheme-dependent and that the framework's
own scope section declares the cutoff-function shape ($f_6/f_5$) **not derived
from first principles** — on the explicit grounds that there is "no such
consumer" for a Starobinsky mass. The tower-anomaly arc built that consumer.

So $M_{\rm eff}$ is not determined by the committed record. This gate asks what
the sector looks like when that is admitted.

## 1. Declared questions

> **Q1.** Does *anything else* in the committed record fix $f_6/f_5$,
> equivalently the finite local $R^2$ counterterm?
>
> **Q2.** With $M_{\rm eff}$ treated as the one free parameter it is, what does
> the sector predict, and how many parameters buy how many outputs?

## 2. Frozen method

R²-class relations, standard and not fitted:
$$n_s=1-\tfrac2N,\qquad r=\tfrac{12}{N^2},\qquad
A_s=\frac{N^2}{24\pi^2}\frac{M_{\rm eff}^2}{M_{\rm pl}^2}.$$

1. **Candidate sweep for Q1.** Enumerate every committed object that could fix
   the shape — the determinant stack, the derived scale ratios, $\gamma=0$,
   the anomaly content — and check each.
2. **Fix the parameter from $n_s$.** Solve $n_s^{\rm meas}=1-2/N$ for $N$.
3. **Predict $r$** from that $N$. This is an output, not an input.
4. **Compute the $M_{\rm eff}$ that $A_s$ requires**, and compare against the
   content-derived peak cap of gate 484. The cap comes from $H_{\rm peak}$,
   which gate 471 obtained from an exact $S^3/T^*$ character count — content,
   not scheme.
5. **State the parameter ledger explicitly:** parameters in, observables out.

## 3. Pre-registered kills

- **K1 (voids the run).** The relations must regress gate 484's published
  numbers ($n_s=0.9649$, $r=0.0037$, $A_s\le8.27\times10^{-10}$,
  $M_{\rm eff}=3.01\times10^{13}$ for exact $A_s$). If not, the formulas are
  wrong.
- **K2 — Q1 comes out positive.** If something *does* fix the shape, gate 533's
  Exit 2 is overturned, $M_{\rm eff}$ is derived after all, and gate 486's kill
  stands. Report and stop.
- **K3 — the sector still fails.** If, with $M_{\rm eff}$ free, $A_s$ misses
  the content-derived cap by more than gate 484's declared 0.5-dex band, the
  route dies again — this time on a constraint that is *not* scheme-dependent.
- **K4 — the honesty kill.** Gate 484 claimed "zero adjustable parameters".
  If this gate fixes $M_{\rm eff}$ from $n_s$, that claim is **false** and must
  be retracted in the same breath as any revival is reported. A one-parameter
  model that reproduces $n_s$ by construction has not predicted $n_s$.

## 4. Declared exits

- **Exit 1 — sector revives as a one-parameter model.** $n_s$ fixed by
  construction, $r$ predicted, $A_s$ within band.
- **Exit 2 — sector dies on a scheme-independent constraint.** K3.
- **Exit 3 — shape is fixed after all.** K2; gate 533 overturned.

## 5. Predictions recorded in advance

- **P1.** K1 passes.
- **P2.** Q1 negative: nothing fixes the shape. The determinant stack fixes
  the *absolute cutoff* $\Lambda$ and the scope section says in terms that it
  does not fix the shape; $\gamma=0$ was shown at gate 533 not to fix $b''$.
- **P3.** $N=57.0$ from $n_s$, hence $r=12/57^2=0.00369$ — reproducing gate
  484's $r$ as an *output* of the one fixed parameter.
- **P4.** $A_s$ requires $M_{\rm eff}=3.01\times10^{13}$ GeV against a cap of
  $1.891\times10^{13}$ — a factor $1.59$, i.e. $0.20$ dex, **inside** the
  declared band. So K3 does **not** fire and the sector survives.
- **P5.** K4 **fires**. Gate 484's "zero adjustable parameters" is false once
  $M_{\rm eff}$ is admitted as free, and this gate must say so.
  → **Exit 1, with K4's retraction attached.**

## 6. What this gate does NOT do

- It does not claim inflation is derived. A one-parameter fit reproducing
  $n_s$ is not a derivation of $n_s$.
- It does not restore gate 484's parameter count or gate 486's kill.
- It does not re-open the $a_6$ or local-$R^2$ routes, closed by dimension.

---

*(Everything above this line is fixed before evaluation.)*

---

## 7. Results (run of 2026-08-09; script 534, **12/12 + 2 asserted**)

**EXIT 1 — ONE-PARAMETER SECTOR, WITH K4'S RETRACTION ATTACHED.** K2 and K3 did
not fire; K1 held; **K4 fired.** All five predictions confirmed.

### 7.1 Q1 — nothing fixes the shape

Four candidates, all negative: the determinant stack fixes the *absolute*
cutoff and the scope section says in terms that it does not fix the shape;
$\gamma=0$ was shown at gate 533 not to fix $b''$; the derived scale ratios
carry no moment information; gate 471's content count fixes $H_{\rm peak}$, not
the counterterm.

The decisive citation is the framework's own: `sec:scope-params` states the
ratio $f_6/f_5$ "is not yet derived from first principles … **It does not
control a Starobinsky mass or scalar amplitude, since there is no $R^2$ term at
$a_4$ order and so no such consumer.**" The 483–486 arc **built that
consumer**, invalidating the premise that licensed leaving the shape underived.
Gate 533's Exit 2 stands.

### 7.2 The sector, with one parameter admitted

| quantity | status | value |
|---|---|---|
| $M_{\rm eff}$ | **the one free parameter** | fixed from $n_s$ |
| $N$ | consequence | $56.98$ |
| $n_s$ | **input, not output** | $0.9649$ by construction |
| $r$ | **PREDICTED** | $\mathbf{0.0037}$ |
| $A_s$ | one-sided | $0.41$ dex short of the cap — **inside** the declared $0.5$-dex band |
| $T_{\rm rh}$ | gate 485 | $1$–$2\times10^9$ GeV, inside the pre-existing leptogenesis window |

K1 regressed all four of gate 484's published numbers exactly, including the
$M_{\rm eff}=3.013\times10^{13}$ GeV that exact $A_s$ requires.

**K3 did not fire, and this matters.** The $A_s$ constraint runs against
gate 484's peak cap, which descends from $H_{\rm peak}=5.828\times10^{13}$ GeV
— gate 471's *exact character count* on $S^3/T^*$. That is **content-derived,
not scheme-derived**, so it is untouched by gate 533. The sector had to survive
a constraint that the counterterm freedom cannot move, and it does: $0.41$ dex,
inside the band gate 484 itself declared.

### 7.3 K4 — the retraction, which travels with the revival

Gate 484 claimed the arc had **"zero adjustable parameters."** That is false
once $M_{\rm eff}$ is admitted as free, and the claim is retracted here.

A one-parameter model that reproduces $n_s$ by construction **has not predicted
$n_s$.** What it predicts is $r$, and — at one-sided $0.41$ dex — $A_s$. That
is a weaker and more honest claim than the arc originally made, and it replaces
it rather than sitting alongside it.

### 7.4 What now stands

**Gate 486's kill does not survive gate 533. Gate 484's parameter count does
not survive this gate.** What is left is neither the derivation the arc claimed
nor the death 486 recorded:

> a **one-parameter inflation sector** on the tower branch, with $n_s$ fixed by
> construction, $A_s$ in-band, reheating concordant, and a **falsifiable
> $r=0.0037$**.

### 7.5 The consequence gate 485 already anticipated

Gate 485 recorded, before any of this: *"a B-mode detection at $r\sim0.004$
would empirically select the tower/global branch (the G-vs-L fork becomes
decidable)."*

That is now the sector's actual content. The **local** branch predicts $r=0$
on legs untouched by any of this (gates 469, 479, 481). The **tower** branch
predicts $r=0.0037$ at one parameter. **LiteBIRD discriminates between them.**

Row 22 should be restructured accordingly: not a single null, but a
**branch discriminator** — which is a stronger and more useful prediction than
either branch alone, and it costs nothing to state, because both numbers were
already computed.

Next free script: 535.
