> # ⚠ RETRACTED 2026-08-10
>
> **This gate's Exit 2 is withdrawn. Its conclusion was wrong.**
>
> The gate concluded that `b''` is scheme-dependent and therefore free, so
> `M_eff` was not derived. The framework **declares a fixed local counterterm
> scheme** — clause (D5): *"The subtraction of heat-kernel coefficients is the
> same subtraction used in the local APS/Feynman spectral action. Thus no
> counterterm can be tuned…"* With the scheme fixed by declaration, `b''` is
> determined and gate 486's kill stands.
>
> §7.2 of this document set out that counterargument explicitly and then
> weighted against it on the gates 455/495 precedent. **That precedent was the
> wrong guide:** those are *topology-selective* finite couplings, which a bulk
> heat-kernel subtraction cannot distinguish and which therefore do escape
> (D5). The `R²` gravitational coupling is a *bulk* counterterm and does not.
> The K2 branch was correct and this gate took K3.
>
> **What survives:** the observation that `γ = 0` is automatic (Wess–Zumino
> consistency) and does not reach the tower route, so gate 486's kill rests on
> its numerical leg alone; and the identification of **(D5) as the licence**
> gate 486 never cited. Both are propagated to `rem:SC533-534-tower-reopening`.

# The b′/b″ audit — is M_eff derived or scheme-dependent?

**Gate 533 — 2026-08-09**
**Certificate:** `scripts/533_bpp_scheme_audit.py`
**Consumes:** `scripts/486_meff_derivation.py` (imported by file),
`M_EFF_DERIVATION_GATE_v94.md`, gates 469, 471, 484, 485, 487;
`prop:a4-starobinsky`; prediction row 22.

---

## 0. Why this gate exists

Gate 486 killed the tower-anomaly inflation route and localised the death:

> "fitting 57 e-folds needs $|C''|\ge841$ vs the committed $20.48$ ($\times41$);
> equivalently the $b''$-required plateau is $2.10\times$ the $b'$-fixed one —
> **the $b'$ and $b''$ sectors of the SAME content disagree by exactly the
> killing factor; no knob exists**."

Consistency check on that framing: $H\propto C''^{-1/5}$ and
$2.10^5=40.8\approx41$, so the plateau disagreement and the $C''$ factor are
**one fact in two units**. Fine.

But "the same content disagrees with itself by exactly the killing factor" is a
death certificate **only if $b'$ and $b''$ are the same kind of object**. They
are not obviously so, and this has never been audited.

$b'$ is the Euler ($E_4$) coefficient — the $a$-anomaly, scheme-independent.
$b''$ is the $\Box R$ coefficient, and $\Box R$ is a **total derivative**:
$\int\sqrt g\,\Box R=0$. In ordinary QFT $b''$ is the textbook
scheme-**dependent** coefficient, shiftable by a finite local $R^2$
counterterm.

Gate 486's own STEP 1 derives exactly that shift:
$\beta\!\int\!\sqrt g\,R^2$ has conformal variation $-12\beta\,\Box R$, whence
$\beta_{\rm eff}=-b''/12$ and $M_{\rm eff}^2=-M_{\rm pl}^2/b''_{\rm phys}$.
**That is a one-to-one correspondence between $b''$ and a local $R^2$
counterterm coefficient.**

Against which stands `prop:a4-starobinsky`: the framework's $a_4$ $R^2$
coefficient is $\gamma=0$ **exactly** — the fact that empties local $R^2$
inflation in the first place (sc.249, gate 469).

So the committed content appears to say both that there is no local $R^2$ term
($\gamma=0$) and that there is an effective one with
$\beta_{\rm eff}=-b''/12\neq0$ driving the scalaron.

## 1. Declared question

> Is $b''_{\rm phys}$ a scheme-**independent** consequence of the committed
> content, so that $M_{\rm eff}=1.212\times10^{14}$ GeV is genuinely derived
> and the kill stands — or is it scheme-**dependent**, in which case gate 486
> killed the route on a number the framework does not fix?

## 2. Frozen tests

1. **T1.** Recompute gate 486's STEP-1 factor $-12$ independently.
2. **T2.** Regress the per-field $b''$ values ($4/3$ scalar, $14/3$ Dirac,
   $-232/3$ vector) by importing gate 486's own machinery **by file**.
3. **T3.** Establish whether a finite local $R^2$ counterterm shifts $b''$,
   and by how much. If $b''\mapsto b''-12\beta$ for free $\beta$, it is
   scheme-dependent.
4. **T4.** Determine whether the committed content **fixes** $\beta$. The
   candidate fixer is $\gamma=0$. Decide whether $\gamma=0$ sets
   $\beta_{\rm eff}=0$ (in which case $b''$ should vanish too and gate 486's
   non-zero $b''$ needs an origin), or whether $\gamma$ and $b''$ are
   independent slots.
5. **T5.** Compute the $\beta$ shift that would close the $\times41$ gap, and
   report whether it is of counterterm-plausible size.

## 3. Pre-registered kills

- **K1 (voids the run).** If T2 fails to regress gate 486's per-field values,
  the machinery is misread and nothing may be reported.
- **K2 — the kill stands.** If $b''$ is fixed by the committed content, gate
  486's death certificate is correct as written and the sector stays dead. The
  $b'$/$b''$ "disagreement" is then a genuine internal inconsistency deserving
  its own gate.
- **K3 — the kill is misstated.** If $b''$ is scheme-dependent and the
  framework does not fix it, then $M_{\rm eff}$ is not derived, the route is
  **not dead but underdetermined**, and gate 486 requires a correction notice.
- **K4 — the row-22 consequence, which must be faced either way.** If K3
  fires, prediction row 22 ($r=0$, status **U**) partly rests on a
  scheme-dependent number. Its status must then be reviewed. **A finding that
  reopens inflation also weakens a promoted null; this gate may not report the
  first without the second.**

## 4. Declared exits

- **Exit 1 — derived.** K2. Sector stays dead; b′/b″ inconsistency escalated.
- **Exit 2 — scheme-dependent.** K3 + K4. Correction to gate 486; row 22
  reviewed; the sector's status changes from dead to underdetermined.
- **Exit 3 — regression failure.** K1.

## 5. Predictions recorded in advance

- **P1.** T1 and T2 pass.
- **P2.** T3 shows $b''$ **is** shiftable: gate 486's own STEP 1 is exactly the
  statement that a local $R^2$ counterterm generates $\Box R$ at $-12\beta$.
- **P3.** T4 is the decisive and genuinely uncertain test. Two readings are
  live and I do not know which holds: either $\gamma$ and $b''$ are
  independent slots of the same $a_4$ (in which case $\gamma=0$ does not fix
  $b''$, and K3 fires), or $\gamma=0$ *is* the scheme choice that fixes
  $\beta_{\rm eff}=0$ (in which case gate 486's non-zero $b''$ is inconsistent
  with its own use of $\beta_{\rm eff}=-b''/12$).
  **Both readings damage gate 486's framing**; they differ in whether the
  sector reopens or an inconsistency is exposed.
- **P4.** T5: closing $\times41$ needs $b''$ from $-20.48$ to $\sim-841$, i.e.
  $\beta_{\rm eff}$ from $1.71$ to $\sim70$. Whether that is "plausible" is a
  judgement this gate should report, not adjudicate.

## 6. What this gate does NOT do

- It does not resurrect inflation. Even under Exit 2 the outcome is
  *underdetermined*, not *predicted*, and an underdetermined scalaron mass is
  not a prediction of $n_s$.
- It does not withdraw row 22 — only flags its status for review if K4 fires.
- It does not re-open the $a_6$ or local-$R^2$ routes, which are closed by
  dimension.

---

*(Everything above this line is fixed before evaluation.)*

---

## 7. Results (run of 2026-08-09; script 533, **13/13 + 3 asserted**)

**EXIT 2 — SCHEME-DEPENDENT. K2 did not fire; K3 and K4 fired.** All four
predictions confirmed, including P3, whose outcome I recorded in advance as
genuinely uncertain.

### 7.1 What is established

**T1.** The conversion factor is $-12$, recomputed independently: the
$\omega R^2$ terms cancel ($4$ from the measure, $-4$ from two powers of $R$),
leaving $-12\,\Box R$ per unit $\beta$. So $b''=-12\beta$ **exactly**, and the
map between a local $R^2$ counterterm and the $\Box R$ anomaly coefficient is
one-to-one.

**T2.** Gate 486's machinery regresses: scalar $b''=4/3$, Dirac $b''=14/3$,
$\gamma_v=0$, $\beta_v=-62/360$.

**T3.** $b''$ shifts by $-12\beta$ for arbitrary finite $\beta$. This is gate
486's own STEP-1 relation read in reverse.

**T4 — the decisive test, and P3's uncertainty resolved.** $\gamma=0$ does
**not** fix $b''$. Gate 486's vector block carries $\gamma_v=0$ and a non-zero
$\Box R$ slot ($-36/360$) **simultaneously**: they are independent entries of
the same $a_4$. So the fact that empties local $R^2$ inflation says nothing
about the $\Box R$ coefficient.

**T5.** Closing the $\times41$ gap needs $\beta_{\rm eff}$ from $1.71$ to
$70.08$ — a finite counterterm of order 70, not a tuning to a special value.

### 7.2 What I am claiming, and what I am not

The script's closing verdict is stronger than what this gate can defend, and
the difference matters.

**Defensible:** $b''$ is the scheme-dependent entry of the trace anomaly.
$\Box R$ is a total derivative, $\int\sqrt g\,\Box R=0$, so it contributes
nothing to the integrated anomaly — which is exactly why its coefficient is the
textbook removable one, while $b$ (Weyl$^2$) and $b'$ (Euler) are not.
**Gate 486 treated $b''$ as fixed by the content without establishing that it
is.**

**Not established:** that the framework leaves $\beta$ free. There is a real
counterargument. The spectral action $\Tr f(D\!\!\!\!/\,^2/\Lambda^2)$ with a
committed cutoff function generates specific finite coefficients; if the
framework's declaration of the action is complete — no counterterms beyond what
$f$ supplies — then the scheme *is* fixed and $b''$ with it. On that reading
gate 486's kill stands and the $b'$/$b''$ disagreement is a genuine internal
inconsistency instead.

**What tips me toward K3 rather than K2** is the corpus's own precedent for
exactly this class of object. Gate 455 found that the de Donder cone
coefficient $C_{\rm gh}=-1543/1728\neq0$ requires "a topology-selective finite
point coupling $c_{T^*}(\mu)$ **not fixed by the committed record**", and gate
495 records "$\Delta c_{\rm top}(\mu)$ or a UV bound" as an outstanding action
datum. The programme has already twice found that finite local counterterms are
*not* determined by its committed content. That is not proof for the present
case, but it is the same class of object failing the same way twice.

**So the honest status is:** gate 486's kill rests on an unexamined assumption
which the corpus elsewhere records as false for objects of the same kind.
Whether it fails here is one further, well-posed question.

### 7.3 The successor that settles it

> **Does the committed spectral action, with its declared cutoff function and
> moments, fix the finite local $R^2$ counterterm?**

If yes: $b''$ is determined, gate 486 stands, and the $b'$/$b''$ disagreement
becomes an internal inconsistency needing its own gate. If no: $M_{\rm eff}$ is
underdetermined and the tower-anomaly route is not dead but pending one datum.
Either outcome closes this cleanly, and it is a bounded question.

### 7.4 K4 — the row-22 consequence, faced as registered

Registered in advance: a finding that reopens inflation also weakens a promoted
null, and this gate may not report the first without the second.

**The consequence is real but narrow.** Row 22's $r=0$ has independent legs:
gate 469 (the $a_6$ route closed by dimension), 479 (the inflaton census), and
481 (no early accelerating epoch) do not depend on $M_{\rm eff}$. Those stand.

What is affected is gate 487's **scope extension** — the claim that there is
"no known committed tensor source on **either** branch." That claim rests
specifically on gate 486's kill of the tower-anomaly route. If $M_{\rm eff}$ is
underdetermined, the tower branch has a live candidate again, pending the
counterterm, and $r=0.0037$ on that branch is not excluded.

**Recommended:** row 22 is **not withdrawn**. Its scope note should be
qualified to say the tower-branch closure is conditional on $b''$ being fixed
by the committed record, with this gate cited, until the §7.3 successor
resolves it.

### 7.5 Disclosure

I wrote gate 533's registration expecting P3 to be genuinely uncertain and it
was; the run resolved it against gate 486. But the script's printed verdict
asserts the reopening more firmly than §7.2 supports, and this results section
is the correction. The finding is that **a kill rested on an unexamined
assumption**, not that the assumption is proven false.

Next free script: 534.
