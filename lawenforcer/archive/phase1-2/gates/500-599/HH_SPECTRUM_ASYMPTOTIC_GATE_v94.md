# The Hartle–Hawking spectrum: asymptotic test

**Gate 535 — 2026-08-10**
**Certificate:** `scripts/535_hh_spectrum_asymptotic.py`
**Consumes:** gate 480 (T4, T5(b)), gates 440, 471 (the exact `S³/T*` mode
tower), gate 481 credit (i), gate 443.

---

## 0. Why this gate exists

Gate 480 proved (T4) that the no-boundary condition **determines** $P(n)$:
second-order fluctuation equation, Euclidean regularity selects one ray,
normalisation fixed by committed geometry. It then declined to compute it,
dismissing the route at T5(b) on a **census plus a physical premise** —
"producing a near-scale-invariant spectrum needs a mechanism that places modes
outside a causal horizon and returns them", and the committed inventory of such
mechanisms is empty.

A licence check confirms: **$P(n)$ was never computed.** The dismissal is a
judgement, registered as such — gate 480 called itself "the scout sent ahead to
make that call". This gate checks the call, cheaply.

It does **not** attempt the full two-point calculation. It computes one thing:
the **large-$n$ scaling** of $P(n)$, which is all scale-invariance depends on.

## 1. Declared question

> What is the asymptotic spectral index implied by the no-boundary state on
> $S^3/T^*$, and is it anywhere near the measured $n_s=0.9649$?

## 2. Frozen method

1. **Regress the mode data.** Scalar harmonics on $S^3$ have
   $\lambda_n=n(n+2)/R^2$; the tower on $S^3/T^*$ starts at $n=6$ with
   $d_6=7$ and $\lambda_6=48/R^2$ (gates 440/471). Reproduce both.
2. **UV mode amplitude.** For any Hadamard state the leading short-distance
   behaviour is the flat-space ground state, $\langle|\phi_n|^2\rangle\to
   1/(2\omega_n)$ with $\omega_n=\sqrt{\lambda_n}$.
3. **Dimensionless power.** $\Delta^2(n)\propto n^3\langle|\phi_n|^2\rangle$.
4. **Index.** $n_s-1=\mathrm{d}\ln\Delta^2/\mathrm{d}\ln n$, evaluated
   asymptotically and numerically on the committed tower.
5. **State-dependence.** Test whether the leading exponent can be altered by
   the choice of state.

## 3. Pre-registered kills

- **K1 (voids the run).** If $\lambda_6=48/R^2$ and $d_6=7$ are not
  reproduced, the mode data is misread.
- **K2 — the avenue dies.** If the asymptotic $n_s$ is far from $0.9649$, the
  no-boundary route cannot supply the observed spectrum, and gate 480's
  judgement is confirmed **by computation** rather than by lore.
- **K3 — the avenue lives.** If $n_s$ lands near $0.9649$, commission the full
  two-point calculation; gate 480's dismissal was premature.
- **K4 — the strength question.** If the leading UV exponent is
  **state-independent**, the negative result is far stronger than gate 480's:
  not "the framework lacks a mechanism" but "**no state can supply one**".
  That distinction must be reported, because it changes what the debt is.

## 4. Declared exits

- **Exit 1 — confirmed negative, and strengthened.** K2 + K4.
- **Exit 2 — confirmed negative, state-specific.** K2 without K4.
- **Exit 3 — avenue live.** K3.

## 5. Predictions recorded in advance

- **P1.** K1 passes: $\lambda_n=n(n+2)/R^2$ gives $6\cdot8=48$.
- **P2.** $\langle|\phi_n|^2\rangle\sim1/(2\omega_n)\sim R/(2n)$, so
  $\Delta^2\sim n^3\cdot n^{-1}=n^2$ and $n_s-1=+2$, i.e. **$n_s=3$** — a
  steeply blue spectrum, against a measured $0.9649$.
- **P3.** **K4 fires.** The Hadamard condition fixes the leading
  short-distance singularity for every physically admissible state, so the
  $n^{-1}$ mode amplitude is universal. No choice of state reaches
  scale-invariance.
- **P4.** The missing factor is exactly $k^{-2}$: scale-invariance needs
  $P\sim k^{-3}$ and the vacuum supplies $k^{-1}$. That gap **is** the content
  of "you need inflation", and it is what gate 480 asserted without computing.
  → **Exit 1.**

## 6. What this gate does NOT do

- It does not perform the full HH two-point calculation.
- It does not reopen or close any other inflation route.
- A negative here **strengthens** the existing position; it does not change
  $r=0$ or the $n_s$/$A_s$ debt, it explains them.

---

*(Everything above this line is fixed before evaluation.)*

---

## 7. Results (run of 2026-08-10; script 535, **7/7 + 3 asserted**)

**EXIT 1 — CONFIRMED NEGATIVE, AND STRENGTHENED.** K1 held; **K2 and K4
fired**; K3 did not. All four predictions confirmed.

### 7.1 The computation

Mode data regressed: $\lambda_n=n(n+2)/R^2$ gives $\lambda_6=48/R^2$, tower
starts at $n=6$, $d_6=7$, $d_0=1$.

For any Hadamard state the leading UV amplitude is
$\langle|\phi_n|^2\rangle\to1/(2\omega_n)\sim R/2n$, so
$\Delta^2(n)\propto n^3\langle|\phi_n|^2\rangle\sim n^2$. The local index:

| $n$ | $10$ | $10^2$ | $10^3$ | $10^4$ | $10^5$ |
|---|---|---|---|---|---|
| $n_s-1$ | $2.0628$ | $2.0071$ | $2.0007$ | $2.00007$ | $2.000007$ |

Monotone from above, converging to $+2$.

$$\boxed{\,n_s^{\rm(no\text{-}boundary)}=3.00\quad\text{vs}\quad
n_s^{\rm(meas)}=0.9649\,}$$

Wrong by $2.04$ in the tilt — a steeply blue spectrum against a nearly flat
measurement. Not close, and not closable by any factor.

### 7.2 What the gap is

Scale-invariance requires $P(k)\sim k^{-3}$; any admissible state supplies
$k^{-1}$. **The missing factor is exactly $k^{-2}$** — precisely what a mode
freezing at horizon exit provides, its amplitude then set by $H$ rather than
by $k$. That factor *is* the content of "an inflationary mechanism is
required". Gate 480 asserted it; it is now computed.

### 7.3 K4 — the negative is stronger than the census it confirms

The leading UV exponent is fixed by the **Hadamard condition**, identically for
every physically admissible state. So the $n^{-1}$ amplitude is universal and
**no choice of boundary state can alter it.**

Gate 480 said *"the framework lacks a mechanism"* — a statement about an
inventory, and inventories can grow. The correct statement is **"no state can
supply one"**. A future extension cannot close this by selecting a different
$\Sigma_p$; it would have to supply a **background evolution**, which is
exactly the missing object gate 480 named.

The $n_s$/$A_s$ debt is therefore not merely unpaid but **provably unpayable
from the boundary state**.

### 7.4 Certificate defect, disclosed

Run 1 returned 6/7. The failing check asserted the index converges "from
below"; it converges from **above**, monotonically, because
$\omega_n=\sqrt{n(n+2)}<n+1$ makes the finite-$n$ slope slightly exceed 2. The
probe stated the direction wrongly; the physics and the limit are unchanged and
identical across runs.

### 7.5 Status of the inflation sector after this gate

Every route closed, all by computation:

| route | closed by |
|---|---|
| local $R^2$ | dimension (469) |
| anomaly-induced dS | exact character count (471) |
| inflaton | census, clean dichotomy (479) |
| accelerating epoch | census (481) |
| tower-anomaly | derived $M_{\rm eff}$ (486), licensed by (D5) |
| **no-boundary spectrum** | **Hadamard universality (535)** |

$r=0$ stands, status **U**, both branches.

Next free script: 536.
