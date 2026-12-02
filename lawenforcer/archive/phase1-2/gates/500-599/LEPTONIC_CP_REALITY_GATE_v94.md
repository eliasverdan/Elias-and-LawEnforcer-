# Leptonic CP — is the cap map's reality forced, or chosen?

**Gate 540 — 2026-08-10**
**Certificate:** `scripts/540_leptonic_cp_reality.py`
**Consumes:** sc.459 (the committed forward map); sc.472/473 (the forward
image, row 21); sc.527 (rows 8); `thm:theta-phys` + `rem:CKM`; gate 441
(J-real residue class); row 13 (the quark Jarlskog).

**Disclosure written before freezing:** sc.459/472/473/527 and the monolith
were read as reconnaissance. In the course of that reading, a hypothesis I had
formed — *"the framework's reality theorem forces $\delta_{CP}\in\{0,\pi\}$"* —
was **falsified before this registration**: `thm:theta-phys` forces the Yukawas
to be **Hermitian, not real**, and `rem:CKM` states explicitly that generic
Hermitian Yukawas *produce* a non-zero Jarlskog invariant. Row 13 duly carries
a non-zero quark Jarlskog. That correction is what motivates the actual
question below.

---

## 0. Why this gate exists

Two facts sit uneasily together.

1. **The framework is Hermitian, not real, and is CP-violating in the quark
   sector.** `thm:theta-phys` gets $\bar\theta_{\rm tree}=0$ from
   $\sigma$-parity via Hermiticity; `rem:CKM` is explicit that this leaves one
   CKM phase and a non-zero Jarlskog.
2. **The committed neutrino cap map is real symmetric.**
   `459_solar_full_observable_propagation.py:49` builds a real matrix and
   diagonalises with `numpy.linalg.eigh`; `U_CHARGED` is a real rotation. The
   sc.472 constraint grid then attaches **16 discrete sign patterns**, i.e.
   entry phases restricted to $\{0,\pi\}$.

A real PMNS has $J_{\rm lept}=0$ and $\delta_{CP}\in\{0,\pi\}$ identically.
**The monolith says nothing about the leptonic Dirac phase anywhere** — a grep
for it returns no hits, and the predictions ledger carries only the *quark*
Jarlskog (row 13).

Gate 527 did notice the restriction for the *Majorana* phases and correctly
labelled $m_{\beta\beta}$ texture-conditional. The **Dirac** phase was never
treated. And **row 21** — a promoted prediction, $\sin^2\theta_{23}\in
[0.5168,0.5723]$, entirely second octant — is the forward image of the C1–C4
region under exactly this real map.

For a Majorana mass matrix the natural condition is **complex symmetric**
($M=M^T$), not real symmetric. Real symmetric is the CP-conserving slice.

## 1. Declared question

> Is the real-symmetric structure of the committed cap map **forced** by the
> framework, or a **parametrisation choice**? And if a choice, what happens to
> (a) the leptonic Dirac phase, and (b) **row 21's second-octant
> prediction**, when it is relaxed to complex symmetric?

## 2. Frozen method

1. **Establish the restriction.** Compute $J_{\rm lept}$ on the committed map
   over the full C1–C4 grid; confirm it is identically zero.
2. **Establish the silence.** Probe the monolith and the predictions ledger for
   any leptonic-$\delta_{CP}$ statement.
3. **Adjudicate forced-vs-chosen** by reading what the committed theorems
   actually constrain: $\sigma$-parity (Hermitian), gate 441's J-real residue
   class, and the Majorana condition.
4. **Generalise faithfully.** Replace the 16 sign patterns by continuous phases
   on the same four entries, keeping the C1–C4 **magnitude** constraints
   verbatim. Diagonalise via $M^\dagger M$ (Hermitian PSD), which reduces
   *identically* to `eigh(M)` when the phases are real — this is the regression
   anchor, not an approximation.
5. **Push forward** and compare the $s_{23}$ image and the $J_{\rm lept}$ range
   against the committed row-21 interval.

## 3. Pre-registered targets, fixed BEFORE evaluation (numerology guard)

- Row 21 interval: $[0.5168,\ 0.5723]$.
- Committed hit count at the ultra grid: **359**, all normal ordering.
- Real-slice Jarlskog: **exactly 0**.

## 4. Pre-registered kills

- **K1 (voids the run).** The complex code at zero phases must reproduce the
  committed real results *exactly* — the 359-hit count and the row-21 interval
  to the digit. If it does not, the generalisation is not faithful and nothing
  downstream counts.
- **K2 — reality is FORCED.** If a committed theorem forces the cap entries
  real (not merely Hermitian, not merely J-real), then $\delta_{CP}\in\{0,\pi\}$
  is a genuine prediction and should be promoted as a new ledger row.
- **K3 — RELAXING DESTROYS ROW 21.** If the phase-marginalised $s_{23}$ image
  escapes the second octant, row 21 is an artifact of an undeclared reality
  restriction and **must be rescoped**. This is the outcome that costs the
  programme something, and it is why the gate is worth running.
- **K4 — relaxing leaves row 21 intact.** If the image stays inside the second
  octant, row 21 is *strengthened*: it survives a restriction it never
  declared.
- **K5 — structure confusion.** Majorana matrices are complex *symmetric*;
  Dirac/Yukawa matrices are Hermitian under $\sigma$. If the script imposes
  Hermiticity on the Majorana cap matrix, or symmetry on the Yukawas, the
  generalisation is wrong. Explicit check that $M=M^T$ and $M\ne M^\dagger$
  generically.
- **K6 — $\bar\theta$ collision.** The strong-CP result must not be disturbed.
  Complex *Majorana* entries are in the lepton sector and do not enter
  $\arg\det M_q$. Explicit check that the quark-sector chain is untouched.

## 5. Declared exits

- **EXIT 1 — reality forced.** K2 fires: promote $\delta_{CP}\in\{0,\pi\}$,
  $J_{\rm lept}=0$ as a new falsifiable row (DUNE/Hyper-K).
- **EXIT 2 — chosen, row 21 survives.** K4 fires: record the restriction, note
  that row 21 is robust to it, and state the leptonic phase as *unconstrained*
  rather than predicted.
- **EXIT 3 — chosen, row 21 does not survive.** K3 fires: row 21 must be
  rescoped or withdrawn, and the reality restriction declared wherever the cap
  map is used.
- **EXIT 4 — mixed/indeterminate.** Record and name a successor.

---

## RESULT — EXIT 3. 13/13 computed, 3 asserted. **K3 FIRED.** Row 21 must be rescoped.

### K1 — the regression is exact

| check | result |
|---|---|
| `forward_complex` at phases $\in\{0,\pi\}$ vs the committed real map | agree to **6.6e-12** elementwise, 4 observables × 6 permutations |
| ultra-grid hit count | **359**, exactly as committed (19,245,600 evaluations) |
| row-21 interval | **[0.51682, 0.57226]**, to the digit |
| ordering census | **359/359 normal**, as committed |
| $J_{\rm lept}$ on the real slice | **0 identically** (max 2.4e-13) |

The generalisation contains the committed computation; it does not approximate
it.

### K2 did NOT fire — reality is a choice, not a theorem

`thm:theta-phys` forces the Yukawas **Hermitian** via $\sigma$-parity, and
`rem:CKM` states outright that generic Hermitian Yukawas *produce* a non-zero
Jarlskog — which row 13 duly carries for the quarks. Gate 441's J-reality
constrains the residue algebra, not the argument of a Majorana cap entry. And
for a Majorana mass matrix the natural condition is complex **symmetric**
($M = M^T$, verified; $M \ne M^\dagger$ generically, verified).

**Nothing in the corpus forces the cap entries real.** The 16 sign patterns of
sc.472 are entry phases restricted to $\{0,\pi\}$ — an undeclared restriction.

### The silence, quantified

A probe for every spelling of the leptonic Dirac phase returns **zero hits in
the 449-page monolith**, and the predictions ledger carries **zero**
leptonic-phase rows.

### K3 FIRED — the decisive result

Relaxing the 16 signs to continuous phases, with the C1–C4 **magnitude**
constraints unchanged (39,375,000 complex evaluations, 21,875 magnitude points
× 300 phase draws × 6 permutations):

| quantity | real slice (committed) | continuous phases |
|---|---|---|
| $s_{23}$ image | $[0.5168,\ 0.5723]$ | $\mathbf{[0.4759,\ 0.5647]}$ |
| first octant | **excluded** | **reached: 18 hits** |
| $\|J_{\rm lept}\|$ | $0$ identically | $[0.0014,\ 0.0345]$ |

**The first-octant population is robust, not a boundary artifact:** 18 hits
below $0.5$, of which **15 are clear of the boundary by $\ge0.005$**, with
minimum $0.4759$ — some $0.024$ below the octant line, far outside numerical
noise. Median first-octant value $0.4883$.

**Row 21's testable content was the octant.** That content does not survive.

### The evidence asymmetry, which is what makes this sound

The real slice is a **subset** of the complex set, so relaxing can only enlarge
the reachable image. Sampling can therefore *miss* first-octant points but can
never *invent* them: **finding one is proof that one exists; failing to find one
proves nothing.** Only the existence direction is graded, and it is the
direction the conclusion rests on.

This also means one thing must **not** be read from the table: the relaxed
image's upper end ($0.5647$) sitting below the committed $0.5723$ is a
**sampling artifact**, not a finding — the true relaxed image necessarily
contains the exhaustively-enumerated real slice.

### What survives

$83.9\%$ of relaxed hits remain in the second octant, so a *preference*
persists. But row 21 was explicitly promoted as **the support of a forward
image, not a likelihood**, and as a support statement the first-octant
exclusion is false. Converting the residual preference into a claim would
require a measure on phase space that the programme does not have, and would be
a different row with a different status.

### K6 — strong CP untouched

The varied entries are lepton-sector Majorana entries; $\arg\det M_q$ runs over
the quark mass matrices, which this gate does not touch. $\bar\theta$ is
unaffected.

### Required propagation

1. **Row 21 rescoped** — the second-octant/first-octant-excluded claim does not
   hold once the undeclared reality restriction is lifted.
2. **Declare the restriction** wherever the cap map is used (sc.459, 472, 473,
   527), as gate 527 already does for the Majorana phases in $m_{\beta\beta}$.
3. **Row 8** ($\Sigma$, $m_{\beta\beta}$, $m_\beta$) comes from the same real
   map and is **not** re-derived here. Its exposure is the same in kind and is
   named as the immediate successor.
4. **$J_{\rm lept}$ is unconstrained** by the committed framework and must not
   be quoted as a prediction in either direction.

### Process note

Run 1 fired K3 on a **single** sampled point $0.0013$ below the octant line —
too thin to rescope a promoted row, and I did not accept it. The scan was
enlarged (5,070 → 21,875 magnitude points; 7.9M → 39.4M evaluations) and a
robustness criterion — at least 5 hits clear of the boundary by 0.005 — was
fixed *before* re-evaluation. Run 1 also contained a containment check of mine
comparing an exhaustive enumeration against a sample; it was ill-posed, and was
removed and replaced by the asymmetry argument above rather than being reported.
