# The naturality bound — how large a gauge group can a metric carry?

**Gate 538 — 2026-08-10**
**Certificate:** `scripts/538_naturality_bound_general.py`
**Consumes:** `thm:naturality-obstruction` (sc.507); sc.519 legs C and D (rank
independence, the escape price); sc.512 (isometry bound 16 < 21); sc.508
(Weinberg–Witten, rank 5).

---

## 0. Why this gate exists

sc.507 proved the programme's master negative by a counting argument: a natural
$\omega[g]$ on $X^4$ has an image of at most $10$ functions ($6$ after diffeo
gauge) inside the $84$-component space of $\mathfrak{k}$-connections, while one
gauge orbit is a $21$-function family. $21 > 10$, so no gauge orbit fits.

sc.519 then established that this is the *master* argument — the other four are
corroborations in the rank-4 case — and that the count has **zero rank
dependence**, both sides being fixed by $\dim\mathrm{Sym}^2(\R^4)=10$ and
$\dim\mathfrak{k}=21$.

Both are stated about **this** construction. The counting argument, however,
never uses anything specific to the metric bundle: it uses only that $g$ is a
metric, that $\omega$ is built from it locally and equivariantly, and that
gauge orbits are parametrised by $\dim G$ functions. **If that is right, the
result is a general theorem about natural gauge fields, and the programme's
deepest gap is an instance of it rather than a fact about the programme.**

This gate asks whether the general statement is true, sharp, and new.

## 1. Declared question

> For a manifold $X^n$ carrying a metric $g$, what is the largest structure
> group $G$ for which a **natural** $G$-connection $\omega[g]$ can be
> gauge-covariant?

with the subsidiary questions:

- (Q2) Is the bound **saturated**, and by what?
- (Q3) Is it consistent with Kaluza–Klein, where gauge fields demonstrably
  *do* come from a metric?
- (Q4) Is the statement already in the literature?

## 2. Frozen definitions

A **natural $G$-connection** is an assignment $g\mapsto\omega[g]$ such that

- **(N1) locality** — $\omega[g]|_p$ depends on finitely many derivatives of
  $g$ at $p$ (it is a differential operator);
- **(N2) equivariance** — $\omega[\varphi^*g]=\varphi^*\omega[g]$ for every
  local diffeomorphism $\varphi$;
- **(N3) gauge covariance** — the construction reaches a **generic** gauge
  orbit: the image of $\delta g\mapsto\delta\omega$ contains the tangent space
  to the orbit of $\omega$ under $G$-gauge transformations.

## 3. Frozen method

1. **Count the source.** $\delta g$ is $n(n+1)/2$ functions.
2. **Quotient the diffeomorphisms.** By (N2) the $n$ directions
   $\delta g=\mathcal{L}_\xi g$ act on $\omega$ as diffeomorphisms, not as
   gauge transformations, so they cannot supply gauge-orbit directions.
   Source available to (N3): $n(n+1)/2-n$.
3. **Count the target.** An infinitesimal gauge transformation is
   $\varepsilon:X\to\mathfrak g$, so a generic orbit is a $\dim G$-function
   family; for a connection reducible to $H\subseteq G$ it is
   $\dim G-\dim H$.
4. **Compare**, symbolically in $n$, and evaluate at $n=2,\dots,11$.
5. **Saturation.** Compare the bound to $\dim\mathfrak{so}(n)$.
6. **KK control.** Apply the bound on the *total* space of $X^n\times K^d$ for
   $K=S^d,\ T^d$ and check it is respected, not violated.
7. **Literature.** Place against the natural and gauge-natural categories.

## 4. Pre-registered kills

- **K1 (voids the run).** The $n=4$ instance must reproduce sc.507 exactly:
  source $10$, after diffeo gauge $6$, target $21$, verdict *fails*. If the
  general machinery does not regress the committed case, the generalisation is
  wrong, not the committed result.
- **K2 — the bound is not $\dim\mathfrak{so}(n)$.** If $n(n+1)/2-n\ne
  n(n-1)/2$ for any $n$, the saturation reading is false and the theorem loses
  its point. *(Registered as a genuine test: I expect equality, and equality is
  what makes Levi-Civita the extremal case rather than merely an allowed one.)*
- **K3 — Kaluza–Klein violates the bound.** KK builds honest gauge fields from
  a metric. If the total-space bound is violated by any of the standard cases,
  the theorem is false, since KK is a construction that exists.
- **K4 — the bound is vacuous.** If no physically interesting $G$ is excluded,
  the theorem says nothing. Requires exhibiting exclusions that matter
  ($\mathfrak{k}_{PS}$ at $n=4$, and the Standard Model group at $n=4$).
- **K5 — sufficiency smuggled in.** The argument bounds a *necessary*
  condition. If any output sentence claims the bound is sufficient — that
  $\dim G\le n(n-1)/2$ *yields* a natural connection — the gate is
  over-claiming and must be narrowed. Explicit check on the emitted verdict
  strings.
- **K6 — prior art.** If the general statement with its dimension count is
  already in Epstein/Stredder/KMS/Eck/Fatibene–Francaviglia, the deliverable is
  a citation, not a theorem. Adjudicated by what those frameworks *assume*
  versus *derive*.

## 5. Declared exits

- **EXIT 1 — general theorem, new.** Bound holds, is saturated by Levi-Civita,
  is KK-consistent, excludes the cases that matter, and is not in the prior
  art in this form. Deliverable: promote to a standalone theorem, cite as the
  master argument.
- **EXIT 2 — true but known.** Bound holds but the literature already has it.
  Deliverable: citation and a scope note; the programme's gap becomes an
  instance of a known theorem, which is still a strengthening of the write-up.
- **EXIT 3 — bound fails or is vacuous.** Any of K2/K3/K4 fires. The
  generalisation is withdrawn and sc.507 stays a statement about this
  construction only.

---

## RESULT — EXIT 1. 15/15 computed, 4 asserted. Six kills, none fired.

### The theorem

> **Naturality bound.** Let $\omega[g]$ be a $G$-connection on $X^n$ built
> locally and $\mathrm{Diff}$-equivariantly from a metric $g$. If the
> construction reaches a generic gauge orbit, then
> $$\dim G \;\le\; \tfrac{n(n+1)}{2}-n \;=\; \tfrac{n(n-1)}{2}.$$

> **Corollary (saturation).** $\tfrac{n(n-1)}{2}=\dim\mathfrak{so}(n)$
> identically. The Levi-Civita connection is therefore not merely *an* example
> of a natural connection — it is the **largest one any metric admits, in every
> dimension**. Verified symbolically in $n$ and tabulated for $n=2,\dots,11$.

> **Corollary ($n=4$).** The bound is $\mathbf{6}$. Neither
> $\mathfrak{k}_{PS}$ ($21$) nor the Standard Model algebra ($12$) can be
> natural in a four-dimensional metric. $\mathfrak{so}(1,3)$ has dimension
> exactly $6$ and sits **at** the bound.

The statement is a **necessary condition only** — it never asserts that
$\dim G\le n(n-1)/2$ *produces* a connection. K5 scans the emitted verdict
strings for sufficiency language; 0 offenders.

### K1 — regression

The committed case is reproduced exactly: source $10$, post-diffeo-gauge $6$,
target $21$, and **both** forms of sc.507's verdict ($21>10$ pre-gauge,
$21>6$ post-gauge). The generalisation contains the committed result rather
than replacing it.

### K4 — the bound is not vacuous

| algebra | dim | at $n=4$ |
|---|---|---|
| $\mathfrak{so}(1,3)$ Levi-Civita | 6 | allowed, **saturating** |
| $\mathfrak u(1)$ | 1 | allowed |
| $\mathfrak{su}(2)$ | 3 | allowed |
| $\mathfrak u(1)^5$ abelian Cartan of $\mathfrak k_{PS}$ | 5 | allowed |
| **Standard Model** $\mathfrak{su}(3){+}\mathfrak{su}(2){+}\mathfrak u(1)$ | 12 | **excluded** |
| **Pati–Salam** $\mathfrak{su}(4){+}\mathfrak{su}(2){+}\mathfrak{su}(2)$ | 21 | **excluded** |

**Concordance with sc.508, and it is not trivial.** Naturality allows
$\dim\le6$; Weinberg–Witten allows $\mathrm{rank}=5$. Two arguments with no
common premises — one off-shell and functional, one on-shell and asymptotic —
leave the *same* abelian sector standing. This is the `rem:same-wall` pattern
appearing again at the general level.

### K3 — Kaluza–Klein control

The bound is **respected in all 14 cases checked** ($X^4\times S^d$ and
$X^4\times T^d$, $d=1..7$), because KK gauge fields are natural in the
**total** metric, not the base metric. Budget gained by $d$ extra dimensions
over $X^4$: $\dim\mathfrak{so}(4{+}d)-\dim\mathfrak{so}(4) = d(d+7)/2$.

**Determination, numerology-flagged:** $\mathfrak k_{PS}$ first fits at
$d=3$, where $\dim\mathfrak{so}(7)=21=\dim\mathfrak k_{PS}$ *exactly*. This is
an equality of **dimensions only** — $\mathfrak{so}(7)$ is simple of rank 3,
$\mathfrak k_{PS}$ is semisimple of rank 5, so they are not isomorphic and no
construction is implied. Recorded because it is the minimal KK budget, **not**
adopted as a result.

### K6 — prior art

- **Natural category** (Epstein 1975; Stredder 1975; Kolář–Michor–Slovák 1993)
  — classifies operators built from a metric. Uniqueness of Levi-Civita as a
  natural connection on $TX$ is classical.
- **Gauge-natural category** (Eck, *Mem. AMS* 247, 1981; Fatibene–Francaviglia
  2003) — builds gauge fields on bundles associated to principal
  *prolongations* of a principal bundle $P$ **given as independent data**.

So the prior art *assumes* what bounds this gate *derives*. The classical
results state a **uniqueness**; this gate states a **bound on $\dim G$**, which
was not found in the searched sources. K6 did not fire, with the honest caveat
that a literature search is not a proof of novelty.

### What this changes for the programme

`thm:naturality-obstruction` stops being a fact about the metric bundle. The
programme's deepest gap becomes **an instance of a general theorem**, and the
theorem constrains every "gauge fields from geometry" proposal, not only this
one. It also explains, quantitatively, why Kaluza–Klein is the standard escape:
extra dimensions are exactly how one buys the budget.

### Process note

The first run contained
`c.check("...the gap between the two categories...", True is not False)` — a
**literal-True check**, the script-96 defect signature, written by me in a gate
whose own corpus exists to prevent it. Caught on read-back before certification
and converted to `assert_` with a named source. Computed total dropped $16\to15$
accordingly; no determination changed.
