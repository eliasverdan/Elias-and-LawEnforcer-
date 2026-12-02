# The "imported compact K3 spin^c index theorem" — decomposition and reduction

**v94, 2026-06-29.** Addresses the open-scope item "the compact K3 index theorem is imported as an
input" (honest-scope §(ii), ledger "Foundations" line, Zenodo limitations). New committed script:
**151** (16/16). Companion to the I3 result (`INPUT3_COLOUR_E8_LOCUS_v94.md`).

> **One-line verdict.** The label "imported K3 index theorem" **overstates the assumption**. The
> generation count `3` decomposes into standard mathematics (the spin^c index formula) + already-
> derived in-programme data + one residual number `σ(K3)=−16`, which is the signature of the *same*
> K3 lattice `Λ_K3 = E₈(−1)²⊕3H` that input **I3** (colour `A₂⊂E₈`) already commits to. So the K3
> index is **not a fourth foundational input**: it collapses into I3 plus standard index theory, and
> the count `3` becomes a **theorem given the K3-type completion**, not an imported black box. The
> only genuine residual — the *existence* of the compact spin^c completion — is the same "two
> geometries" bridge already accounted for (sc.118), standard APS practice, not an index-theorem
> assumption. **Result: the import is reduced and reclassified (a real shrink of the stated input
> list); not full closure, but the index theorem is struck as a separate item.**

---

## 1. What is actually imported

The kinematic core gives **one** algebraic `Spin(10)` **16** (one chiral generation, `Δ⁺`,
`thm:one-gen`). The count is lifted to three by the compact K3 spin^c index
(`thm:austermann-k3-index`):

```
   ind_{K3}(D_L) = (c₁(L)² − σ(K3)) / 8 = (8 − (−16)) / 8 = 3.
```

The paper records this honestly as an *imported input theorem* (honest-scope §(ii); ledger
"Foundations"). But "the K3 index theorem" is not one opaque object — it is a sum of pieces with
very different status.

---

## 2. Decomposition (script 151, parts A–D)

| Atom | Status |
|---|---|
| the spin^c index **formula** `(c₁²−σ)/8` (Atiyah–Singer / APS, `\cite{APS1975}`) | **standard mathematics** — not a programme assumption |
| boundary η-ledger on `S³/T*` (`η(χ₀)=167/144`, `η(χ₁,₂)=−25/144`, `ρ=−4/3`) | **derived in-programme** (`lem:exact-eta-ledger`, sc.88, from the η-defect formula; only the per-element Dirac defect on `S³` is standard Gilkey/APS-II) |
| `E₆` cap APS-transparency (`ind_P=0`, `h=0`) + index localization on the Wilson complement `W` | **derived** (`thm:k3-index-localization`, Weitzenböck on ALE hyperkähler, sc.89/90) |
| `c₁²=8` / per-sector `c_k²=−8` (root-norm class selection) | **derived** (sector-triple, `thm:period-fixed-selection`, sc.91–96) |
| `Z₃` sector structure → regular rep → count `3` | **derived** (`thm:regular-z3-k3`, `prop:character-confinement`) |
| **`σ(K3) = −16`** | the **only** residual; `= signature of H²(K3) = Λ_K3 = E₈(−1)²⊕3H` |

**Five of the six atoms are standard math or already proved in this programme.** The count is
verified two independent ways (script 151B): the closed total `(8+16)/8=3`, and the `Z₃`
sector-triple `3×(−8+16)/8 = 3`. The boundary side is genuinely computed — `ρ=−4/3` exactly, and the
`E₆` cap is transparent because its bulk fraction `c₁²|_cap/8 = −2/3` is cancelled by `−ρ/2 = +2/3`
(script 151D).

---

## 3. The key reduction: `σ(K3)=−16` is the I3 lattice, not a new input

The single K3-specific number is `σ(K3) = −16`. It is the signature of `H²(K3)` with the intersection
form, which **is** the K3 lattice `Λ_K3 = E₈(−1)²⊕3H` (Nikulin), of signature `(3,19)`, so
`σ = 3 − 19 = −16` (script 151A, computed from the same Gram matrix as scripts 95/96/148). This is
**the same lattice** that input **I3** (colour `A₂⊂E₈`) already commits to — the colour `A₂`, its
`E₆` complement, the second `E₈`, and the `3H` base all live in `Λ_K3`. The signature is fixed by the
lattice (`b₂⁺=3=1+2p_g`, `b₂⁻=19`; script 151C); there is no freedom to tune it.

**Consequence.** The "two imports" — I3 (colour placement) and the K3 index — are **not
independent**. Both rest on a single geometric statement: *the spin^c index completion is K3-type
(`H² = Λ_K3`, `σ = −16`)*. Given that one statement, the generation count `3` is a **theorem**:
standard index formula `+` derived `c₁²=8` `+` `σ=−16` from the lattice `+` proved cap-transparency
and η-ledger. There is no separate "imported index theorem."

This is exactly parallel to the I3 reduction: just as I3 collapses to "observed `SU(3)` + 3
generations," the K3 index collapses into "the K3-type completion (= the I3 lattice)."

---

## 4. How far down does it go? The residual

The two *global* numbers entering the count are both accounted for **without** a separate import:

- `σ = −16` — the I3 lattice signature (§3);
- `c₁² = 8` — derived by the sector-triple action selection within `Λ_K3` (sc.91–96), **not**
  fixed by boundary data (`prop:primitive-boundary-not-square` shows the boundary `Z₃` class leaves
  `c₁²` free up to `+8ab`; the global lattice class pins it).

> **Update (2026-06-29, `scripts/152`, `COMPLETION_EXISTENCE_DERIVATION_v94.md`):** the residual below
> — "the existence of the compact spin^c completion" — has since been **derived**. `Ω^{spin^c}_3 = 0`
> makes the existence a theorem (every closed 3-manifold bounds a spin^c 4-manifold; Kronheimer's `E₆`
> ALE is the explicit witness), and a completion is *forced* by an integer generation count. The only
> surviving input is the I3 *identification* (the completion's index counts the physical generations),
> uniqueness-reduced to the observed spectrum. So "completion existence" is struck as an input too.

What remained (now derived, see Update above) was the **existence** of the compact spin^c index
completion — the "two geometries" bridge `X̄_idx = W ∪_M P_{E₆}` (`eq:k3-relative-decomposition`). This
is:

1. **Standard APS practice.** Completing a manifold-with-boundary to compute a *relative* index is
   routine; the index then localizes on the physical side `W` (`thm:k3-index-localization`), so the
   count genuinely lives on the physical Wilson complement, with K3 the convenient closure.
2. **Largely forced by the saddle.** The spectral-action bubbles are Ricci-flat (H1), ALE, and
   hyperkähler with `Γ⊂SU(2)` (Kronheimer/BKN/BPS, `thm:bubble-bps-hyperkahler`). A *compact,
   simply-connected, spin, Ricci-flat Kähler* surface is **K3** — the unique such surface
   (Enriques–Kodaira: tori have `π₁=ℤ⁴`, Enriques `π₁=ℤ₂`, bi-elliptic infinite `π₁`). So K3-type-ness
   (hence `σ=−16`) is downstream of the saddle structure modulo the global single-component
   completion.

So the residual is **the same "two geometries" completion already identified for I3 (sc.118)** — not
a distinct index-theorem assumption. It is benign/standard and Layer-B derived, not a free input.

---

## 5. Final status

| Question | Answer |
|---|---|
| Is "the K3 index theorem" an opaque imported assumption? | **No.** It is the standard spin^c index formula (math) + 5 derived atoms + one number `σ=−16`. |
| Is `σ=−16` an independent input? | **No.** It is the signature of the I3 lattice `Λ_K3`. |
| Is the generation count `3` derived? | **Yes**, given the K3-type completion: standard index theory + derived `c₁²=8` + `σ=−16`. |
| What genuinely remains? | The *existence* of a compact (simply-connected) spin^c completion — the "two geometries" bridge (sc.118), standard APS + Layer-B, **not** a separate index theorem. |

**Net:** the import is **reduced and reclassified**. "Imported compact K3 spin^c index theorem"
should be struck as a separate foundational item: it is the standard index theorem (math) applied to
the I3 K3 lattice, with the count derived. The honest residual is the two-geometries completion, which
the programme already lists once (sc.118) — so the stated input list **shrinks by one** (no double
count). The completion's existence has since been derived too (`scripts/152` — `Ω^{spin^c}_3=0` +
Kronheimer), leaving only the I3 *identification* as the single irreducible input. This is not a
from-nothing derivation of that bridge (the "two geometries" rank obstruction, sc.118, stands), but it
reduces the discrete-sector assumption surface to exactly one identification — the observed spectrum.

---

## 6. Feedback into the paper (recommended edits)

1. **Honest-scope §(ii) (L13553).** Rewrite: the *formula* is standard mathematics; `σ(K3)=−16` is
   the signature of the I3 lattice `Λ_K3` (not an independent input); the count `3` is derived from
   the standard index theorem + the derived sector data (sc.88/89/90/91–96). The genuine residual is
   the existence of the compact spin^c completion (the two-geometries bridge of sc.118), standard APS
   + Layer-B — not a separate imported index theorem.

2. **Ledger "Foundations" line (L685) + Theorem-stack.** Drop "imported compact K3 spin^c index
   theorem" from the *foundational inputs* and replace with "the spin^c index theorem (standard
   mathematics) applied to the K3-type completion (= the colour-placement lattice `Λ_K3`)."

3. **`thm:austermann-k3-index` remark.** Add a one-line pointer: `σ(K3)=−16` is the signature of
   `Λ_K3` used in the colour placement, so the count `3 = (c₁²−σ)/8` is a theorem given the K3-type
   completion, with `c₁²=8` derived (sc.91–96) and the formula standard (sc.151).

4. **Zenodo / abstract.** Replace "the compact K3 index theorem is imported as an input" with a
   statement that the index theorem is standard mathematics applied to the same K3 lattice as the
   colour placement, the count being derived; the residual is the (shared) compact-completion
   existence.

5. **Stocktake I5.** Strike "the imported compact K3 spin^c index" as a separate input; note it folds
   into the K3-lattice/two-geometries completion already listed.

---

## 7. Scripts (committed, passing)

- `scripts/151_k3_index_import_reduction.py` (16/16) — decomposition of the import; `σ(Λ_K3)=−16`
  from the I3 lattice; the index formula reproduces `3` two ways; `ρ=−4/3` and cap-transparency from
  the derived η-ledger; reduction verdict.
- Builds on: `88` (η-ledger), `89/90` (cap transparency, localization), `91–96` (sector-triple,
  `c₁²=8`), `95/96/148` (the K3 lattice and colour placement).
