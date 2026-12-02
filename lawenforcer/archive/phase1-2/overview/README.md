# The overview paper

`metric_bundle_overview.tex` — **18 pp**, self-contained (no bib database, no
graphics, no `\input`). Post-reset build: **0 errors, 0 undefined references,
0 overfull boxes**; four underfull-box layout warnings remain.

> **PUBLIC ARCHIVE CURRENT (2026-08-15).** Gates 602--605 are incorporated in
> the rebuilt 18-page overview and 460-page monolith, with verified package
> manifest and source/PDF mirrors.

Two preamble fixes from the earlier clean-room pass remain worth keeping if this
file is used as a template:

- **PDF metadata is set explicitly** (`pdftitle`/`pdfauthor`/`pdfsubject`/`pdfkeywords`)
  rather than via `pdfusetitle`. `pdfusetitle` reads `\@title`/`\@author` at
  `\hypersetup` time — before they are declared here — and would in any case copy
  the byline's footnote markers verbatim into the PDF author field. The monolith
  carries the same `pdfusetitle`-before-`\title` ordering and so likely emits the
  same warning.
- **`leftmargin=0pt` removed** from the `description` list in §10, which gave
  `enumitem` a negative labelwidth.

A dependency-ordered summary of the main chain of results, written to give a
reader a short technical orientation before committing to the monograph.
Theorem-numbered statements, **no proofs**; conditionality tiered throughout;
every input named; every live prediction carries its killing condition.

> **Foundation reset, 2026-08-14:** `../FOUNDATION_CONTRACT_v94.md` is the
> normative source. The overview now separates the DeWitt/representation
> kinematics from the physical gauge/matter extension. Gate 584 proves that the
> former family-form hypotheses do not determine generation rank; three regular
> sectors require explicit cover-primitivity. Gate 595 shows that generic
> interactions can break the amplified family commutant for every multiplicity,
> so no-global-symmetry does not select one copy. Gate 596 identifies only a
> relative least vertical-frame bundle home in the induced faithful-quotient
> sector, and Gate 597 proves only a restricted base-spacetime scalar
> on-diagonal Lorentzian density. Gate 599 verifies the exact formal full-Dirac
> Wick/local `a4 F2` coefficient but leaves its canonical direct Lorentzian
> constant-order extraction open. Gate 600 retains a causal/Hadamard BRST
> complex and conditional `xi=1` doublet lemma, not a common Gaussian
> supertrace or gauge-fixing-independence theorem. The connection/field/action
> and global trace remain supplied or open. Gate 602 finds no zero-cost strict
> KO-6 repair or generated-family multiplicity selector in its bounded class.
> Gate 603 proves that a universal local finite-jet observer/foliation does not
> follow from the bare metric, so the exact HDA/HKT `lambda=-1/2` match remains
> conditional with zero ledger reduction. Gate 604 supplies one coherent
> declared faithful-quotient benchmark, while Gate 605 keeps its physical
> self-adjoint Weyl Hamiltonian distinct from the auxiliary index-only APS wall
> operator. The next high-leverage phenomenology target is an explicit
> resolved-`E6` charged-core profile calculation; it is not a generation
> theorem.

```bash
pdflatex -interaction=nonstopmode metric_bundle_overview.tex   # run 3x for TOC
```

## Structure

| § | Content |
|---|---|
| — | **For the non-technical reader** (~4 pp) — unnumbered, sits after the TOC, listed in it. Assumes no physics, and is **interpretive rather than descriptive**: what the results would *mean*. Written fresh — the v50-era non-technical subsections (per `metric_origin_v82/CHANGELOG.md`) do not survive in any version in the tree, v67 being the oldest and already lacking them |
| 1 | What is being claimed, and why it would matter — rigidity, sharp negatives, audited conditionality |
| 2 | The spine — seven layers L1–L7 with status keys |
| 3 | Kinematic core and physical boundary — Schur → DeWitt family → explicit selector → (6,4) → compact type → **16** branching |
| 4 | The proved **negatives** — reach no-go on five routes; the naturality bound `dim G ≤ dim so(n)` |
| 5 | The discrete sector, and the one analytic step — internal scan, glue/link/deck, **colour is not an input**, the trade |
| 6 | Breaking, generations, scales |
| 7 | The input ledger, with A4/A5/premise (b) scoped, and the five closed routes |
| 8 | Falsifiable output — eight live rows |
| 9 | Refuted, open, parked, withdrawn |
| 10 | Summary |

## Sourcing

Normatively scoped by `FOUNDATION_CONTRACT_v94.md`, then written against
`LOGICAL_CHAIN_v94.md` (the older layer-by-layer argument) and
`PREDICTIONS_LEDGER_v94.md` (the 22 rows), with numbers verified back to the
gate documents. It is **not** derived from `short_paper/metric_bundle_condensed.tex`,
which was retired on the same date — see `../short_paper/SUPERSEDED.md`.

### Deliberate divergences from `LOGICAL_CHAIN_v94.md`

The chain document is stale in three places; the overview follows the gates.

| Item | `LOGICAL_CHAIN` says | Overview says (correct) |
|---|---|---|
| Monolith length | stale historical counts | **460 pp current** -- three-pass build through Gate 605, 2026-08-15; archive manifest verified |
| Row 8 | `Σ ∈ [0.0632, 0.0661]`, `m_ββ ∈ [0.0038, 0.0051]`, "not yet re-derived" | **Re-derived at g.547**: `Σ ∈ [0.0609, 0.0679]`, `m_ββ ∈ [0.00159, 0.00506]`; "sharpest of the three" withdrawn; ceiling is **not** a bound |
| Rows 2 / 10 | parked behind the Gate-465 package | park **diagnosed** at g.550–552: `η` is a flat direction, so the aggregate is *irreducibly moduli-conditional* and the package cannot by itself deliver these rows |

One further point the chain document under-explains: it lists the electroweak
hierarchy **both** under Kind 3 (proved irreducible) and under `[O]` open. These
are not in conflict — `δ_EW` the *datum* is a boundary counterterm proved
irreducible, while the *residual tuning* (~32 orders → ~6.5 orders in `v`,
`rem:hierarchy-status`) is the same fact from the other side and is unexplained.
§9 of the overview says so explicitly rather than double-entering it.

### The interpretive claims, and what licenses each

The non-technical section argues, not just reports. Each beat is anchored:

| Interpretive claim | Anchor |
|---|---|
| Internal symmetry is not abstract — colour is an orientation among possible metric shapes | the fibre *is* `Sym²(T*X)`; force localisation `prop:local` |
| Weak isospin is where the geometry puts time — the parity-violating force sits in the block involving time directions | `R⁶₊` colour / `R⁴₋` weak isospin as temporal–spatial mixing |
| "Why these particles?" becomes "what is a spinor here?"; `ν_R` is the leftover slot, not an insertion | `Δ⁺ = 16 → (4,2,1) ⊕ (4̄,1,2)` |
| The no-go is a statement within the registered naturality class, not a dimension coincidence | g.538 under N1--N3, `dim G ≤ dim so(n)`; at `n=4`, ceiling 6 vs SM's 12; `so(1,3)` saturates |
| Division of labour: the compact algebra type and spin representation are kinematic; the physical group, matter and force field are extension data | foundation contract + `rem:g539` |
| Five independent routes failing identically is evidence of a real obstruction | five premise-disjoint routes, wall 21 vs 10/6/5/74/0 |
| Being wrong should be survivable *and locatable* — that's what the ledger is for | row 11 refuted; `N_g = 12` retired-as-physics, strong CP traced and survives |
| Proved-irreducible ≠ unpaid debt; it marks where a deeper theory attaches | `thm:interface`, completeness + minimality |
| Rigidity kills curve-fitting but not the coincidence question; only predictions decide | stated explicitly as a limit |

**Corrected in this pass.** The first draft of the plain section said no theory can
build force fields "of this size out of a metric alone, **in any number of
dimensions**". That misstates g.538: under its registered N1--N3 naturality
assumptions the bound is `dim G ≤ dim so(n)`, which *grows*
with `n` — extra dimensions raise the ceiling, which is precisely why Kaluza–Klein is
consistent with the theorem. The section now says the four-dimensional ceiling is 6
against the SM's 12, that `so(1,3)` sits exactly at it, and that KK fields are natural
in the *higher-dimensional* metric rather than spacetime's. (The abstract was always
correct: Levi-Civita saturates in every dimension.)

## Claims deliberately not made

- **No Wilson-line uniqueness over-claim.** `cor:WL`/`cor:Wilson-unique` were found
  to over-claim at g.543 (Exit 3) and have since been corrected in the monolith.
  §6 states uniqueness up to its **two labelled ambiguities** (the `Z₃` generator
  choice and the `L↔R` outer automorphism), and carries A5 as a declared input.
- **No unification consequence from g.539's uniformity** — that uniformity *is*
  row 11's `g₄ = g_L = g_R`, refuted at ~460σ. §4 disclaims it in place.
- **No first-octant exclusion** (row 21, withdrawn g.540) and **no `δ_CP`
  statement** in either direction.
- **No colour-placement input** — `G_geom` is unavailable and not adopted.
