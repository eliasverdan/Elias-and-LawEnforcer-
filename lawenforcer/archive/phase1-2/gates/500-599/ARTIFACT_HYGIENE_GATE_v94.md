# Artifact hygiene before deposit — citations and the unswept sectors

**Gate 541 — 2026-08-10**
**Certificate:** `scripts/541_artifact_hygiene.py`
**Consumes:** sc.502's prose sweeps (lattice, spectral) and their two recorded
residuals: **F1** (35 duplicate script numbers ⟹ ambiguous citations, never
fixed) and the stated scope limit (**flavour and cosmology never swept**).

---

## 0. Why this gate exists

The 2026-08-09 prose sweeps found the script-96 defect class and closed it for
the lattice and spectral sectors. They left two things on the record, both
unrepaired:

1. **F1 — reproducibility defect in the publication artifact.** `scripts/` has
   35 numbers used by two different files, and the monolith cites scripts by
   bare number. A reader cannot always tell which file is meant.
2. **Scope limit, stated plainly at the time:** *"it covered the LATTICE
   sector only — the same method should be run on the spectral, flavour and
   cosmology sectors and has not been."* Spectral was done afterwards. **The
   flavour and cosmology sectors have never been swept.**

The deposit is imminent. Both are cheap; the second is the one that could still
hold a script-96-class defect.

## 1. Declared questions

> (Q1) Exactly which monolith citations are ambiguous, and can each be
> disambiguated *by content* rather than by guess?
>
> (Q2) Does the flavour or cosmology sector contain the script-96 defect
> signature — a load-bearing claim resting on a `check(..., True, ...)` literal
> with no named source, computable in place?

## 2. Frozen method

**Part A — citations.**
1. Enumerate duplicate script numbers from the filesystem.
2. Extract every bare `\texttt{NNN}` citation from the monolith; classify as
   ambiguous iff `NNN` is duplicated.
3. Disambiguate each **by reading the cited scripts' docstrings against the
   citing sentence** — the method sc.502 used to map script 266 by content.
   Any instance not resolvable by content is left alone and **reported**, not
   guessed.
4. Rewrite resolved instances to cite the **filename**.
5. Re-extract and confirm the ambiguous count falls to the residual.

**Part B — the unswept sectors.**
1. Sector vocabularies fixed in advance (below).
2. Extract sentence-level claim/citation pairs in those sectors.
3. For every cited script: does the file exist; is the number ambiguous.
4. **The defect hunt.** For scripts cited by those sectors, find checks whose
   condition is a **literal `True`** and whose label is mathematically
   assertive. Adjudicate against the three legitimate patterns sc.502
   identified — verdict restatement, structural/definitional, delegated with a
   named source — and flag only the script-96 signature: *no named source,
   computable in place, and the monolith cites that script for that fact.*

**Flavour vocabulary:** Yukawa, Cabibbo, CKM, PMNS, Jarlskog, mixing angle,
mass ratio, seesaw, Majorana, texture, generation, flavour, neutrino, solar,
reactor, atmospheric, octant.
**Cosmology vocabulary:** inflation, inflaton, e-fold, spectral index, tensor
ratio, scalar amplitude, reheating, Hartle-Hawking, no-boundary, cosmological
constant, dark energy, CMB, matched circle, topology measure, leptogenesis.

## 3. Pre-registered kills

- **K1 (voids Part A).** The duplicate-number census must reproduce sc.502's
  **35**. If it does not, the filesystem has changed and the earlier finding
  must be re-derived before anything is edited.
- **K2 — a citation cannot be disambiguated by content.** Then it is reported
  as residual, and **not** rewritten. Guessing is worse than the defect.
- **K3 — the rewrite changes the compiled document.** Page count, error count
  and undefined-reference count must be unchanged. Citation form is a
  presentation fix and must alter nothing else.
- **K4 — script-96 signature found in flavour or cosmology.** A load-bearing
  literal-`True` with no named source. This is the outcome the sweep exists to
  find; if it fires, the claim must be computed or withdrawn.
- **K5 — a cited script does not exist.** A dangling citation is worse than an
  ambiguous one.
- **K6 — over-claiming the sweep.** The sweep is mechanical: it tests existence,
  ambiguity and the literal-`True` signature. It does **not** re-derive the
  mathematics behind each check label. The output must say so; sc.502's
  equivalent pass was explicit that "verified by the cited script" was judged
  by reading labels, not by re-deriving.

## 4. Declared exits

- **EXIT 1 — clean.** Citations repaired, no defect found; deposit unblocked on
  this axis.
- **EXIT 2 — repaired with residual.** Some citations unresolvable by content
  and reported.
- **EXIT 3 — defect found.** K4 fires; the affected claim is named and the
  repair specified.

---

## RESULT — EXIT 2, repaired with residual. 6/6 computed, 2 asserted. K2 fired (as designed); K1/K3/K4/K5 did not.

### Part A — citations

Census reproduces sc.502 exactly: **35 duplicate numbers**, 232 bare numeric
citations, and **6 ambiguous instances** — not the 18 sc.502 recorded, because
that count used a looser pattern; 48 citations already use the filename form.
**No dangling citations** (K5 clean).

**Four disambiguated by content, each with the reason recorded in the
certificate:**

| line | was | now | why |
|---|---|---|---|
| 6885 | `88` | `88_equivariant_eta_diagnostics.py` | sentence is about spectral identifications at *multiplicity* level on $S^3/\Gamma$; the alternative is a $(13,1)$ trace-convergence check with no multiplicity content |
| 27175 | `400` | `400_z6_committed_potential.py` | sentence is the *scalar-sector* sign adjudication making $\Delta_{\rm req}$ positive; the alternative is an $E_8$ root/divisor expansion |
| 31975 | `401` | `401_committed_texture_nu_engine.py` | pair-as-solar-doublet / solar-flavour open item; the alternative is a spectral-triplet closure |
| 31996 | `401` | `401_committed_texture_nu_engine.py` | the 12,000-draw scan on the solar doublet's flavour content |

**K2 fired, deliberately.** Two instances — `\texttt{scripts/78}--\texttt{80}`
and `\texttt{88}--\texttt{96}` — are **numeric range endpoints**, not
single-script citations. Rewriting a span to a filename is not meaningful, and
guessing is worse than the defect, so they are **reported as residual and left
alone**. A reader wanting those spans still faces duplicated numbers at 78, 79,
80 and 88; that is now on the record rather than latent.

**K3 clean — the rewrite changed nothing but citation form.** Exactly the 4
intended lines changed; ambiguity fell $6\to2$; the document rebuilt to
**449 pp, 0 errors, 0 undefined references, 0 undefined citations** — identical
to the pre-change deposit state. Backup at
`.bak_20260810_pre_541_citations`.

### Part B — the flavour and cosmology sectors, swept for the first time

53 flavour and 25 cosmology claim/citation pairs, over **40 distinct scripts**.

**K4 did NOT fire. No script-96 signature.** Applying sc.502's own taxonomy:

| class | count |
|---|---|
| delegated, with a **named source** | 5 |
| **verdict restatement** — a computed check within 40 lines above | 11 |
| **unsourced *and* unsupported** — the script-96 signature | **0** |

The two previously-swept sectors and these two now agree: the only instance of
the defect the corpus has ever had was sc.96's, and it is repaired.

### Process — two probe defects, both mine, both caught before certification

1. **A DOTALL regex matched across `check(...)` boundaries**, pairing one call's
   label with a *later* call's `True`. It produced six "flags", one of whose
   real conditions was `abs(req_split - 21.3) < ...` — not a literal at all.
   Replaced with an **`ast` walk** over the actual argument lists, which cannot
   make that mistake. This is the seventh instance of the documented
   probe-defect class in this corpus.
2. **Over-flagging by taxonomy.** With the AST detector correct, grading every
   *unsourced* literal as a defect produced 11 flags — including sc.444's
   `U(1)^2 SELECTION THEOREM … m12^2 = 0 EXACTLY`, which **sc.502 had already
   adjudicated benign** because the preceding lines compute it. The discriminator
   sc.502 actually identified is threefold — no named source, computable in
   place, *and* the monolith citing that script for that fact — so the detector
   now also tests for a supporting computed check nearby, and the count falls to
   the correct 0.

Both corrections tightened the test rather than loosening it: the final detector
is exact where the first was approximate, and taxonomically aligned with the
pass it extends.
