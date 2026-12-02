# The topology/orbifold dependency audit — REGISTRATION WRITTEN BEFORE CLASSIFICATION

**Gate 502 — 2026-08-06**
**Certificate:** `scripts/502_topology_dependency_audit.py` (to be written)
**Consumes:** monolith §§`sec:geom-setup`, `sec:k3-ade-closure`, `sec:Wilson`,
`sec:topology`, `sec:cover-family`, `app:scan-LR`, `app:topo-selection`,
`sec:reader-guide`; gates 231, 232, 233, 396, 438, 441, 442, 452, 453, 454,
455, 456, 493, 494, 495, 498, 499.

---

## 0. Why this gate exists

The Wilson/orbifold layer is load-bearing for the gauge-group breaking, the
colour identification, the family count, the $B{-}L$ breaking, the Majorana
scale, and the superselection reading of the cosmological constant. Each
individual result declares its own premises locally and honestly. What does
not exist anywhere is a single statement of the **joint** premise set, the
**branch scope** of each object, or a check that every object classifying as
an input actually appears in the paper's single authoritative input ledger
(`sec:reader-guide`).

This gate produces that statement. It is an audit, not a derivation.

## 1. Declared question

> For each load-bearing topological or orbifold object in the committed
> record: what is its status, what premises does it rest on, on which
> branch, what dies without it, and is it accounted for in the authoritative
> input ledger?

The gate is a **test**, not a confirmation pass. It has a failure exit that
fires against a published claim (§7, Exit C).

## 2. The object list (FROZEN)

Objects grouped by geometric locus per Table `tab:geom-disambig`.
No object may be added or removed after this registration.

> **Disclosure (post-run, 2026-08-07).** This header originally read "Twenty
> objects". That numeral was wrong: the enumerated list below is **22 objects
> plus the N1 negative control = 23 rows**. The enumerated list itself is
> unchanged — nothing was added or removed — and it is exactly the table
> carried in `scripts/502_topology_dependency_audit.py`. The miscount
> propagated into the certificate's frozen row count and was caught by the
> certificate's own completeness check on run 1. Corrected here rather than
> silently.

**A — base-spatial, GUT scale**
- **A1** $\Sigma_{\rm GUT}=S^3/T^*$, the ADE boundary link
- **A2** the deck group $\Z_3\cong T^*/Q_8$
- **A3** the Wilson class $W_4=\diag(\omega,\omega,\omega,1)$
- **A4** the non-trivial holonomy sector (vs. the lower trivial vacuum)
- **A5** the $L\!\leftrightarrow\!R$ / parity assignment — which $\SU(2)$ is weak

**B — base-spatial, cosmological, and past boundary**
- **B1** $\Sigma_{\rm cosm}$
- **B2** the Hartle–Hawking past-boundary cap
- **B3** the global-vs-local (G/L) branch selection itself

**C — fibre-internal**
- **C1** $(S^1/\Z_2)_{\rm trace}$, the compactified trace direction
- **C2** the asserted equivalence of the orbifold and Morse-confinement readings
- **C3** the metric-fibre orbifold $R^4_-/C_3$ — clauses $\mathsf G_-$ and $\mathsf G_{\rm ALE}$

**D — auxiliary index completion**
- **D1** the K3-type compact spin$^c$ index completion $\overline X_{\rm idx}$
- **D2** the primitive placement $A_2\subset E_8$ with complement $E_6$
- **D3** the negative $E_6$ ALE cap $P_{E_6}$
- **D4** premise (b) — connectedness of the link / spherical space form
- **D5** the crepant / ALE / Ricci-flat-Kähler bubble hypotheses (H1)–(H3)

**E — family sector**
- **E1** the threefold cover $\widetilde X\to X$
- **E2** the completed-wall family lines $K_{\rm ADE}=K_0\oplus K_1\oplus K_2$
- **E3** the local ADE physical-index principle $P^{\rm mat}_{\rm ADE}$

**F — derived costs and forks**
- **F1** the cone datum $c_{T^*}(\mu)$ (slot S-VI-b)
- **F2** the spacetime orientation bit
- **F3** the carrier-metric ratio fork (Haar $1$ / $\eta$ $167/25$ / torsion $5.47$)

**N — negative control (declared non-load-bearing)**
- **N1** the "$5+9$ vs $4+10$" dimensional bookkeeping reading

## 3. The status ladder (FROZEN)

Exactly one status per object, assigned from its **point-of-use** statement.

| code | meaning |
|---|---|
| **T** | theorem from the declared foundational core alone; no further premise |
| **T/P** | exact derivation conditional on premises $P$, **and $P$ is declared at the point of use** |
| **T/P⁻** | exact derivation conditional on premises $P$, **but $P$ is not declared at the point of use** |
| **S** | *selected*: fixed by a measure or dominance argument. Alternatives suppressed, not excluded |
| **I** | declared irreducible input |
| **O** | load-bearing and unfilled: no derivation and no ledger entry that establishedly fills it |
| **A** | *asserted*: claimed in the text with no certificate or proof reference |

The distinction **S vs T** and the distinction **T/P vs T/P⁻** are the two the
gate exists to draw. Neither may be blurred in classification.

## 4. Per-object fields (FROZEN)

Eleven fields, all mandatory:

1. object id and name
2. locus (base-small / base-large / fibre / auxiliary / boundary / cost)
3. **load** — the named results that fail without it
4. **status** (§3)
5. premises, named
6. premises declared at point of use? (Y/N + citation)
7. **branch scope** (global / local / both / N/A)
8. **filled by** — which `sec:reader-guide` entry claims to supply it, and is
   that filling *certified* or *asserted*?
9. present in the authoritative input ledger? (Y/N)
10. countermodel on record? (named, or none)
11. evidence — monolith label/line, gate document, or script certificate

## 5. Evidence rules (FROZEN)

- Every cell carries a citation.
- **"No citation found" is a permitted and recordable value.** It must not
  trigger a widened search for a more favourable citation. Recording the
  absence is the finding.
- Status is read from the **point-of-use** statement, not from the strongest
  statement anywhere in the corpus. Where the two differ, **both are
  recorded and the difference is itself a finding.**
- No row may be reclassified after it is written. Corrections are appended
  with a reason, not overwritten.

## 6. Controls (FROZEN — misclassification voids the run)

- **CTRL-1** D2 ($A_2^\perp=E_6$ in $E_8$) must classify **T**. It is pure
  lattice theory. If the criteria cannot return T here, they are too strict.
- **CTRL-2** A4 (holonomy sector) must classify **I**. The paper itself calls
  it a topological superselection rule and records that the trivial vacuum is
  lower. If the criteria return T or T/P here, they are too loose.
- **CTRL-3** B1 ($\Sigma_{\rm cosm}$) must classify **S**. Gate 454 is
  explicitly a dominance argument, conditional on the no-boundary measure
  applying to spatial topology. If the criteria return T, the S/T distinction
  has failed and the whole run is void.
- **CTRL-4 (negative)** N1 must return **load = none**. If the audit assigns
  it load, the load criterion is too loose and the run is void.

## 7. Declared exits (FROZEN)

- **Exit A — clean.** Every object classifies; every I/O/S object is either in
  the authoritative input ledger or explicitly declared at its point of use;
  no branch mismatch. → publish the table as a reference appendix. No repairs.
- **Exit B — presentation gap.** At least one object is stated at its point of
  use at a *stronger* status than its audited status, or its branch scope is
  not stated at the point of use. → named text repairs. No result changes, no
  ledger changes.
- **Exit C — ledger gap.** At least one object audits **I** or **O** and does
  not appear in `sec:reader-guide`. → the abstract's completeness claim (that
  the input ledger is proved irreducible and complete) is affected. Repair
  required before the next deposit.
- **Exit D — branch incoherence.** Two load-bearing objects require
  *incompatible* branches with no transport theorem covering the gap. → real
  internal inconsistency. Escalate; halt promotion in the affected sector
  until resolved.
- **Exit E — criteria failure.** Any control in §6 misclassifies. → run void.
  Revise criteria and re-register under a new script number.

Exits B, C and D are not mutually exclusive; all that fire are reported.

## 8. Predictions recorded in advance

Fixed before classification, from four sections read on 2026-08-06. If these
come out otherwise, that is information and must be recorded as such.

- **P1** A5 ($L\!\leftrightarrow\!R$) audits **O**. `thm:LR-exact` proves the
  SM and parity-conjugate vacua exactly degenerate to all orders with a
  corollary that no perturbative computation lifts it; `rem:LR-resolution`
  leaves both candidate mechanisms open. F2 (orientation) is in the ledger,
  but whether it *fills* A5 is explicitly unresolved. → expect **Exit C**.
- **P2** E1 (threefold cover) audits **T/P** with branch scope **global**,
  while §`sec:cover-family` states it without that scope at the point of use
  (the scope appears ~300 lines later at
  `rem:cover-pushforward-branch-scope`). → expect **Exit B**.
- **P3** C2 (orbifold vs Morse equivalence) audits **A** — asserted, no
  certificate.
- **P4** No **Exit D**. Gates 438 and 442 appear to cover the branch gaps by
  transport and equivalence theorems respectively.

CTRL-2 and CTRL-3 are controls, not predictions, and are excluded from this
list deliberately.

## 9. What this gate does NOT do

- It does not re-derive anything. It classifies committed statements.
- It does not adjudicate whether a premise is **true** — only whether it is
  declared, where, and what rests on it.
- It does not resolve $L\!\leftrightarrow\!R$, the G/L branch fork, the cone
  datum, or any other open item.
- It creates no new input, promotes no prediction, and changes no result.
- A status of **I** or **O** is not a criticism. It is a location.

## 9a. Certificate scope (what the script checks vs. what is judgement)

**Mechanically checked by `502_...py`:** every cited monolith label exists;
every cited script/gate file exists; for each object with status I or O,
whether its name appears in the `sec:reader-guide` ledger text; the four
control classifications; row count equals object count; no mandatory cell
empty.

**Judgement, recorded but not machine-checked:** the status assignment itself
and the load list. The certificate does **not** certify the classification —
it certifies that the classification is complete, cited, and control-consistent.

---

*(Everything above this line is fixed before any object is classified.)*

---

## 10. Results (run of 2026-08-07; script 502, **134/134**)

**EXITS FIRED: B + C.** Exit D did not fire. Exit E did not fire — all four
controls classified as registered, so the criteria stand and the run is valid.

### 10.1 Controls

| control | object | registered expectation | actual | verdict |
|---|---|---|---|---|
| CTRL-1 | D2 | **T** | T | PASS |
| CTRL-2 | A4 | **I** | I | PASS |
| CTRL-3 | B1 | **not T** | S | PASS |
| CTRL-4 (neg.) | N1 | load = none | none | PASS |

### 10.2 Exit C — LEDGER GAP (the material finding)

Three objects audit as **I** or **O**, are load-bearing in the committed
content, and **do not appear in the paper's single authoritative input
ledger** (`sec:reader-guide`). Since the abstract claims the input ledger is
*proved* complete and irreducible, these are gaps against a published claim.

| id | object | status | why it is an input | what rests on it |
|---|---|---|---|---|
| **A4** | the non-trivial holonomy sector | **I** | the paper itself calls it "a topological superselection rule, analogous to the theta-vacuum in QCD"; the trivial vacuum is energetically *preferred* (`rem:trivial-vacuum`, gate 495) | A3 and **every downstream breaking result**; without it the gauge group is unbroken Pati–Salam |
| **A5** | the $L\!\leftrightarrow\!R$ / parity assignment | **O** | `thm:LR-exact` proves exact degeneracy to all orders; its corollary proves no perturbative computation lifts it; `rem:LR-resolution` leaves both candidates open | which $\SU(2)$ is the weak force — i.e. the SM vs the mirror SM |
| **E3** | $P^{\rm mat}_{\rm ADE}$ | **I** | called "the price" of the local branch, and **certified irreducible** by script 441 | E2, hence the family count $=3$ **on the branch B1 favours** |

Fairness carve-outs applied and recorded: **F1** ($c_{T^*}$) is excluded
because it is declared as a cost of an *extension* the committed content does
not adopt; **C3** and **F3** are excluded because their load in the committed
content is none. These are registered exclusions, not judgement calls made
after seeing the result.

A4 is the most consequential row in the table: it sits upstream of essentially
all the gauge physics, and it is an input that the authoritative ledger does
not list.

### 10.3 Exit B — PRESENTATION GAP

| id | finding |
|---|---|
| **D4** | **`premise (b)` has no definition anywhere in the monolith.** Referenced three times (as a ledger entry, in the singularity scan, in the net-ledger summary); glossed twice — and *the two glosses differ*: "connectedness of the link" vs "the spherical-space-form premise". No `\label`, no `\begin{definition}`, no statement. A load-bearing ledger input with no definition and two non-identical readings. |
| **C2** | The claim "the two treatments lead to identical low-energy physics" (orbifold vs Morse readings of the trace direction) carries **no certificate, no script and no proof reference**. Status **A**, asserted. It is load-bearing throughout, and it also governs whether the fibre orbifold owes a fixed-point datum analogous to F1 — which has never been computed there. |
| **E1** | `sec:cover-family` *does* name "the homogeneous physical branch" in situ, but does not state there that this presupposes the entire Cauchy surface is $S^3/T^*$, nor that the alternative branch costs E3. The full scope statement is ~300 lines later. |
| **B1** | Point-of-use text (`rem:GUT-cosm-relation`, `sec:geom-cosm-status`) still reads "underived independent global datum" (= status **I**), while gate 454's dominance result (= status **S**) is not yet propagated there. |

### 10.4 Pre-registered predictions

| # | prediction | outcome |
|---|---|---|
| **P1** | A5 audits **O**, absent from the ledger, fires Exit C | **CONFIRMED** |
| **P2** | E1 audits **T/P⁻** (branch not named at point of use) | **FAILED IN DETAIL.** E1 audits **T/P** — the branch *is* named in situ at `sec:cover-family`. Exit B still fires for E1, but on the narrower ground in 10.3. The prediction was wrong and is recorded as wrong. |
| **P3** | C2 audits **A**, asserted, no certificate | **CONFIRMED** |
| **P4** | no Exit D — 438/442 cover the branch gaps | **CONFIRMED** |

### 10.5 Certificate defects, both runs on the record

Run 1 returned 131/133 with two defects, **both in the certificate, neither in
a classification**; no row was added, removed or reclassified between runs.

1. **Frozen row count wrong (21 vs 23).** Taken from the registration's prose
   header "Twenty objects", which miscounted its own enumerated list. Caught by
   the certificate's completeness check. See the disclosure at §2.
2. **Ledger probe line-break fragile.** Row E1's key "gauged continuous
   symmetry" is wrapped across monolith lines 779/780 and was reported absent
   when present. Fixed by whitespace-normalising the ledger slice.
   **Consequence check:** the three Exit C keys ("superselection", "parity",
   "physical-index") are single tokens, provably immune to this defect, and
   the normalised re-run confirms their absence independently — so the Exit C
   finding does **not** depend on the repair.

### 10.6 What this gate did not do

No result was re-derived, no premise was adjudicated true or false, no open
item was resolved, no input was created, and no prediction was promoted. A
status of **I** or **O** is a location, not a criticism.

**Named successors (each needs its own registration):** (i) repair the
authoritative input ledger for A4, A5 and E3, and re-check the abstract's
completeness claim against the repaired ledger; (ii) define `premise (b)` and
reconcile its two glosses; (iii) certify or withdraw the C2 equivalence claim,
including whether the fibre orbifold owes a fixed-point datum.

Next free script: 503.
