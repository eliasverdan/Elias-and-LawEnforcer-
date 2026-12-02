# The input-ledger repair — REGISTRATION WRITTEN BEFORE CLASSIFICATION

**Gate 522 — 2026-08-09**
**Certificate:** `scripts/522_input_ledger_repair.py` (to be written)
**Executes:** gate 502's named successor task **(i)** — "repair the authoritative
input ledger for A4, A5 and E3, and re-check the abstract's completeness claim
against the repaired ledger".
**Consumes:** monolith `sec:reader-guide` (the authoritative ledger), the
abstract, `rem:trivial-vacuum`, `rem:center-resolution`, `thm:LR-exact`,
`rem:LR-resolution`, `rem:cover-route-scope` and the $P^{\mathrm{mat}}_{\mathrm{ADE}}$
remark preceding it, `sec:aps-layer-status`; gates 438, 441, 442, 495, 502, 520;
`TOPOLOGY_DEPENDENCY_AUDIT_GATE_v94.md`, `INPUT3_COLOUR_E8_LOCUS_v94.md`,
`TOPOLOGICAL_SELECTION_COLOUR_BOOTSTRAP_v94.md`.

---

## 0. Why this gate exists

Gate 502 fired **Exit C**: three load-bearing objects audit as **I** or **O**
and do not appear in the paper's single authoritative input ledger. The
abstract makes a completeness claim about that ledger. Until the ledger is
repaired, the paper asserts a completeness it does not have.

This gate writes the repair. It is a bookkeeping gate: it adds no mathematics
and changes no result.

## 1. Declared questions

> **Q1.** For each object gate 502 classified **I** or **O** and found absent
> from `sec:reader-guide`, what is the minimal, correct, branch-scoped ledger
> entry?

> **Q2.** Does the repaired ledger satisfy the abstract's completeness claim as
> that claim is currently worded, or must the claim be rescoped?

> **Q3 (raised by this gate, not by 502).** Three committed documents state the
> colour-sector input differently — `INPUT3_COLOUR_E8_LOCUS_v94.md` ("one
> structural identification: colour geometrised in $E_8$"),
> `TOPOLOGICAL_SELECTION_COLOUR_BOOTSTRAP_v94.md` §4 ("the geometrisation
> identification"; the *type* $A_2$ is an output), and the monolith
> `sec:reader-guide` ($G_{\rm geom}$ "not available", absent from the ledger).
> Which is the current statement, and does the repaired ledger owe a
> colour-sector entry at all?

## 2. Frozen repair targets

Exactly the three Exit-C rows of gate 502. **No target may be added or removed
after this registration.**

| id | object | 502 status |
|---|---|---|
| **A4** | the non-trivial holonomy sector | **I** |
| **A5** | the $L\!\leftrightarrow\!R$ / parity assignment | **O** |
| **E3** | $P^{\mathrm{mat}}_{\mathrm{ADE}}$ | **I** |

Gate 502's registered fairness carve-outs (**F1** $c_{T^*}$, **C3**, **F3**)
are carried over unchanged and are **not** repair targets.

## 3. Frozen entry criteria

A repaired ledger entry is valid iff it states all five of:

- **(E-i)** the object, named as it is named at its point of use;
- **(E-ii)** its status — declared input (**I**) or load-bearing-and-unfilled (**O**);
- **(E-iii)** its **branch scope** (global / local / both / pure-$S^3/T^*$ / orbifold);
- **(E-iv)** the certificate, theorem or remark that fixes that status, cited;
- **(E-v)** what fails without it.

An entry missing any of the five is not a repair and the gate must record it as
a failure, not soften the criterion.

## 4. Controls (FROZEN — misclassification voids the run)

- **CTRL-1 (over-broad repair).** The repair must not add, as a ledger input,
  any object gate 502 classified **T**, **T/P** or **S**. In particular **D2**
  ($A_2^\perp = E_6$ inside $E_8$) classified **T** — pure lattice theory — and
  must **not** appear as an input. If it does, the repair is over-broad and the
  run is void.
- **CTRL-2 (monotonicity).** No existing ledger entry may be removed, weakened
  or merged away. The ledger may only grow.
- **CTRL-3 (no silent filling).** **F2**, the spacetime orientation bit, is
  already in the ledger. Gate 502 recorded that whether F2 *fills* A5 is
  explicitly unresolved (`rem:LR-resolution`, Candidate 1). The repair must
  **not** merge A5 into F2. Doing so would promote an open question to a
  closed one without a certificate.
- **CTRL-4 (negative).** **N1** (the "$5{+}9$ vs $4{+}10$" bookkeeping reading)
  must remain load = none and must not appear in the repaired ledger.

## 5. Declared exits

- **Exit 1 — clean repair.** All three entries written to criteria; the
  abstract's completeness claim survives as worded. No abstract edit.
- **Exit 2 — repair + abstract rescope.** Entries written; the abstract's
  completeness claim is found to over-reach and is narrowed to its true scope.
- **Exit 3 — repair + fourth defect.** Q3 resolves to a further ledger or
  corpus defect requiring its own entry, correction or retraction.
- **Exit 4 — repair blocked.** An entry cannot be written without adjudicating
  a question this gate declared it would not adjudicate (§7). Halt and name the
  blocker; do not write a provisional entry.

Exits 2 and 3 are not mutually exclusive; all that fire are reported.

## 6. Predictions recorded in advance

Fixed before any entry is drafted. If these come out otherwise, that is
information and must be recorded as such.

- **P1.** The abstract's clause "*a completeness and minimality theorem showing
  the input ledger is exactly the boundary counterterm basis*" **over-reaches**.
  The ledger demonstrably contains entries that are not boundary counterterms
  (premise (b); the existence of $\ge 1$ chiral generation; the spacetime
  orientation; the imported K3 spin$^c$ index theorem; family-not-gauged). The
  completeness theorem's true scope is the *interface/boundary* sub-ledger
  $\{\kappa_\Delta,\delta_{\rm EW},\ell_{\rm cc},m_{12}^2\}$ plus the CC
  magnitude and the EW hierarchy. → expect **Exit 2**.
- **P2.** A4's entry must be **branch-scoped**: `rem:trivial-vacuum` states the
  superselection rule "remains the required input" on the pure $S^3/T^*$
  construction, while `rem:center-resolution` claims it is dynamically resolved
  in the $S^3/T^*\times S^1/\Z_2$ orbifold framework. That resolution rests on
  the orbifold/Morse equivalence which gate 502 audited **A** (asserted, no
  certificate). The entry must carry that caveat rather than pick a branch.
- **P3.** Q3 resolves **in favour of the monolith**: $G_{\rm geom}$ is not
  claimed; given that geometrisation occurs, the *type* $A_2$ and the cap $E_6$
  are outputs of the sc.231 exhaustive placement scan; the live residual input
  is **E3**, not "colour $= A_2 \subset E_8$". The two reports are stale
  relative to the post-RA-decision monolith. → expect **Exit 3**.

## 7. What this gate does NOT do

- It does not adjudicate whether the orientation bit fills A5. That is open and
  CTRL-3 protects it.
- It does not define `premise (b)` — gate 520 did that.
- It does not certify or withdraw the C2 orbifold/Morse equivalence — that is
  gate 502's successor task (iii), still outstanding.
- It does not re-derive anything, create any new input, or promote any
  prediction.
- Writing an object into the ledger is **not** a demotion of the result that
  uses it. A status of **I** or **O** is a location, not a criticism.

---

*(Everything above this line is fixed before any entry is drafted.)*

---

## 8. Results (run of 2026-08-09; script 522, **50/50 computed + 1 asserted**)

**EXITS FIRED: 2 + 3.** Exit 1 did not fire (the abstract required a rescope).
Exit 4 did not fire — no entry was blocked. All four controls held, so the
criteria stand and the run is valid.

### 8.1 Controls

| control | requirement | actual | verdict |
|---|---|---|---|
| CTRL-1 | no object classified T/T/P/S added as an input; D2 in particular | D2 recorded as a lemma, not an input; 4 input lists scanned, none contains the placement | PASS |
| CTRL-2 | monotonicity | 10/10 pre-existing ledger keys survive; slice grew 4,197 → 7,225 chars | PASS |
| CTRL-3 | A5 not merged into the orientation bit | entry carries "whether it *fills* this entry is open" | PASS |
| CTRL-4 (neg.) | N1 absent | absent | PASS |

### 8.2 The repair (Q1)

Three entries written to all five frozen criteria (E-i…E-v), 15/15 criterion
checks pass:

- **A4 — the non-trivial $\Z_3$ holonomy sector**, into *Discrete sector*.
  Status **I**; a topological superselection rule, not a dynamical outcome.
  Branch-scoped: required on the pure $S^3/T^*$ construction, with
  `rem:center-resolution`'s orbifold resolution recorded together with the
  caveat that it inherits the **uncertified** orbifold/Morse equivalence
  (gate 502 Exit B, status **A**). Load: without it the gauge group is
  unbroken Pati–Salam.
- **A5 — the $L\!\leftrightarrow\!R$ assignment**, into *Discrete sector*.
  Status **O** — load-bearing and *unfilled*. Cites `thm:LR-exact` (exact
  all-orders degeneracy) and `rem:LR-resolution` (two candidates, neither
  adopted). Explicitly does **not** claim the orientation bit fills it.
  Branch scope: both, the degeneracy being a fibre-spectrum statement.
- **E3 — $P^{\mathrm{mat}}_{\mathrm{ADE}}$**, into *Family sector*, on the
  **local** branch. Status **I**, certified irreducible by script 441.

Gate 502's own Exit-C probe, re-run: all three keys (`superselection`,
`parity`, `physical-index`) **absent before, present after**. All seven
introduced labels resolve.

### 8.3 The abstract (Q2) — P1 CONFIRMED, Exit 2

The clause "*a completeness and minimality theorem showing **the input ledger**
is exactly the boundary counterterm basis*" over-reached: the check exhibits
**10** ledger entries that are not boundary counterterms (the spacetime
orientation, the imported K3 spin$^c$ index theorem, premise (b), $\ge 1$
chiral generation, family-not-gauged, …). The completeness theorem's true
scope is the *interface* sub-ledger $\{\kappa_\Delta,\delta_{\rm EW},
\ell_{\rm cc},m_{12}^2\}$ together with the CC magnitude and the EW hierarchy.

Repaired to "*…showing that this **interface** ledger is exactly the boundary
counterterm basis … the framework's remaining structural inputs are ledgered
separately and are not claimed to be of that form.*" (+16 words.)

### 8.4 Q3 — P3 CONFIRMED, and more strongly than predicted. Exit 3.

The three-way disagreement resolves **entirely in favour of the monolith**,
and the monolith's position is not an omission but an *exact inconsistency
proof*:

- `rem:E6-not-E8-contraction`: because $A_2$ and $E_6$ span $E_8$ rationally,
  their common orthogonal complement in $\R^8$ is **zero**. Imposing
  $\Sigma\perp A_2$ alongside the derived $\Sigma\perp E_6$ therefore
  collapses **all 240** $E_8$ roots, giving link $S^3/2I$ with
  $H_1=2I^{\rm ab}=0$ — no flat characters, no deck $\Z_3$, no three boundary
  sectors, no $\eta$-ledger. That would destroy all 244 uses of $S^3/T^*$.
  The colour-period condition is therefore **not imposed**; the colour $A_2$
  classes "remain present and algebraic, merely not collapsed".
- `rem:bridge-irreducible` splits the old "I3 identification" into three maps
  and disposes of each: $G_{\rm geom}$ **unavailable and not adopted**
  ("the colour-period theorem is not invoked anywhere downstream"),
  $G_{\rm bdry}$ **derived** (`thm:boundary-character-glue`), $G_{\rm ind}$
  **not an input** (family count from the cover).

**Consequence, recorded because it changes what future work should target.**
The monolith states that the non-selection results of scripts 101/118/149/150
concern $G_{\rm geom}$ — "*an input this paper does not adopt, so the
non-selection results of this census are not a gap but simply the absence of a
hypothesis the paper does not use*". The energetic no-go on the colour locus is
therefore **not a gap in the committed content**, and "colour $=A_2\subset E_8$"
is **not an input awaiting derivation** — there is nothing there to derive.

`INPUT3_COLOUR_E8_LOCUS_v94.md` (2026-06-28) and
`TOPOLOGICAL_SELECTION_COLOUR_BOOTSTRAP_v94.md` §4 (2026-07-14) both predate
the RA decision of 2026-07-26 and are **stale**: both still present the
geometrisation identification as the framework's one irreducible
identification. Neither is wrong as a statement about the architecture it was
written against; both are superseded. Staleness banners are the named
successor to this gate.

A fifth object is recorded but **not** repaired here, the target list being
frozen at §2: `thm:finite-action-crepant-ade-closure` still carries the
hypothesis "*Standard Model colour is represented by a primitive root subsystem
$A_2\subset E_8(-1)$*". Gate 502's **D2** was registered and controlled as the
*pure lattice fact* ($A_2^\perp=E_6$, classified **T**), so this **lattice
placement hypothesis** — distinct from both D2 and E3 — was never audited. It
needs its own registration.

### 8.5 Certificate defect, on the record

Run 1 returned 49/50. The single failure was in the **probe, not the content**:
row A5's E-i pattern expected `R} assignment` where the source closes the
inline math as `R\) assignment`. The ledger entry was correct throughout. Fixed
and disclosed in situ in the script; no criterion was relaxed and no entry was
altered in response.

### 8.6 Method note — the `[ASSERT]` tag, now implemented

Gate 502's spectral prose sweep recorded a "cheap mitigation, recommended, not
implemented": make `check(label, True, …)` visually distinct from a computed
check, since the two render identically and that is precisely how sc.96's
hardcoded pass survived until the independent audit found it. Script 522
implements it — `check()` for computed conditions, `assert_()` for
definitional/delegated ones, with **two separate tallies**. This certificate
reports **50 computed, 1 asserted**, and the single assertion names its source.
Recommended as the house idiom for future certificates.

### 8.7 Build

`pdflatex` ×2: **445 pp, 0 errors, 0 undefined references.** Backup
`sm_from_lorentzian_metrics_standalone_clean.bak_20260809_pre_522_ledger_repair.tex`.
(The last page count recorded in the corpus was 446 pp at gate 489; the
pre-edit count was not independently rebuilt, so the delta is not attributed.)

### 8.8 Named successors (each needs its own registration)

1. **Staleness banners** on `INPUT3_COLOUR_E8_LOCUS_v94.md` and
   `TOPOLOGICAL_SELECTION_COLOUR_BOOTSTRAP_v94.md`, pointing to
   `rem:bridge-irreducible`.
2. **Audit the lattice placement hypothesis** of
   `thm:finite-action-crepant-ade-closure` (§8.4, the fifth object).
3. Gate 502's successor **(iii)**: certify or withdraw the C2 orbifold/Morse
   equivalence — now load-bearing for A4's branch scope, so its priority has
   risen.

Next free script: 523.
