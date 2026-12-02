# The colour-hypothesis audit — the fifth object

**Gate 528 — 2026-08-09**
**Certificate:** `scripts/528_colour_hypothesis_audit.py`
**Executes:** gate 522's named successor **(2)** — audit the lattice placement
hypothesis of `thm:finite-action-crepant-ade-closure`, the object that fell
between gate 502's **D2** (the pure lattice fact, controlled as **T**) and
**E3** ($P^{\rm mat}_{\rm ADE}$) and was therefore never classified.

---

## 0. Declared question

> `thm:finite-action-crepant-ade-closure` assumes "*Standard Model colour is
> represented by a primitive root subsystem $A_2\subset E_8(-1)$, and the
> Wilson cap is the primitive nonabelian ADE complement of this colour
> subsystem*". Gate 522 established that the carrier $G_{\rm geom}$ is
> unavailable and not adopted. **Is this hypothesis a load-bearing unlisted
> input, or is it redundant?**

The stakes: gate 522 rescoped the abstract to claim a *repaired* ledger. If
this hypothesis is an input, that claim is still incomplete.

## 1. Frozen criteria

The hypothesis is **redundant** iff the theorem's conclusion — cap $=E_6$,
boundary $=S^3/T^*$, deck $=\Z_3$ — is independently derived in the committed
content **without any colour input**. Otherwise it is **load-bearing** and must
be added to `sec:reader-guide`.

## 2. Pre-registered kills

- **K1 (ledger gap — the bad outcome).** If no committed route reaches
  $E_6$ without colour, the hypothesis is an unlisted input, the abstract's
  repaired-ledger claim is still wrong, and a fourth entry must be written.
- **K2 (voids the run).** If the claimed independent route itself smuggles in
  a colour input, K1 fires after all.
- **K3 (presentation defect).** If the route exists but the theorem *statement*
  still asserts the colour clause, that is a text defect requiring repair
  — distinct from a ledger gap and repaired differently.

## 3. Declared exits

- **Exit 1 — redundant.** The hypothesis is not an input; repair the text.
- **Exit 2 — load-bearing.** Add a fourth ledger entry; the abstract's claim
  needed further repair.

## 4. Prediction recorded in advance

**P1.** Exit 1, and K3 also fires. `rem:internal-selection-arc`(ii) states the
total-singularity scan re-run with internal conditions — Kronheimer ADE cap,
Nikulin glue integrality, the parity selector, connectedness (premise (b)) —
has the **unique** survivor $E_8$ with cap $E_6$, explicitly "with no
generation-count input" and with no colour input. If so the hypothesis is
redundant, but the theorem statement still carries it, and
`thm:action-to-ade` still routes its final clause through
`thm:colour-period-root-summand` — which is conditional on the unavailable
$G_{\rm geom}$ and is disclaimed by that theorem's own rigour note.

---

## 5. Results (run of 2026-08-09; script 528, **11/11**)

**EXIT 1 — THE HYPOTHESIS IS REDUNDANT. K1 did NOT fire. K3 DID.**
P1 confirmed in full. **The input ledger is complete as gate 522 left it**;
no fourth entry is required, and the abstract's repaired-ledger claim stands.

### 5.1 The independent route exists and is colour-free

`rem:internal-selection-arc`(ii), scripts 230/233: the total-singularity scan
under four internal conditions has the **unique** survivor $G=E_8$ with cap
$E_6$ —

- $A$/$D$ series die by a non-root rank-one leftover;
- $E_7$ (cap $A_5$, glue index 3 integral) dies by **parity alone** — the work
  formerly done by the generation count;
- $E_6$-total (cap $A_2{+}A_2$) dies by **connectedness**, premise (b).

Hence $n_{\rm char}=3=\operatorname{disc}(E_6)$ **with no generation-count
input and no colour input**. K2 did not fire: the four conditions are
Kronheimer's classification, Nikulin glue integrality, the script-221 parity
selector and premise (b) — none mentions colour.

### 5.2 K3 fired — a statement/note contradiction, in two places

1. `thm:finite-action-crepant-ade-closure` still carries the colour clause in
   its hypothesis list, presenting as necessary something the committed content
   derives without.
2. `thm:action-to-ade` is worse: its **statement** reaches the $E_6$ conclusion
   "*with Standard Model colour realised in the compact gauge-enhancement sense
   of Theorem `thm:colour-period-root-summand`*" — a theorem conditional on
   $G_{\rm geom}$ — while its **own proof's rigour note** says that carrier
   "*is unavailable … and colour is realised in the fibre/Wilson sector*".
   **The statement and the note contradict each other.**

The paper is already self-aware here; what is missing is that the awareness
lives only in the rigour note and never reached the theorem statements.

### 5.3 Repair applied

Both statements re-sourced to the internal route. The colour clause is
retained only as a *labelling* remark — the $A_2$ is a distinguished sublattice
whose complement is $E_6$ (`lem:colour-cap-index-three`, a theorem about
$E_8$), not a physical carrier claim.

### 5.4 Net effect on the ledger

**None.** The ledger is complete after gate 522. This gate closes the last
object gate 502's audit left unclassified, and closes it negatively — the
fifth object was never an input.

Next free script: 529.
