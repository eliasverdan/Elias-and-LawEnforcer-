> # STALE - snapshot, retired 2026-08-17
> This was the hand-maintained entry point. Its conventions moved to
> `README.md` and its frontier reporting is now generated into `STATUS.md`,
> which cannot drift. It is kept because its per-gate notes for 584-605 are
> a record, but it presented gate 605 as the frontier when the corpus had
> reached 649. Read it as a dated snapshot, never as current state.

# START HERE

Entry point for the v94 corpus. Written 2026-08-10; foundation status reset
2026-08-14 and frontier status updated 2026-08-15.

> # CURRENT FOUNDATION RESET -- GATES 584--605
> `FOUNDATION_CONTRACT_v94.md` is the normative dependency ledger. Older
> claims that two postulates unconditionally yield a physical Pati–Salam
> theory or a generation count are superseded.
>
> **PUBLIC ARCHIVE CURRENT (2026-08-15).** The 460-page monolith, 18-page
> overview, Gates 602--605, split ledgers, environment report and SHA-256
> manifest have been rebuilt and verified by package checks B01--B12.

---

## What this is

A programme testing which Standard Model structures follow from the bundle of
pointwise Lorentzian metrics over spacetime. Its proved foundation is a
kinematic classification plus explicit obstructions; physical gauge/matter
and family claims are conditional on the extension axioms in the foundation
contract. The main technical source is
`sm_from_lorentzian_metrics_standalone_clean.tex`.

Three standalone spectral-algebra papers and a standalone Paper I sit alongside
it in `spectral_algebra_paper/` and `series/`.

## Read in this order

| # | file | what it gives you |
|---|---|---|
| 1 | **`FOUNDATION_CONTRACT_v94.md`** | canonical ontology, physical-extension boundary, spectral scope, and rank-free family theorem |
| 2 | **`RANK_FREE_FAMILY_MODULE_GATE_v94.md`** | gate 584: arbitrary-rank classification and conditional cover-primitivity theorem |
| 3 | **`FOUNDATION_SEMANTIC_PROPAGATION_GATE_v94.md`** | gate 586: whole-surface semantic and release/reproducibility audit |
| 4 | **`PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md`** | gate 591: homogeneous spin lift, invariant-majorant obstruction, and auxiliary realization boundary |
| 5 | **`OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md`** | gate 592: no-amplification obstruction and deck/full-$T^*$ module split |
| 6 | **`GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md`** | gate 593: global-form census, genuine-line input, and conditional deck-anomaly exclusion |
| 7 | **`FAMILY_COMMUTANT_NO_GLOBAL_SYMMETRY_GATE_v94.md`** | gate 595: interacting-family commutant test and no-global non-selector |
| 8 | **`MINIMAL_PHYSICAL_EXTENSION_CLASSIFICATION_GATE_v94.md`** | gate 596: least extension classification and vertical-frame reuse theorem |
| 9 | **`RESTRICTED_MICROLOCAL_LORENTZIAN_SPECTRAL_ACTION_GATE_v94.md`** | gate 597: restricted direct Lorentzian density and remaining BV/$a_4$ boundary |
| 10 | **`LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md`** | gate 599: exact formal $a_4F^2$ coefficient and direct-Lorentzian constant-term obstruction |
| 11 | **`BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md`** | gate 600: common-calculus obstruction and conditional local BRST doublet lemma |
| 12 | **`LORENTZIAN_A4_BV_PROPAGATION_GATE_v94.md`** | gate 601: cross-surface propagation and release verification |
| 13 | **`FINITE_KO6_MINIMAL_REPAIR_CLASSIFICATION_GATE_v94.md`** | gate 602: bounded strict-repair classification and generated-family-algebra trilemma |
| 14 | **`LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md`** | gate 603: no natural local observer and exact conditional HDA match |
| 15 | **`BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md`** | gate 604: one explicit declared EFT/operator benchmark with its wall seam |
| 16 | **`CANONICAL_WALL_KERNEL_COMPLETENESS_GATE_v94.md`** | gate 605: selected APS branch remains index-only; transmission alternative conditional |
| 17 | **`LOGICAL_CHAIN_v94.md`** | older whole-chain map; read only with the foundation contract |
| 18 | **`PREDICTIONS_LEDGER_v94.md`** | dependency-aware prediction and negative-result rows |
| 19 | **`GATE_INDEX.md`** | gate documents and status banners |
| 20 | `SCRIPT_NUMBER_LEDGER.md` | detailed prose verdict for each script, newest first |

If you only read one thing, read **`FOUNDATION_CONTRACT_v94.md`**.

## The one-paragraph version

Metric-bundle geometry classifies a DeWitt family. The explicit
GR/trace-reversal selector $\lambda=-1/2$ gives tangent signature $(6,4)$, a
maximal-compact algebra type of Pati--Salam, and half-spin content
$\mathbf{16}$. Gate 591 proves that the homogeneous full complex spinor bundle
exists with rank $32=16+16$, but its formal Dirac expression exchanges the two
chiral halves and there is no full-$G$-invariant local fundamental symmetry or
positive Hilbert majorant. A closed physical Krein--Dirac realization therefore
needs an auxiliary spacelike reflection; Krein self-adjointness is conditional
on completeness of its reflected Riemannian metric. Separately declared
physical data turn the kinematics into an EFT. Gate 584 shows that the family
forms allow rank two and every higher rank. Under `GEN3-COV`, cover-module
simplicity gives exactly three regular **deck modes**; the independent
`GEN3-FAC` factorisation premise is needed to identify the full-$T^*$ module as
$K_{\rm reg}$ rather than the triplet $\tau$. Gate 593 leaves the connected
global form and genuine-line lattice as inputs; its deck anomaly excludes a
nontrivially and uniformly charged one-$\mathbf{16}$ only if the deck
$\mathbb Z_3$ is promoted to a gauged internal symmetry. ADE, cap, Wilson and
phenomenological layers inherit these dependencies. Gate 595 shows that
ordinary interactions can remove an amplified family symmetry for every
multiplicity, so “no global symmetries” does not select one copy. Gate 596
identifies a genuinely economical physical extension: in the faithful-quotient
sector the pulled-back vertical frame bundle can be reused as the principal
bundle home, although the reduction, connection, field and action remain
inputs. Gate 597 directly constructs a Lorentzian scalar on-diagonal density on
a restricted non-trapping/ultrastatic base class. Gate 599 verifies the exact
full-Dirac Wick/local $a_4F^2$ coefficient and its Gate-270 match, but does not
extend the current Lorentzian theorem: $u_2$ is regular, the target $h^0$ term
remains inside $O(h^0)$, contour resonance projectors can contribute at that
order, and phase/cutoff-moment matching is unresolved. Gate 600 retains a
rigorous linear local causal/Hadamard BRST framework and a conditional
exact-$Q$, $\xi=1$
doublet lemma; the common BV/BRST supertrace, gauge-fixing independence and a
global trace remain open. Gate 602 finds no zero-cost strict KO-6 repair in its
complete one-central-point search and no gauge-free generated family-mixing or
amplification selector in its bounded block-algebra class. Gate 603 proves that
the bare metric supplies no universal local finite-jet observer/foliation: the
HDA/HKT route matches `lambda=-1/2` exactly only after its canonical bridge is
supplied, so it deletes no input. Gate 604 freezes one coherent faithful-
quotient benchmark, with a self-adjoint physical Weyl Hamiltonian and a
separate closed-Fredholm partial-`E6` APS wall operator. Gate 605 leaves the
selected APS wall at index-only status; its exact transmission alternative is
a different conditional operator, and neither route derives a physical
intertwiner, exhaustiveness, no amplification or full-`T*` factorisation. The
narrow downstream phenomenology target is therefore an explicit resolved-`E6`
representative and charged resolved-core profile calculation.

## Conventions

**Registration before execution.** Every investigation has a `*_GATE_v94.md`
document whose question, method, pre-registered kills and declared exits are
written *before* any computation runs. Everything above the horizontal rule in
those files is frozen; results go below it.

**Certificates.** Every structural claim has an executable script in
`scripts/`. Output uses three tags, tallied separately:

- `[PASS]`/`[FAIL]` — a **computed** condition
- `[DETERMINATION]` — a recorded value, not graded
- `[ASSERT]` — delegated or definitional, with a **named source**

The split exists so an N/N total can never silently conflate a computation with
an assertion.

**Status banners.** A superseded document says so in its first line:

```markdown
> # RETRACTED 2026-08-10
> # VOID - superseded by gate NNN
> # STALE - SUPERSEDED by gates NNN/NNN
```

Run `python scripts/tools/build_gate_index.py --check` to find documents
without one. **Do not trust an unbannered document to be current** — most of
the corpus predates this convention, and that gap is reported rather than
hidden.

**Negatives stay on the record.** Retracted conclusions, voided runs and
refuted predictions are kept with their reasoning intact, not deleted.

## Tools

```bash
python scripts/tools/build_gate_index.py      # regenerate GATE_INDEX.md + gates.json
python scripts/tools/lint_repo.py             # cross-reference and ledger consistency
python scripts/tools/gatelib.py               # self-test the certificate helpers
python scripts/489_build_publication_packages.py   # rebuild the deposit archives
```

New certificates should `from gatelib import Cert, tex` rather than hand-roll
probes — see the header of `scripts/tools/gatelib.py` for why.

## Current state

- **The frontier audit is complete through Gate 605.** Consult
  `SCRIPT_NUMBER_LEDGER.md` before claiming the next number.
- **Foundation reset (2026-08-14):** canonical contract installed; the
  metric-only connection obstruction is retained; flat-fibre and unconditional
  physical-generation headlines are withdrawn.
- **Gate 584:** 32/32 computed checks passed, with 2 sourced algebra
  assertions. Exit **NOT FORCED / PRIMITIVITY SUFFICIENT**: the weak forms
  admit rank 2; cover-primitivity gives the regular rank-3 module without
  assuming rank.
- **Gate 585:** 36/36 computed checks passed, with 1 sourced spin assertion.
  Exit **RESET COHERENT**: the contract DAG, exact DeWitt/global-kernel
  algebra, and its registered presence checks agree. Gate 586 supersedes its
  propagation coverage with whole-surface semantic tests.
- **Gate 586:** 59/59 semantic propagation checks pass; the release tooling and
  whole-body status surfaces are repaired.
- **Gate 587:** the old scalar-to-spinor spectral proof fails; a named product-
  Wick model has no $L^2$ kernel, but it is only an auxiliary realization, not
  the physical homogeneous Krein--Dirac operator. The curvature contribution
  is $R_F/4=-9$, not a positive mass bound.
- **Gate 588:** the HKT/ADM coefficient matches $\lambda=-1/2$ only after an
  explicit canonical-to-covariant bridge axiom, so it does not reduce inputs.
- **Gate 589:** the completed-wall Berry family has nonzero commutant curvature
  but spans rank 0 of the 21 Pati--Salam directions.
- **Gate 590:** neither strict nor relaxed positive trace weights repair the
  refuted coupling relation, and positive weights preserve the rank-two
  finite-vacuum anti-selection.
- **Gate 591:** 26/26 computed checks passed, with 6 sourced assertions. Exit
  **AUXILIARY REALIZATION ONLY**: the homogeneous rank-32 spinor bundle and
  formal chiral Dirac expression exist, but no $G$-invariant local positive
  majorant does. A chosen polarization gives a closed dense minimal domain;
  Krein self-adjointness additionally requires completeness of the reflected
  Riemannian metric. Spectrum and kernel claims stop before that choice.
- **Gate 592:** 32/32 computed checks passed, with 6 sourced assertions. Exit
  **CONDITIONAL / RESTATEMENT ONLY**, with a wrong-module warning: locality,
  covariance, pure Fock vacuum, irreducible CAR GNS and connectedness all
  permit arbitrary amplification. `GEN3-COV` fixes three deck modes, while the
  independent `GEN3-FAC` selects $K_{\rm reg}$ rather than $\tau$ as the
  full-$T^*$ extension; neither premise is derived by those standard axioms.
- **Gate 593:** 42/42 computed checks passed, with 9 sourced assertions. Exit
  **INPUT / ANOMALY-BLIND**: local $\mathbf{16}$ matter permits the cover or its
  faithful diagonal-$\mathbb Z_2$ quotient, and genuine lines remain input.
  Anomaly arithmetic conditionally excludes a nontrivial uniform gauged-deck
  charge on a single $\mathbf{16}$; it does not apply to a geometric deck label
  and does not select one regular triple.
- **Gate 595:** 35/35 computed checks passed, with 3 sourced assertions. Exit
  **NO SELECTOR -- INTERACTIONS BREAK**: generic connected mixing removes the
  amplified family commutant for every $m$. A no-global-symmetry principle can
  constrain interactions, but it does not derive $m=1$ or choose
  $K_{\rm reg}$ over $\tau$.
- **Gate 596:** after an adversarial topology correction, 90/90 computed checks
  passed, with 14 sourced assertions. Exit **REUSED/RESTRICTED-DIRECT EQUALITY
  CLASS LEAST IN REGISTERED PREORDER / RELATIVE ONLY**: under A1--A7, the pulled-back
  vertical orthonormal frame construction lies in the least direct-bundle
  equivalence class in the faithful diagonal-$\mathbb Z_2$ quotient sector. It
  reuses a bundle home, not the
  reduction, connection, field, action or line data. In the live spin-spacetime
  branch the fixed spacetime spin structure induces the compatible product
  lift; generic bundles outside that induced sector may remain obstructed.
- **Gate 597:** 35/35 computed checks passed, with 8 sourced assertions. Exit
  **RESTRICTED LOCAL DENSITY ONLY**: the published scalar theorem applies on
  imposed non-trapping Lorentzian-scattering or complete ultrastatic bases, and
  a narrower Dirac-square result is a preprint reaching $a_2/u_1$. The full
  BV/BRST supertrace, global trace and Lorentzian Yang--Mills $a_4/u_2$ term
  remain open.
- **Gate 599:** 59/59 computed checks passed, with 12 sourced assertions. Exit
  **L**: the full-Dirac Wick/local $a_4F^2$ coefficient is exact, but the direct
  Lorentzian $u_2/h^0$ bridge fails its remainder, contour, regulator, phase and
  moment tests.
- **Gate 600:** 96/96 computed/static checks passed, with 13 sourced assertions.
  Exit **O**: the literal common Lorentzian BV spectral calculus is obstructed
  on the frozen standard formulation. A linear local causal/Hadamard BRST complex and
  conditional exact-$Q$, $\xi=1$ doublet cancellation survive; neither is a
  common Gaussian supertrace or gauge-parameter-independence theorem.
- **Gate 602:** 67/67 computed/static checks passed, with 4 separately reported
  sourced assertions. Exit **RELATIVE-ONLY / NO ZERO-COST STRICT REPAIR**: the
  54-case one-central-point search contains rational-PD repairs, but every one
  adds gauge/exotic/one-form or vacuum costs. The tested family algebras yield a
  trilemma, not a multiplicity selector.
- **Gate 603:** 42/42 computed checks passed, with 4 sourced assertions. Exit
  **N**: no universal local finite-jet observer/foliation follows from the bare
  Lorentzian metric. The supplied HDA/HKT package matches `lambda=-1/2`, but
  `AX-LAMBDA -> AX-HDA-BRIDGE` deletes zero foundational inputs; signature
  `(6,4)` fixes only the ray `lambda < -1/4`.
- **Gate 604:** 69/69 computed/declaration checks and 20/20 source assertions
  passed (**89/89 total**). Exit **B**: one faithful-quotient EFT/operator
  benchmark is internally consistent. Its physical Weyl Hamiltonian is
  self-adjoint on `H^1`; its auxiliary partial-`E6` chiral APS operator is only
  closed Fredholm, uses `V16` as an external spectator and claims no kernel
  completeness or honest physical wall twist.
- **Gate 605:** 77/77 computed/static checks and 8/8 analytic/source assertions
  passed. Exit **I**: the selected spectral-APS wall remains index-only. The
  rigid-root transmission theorem is a different cap-dependent problem unless
  no-crossing and boundary comparison are proved; physical realization,
  exhaustiveness, amplification and the `K_reg`/`tau` fork remain open.
- Input ledger repaired (gate 522) and independently audited complete (gate 528)
- **Public archive current:** the 460-page archive includes all eight
  Gate-602--605 note/script files and the present control-surface updates; its
  payload manifest and source/PDF mirrors verify byte-for-byte.

**2026-08-10 strengthening arc (gates 538–541 + the Lean audit):**

- **Gate 538** — the connection obstruction is now a **general theorem**: a
  natural $G$-connection on $X^n$ needs $\dim G \le n(n-1)/2 = \dim so(n)$, so
  **Levi-Civita saturates the bound in every dimension**, and at $n=4$ both
  Pati–Salam (21) and the Standard Model algebra (12) are excluded. The
  programme's deepest gap is an instance of it.
- **Gate 539** — Route A assembled as a **qualified positive**: given the
  connection as one declared field, its kinetic term, location, sign,
  coefficient and uniformity are all derived. The unification consequence is
  **refuted** (row 11) and is disclaimed.
- **Gate 540** — the committed cap map's reality is an **undeclared
  restriction**, not a theorem. **Row 21's first-octant exclusion is
  WITHDRAWN**; row 8 is flagged as exposed and not yet re-derived.
- **Gate 541** — 4 ambiguous citations repaired by content, 2 range endpoints
  reported; flavour and cosmology swept for the first time, **no script-96
  signature**.
- **Lean** (`LEAN_FORMALISATION_AUDIT_v94.md`) — **eight theorems asserting
  `True`** were removed; gate 538's arithmetic is machine-checked; the
  hypercharge result is now **kernel**-checked rather than compiler-checked.

**Open, in rough order of tractability:**

1. **Prove the missing vector-bundle $u_2$ theorem** with a remainder smaller
   than constant order, controlled $\varepsilon\downarrow0$ limit and phase,
   and a canonical contour or relative resonance-projector subtraction. Then
   construct a mixed/nonminimal BV calculus with common BRST graph domains and
   projectors, correct determinant weights, eta phase and a Nielsen identity.
2. **Turn the Gate-596 vertical-frame reuse into a fully specified faithful-
   quotient EFT package**, or prove that its compact reduction/spin choice is
   necessarily observer- or topology-dependent. Treat the global-form choice,
   line lattice, connection and propagating field as explicit inputs unless a
   new theorem supplies them; the live spin branch already supplies a compatible
   product lift.
3. Does the fibre orbifold owe an undetermined fixed-point coupling analogous
   to `c_T*(mu)`? (gate 502's flag; gate 537 could not settle it)
4. A source of an independent CP-odd phase for the $L\!\leftrightarrow\!R$
   assignment (gate 532 sharpened the requirement)
5. Supply a physically motivated spacelike reflection/polarization and domain
   for the curved-fibre Dirac operator, then prove completeness or another
   self-adjointness criterion. The full-$G$-invariant-majorant route is closed.
6. Find an independent dynamical or superselection principle that forbids
   $K_{\rm reg}\otimes\mathbb C^m$ for $m>1$ without merely restating the family
   commutant, while separately justifying `GEN3-FAC` if the full-$T^*$ module is
   meant to be $K_{\rm reg}$.
7. Specify the connected global form, genuine-line lattice/discrete theta data,
   LR lift and whether deck $\mathbb Z_3$ is geometric, global or gauged. Local
   anomaly cancellation does not choose these data.
8. The physical connection's **origin** is not an open metric derivation: the
   metric-only route is closed negative and the EFT supplies it through
   `AX-PHYS`. A new proposal must add genuinely new source data.
9. **Only after the operator and cap profile are specified**, compute the
   charged resolved-core radial profile identified by Gates 579--583. More
   proxy, eta-only or scalar-rescaling scans are a stop condition.
10. Formalise the representation-theoretic Tier-0 core in Lean (max compact,
   branching, force localisation) — the claims most worth machine-checking,
   and not started

**Closed and not worth reopening:** inflation (six computed routes), the colour
placement (never an input), branch-locality (forced and localised), the
interface ledger (proved irreducible), a full-$G$-invariant local spinor
majorant, no-amplification from the Gate-592 standard axioms alone, and a
global-form selector from local anomaly freedom alone. Gate 595 also closes a
bare no-global-symmetry selector for $m=1$.

## A caution for anyone auditing

Five probe defects occurred in the 522–537 arc — hand-rolled patterns looser or
subtler than the claims they tested. In **every** case the underlying content
survived and the probe was wrong. When reading certificates from that arc, the
`[DETERMINATION]` lines are more reliable than the pass/fail lines, and
`gatelib.py` exists to stop the pattern recurring.
