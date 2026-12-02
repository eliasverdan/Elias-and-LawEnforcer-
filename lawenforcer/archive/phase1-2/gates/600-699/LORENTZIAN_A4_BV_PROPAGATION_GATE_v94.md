# Lorentzian \(a_4\) and BV/BRST propagation gate (v94)

## Registration

**Gate 601 -- 2026-08-14**  
**Registered:** after Gate 599 reached its final certified exit, after Gate 600's
scientific tests and exits were frozen, but before the Gate 600 certificate was
created or run, before `scripts/601_lorentzian_a4_bv_propagation.py` existed,
and before any Gate 599--600 result was propagated into maintained contract,
paper, ledger, PDF, or release surfaces.  
**Consumes:** Gate 599's certified `EXIT L` and the eventual exact certified
Gate 600 branch without strengthening either result.

This gate checks semantic propagation and release currentness.  It does not
turn a formal heat coefficient into a Lorentzian asymptotic, and it does not
turn a conditional cohomological cancellation into a one-loop determinant or
gauge-fixing-independence theorem.

## Frozen tests

### P1 -- exact formal \(a_4F^2\) coefficient

The maintained contract and explanatory surfaces must preserve all of the
following.

1. For the full four-component spacetime Dirac trace, with anti-Hermitian gauge
   curvature and the Gate-270 Wick/local conventions,
   \[
   \frac1{(4\pi)^2}\frac{180(-2)+30(4)}{360}
   =-\frac1{24\pi^2}
   \]
   multiplies \(\operatorname{tr}_V F_{\mu\nu}F^{\mu\nu}\).  A spacetime-Weyl
   trace gives half this coefficient.
2. The three internal Pati--Salam Dynkin indices are \((2,2,2)\), so the same
   formal convention reproduces Gate 270's
   \(\mathcal M_\chi(12\pi^2)^{-1}\sum_iF_i^2\) and
   \(g_i^{-2}=\mathcal M_\chi/(3\pi^2)\).
3. This is a formal Wick/local coefficient identity.  The Lorentzian phase,
   the identification of \(\mathcal M_\chi\) with the microlocal cutoff moment,
   and the full-Dirac versus chiral determinant data remain named
   prescriptions.

**Kill A1:** advertise Gate 599 as a proof of a canonical directly Lorentzian
four-dimensional \(a_4F^2\) spectral-action coefficient.  
**Kill A2:** omit the spacetime-spin-trace, phase, cutoff-moment, or parity-odd
chiral-phase qualifications.

### P2 -- constant-order analytic obstruction

The maintained surfaces must say why the direct Lorentzian bridge remains
open.

1. In four dimensions the proved twisted-Dirac-square poles are
   \(\alpha=2,1\); \(u_2/a_4\) lies at regular \(\alpha=0\).
2. The displayed Dirac cutoff result leaves an \(O(h^0)\) remainder at the
   desired constant order.  It supplies neither an isolated \(u_2\) term nor a
   smaller remainder.
3. Changing an admissible resonance contour can contribute
   \(f(0)\Pi(x,x)\) at that same order.  Residue independence therefore does
   not imply constant-term independence.
4. A vector-bundle \(u_2\) expansion, coefficientwise
   \(\varepsilon\downarrow0\) control, a fixed scale convention, Lorentzian
   phase, and a canonical contour or justified relative projector subtraction
   are still required.
5. `S3-LOR` remains open, and no result is promoted from the restricted base
   class to the multi-time metric bundle \(Y\).

**Kill A3:** treat the phrase “further terms can be expressed” or an
\(O(h^0)\) remainder as an isolated \(h^0\) coefficient.  
**Kill A4:** discard finite-rank smoothing terms at constant order merely
because they do not affect residues.

### P3 -- BV/BRST result and exact scope

Propagation must follow Gate 600's exact certified exit.  At most the
following conditional lemma may be retained unless its stronger exit tests
actually pass:

> At \(\xi=1\), if paired even and odd blocks share their closed domains,
> contour, cutoff and regulator limit; if \(Q\) and a contracting homotopy
> intertwine the operators and resolvents; and if every crossed resonance
> projector is paired with the required relative weight, then an acyclic local
> cohomological doublet contribution cancels through constant order, modulo
> cohomology and determinant/eta phase.

The maintained surfaces must distinguish that implication from the programme's
actual one-loop BV Hessian problem:

1. the standard \(\xi\ne1\) gauge Hessian is nonminimal;
2. retaining the Nakanishi--Lautrup \(B\) field gives a mixed-order system,
   while eliminating it requires the Schur determinant and normalization;
3. a common scattering graph domain, resolvent, contour and paired resonance
   subcomplex have not been constructed;
4. Gaussian determinant weights are not merely \((-1)^{\mathrm{gh}}\), and the
   Gate-270 fermionic spectral-triple trace is not the BV one-loop
   superdeterminant or beta-function coefficient;
5. squaring chiral fermions loses the determinant-line/eta phase; and
6. a calculation in one Feynman-type gauge does not prove a Nielsen/Ward
   identity or gauge-parameter independence.

The proven causal/Hadamard BRST complex and conditional Ward identities may be
reported at their actual local/formal level.  They are not a common
complex-power supertrace.

**Kill B1:** claim that Gate 600 proves a common BV/BRST Lorentzian supertrace
unless its final certificate reaches the preregistered positive exit.  
**Kill B2:** infer \(\partial_\xi=0\) from a calculation only at \(\xi=1\).  
**Kill B3:** identify cohomological supertrace weights with Gaussian determinant
weights, or identify the classical spectral action with a one-loop induced
action.  
**Kill B4:** treat the order-zero \(B\) block, eta phase, boundary terms, or
resonance projectors as automatically harmless.

### P4 -- canonical claim rows and dependency ceiling

The foundation contract must:

- retain `S3-LOR` and the common-BV claim as `[OPEN]`;
- add a separate conditional formal/local \(a_4F^2\) row depending on the
  supplied physical connection and analytic/Wick prescription;
- add only the conditional paired-doublet lemma actually earned by Gate 600;
  and
- keep both new rows off the main dependency spine as side results that do not
  close the open analytic nodes.

Every physical Yang--Mills statement continues to depend on `E1-PHYS` and
`S1-SA`.  No gauge bundle, connection, field, cutoff datum, family multiplicity,
global trace, or full-\(Y\) operator is derived by Gates 599--600.

### P5 -- control surfaces

Require:

- exact Gate 599--601 rows in the detailed ledgers and generated gate index;
- dynamically recomputed script-ledger counts rather than frozen expected
  totals;
- current Gate 599/600 wording in the contract, `START_HERE.md`, root README,
  root and publication Zenodo descriptions, logical chain, overview, monolith,
  overview README, and publication-builder README template;
- scoped static bans for the upgrades in P1--P4; and
- zero malformed control bytes or unbalanced TeX environments/delimiters in the
  touched Markdown and TeX sources.

### P6 -- release verification

After semantic propagation, rebuild and verify:

1. the root monolith and overview PDFs;
2. the generated publication monolith source/PDF mirrors;
3. the monolith archive and manifest;
4. inclusion of all six Gate 599--601 note/script artifacts;
5. byte equality of live, publication, and archived monolith source/PDF; and
6. public metadata, page counts, gate ranges, and archive-currentness wording.

The pre-build certificate must truthfully return release rebuild required.  A
verified exit is available only after the final deterministic archive includes
the updated Gate 601 result itself.

## Frozen exits

- **EXIT PROPAGATED / RELEASE VERIFIED:** every semantic, dependency, ledger,
  index, PDF, archive and currentness test passes.
- **EXIT PROPAGATED / RELEASE REBUILD REQUIRED:** semantic propagation and
  control surfaces pass, but the package is not yet rebuilt and verified.
- **EXIT CONTRADICTED:** a maintained surface promotes the formal \(a_4\)
  identity or conditional BRST result beyond the certified scope.
- **EXIT MACHINERY FAILURE:** a source, parser, certificate, build, manifest or
  byte-currentness check cannot be evaluated.

## Stop rule

Gate 601 may repair claims, dependencies, ledgers, generated indexes, PDFs and
release artifacts.  It may not change the scientific verdicts of Gates 599 or
600, choose a resonance prescription, supply a new gauge-fixing theorem, or
remove an analytic/physical input.

*(Everything above this line was frozen before the Gate 600 certificate, the
Gate 601 certificate, propagation edits, or release rebuild.)*

## Results

Gate 600 finalized at **96/96 computed/static checks passed, 13 sourced
assertions, EXIT O**.  Its scoped obstruction and local survivor were then
propagated together with Gate 599's **59/59 + 12 sourced, EXIT L** result.

The first Gate-601 execution returned 56/61 because five static probes were too
literal: one expected “12 sourced assertions” rather than the note's “12
literature statements ... as sourced assertions,” and four did not normalize
LaTeX's nonbreaking `~` in `Gate~599`/`Gate~600`.  The semantic sources already
contained the required distinctions.  The normalizer and count needle were
corrected; no claim, dependency, kill, release condition, or scientific exit
changed.

The corrected pre-release execution returned:

    COMPUTED: 61/61 passed, 0 failed
    ASSERTED: 0

    EXIT PROPAGATED / RELEASE REBUILD REQUIRED

All semantic, dependency, ledger, generated-index and builder-template checks
therefore pass.  The remaining negative determination is intentional: the last
archive stops at Gate 598 and contains 0/6 Gate-599--601 note/script artifacts.
The final execution follows the two PDF builds and deterministic package
rebuild.

The first deterministic package rebuild then passed all **13/13** builder
checks.  It produced a 459-page monolith and retained the 18-page overview as
the separately delivered companion PDF.  The terminal Gate-601 execution
returned:

    COMPUTED: 61/61 passed, 0 failed
    ASSERTED: 0

    EXIT PROPAGATED / RELEASE VERIFIED

The terminal determination found all **6/6** Gate-599--601 note/script
artifacts in the archive, verified all **1171** declared payload hashes, and
confirmed byte equality of the live, publication and archived monolith source
and PDF.  This changes only the release-currentness determination; the Gate-599
and Gate-600 scientific verdicts are unchanged.
