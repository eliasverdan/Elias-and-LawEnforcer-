# The cap-flux deck-breaking gate: the boundary supplies what the bulk cannot (v94)

**Gate 447 — 2026-08-04 (boundary programme Gate A)**
**Certificate:** `scripts/447_cap_flux_deck_breaking.py` — **25/25 PASS**
**Consumes:** gates 434/436/437 (SNF, linking form, APS transparency,
decorated bordism), gate 441 (covariance-diagonality), gates 444/445 (the
two bulk no-gos + their targets), gate 418 (the numerical affine-E₆
background, as the named follow-on venue).
**Type:** deterministic proof/consistency certificate (exact SNF over ℤ,
exact fractions, constraint-rank arguments).

## 1. Executive verdict

**The channel exists, is forced, and has exactly the right anatomy.**

Two committed topological facts, read together for the first time:
1. the flat ℤ₃ deck class does NOT extend over the simply connected E₆
   cap, and its decorated-bordism invariant is nonzero (gates 434/437);
2. the associated spin^c line DOES extend **non-flatly** — SNF(E₆) =
   (1,1,1,1,1,3) exact, fractional dual pairings with denominator 3
   (Q⁻¹ diagonal = 4/3, 10/3, 6, 10/3, 4/3, 2), generator self-pairing
   v² = −4/3, APS transparency (2v)²/8 − ρ/2 = 0 reproduced.

So the committed topology **forces flux on the cap**, and the flat deck
datum terminates on a charge-absorbing locus.  From this:

**MANDATORY-BREAKING THEOREM (S3).**  The symmetry that forbids the
deck-charged entries in the bulk *does not exist on the cap*.  In the
boundary quotient model, deck covariance kills all six off-diagonal
overlap directions (constraint rank 6 — the gate-441 theorem).  On the
cap, π₁(P) = 1 and the flat character does not extend: the three
boundary characters become sections of three *distinct honest line
bundles* L⁰, L¹, L² over one simply connected base, and the constraint
system on their joint pairings is **empty** (rank 0).  Charge-mixing
pairings are generically nonzero.  Bulk: forbidden.  Cap: mandatory.

**SELECTION RULES (S4).**  All ℤ₃ channels {1,2} are open (S1
surjectivity supplies integral lifts for every boundary charge — every
entry of gate 445's minimal point is reachable), and the m₁₂²
sector-phase channel is open through the center-allowed 10·16·16 Δ leg
(gate-444 B imported).  Both targets: OPEN.

**AMPLITUDE-CLASS DICHOTOMY (S5) — the structural result.**
- *Class (ii), wall-localized operators* (the Majorana/Δ sector: M_R
  entries, the μ₃ trilinear): these share the cap locus at the same
  committed scale (M_KK-class; no committed hierarchy separates wall
  from cap), so their flux pairings are **O(1) geometric overlaps** —
  exponential suppression would require an uncommitted scale.
- *Class (iii), bulk-fermion operators* (charged Yukawas): these reach
  the cap only through the committed instanton class
  e^{−S_eff} = 5.1×10⁻³.

**This explains the committed pattern the data demand**: deck breaking
is percent-class in the charged sector (where the m_s/m_d chain confirms
it) and O(1)-capable *exactly and only* in the Majorana/wall sector
(where the solar block needs d_min = 0.5 and the Higgs mixing needs
m₁₂²/w² = 0.9952 — both inside the natural O(1) window).  The split is
structural, not tuned: it follows from where the committed operators
live, the same anatomy gates 423/428 derived for the mass blocks.

## 2. Safety and discipline (S6)

- **Strong CP untouched**: cap-induced Majorana phases never enter
  arg det of the charged mass matrix; the charged-sector cap feed is
  class-(iii) small and inside the committed radiative bound.
- **Family kinematics untouched**: the rank-3 carrier and analytic index
  are index-level, boundary-covariant statements; the cap feeds
  mass/coupling entries only.  (Indeed this *supplies* the "controlled
  deck breaking" that gates 438/441 said realistic mixing requires.)
- **The no-gos are discharged, not contradicted**: gates 441/444/445
  excluded deck/sector-covariant sources; the cap flux is the named
  non-covariant datum, FORCED by committed topology (SNF + bordism),
  not postulated.  The gate-444/445 guard ("name your deck-charged
  datum first") is satisfied by construction.
- **The bordism ledger balances**: the nonzero ν(S³/T*, a) terminates on
  exactly this flux locus — gate 437's escape route (3) is the committed
  completion's own choice, now consumed rather than merely listed.

## 3. What changed in the ledger

| Object | Before | After |
|---|---|---|
| m₁₂² = 0.9952 w² | irreducible interface boundary datum (gate 444) | **cap-geometric quantity**: defined, unexecuted overlap quadrature |
| solar block (d₁,d₂,b₁,b₂) ≈ (0.4, 0.5, −0.4, −0.5) | data-blocked, awaiting JUNO (gate 445) | **cap-geometric quantity** (same venue); JUNO wiring unchanged until computed |
| deck-breaking anatomy | unexplained split (percent charged vs O(1) Majorana demanded) | **explained structurally** (class (ii)/(iii) dichotomy) |

Nothing is *derived numerically* yet: the O(1) coefficients require the
actual cap wavefunctions.  The named decisive follow-on is a bounded
computation in the style of sc.418:

> **THE CAP-OVERLAP QUADRATURE (next gate of this arc):** on the sc.418
> numerical committed affine-E₆ stable point (KN residual 7e-18),
> evaluate the flux-weighted overlap integrals of the wall-localized
> Majorana operators between charge sectors.  Targets, fixed in advance
> by gates 444/445: μ₃/w = 0.995 and the solar pattern
> (0.4, 0.5, −0.4, −0.5) at the sc.139 assignment.  A hit on either is
> a derivation of a former boundary datum from forced topology; a
> a structured miss (wrong pattern/magnitude) sends the data back to the
> irreducible ledger with the channel quantitatively closed.

Numerology guard: both targets were fixed by gates 444/445 BEFORE this
channel was opened; the quadrature's functional class must be stated
before evaluation.

## 4. Proposed propagation list — not executed

After author approval:
1. gate-444 and gate-445 docs: reclassification banners (datum →
   cap-geometric quantity, computation defined);
2. PREDICTIONS_LEDGER rows 1/2/8/10: append the cap-channel note
   (conditionality unchanged until the quadrature runs);
3. monolith rem:solar-flavour-status + prop:higgs-mass addendum: one
   sentence each (the named non-covariant source now exists; values
   pending the quadrature);
4. BOUNDARY_PROGRAMME_WORKPLAN.md: Gate A row DONE, quadrature row added.

Next free script: 448.
