# Scoping D0P: door 0, what other than supersymmetry could force a pure-spinor vacuum? (15 November 2026)

*The stock-take of 15 Nov named door 0, "a framework not yet named", as the one open door and asked its sharpest
question: what, other than supersymmetry, could force the vacuum to be the square of a right-handed pure spinor? The
author said "do both" (this scoping and Test Q9-GW).*

- *Files (this folder):*
  - *`BRIEF.txt`: the brief, with the target P1–P5, the bar and the known obstructions. Its prefix sha256 is 988f867d…
    f00d (witness in the main session's scratchpad, 15 Nov 12:05).*
  - *`working/G_CANDIDATES.txt`: Agent G, the generator, record-blind. 31 candidates and a top ten; checks in
    `working/G/`.*
  - *`working/Q_SCREEN.txt`: Agent Q, the screen against the record. Checks in `working/Q/`.*
- *Not refereed. Nothing outside this folder was edited.*

## 0. Short answer

- **None of the 31 candidates survives.** The screen found 24 CLOSED-BY-RECORD, 6 KILLED-QUICK, 1 RELOCATES, 0 GENERIC
  and 0 SURVIVES.
- **The frontrunners:**
  - **G10, decoherence by charge monitoring.** During condensation the gauge bosons "measure" the condensate's charges,
    and the state that produces least entropy is selected. Complete positivity makes every rate positive, so the sign
    comes free.
    - The variance the generator computed is for one carrier fermion, z in C⁸. There it is least at D5 for every pair
      of rates.
    - The construction's order parameter is the bosonic block H = zz^T (BIG l.3010-3027), read as a classical field.
      There the variance is Casimir-weighted: E is the minimum among rank-one blocks, and the sextet is the global
      minimum. This is the record's tr M_V² functional, which favours E (Q_SCREEN check 1).
    - A Majorana pair condensate gives E for every pair occupation below ½, which covers the whole relativistic vacuum.
    - So complete positivity supplies exactly the positive sign that the record's monotone theorem says gets the
      ordering wrong. The record closes einselection and classicality selection already (classicality screen §3.1,
      §3.3; kill ledger B11, B32).
  - **G07, any generic one-body background.** This is the record's adjoint-vev "Zeeman" mechanism. The background's
    presence, portal and scale are declared, and strict K2's content has no (15,1,1) or (1,1,3) scalar.
  - **G17, a reality condition plus the majorant.** For the always-null vector bilinear v(z), "real up to a phase" is
    the same as v = 0, which is P1 restated (computed). Nothing in the construction supplies the reality condition.
    The majorant, which gravity's emergence supplies, only turns "real" into "zero". It RELOCATES the dial.
- **New results, unrefereed:**
  - **A carrier-level Koszul obstruction (Q-2).** The six Cartan quadrics that cut out D5's cone span exactly the
    sextet. So any nilpotent charge Q = z·d whose square gives them needs odd (4,1,2) and even (6,1,1) generators with
    {d, d} ∝ ε P: the 6D N = (1,0) super-translation algebra, with SU(2)_R as its R-symmetry. Scoping DT had the 10D
    version, on the 16. This shows the supersymmetry requirement is not a 10D artefact: it already holds on the
    8-dimensional right-handed carrier. Strict K2 excludes it, as in DT.
  - **The three readings of charge-monitoring decoherence (Q-1),** on unit rank-one blocks:

    | Reading | Variance | Minimum |
    |---|---|---|
    | Classical field (Glauber) | 2C₂ + 2\|μ\|² | E among rank one; the sextet overall |
    | Number state | 2(C₂ − \|μ\|²) | D5 among rank one; the sextet overall |
    | Pair condensate | 2pC₂ + (2p − 4p²)\|μ\|² | E for every p < ½ |

    Only the one-fermion reading, whose domain contains no sextet, favours D5.
  - **Reality is purity (Q-3).** For v(z) in V₊ ⊗ C, any reality-up-to-phase condition is equivalent to v = 0.
  - **The two vacuum signs (Q-4).** η_eff's quadratic part is the decuplet-over-sextet mass ordering. The two signs
    differ only through quartic terms at the vev, so the count does not fall.
- **What it means** [I].
  - Forcing purity kinematically needs a holomorphic constraint with a nilpotent origin. That is supersymmetry, now at
    the level of the carrier itself. Strict K2 excludes it at every scale: it forbids c = +1 fermions such as
    gauginos, not just light ones.
  - The routes that are not kinematic choose a state or minimise an energy. Those meet the lock, which needs a
    negative-norm state below 2 m_R, and the Casimir anti-correlation, which needs a negative-norm compact-channel
    mediator.
  - So a door-0 framework must do one of three things:
    - carry a Krein-negative structure (a ghost or fakeon; door H7b is bounded at MODEL-BUILDING);
    - fix the datum by a mechanism outside every class the record has characterised;
    - or reopen strict K2, which the author has kept.

## 1. Proposed sharpenings for SPEC (unrefereed)

*Applied 16 Nov at the author's instruction ("Apply SPEC lines"): Q-2, Q-3 and Q-4 under J3 (i), Q-1 under J3's
(iv)/ordering bullet, and a line in SPEC §4's searches block, all marked unrefereed.*

- Under J3 (i): the carrier-level Koszul obstruction (Q-2), and "reality is purity" (Q-3).
- Under J3's (iv)/ordering bullet: charge-monitoring decoherence with completely positive rates is a Casimir-monotone
  rule. In the construction's readings it favours E and the sextet (Q-1).
- Under J3 (i): η_eff's quadratic part is the decuplet-over-sextet ordering, and only quartic terms separate them
  (Q-4).
- Not new, but checked:
  - "D5 against E is 'no sextet' for rank-one blocks" is in the record (BIG l.3054-3058, prop:dressing).
  - "Charge-rewarding backgrounds give D5" is the record's boson-signed rule (BIG l.4825-4831).
  - The generator's slogan "unitary structures pick E, holomorphic ones pick D5" is wrong as stated: maximising the
    unitary moment map picks D5 (Theorem T). The sign decides.

## 2. The 31 candidates

| | Candidate | Class |
|---|---|---|
| G01 | Koszul nilpotency on the carrier | CLOSED (DT; extended by Q-2) |
| G02 | Holomorphic dual-pair Gauss law | CLOSED (zero set is C3, declared) |
| G03 | Plebanski simplicity on a unified B-field | CLOSED |
| G04 | Exceptional Jordan rank one | CLOSED |
| G05 | Rank one in a definite channel | CLOSED (prop:dressing, cor:onebit, premise B2) |
| G06 | Large-representation coherent limit | CLOSED (classicality screen) |
| G07 | One-body genericity | CLOSED (adjoint-vev Zeeman mechanism) |
| G08 | Wilson-line fixed space | CLOSED (topology projects, never selects) |
| G09 | Chromomagnetic domains, Landau levels | KILLED (penalising charge favours E) |
| G10 | Predictability sieve with completely positive rates | CLOSED (einselection; Q-1) |
| G11 | Quantum Darwinism, weight vectors | CLOSED |
| G12 | A minimum-entanglement principle | CLOSED |
| G13 | Kähler vacuum manifold | CLOSED |
| G14 | KKS quantisation of the orientation modes | KILLED (Lorentz-invariant vacuum, ⟨[Q_a,Q_b]⟩ = 0) |
| G15 | Twistor fibre, a pair of twistors | CLOSED |
| G16 | Annihilator jump, massless fibre modes | KILLED |
| G17 | Reality plus definiteness of the majorant | RELOCATES (Q-3) |
| G18 | Emergent Hermitian structure | CLOSED |
| G19 | Emergent null pentad, spinor gravity | CLOSED (MODEL-BUILDING) |
| G20 | The sextet as a complex metric perturbation | KILLED (spurion charge) |
| G21 | Parallel-spinor genericity | CLOSED (EMJ) |
| G22 | Signature-change matching | CLOSED |
| G23 | Gaussian fermionic no-boundary state | CLOSED |
| G24 | Spin-Z4 or Z16 global anomaly | CLOSED |
| G25 | Cobordism, no global symmetries | CLOSED |
| G26 | Unbroken SU(3) of 3+1 type | CLOSED (equivalent on the cone, insufficient off it) |
| G27 | Quench, Kibble–Zurek growth rates | CLOSED (the sextet goes tachyonic first) |
| G28 | Charged-background condensation | CLOSED (Gauss law) |
| G29 | Site-local bosons on a deconstructed internal space | KILLED (breaks hypercharge, computed) |
| G30 | A brane-sourced decomposable 5-form | CLOSED |
| G31 | 6D spinor-helicity zero momentum | KILLED |

Pointers for each are in `working/Q_SCREEN.txt` §1.
