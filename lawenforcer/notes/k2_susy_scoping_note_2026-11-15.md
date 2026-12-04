# Scoping KS2: is strict K2 forced by the bundle, or does the bundle carry supersymmetry? (15 November 2026)

*Author, 15 Nov: "it seems perhaps we need to reexamine the 'no supersymmetry' condition ... we previously had
identified emergent supersymmetry 186=186 etc, but didnt really use it. perhaps its actually the way to make progress";
then "Yes, scope it". Files: `BRIEF.txt`; `working/A_ORIGIN_STRUCTURE.txt` (Agent A: Q1–Q3);
`working/B_PAYOFF_COST.txt` (Agent B: Q4–Q5). Not refereed. Nothing outside this folder was edited.*

## 0. Short answer

**Verdict: MIXED, leaning K2-PREMISE-SUSY-ABSENT.**

- **K2 has a split origin (A, Q1).**
  - *Derived:* K2 on the construction's own fields. The fermions form the Majorana–Weyl module of Cl(7,7), the group
    acting faithfully on them is spin-PS, and prop:spinps-fields admits the construction's bosons and excludes a
    Lorentz scalar in (4̄,1,2) (BIG l.1700-1777).
  - *Premise and author decisions:* the part that kills supersymmetry, "no c = +1 fermion in any outer theory, at any
    mass". That comes from SPEC l.124-128 (BIG l.1888 calls it "a screen on completions, not a derivation"), from
    choosing strict K2 over K2′ (16 Oct), and from the decisions of 9 and 12 Nov.
- **The bundle has only a count, not a super-structure (A, Q2).** 186 = 186 is degree counting. The record writes down
  no odd generator, never checks {Q,Q} = P, and gives no transformation rules and no invariant action. The graviton has
  no partner. The monolith limits the claim itself (rem:exact-susy, rem:susy-retraction). Agent A suspects the
  "24 linear" row relabels rather than counts, since F_ASD is not an independent field; that is unverified.
- **The 186 fields are excluded by the derived part (A, Q3).** The 45 fermions (c = +1) and the ν scalars in the 16
  (c = −1) are exactly what the *derived* prop:spinps-fields rules out. So 186 = 186 needs the product form or K2′, not
  just dropping the premise. Both fields are also conditional: the 45 rests on Shiab, ν on an AX-PHYS input, and ν's
  masslessness was withdrawn.
- **The variants (A, Q3):**
  - Pati–Salam-charged supercharges: only N = 8 is allowed, and it is non-chiral.
  - 6D (1,0) on the carrier: needs gauginos.
  - Volkov–Akulov: needs a c = +1 goldstino.
  - Twisted or topological: compatible with K2, but its partners are ghosts and it protects no physical masses.
  - K2′ with h = R-parity: the realistic relaxation, but it is Martin's gauged matter parity, which the record already
    grades generic.
- **Payoff and cost (B, Q4–Q5).**
  - Of about ten closures tagged as K2's, only the pure-spinor route to D5 rests on K2 alone. The rest already have a
    second failure in the record (D-terms anti-D5, non-chirality, wrong-sign scalars) or reopen only as
    model-building.
  - No input drops; each moves:
    - (i) D5 becomes a declared odd symmetry or the sign of a soft mass;
    - (ii) the doublet splitting becomes a declared μ;
    - (iv) the ordering signs become soft signs;
    - (v) the hierarchy becomes a declared supersymmetry-breaking scale, since the 186 partners have unequal masses.
  - Costs:
    - the gravitino (c = +1), which also creates a reheating problem for the leptogenesis at m_R;
    - a breaking scale, a mediation pattern and an R-parity choice, all declared;
    - possible dimension-5 proton decay;
    - the loss of K2's falsifier and of K2's outputs (the triplet carrier, odd heterotic levels, the excluded
      orientifolds).
  - Net count: +1 to +4, most likely +2.
- **What remains open** [I]. Two cheap checks; both could close the line.
  1. *Kill test SQ (A).* Build an explicit Q from ★ = ∗⊗θ on the 90 + 90 gauge and coset sector, and check
     {Q,Q} = P and the invariance of the quadratic action. Expected to fail. Only a pass would justify a K2′
     supersymmetry payoff test.
  2. *Internal nilpotent (B).* Is the 6D (1,0) odd structure that Scoping D0P needs for D5 a physical spacetime
     supersymmetry, or an internal, BRST-type nilpotent with no physical c-odd states? If it is the latter, K2 is not the
     obstacle, and D5 as a Q-cohomology condition is a question K2 allows. The kill criterion: any physical
     (positive-norm, unconfined) c-odd state at ghost number 0. Per A, the twisted variant's partners are ghosts. That
     makes this the one K2-compatible odd structure, so the question is whether its cohomology can select D5 without
     re-declaring it.

## 1. Addendum, 15 Nov: the two follow-ups (unrefereed)

*Author: "I'm think we do 2 first ... c =+1 could be the more interesting K2 premise to look at, as it could
potentially open the Higgs parity route." Files: `working/C_NILPOTENT.txt`, `working/C/c1.py` (Agent C);
`working/D_CPLUS_HIGGSPARITY.txt` (Agent D).*

- **The internal nilpotent: NO-K2-REALISATION (Agent C).**
  - *Checked numerically:* the six quadrics are the 2×2 minors of z. Their zero set is exactly the 5-dimensional Segre
    cone, D5's cone.
  - *With z bosonic:* the charge needs physical odd coordinates. Its cohomology then contains a 6D gaugino in (4,1,2),
    a physical c-odd state at ghost number 0. This is spacetime supersymmetry under another name.
  - *With z Grassmann (ghosts):* the quadric term in Q² vanishes identically, because z^A z^B is antisymmetric and the
    bracket is symmetric. This version is K2-compatible, but the cone disappears, so there is nothing to select.
  - *Twisted gradings* change spins, not the relative parity of z and D, so they fall into one of the two cases.
  - *On a translation-invariant vacuum,* nilpotency imposes nothing. Demanding Q² = 0 on all momentum states is C3
    imposed by hand.
  - *Minor gap:* superalgebras with an even part larger than (6,1,1) were not enumerated. The same parity argument
    excludes them.
- **c = +1 fermions and Higgs Parity: GENERIC (Agent D).** Net count 0 to +4, most likely +2.
  - *The K2 form.* Admitting c = +1 fermions without supersymmetry needs one of two things:
    - K2′ with h = τ, in the state form. That is the extension the author declined on 12 Nov, and SPEC's rider applies:
      with a discrete Z2 the group is the product form.
    - The product form Spin × G_PS, which exists only on spin manifolds.
    prop:spinps-fields still holds on the construction's own fields, but its global consequences become statements
    about one phase, not kinematic facts.
  - *What Higgs Parity supplies.*
    - Gains: the objects of (ii) and (iv) go, −1 each; θ̄, −1 to 0, with a two-loop risk.
    - Losses: the colour half of (i) moves to the orbit of the (15,1,1) breaker, 0 to +1. The added content is +3 to
      +5 (X_L and X_R, the (15,1,1) sector, the mediators, and the premise that the three couplings meet at M_C).
    - (ii) and (iv) reappear as mediator couplings and masses, so this is a relocation.
    - The parity scale v_R ≈ 3.4e10 GeV follows from λ_SM = 0 plus the declared meeting premise. The one relation is
      M_t = 172.55–172.79 GeV, against 172.57 measured.
  - *The S4 objection stands.* This is the published Hall–Harigaya model. Its one-loop invariant and its M_t relation
    hold for the record's triplet content too (172.563 GeV), so nothing ties it to the bundle.
  - *Other reopenings.* Only Higgs Parity reopens cleanly. Gauge-neutral fermions reopen into failures already on
    record (type-I singlet N, keV sterile dark matter, modulino) or into model-building.
  - *Costs.*
    - The falsifier loses its content for τ-odd fermions.
    - K3/H16 ("no fermions are added") is broken.
    - The Higgs is no longer a menu field.
    - The forced triplet, the gauge-loop line and T0 are lost, and every pass resting on m_R ≈ 4.5e13 GeV must be
      redone.
    - New risks: two-loop θ̄; leptogenesis at 3e10 GeV, which needs degenerate N; parity domain walls.
- **Reading** [I]. Every relaxation of K2 tried — full supersymmetry, an internal nilpotent, c = +1 fermions — moves
  inputs rather than removing them. Strict K2 is a premise, but on this evidence it is not the premise hiding the
  progress. Relaxing it costs the record's falsifier and its K2-based outputs for no fall in the count.
