# What we missed, what we are missing, and what could supply it (22 September 2026)

> **Read with (note added 2026-09-23; the body below is unchanged).** This note's input list (§0 item 5, §3) is
> superseded. `ADDENDUM_2026-09-23_other_side.md` §4 identifies the Majorana-shape sign with the KO-6 paper's premise
> D5. `ADDENDUM_2026-09-23b_D5.md` then shows that the identification is not new, that no principle examined derives D5,
> and that the whole Majorana vacuum datum reduces to one bit, to be declared as a hard constraint. The boundary route
> the addenda proposed was run to a frozen protocol and FAILS (`../../RESULTS_2026-09-23_two_region_boundary.md`). This
> folder's `README.md` lists the other statements corrected later.

*Non-canonical research note. Nothing in `canon/`, `gates/`, `paper/`, `paper_reading_A/` or the ledgers was
changed. It was written by the orchestrating session from two multi-agent panels (eight agents in all) and one
spot-check of its own. The panel reports, briefs and every script live under `working/`. The scripts cite their
original scratchpad paths; read those paths as `working/`.*

Labels: **[E]** established in the corpus or a verified reference. **[C]** computed in this exercise (the script is named). **[I]** inference. **[S]** speculation.

## 0. Bottom line

1. **The dynamical walls of phases II–IV are one wall, and it now has a sharp form.**
   - Fermion-induced trace functionals are Schur-convex. At fixed norm they therefore make the SM-preserving,
     rank-one Majorana configuration the global *maximum*.
   - The positivity that makes the gauge kinetic terms healthy is the same positivity that selects the spread
     (charge-breaking) vacuum.
   - At a₄ this is the f₀ lock. The panel's referee extended it to every cutoff function, for flat space and constant
     fields. A spectral action can prefer the SM vacuum at the Majorana scale only if its gauge vacuum-polarisation
     form factor turns negative below p ≈ 2m_R, i.e. only with a gauge ghost there.
   - Evidence: [C] `working/stage2/referee/r7_lock_theorem.py`. Independently spot-checked: in `working/orch_lock_check.py`,
     16 of 40 random cutoffs (34 of them sign-changing, the 16 among them; 30 Oct, spectral-action audit) prefer rank one against some spread, all 16 have π < 0 on (0, 4M], and there
     are 0 counterexamples.
2. **The fix is known and small.**
   - What is needed is a negative purity-type (single-trace) coefficient held up by a positive double trace. This is
     Li's regime (PRD 9 (1974) 1723).
   - "Add a multi-trace term" is the wrong pointer: a double trace alone gives η = 0.
   - Our own paper's section 9 EFT (`thm:eft-vacuum`) already has these signs. The 22 Sep audit never cited it.
   - So the programme is not missing a vacuum *functional*. It is missing a *principle* for one to three signs.
3. **No principle supplying those signs was found, inside or next to the construction.** Tested to a decision, with
   numbers:
   - graded, Krein-weighted, family-graded and super traces;
   - Connes–Lott–Elsner under both Krein conventions;
   - twisted and grand-symmetry variants;
   - one- and two-loop running, thermal history, the most-attractive channel and the gap equation;
   - asymptotic safety;
   - the entropy cutoff;
   - soldering and gravi-GUTs;
   - the non-compact 54′ sigma model;
   - the Goldstone-coset view;
   - Kac–Moody routes.

   Every survivor is a declared EFT term.
4. **The identified reading (Pati–Salam acting on the metric's own fibre) is excluded.**
   - Linear algebra: the centraliser of the Lorentz image in so(6,4) is 0.
   - The charged graviton.
   - Every expanding congruence breaks colour.
   - GW170817.

   So the observer and the framed observer are gauge labels of the internal condensate, not suppliers of dynamics.
   The kinematic core survives as a *type-matching selection rule* that needs only λ < −1/4. The Pati–Salam uniqueness
   at λ = −1/2 is then a statement about the gravitational contour.
5. **What must be accepted as input,** in the most compressed form found (section 3):
   - one Majorana-shape sign;
   - one doublet-splitting sign, or both as one flipped finite single trace;
   - explicit Peccei–Quinn breaking, or another source of m_b;
   - one more mass sign on the general arena;
   - two hierarchy tunings;
   - N_gen = 3;
   - the Yukawas;
   - the choice of finite Krein form.

   This is option (a) of `START_HERE.md`, now with its input list made exact.

## 1. How this was done

| stage | agents | output (under `working/`) |
|---|---|---|
| brief | orchestrator | `BRIEF.md`; its Gate 538 statement is corrected in `BRIEF2.md` |
| 1. what we missed | A1 internal implications, A2 anatomy of the walls, A3 literature, A4 critic (spot-verified six claims) | `A1_implications.md`, `A2_walls.md`, `A3_literature.md`, `A4_critic.md`, `a1_*.py`, `a2/`, `a4_*` |
| synthesis 1 | orchestrator | `BRIEF2.md` (what was missed, missing ingredients M1–M5) |
| 2. what could supply it | P1 NCG / bosonic principle, P2 QFT dynamics, P3 gravitational / structural, P4 adversarial referee (re-derived every load-bearing number with its own code) | `P1_ncg.md`, `P2_qft.md`, `P3_structure.md`, `P4_referee.md`, `stage2/` |
| spot-check | orchestrator | `orch_lock_check.py` (lock theorem, necessary direction) |

Every computed claim below was re-derived by a second agent unless marked otherwise.

## 2. What we missed

**2.1 One wall, one sign.** [I, high; ingredients E; theorem C]
- The tree/boundary walls are one fact: a positive single-trace functional Tr F(D†D) with F convex is Schur-convex in
  the spectrum. On the composite cone, the rank-one (SM-preserving) spectrum majorizes every other spectrum of the
  same norm, so it is the fixed-norm maximum. The walls this covers:
  - the 10 Sep rank-two preference (`audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10.md` l.176–183);
  - `VACUUM_PRIORITIES_2026-09-21.md` Prop. 2 and C3;
  - η = −4α at Λ;
  - the Krein sector (G3);
  - Stage H's C_R ∝ 1, since multiples of the identity do not change the majorization order.
- This was proved three times (10, 21 and 22 Sep) without cross-reference.
- The Phase II chord and transparent-parent theorems are the same positivity seen on Wilson-line backgrounds (A2 F3).
- Referee theorem (`P4_referee.md` R1-12). For flat space, constant finite fields and a single Dirac-type sector:
  - rank one minus any equal-norm spread is ΔV = ∫₀^{4M}… = ∫ μ(s) π(4s) ds;
  - here μ ≥ 0, and π(q) = 4∫ξ(1−ξ)F(ξ(1−ξ)q)dξ is the gauge vacuum-polarisation form factor (it matches QED to 12 digits);
  - hence rank-one preference at total scale M needs π < 0 at some p² ≤ 4MΛ².
- The theorem has not yet been extended to curvature, non-constant backgrounds or the Lorentzian/Krein setting.

**2.2 "Multi-trace" was the wrong pointer, and our own paper already contains the fix.** [E + C]
- On the cone, the shapes (α, η, κ) are:
  - single trace: (1, −4, 4);
  - double trace: (1, 0, 0);
  - colour or weak partial trace: (1, −2, 0);
  - reference: [C] `working/a2/`, re-derived in `stage2/referee/r1_cone_casimir.py`.
- The SM-preserving direction needs η > 0. That takes a negative purity coefficient plus a positive double trace
  (Li 1974). Karimi Khozani (arXiv:1905.04533) states the same window for spectral PS.
- `paper_reading_A/sec9_dynamics.tex` eq:positive-potential has exactly κ(t² − q) = κ·2Σ_{i<j}s_is_j, plus a sextet
  term η‖S‖² and a doublet term ρ‖P − v²1 − bR_H‖². Its global minimum is a single SM-preserving orbit.
- It is a declared EFT. Its portal study found a light-singlet sensitivity of 2.75e18 and f_D = 260 at the tested
  points (`PS_PORTAL_RESULTS_2026-09-21.md`).
- The paper's pointer "a multi-trace term" (`sec7_spectral.tex` l.383, `sec8_status.tex` l.197) should read "a negative
  purity-type single-trace coefficient with a dominant double trace".

**2.3 The alignment wall was misframed. It is the doublet-splitting and top-mass wall, and it hides an axion wall.** [C]
- The three-family "charged slot 68/68" result needs the bidoublet vev, which is zero when the Majorana condensate
  forms.
- At the ν_R slot, on the full (1+15, 2, 2) Dirac block, the Majorana-induced mass form is:
  - positive semidefinite on the up column (4 × 16, 0 × 48);
  - zero on the down column;
  - with zero up–down mixing.
- An exact Peccei–Quinn U(1) holds to 1e-12. So λ_min(M_u) ≥ λ_min(M_d): with spectral structure the light doublet is
  down-type (P2 T3, confirmed by the referee).
- If both doublets get vevs, the PQ Goldstone is a visible Weinberg–Wilczek axion (excluded). This is the "massless
  neutral pseudoscalar" of the corpus's CLE result.
- In the quaternionic image the wall becomes m_t = m_b instead.

**2.4 The observer carries every direction and no dynamics. The identified reading is dead.** [C + E]
- Kinematically, n and u supply every direction used in PS → SM (A1 F1).
- In the identified reading:
  - the centraliser of Lorentz in so(6,4) is 0, so no internal generator commutes with Lorentz on V (P3; referee R1-9);
  - the only Lorentz-invariant directions in 10, 126 and 210 do not give the SM (A1 F4);
  - an FRW comoving congruence breaks SU(3) → SU(2) (A1 F10);
  - a physical frame that orients the condensate has c₁ ~ 10⁻⁹–10⁻⁵ against |c₁₃| ≤ 10⁻¹⁵ from GW170817 (A4 V5);
  - soldering is either Lorentz-breaking or PS-destroying (P3).
- In the separated reading, n and u are gauge labels, and the internal chain is the stabiliser of the polar parts of
  the frame data (A1 F2).
- What selects PS among equal-energy polarisation orbits is unitarity of the massless gauge sector (a compact
  stabiliser), not λ (P3 item 4).
- Side results, of bookkeeping value:
  - an isotropy-compatible complex structure J′ makes the frame rotation L_u = −Q_em + (colour Cartan). This repairs
    the withdrawn FO4 formula (A1 F3; spinor-level check still owed);
  - spacetime parity acts on V as left–right parity (P3, explicit Clifford computation). In the identified reading,
    omitting Δ_L then breaks a symmetry of the geometry explicitly.

**2.5 Standing overclaims and untested routes.** [E]
- Gate 538's naturality bound was suspended on 9 Sep (`audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md`
  l.37–54). It is still printed as GENERAL in `notes/status_report.md` l.55 and in the gate's RESULT section.
- "Every route inside the construction is exhausted" (audit E5–E7) was established for one functional form, one
  fibre-curvature structure, two field spaces and one loop. Stage 2 has now closed most of the untested routes;
  section 4 lists which.
- The 10 Sep warning that heat-kernel truncations create spurious minima was re-violated on 16–21 Sep (E1).
- Every frozen Phase IV criterion was a fixed-norm quartic shape, so relevant operators and ordering were never
  covered.

**2.6 The literature frames the fibre as a Goldstone coset.** [E refs; C]
- GL(4)/SO(1,3) is the coset of gravity as a nonlinear realisation (Isham–Salam–Strathdee 1971; Borisov–Ogievetsky
  1974; E11 level 0).
- In the CCWZ construction the induced connection is so(1,3)-valued, checked numerically by P3. So only Lorentz acts
  on matter.
- That explains Fact 1, the holonomy control and Stage H in one sentence, and it predicted the fibre-side walls before
  any calculation.
- The only structural escape is a group whose isotropy contains the internal group. The known enlargements don't use
  our fibre that way:
  - Nesti–Percacci SO(3,11) and Krasnov Spin(11,3) have a definite internal R¹⁰;
  - in K(E10), SU(8) acts on internal dimensions and the graviton is neutral.
- Three routes are closed cheaply:
  - asymptotic safety cannot make rank one the minimum (index-blind gravity; A3 F6; Held–Kwapisz–Sartore 2204.03001
    for SO(10));
  - the CCvS entropy cutoff gives f₀ = ln 2, i.e. g²(Λ) = 7.1;
  - Out(D₅) = Z₂, so there is no triality and no 3 from the fibre.

## 3. What we are missing: the irreducible inputs, as compressed as they go

| ingredient | status after stage 2 | most compressed form | cost |
|---|---|---|---|
| **M1a Majorana shape** | irreducible input | on the cone: λ₂(X) < 0 for the (4,1,2) precursor, i.e. a negative purity coefficient; on the linear arena, add the sextet-orientation sign (sec9's η‖S‖²), because gauge alignment prefers entangled, colour-breaking orientations (Casimir energy 13/2 for product vs 11/2 for maximally entangled) | 1 sign (cone), 2 (linear) |
| **M1b doublet splitting** | irreducible input | the same flipped finite single trace flips the portal (Q9 below) | 0 extra signs if it is one functional; else 1 |
| PQ breaking | irreducible input | explicit m₁₂², or m_b from elsewhere (Q9 gives m_b = 0 at tree level, which is compatible with large tan β) | 1 small parameter |
| (15,2,2) vs (1,2,2) | irreducible on the general arena | m²(15,2,2) > m²(1,2,2); otherwise a colour-triplet leptoquark is exactly degenerate with the Higgs (referee, new) | 1 sign |
| **M2 scales** | irreducible, shared with all spectral models | f₀ (↔ g(Λ)); two tunings (m_R, v) | 1 datum + 2 tunings |
| **M3 family number** | irreducible | N_gen = 3: no family group in the fibre spinor module (commutant 4-dim abelian); Clifford enlargements give powers of 2; Out(D₅) = Z₂ | 1 integer |
| **M4 flavour** | irreducible (one candidate constraint untested) | Yukawa matrices; test the Dabrowski–Sitarz Hodge-duality condition (arXiv:1806.07282) on the reading-A D_F | matrices |
| M5 soldering | not needed | the separated reading makes it moot | — |
| reading decision | supplied: separated | the separated reading is forced | the physical content of "colour = gravitational half", "framed observer supplies J", "λ = −1/2 selects PS" |
| finite Krein form | a separate decision | either η_F = χ₋ (reading A: finite Wick rotation, but the Majorana line is frozen or a ghost) or η_F = γ_F (Besnard–Brouder: healthy, but Connes–Lott is exactly degenerate on PS) | 1 binary choice |

**The best single compression, "Q9"** (P2; the referee ran it through the RG), is the finite functional
−c₁ Tr D_F⁴ + c₂ (Tr D_F²)² with c₂ > c₁ > 0.

What it does:
- On the minimal arena (the cone plus the colour-universal (1,2,2)), one sign does three jobs:
  - a rank-one Majorana vacuum;
  - an up doublet lighter than the down doublet;
  - a rank-one bidoublet vev (m_t ≠ 0, m_b = 0, PQ unbroken, no axion).
- Its one-loop flow keeps both signs and breaks PS radiatively *along the SM direction*. This is the only genuinely
  positive dynamical finding.

What it doesn't do:
- The breaking happens at μ* ≈ Λ·exp(−0.65/|a|). Reaching m_R/Λ ≈ 1/57 needs a flipped single trace about 14 times
  weaker than the spectral one.
- It predicts nothing: c₂ absorbs m_H.
- A positive double trace has no natural UV origin. Integrating out a healthy heavy field at tree level gives a
  *negative* double trace.
- On the general arena it leaves a leptoquark degeneracy.

Verdict: a compression of sec9, not a supplier.

*Note added 21 Oct (`notes/vacuum_su16_exchange_2026-10/`, refereed).*
- Q9's functional is α Tr(M†M)² + β (Tr M†M)² with α = −2c₁ and β = 4c₂ (the record's D_E). That is the
  su(16)-adjoint exchange's quartic up to scale. An exchange gives it only with healthy, compact L–R components;
  with SO(6,4)-invariant kinetic terms they are ghosts, and the doublet ordering does not flip.
- At tree level on the linear 80-field arena it does Q9's three jobs:
  - rank one, over the whole rank-one orbit, with the orientation left free;
  - an up doublet lighter than the down one;
  - a rank-one bidoublet.
- But with tree masses tuned to make the up doublet light at D5, that doublet's own vacuum is deeper than D5 on the
  whole bounded Li region: (α + 4β)²/((α + β)(2α + 16β)) > 1 for α < 0 < α + β. Q9's c₂ > c₁ is β > 2|α|.
- The radiative version was not tested.
- On "a positive double trace has no natural UV origin" (above): a traceless-adjoint exchange of healthy heavy fields
  does give Q9's sign pattern, a negative single trace with a positive double trace (TJ D1's "the exchange of an
  adjoint has the Li sign automatically"). That narrows P4 R2-Q9's attack 3, which assumed a singlet coupling to
  Tr D_F².

## 4. What could supply them: everything tested

| candidate | supplies | test and outcome | verdict |
|---|---|---|---|
| sector-graded / Krein-weighted trace Tr(εF) | M1a, M1b | the commutant of PS on H_F has 4 sectors (four real weights). The Majorana quartic is ∝ (w_pR + w_aR)(1,−4,4) = SU(2)_R kinetic/8 = Σ kinetic identically; the up portal is ∝ (k_L + 3k_R)/8 > 0 always (`stage2/p1_graded.py`, re-derived) | dead: the Li sign only with ghosts |
| family-graded trace | M1a | Li sign with healthy kinetic terms only for 2^{1/4} < r₃/r < √2; the shape stays (1,−4,4), so the potential is unbounded and the exact functional runs away (`p1_family.py`) | dead |
| supertrace, bosonic finite partners (SUSY-like) | M1a | legitimately breaks the f₀ lock, but gives single traces only; exact SUSY cancels the quartic; the D-term prefers spread (η/α = −3.2; Kuchimanchi–Mohapatra PRD 48 (1993) 4352) (`p1_bosonic.py`) | dead |
| two-sector supertrace (bosons plus adjoint fermions) | M1a | a bounded Li window 1/33 < t < 1/24 exists, but it is tuned and adds sectors (`p1_twosector_window.py`) | model building |
| extra fermion with y₆/y₁₀ < −1 | M1a | its single trace is (1, 5, 3.25): bounded, rank-one; Li-shaped for any weight t > 0.8 (`referee/r5_single_trace_shapes.py`) | cheapest model building; not a principle |
| Connes–Lott–Elsner, dynamical Majorana | M1a, M1b | the Σ ghost depends on the Krein convention. With the healthy Besnard–Brouder form, V = 0 at charge-breaking rank-two points (32/32 off-orbit zeros with a new seed; up to the maximally spread block). CL sees only block traces: the double-trace face of the same wall (`stage2/cle/`, `referee/cle_rerun/`) | dead |
| grand symmetry / twisted triples | M1a | PS → SM is imposed by the first-order condition, or dynamical only along an input ν_R direction; single-trace, so η/α = −4 (inference) | dead |
| running: one loop, two loops, sextet–decuplet mass split | M1a | U(8) is accidental: only gauge loops break it. The two-loop scalar term generates a positive double trace, not the Li sign. The mass split has the right sign in MS-bar but is 12× short (0.204 against 2.45), and has the wrong sign and a 70 m_R² magnitude under a hard cutoff (`p2_*`) | dead; the sign is a scheme-dependent UV datum |
| vacuum alignment (Peskin–Preskill) | orientation | prefers entangled, colour-breaking orientations (13/2 vs 11/2) | wrong sign |
| MAC / gap equation, thermal history | M1a | the gauge MAC is the (6,1,1). Thermally, Π₁₀ − Π₆ = g²T², so the sextet goes tachyonic first. On the cone there is no barrier, so history cannot decide. Post-inflation PS → SM overcloses with monopoles | dead |
| asymptotic safety | M1a (M1b, m_H) | α* > 0 needs w > 49.5g⁴ while η* > 0 needs w < 33g⁴ (A3 F6); HKS 2204.03001 | dead for M1a; the literature route for m_H if the vacuum is an input |
| entropy spectral action | M2 | f₀ = ln 2, g²(Λ) = 7.1 | dead |
| soldering, gravi-GUT, Stelle–West compensator | M5, reading | Killing form (24+, 21−). A compensator on a separate bundle is consistent but empty: no PS-singlet soldering vev; unitary gauge = PS Yang–Mills + optional Proca (`p3_*`) | dead / empty |
| non-compact 54′ sigma model (polarisation field) | M1, PS | ghost (6,2,2) block; every renormalisable invariant potential is unbounded; five degenerate orbits (`p3_54_*`, `p3_622_vacua.py`) | dead; PS is picked by gauge unitarity instead |
| K(E10) (Meissner–Nicolai) | M3 | 48 = 56 − 8 once the SU(3)×U(1) embedding is chosen; it replaces the fibre rather than extending it | out of programme |
| Ricci-eigenvector observer, Carroll limit | observer | supplies n only; FRW supplies no axis; the Carroll limit concerns 3-metrics | no supplier |
| **not yet tested** | M1a | extend the lock theorem to non-constant and curved backgrounds (Wilson-line/Hosotani-type). This is the one place a spectral principle could still hide. Expected outcome: negative, because the Phase II chord and transparent-parent theorems are the same positivity on Wilson lines, and Hosotani breaking needed input adjoint fermions | open |
| **not yet tested** | M4 | Dabrowski–Sitarz Hodge duality on the reading-A D_F | open (hours) |

## 5. What this changes

1. **The open decision in START_HERE becomes concrete.**
   - Option (a), vacuum as input, is supported by a theorem-level explanation of why it must be an input within
     fermion-induced functionals, and by the exact input list of section 3.
   - Option (b), a new bosonic functional, must supply a sign that no fermion-induced functional can supply without a
     gauge ghost. Every principled bosonic candidate tried points the wrong way.
2. **Adopt the separated reading explicitly.**
   - Restate the kinematic core as a type-matching selection rule (λ < −1/4).
   - Report the λ = −1/2 Euclideanisation result as a statement about gravity.
   - Record the left–right parity fact.
3. **Corrections owed in the documents.**
   - Gate 538's GENERAL label (`notes/status_report.md` l.55; the gate's RESULT section).
   - The "multi-trace" pointer (`sec7_spectral.tex` l.383, `sec8_status.tex` l.197).
   - The "every route exhausted" wording, which should now cite the closure of stage 2 instead.
   - Cite Li 1974, Khozani 2019 and Kuchimanchi–Mohapatra 1993 for the shape wall.
   - Cite ISS 1971 and Borisov–Ogievetsky 1974 for the coset diagnosis.
4. **Worth writing up after an independent check:**
   - the lock theorem (section 2.1);
   - the U(8) accidental symmetry and the Casimir-alignment sign;
   - the Weyl-monotonicity lemma for the doublet (section 2.3).

   These are clean, general statements about spectral Pati–Salam models, not about v94 alone.

## 6. Next calculations, if any are funded (ranked)

1. An independent derivation and write-up of the lock theorem, including the one-sided NNLS representation. About 1 day.
2. The Q9 full Coleman–Weinberg minimisation on the constrained cone (Stage E/F engine) with the (15,2,2) sector:
   is the radiative vacuum rank one and SM-oriented, is the leptoquark degeneracy lifted in the right direction, and
   what is μ*/Λ? About 1 day.
3. Extend the lock theorem to non-constant backgrounds (Wilson lines, curvature). This is the last in-class place.
   About 1–2 days; the expected outcome is negative.
4. The Dabrowski–Sitarz Hodge condition on the reading-A D_F (M4). Hours.
5. Optional: one reading day on arXiv:2503.13155, to see whether the K(E10) embedding passes through Pati–Salam.

## 7. Caveats

- The lock theorem covers flat space, constant finite fields, one Dirac-type sector, quadratic order for the form
  factor, and Euclidean signature.
- P2's RG-improved no-crossing margins are about a factor of 2, not 10. The referee audited but did not re-derive
  them.
- Q9 was run on the linear arena only.
- Literature items read at abstract level are marked as such in the stage reports.
- The Besnard–Brouder kinetic sign was taken from a fetched summary of their eq. 74, not inspected directly.
