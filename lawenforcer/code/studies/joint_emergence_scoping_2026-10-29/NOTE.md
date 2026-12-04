# Joint emergence of the metric and the internal sector: a scoping screen (29 October 2026)

*Exploratory and unrefereed; nothing computed. Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md, and
nothing is committed.*
- *The author's question:* "maybe the route to figuring out the dynamics would be to attack gravity and GR itself - if
  we can identify what makes gravity and its metric emerge naturally, we would be able to start thinking at a higher
  level about what that says about the dynamics etc". Then: "yes scope it now".
- *Tags:* [R] the record; [L] literature, from general knowledge and **not re-read for this note**; [I] inference.
- *Where it sits:* door 0 with emergence (dynamics blueprint §9.3: "open only generically"); register X154 and X156
  (`vacuum_bit_loop_2026-10/working/B_closed_register.txt`).

## 0. Short answer

- **Emergence of gravity alone cannot reach the dynamics the record needs.** [R, I] The obstruction is blindness
  (blueprint §9.1 item 1; NC N5). Gravitational and de Sitter effects see only the norm of the Pati–Salam vacuum, not
  its orbit. Any mechanism whose only output is a metric (with GR's kinetic form) therefore cannot set the vacuum bit.
- **So the screen asks about joint emergence:** one substrate that yields both the metric and the internal sector. Two
  questions:
  - **Q1 (kinematics).** Does the emergent metric come with full diffeomorphism invariance and GR's kinetic form, so
    that the fibre's (6,4) arises (SPEC K1, 16 Oct; K4)?
  - **Q2 (dynamics).** Does the substrate couple to the vacuum *orbit* (the D5 choice), not only to its norm, without
    the answer being declared? It must also pass strict K2 and the genericity screen.
- **Result of the screen.** No programme in §2 passes both questions on what is known. Two are worth a time-boxed look:
  - matrix-model emergence (IKKT-type), which is already OPEN-GENERIC [R] but in tension with strict K2;
  - pregeometric spinor gravity (the metric as a fermion bilinear), which is not in the record [R, grep] and is the only
    candidate where Q1 and Q2 have the same origin.
  Both are rated low-prior [I]. Everything else is closed by the record or fails Q1 or Q2 structurally.

## 1. Why gravity alone is not enough

- [R] Blueprint §9.1 item 1: invariant measures, frames, observers and gravitational effects act within orbits or see the
  norm only. The 27 Oct last-round note grades Jacobson-type thermodynamic or entanglement derivations OPEN-GENERIC:
  they reproduce the field equations of the content posited and say nothing about a quartic sign.
- [R] What gravity already supplies is upstream of the kinematics, not the dynamics: full diffeomorphism invariance
  with null gauge modes fixes G₋½ and the λ sign (`thm:gauge`; SPEC K1, K4). [L] This is the content of the
  Feynman–Deser bootstrap: a consistent self-coupled massless spin-2 field is GR.
- [I] So the useful version of the author's idea is: a mechanism whose output is GR *and* an internal sector that it
  couples to beyond the metric. That is what Q2 asks.

## 2. The screen

| programme | Q1: GR's kinetic form and full Diff? | Q2: sees the orbit, undeclared? | record | grade |
|---|---|---|---|---|
| Sakharov induced gravity (matter loops induce Einstein–Hilbert) | yes [L] | no: the induced terms depend on the content, not the orbit [I]; matter-induced curvature² fails R6 for every content | QG bundle scoping S4 [C]; Sakharov/NJL induction DEAD (BP §1.4, l. 451) | CLOSED |
| Thermodynamic / entanglement gravity (Jacobson 1995; Verlinde-type) | yes, field equations only [L] | no [R] | last round §2: OPEN-GENERIC | generic, no route |
| Holographic emergence (AdS/CFT bulk from boundary) | yes, in the bulk [L] | only through declared boundary data [I] | class 8: "generic at best" | generic |
| Fermi-point emergence (Volovik: metric and gauge fields from one Fermi point) | effective metric only; Diff is approximate [L] | in principle, through the same Fermi point | DEAD (BP l. 810; HLS loopholes f3) | CLOSED |
| Analogue gravity in condensates (acoustic metrics) | no: no full Diff, so no gauge reason for λ < −¼ (SPEC K1, 16 Oct) [I] | — | not separately recorded | fails Q1 |
| String nets / Levin–Wen (emergent gauge fields and fermions) | no: emergent gravitons are not achieved in the standard constructions [L] | unknown | X154 OPEN-GENERIC ("no D5, no scales") | fails Q1 as known |
| Discrete QG (causal sets, CDT, group field theory, tensor models) | partial [L] | no | discrete QG CLOSED (27 Oct last round) | CLOSED *13 Nov: the 27 Oct round did not read tensor models; they and group-field condensates were first read on 13 Nov (`../upstream_frameworks_check_2026-11-13/NOTE.md` §4): the internal group is an input or absent, so CLOSED stands for the families read.* |
| Spectral action (gravity and gauge fields from one Dirac operator) | yes | its sign is wrong: `thm:lock`, `prop:schur` | closed four ways (dynamics options 13 Oct) | CLOSED |
| Causal fermion systems | yes, emergent | selects a mirror-symmetric PS | door 0 CFS CLOSED (tested) | CLOSED |
| Matrix models (IKKT: geometry and gauge fields from one set of matrices) | emergent metric from the matrix background; its kinetic form is not known to be DeWitt's [I] | possibly: the vacuum is a matrix configuration, so a tree-level bosonic minimum outside Trap 2 (X156) | IKKT kill test: content-match CLOSED, brane route OPEN-GENERIC; type IIB origin conflicts with strict K2 (K2 UV screen) | **look, low prior** *13 Nov: CLOSED under strict K2 (Check M, `../upstream_frameworks_check_2026-11-13/NOTE.md` §2).* |
| Pregeometric spinor gravity (metric as a fermion bilinear: Akama 1978; Wetterich 2004+; Hebecker–Wetterich) | the composite metric inherits Diff if the fermion action is Diff-invariant [L]; whether its induced kinetic form is G₋½ is not known | possibly: if the same fermions carry the internal index, the metric bilinear and the Majorana bilinear come from one condensate [I] | not in the record (grep: only Terazawa–Akama–Chikashige compositeness, which overshoots: BRAINSTORM; HLS loopholes f2) | **look, low prior** |

## 3. The two candidates, and what a first look would check

**3.1 Matrix-model emergence (IKKT-type).** [R: `ikkt_2026-10/NOTE.md`]
- Already tested for content: the fibre's (6,4) does not match IKKT's ten bosonic matrices in any real form (content
  match CLOSED). Only the brane route is open, generically.
- The new question would be Q1 for the *emergent* metric: does the induced effective action on a matrix background give
  the emergent metric GR's kinetic form, with null gauge modes? If yes, the fibre arises on the emergent spacetime.
- Obstacles [R, I]: type IIB carries a gauge-neutral gravitino, which strict K2 forbids (K2 UV screen); any
  non-supersymmetric deformation has to be specified, and then the genericity screen applies.
- First look: half a day, literature only. Kill condition: no non-supersymmetric IKKT-type model with an emergent
  4D metric is known that keeps strict K2. *13 Nov: the condition applies (Check M, `../upstream_frameworks_check_2026-11-13/NOTE.md` §2).*

**3.2 Pregeometric spinor gravity.** [L, not in the record]
- The metric (or vierbein) is a bilinear of fundamental fermions; no metric exists at the fundamental level.
- Why it is the more interesting candidate [I]: if the same fermions carry the internal index, the metric condensate
  ⟨ψ̄γψ⟩ and the Majorana condensate ⟨ψψ⟩ come from one four-fermion dynamics. Then the orientation of the Majorana
  condensate (the vacuum bit) is decided by the same couplings that produce gravity. That is the only structure on the
  list where Q1 and Q2 share an origin.
- Obstacles [R, I]:
  - Compositeness unification overshoots in every instance the record has tested (Terazawa–Akama–Chikashige 1977;
    Bardeen–Hill–Lindner; BRAINSTORM; Test HLS DEAD). A spinor-gravity version would need to avoid that.
  - The four-fermion couplings that decide the orbit would be free parameters, so the genericity screen bites: the
    answer risks being declared in a new place.
  - Weinberg–Witten does not forbid a composite graviton here only because the fundamental theory has no metric and no
    conserved Lorentz-covariant stress tensor [L]; that has to be checked for each model.
- First look: one day. Read Wetterich's spinor-gravity papers and Hebecker–Wetterich (2003); ask:
  - Q1: is the induced kinetic term of the composite metric GR's (so G₋½ and the (6,4) fibre)?
  - Q2: in models whose fermions carry an internal index, is there a computed statement about which internal
    condensate orientation is preferred, and is its sign fixed or a free coupling?
  - Kill condition: the orientation is set by a free coupling of either sign (MODEL-BUILDING), or the composite metric
    has no healthy kinetic term.

## 4. Limits

- Nothing was computed or re-read for this note; the [L] items are from general knowledge and must be checked before use.
- The screen covers known programmes. A framework not yet named stays door 0, untested by definition.
- Both candidates are low-prior: the record's three traps (BRAINSTORM 28 Sep) and the blindness obstruction apply to
  any dynamics, emergent or not.

## 5. Kill conditions for the spinor-gravity look, fixed before reading (29 Oct)

- **K-a (Q1 fails):** no model in the literature yields a composite metric whose induced kinetic term is Einstein–Hilbert
  with full diffeomorphism invariance (so no G₋½ fibre); or the composite metric has no healthy kinetic term.
- **K-b (Q2 model-building):** in models whose fermions carry an internal index, the orientation of the internal
  condensate is set by a free coupling of either sign, or is not addressed at all.
- **K-c (strict K2):** the models require a gauge-neutral fermion or supersymmetry.
- Verdicts: CLOSED if K-a; MODEL-BUILDING if K-b; OPEN-SPECIFIC only if none applies.

## 5a. The spinor-gravity look (29 Oct): MODEL-BUILDING (K-b) [L]

*Read through ar5iv with a summariser, not line by line: Hebecker–Wetterich, "Spinor gravity", hep-th/0307109 (2003);
Wetterich, "On the origin of the difference between time and space", hep-th/0405223 (2004); Diakonov, "Towards
lattice-regularized quantum gravity", arXiv:1109.0091 (2011). One web search for spinor gravity with an internal
SO(10) or Pati–Salam condensate found nothing beyond a talk by Nesti (graviGUT, not peer reviewed). Not read: Akama 1978,
Wetterich's lattice spinor gravity (arXiv:1201.6505), Hebecker–Wetterich hep-th/0307145.*

- **Q1 (K-a): passes conditionally.**
  - Hebecker–Wetterich derive an Einstein–Hilbert term at one loop (with partial bosonisation), keeping full
    diffeomorphism invariance. The coefficient is identified with the Planck mass; the calculation is called rough.
  - Lorentz symmetry is only global at the fundamental level, which brings extra massless modes; a reformulation
    restores local Lorentz invariance with a constrained torsion.
  - Diakonov keeps local Lorentz invariance on a lattice but does not derive the Einstein–Hilbert term or its sign;
    whether Einstein gravity emerges in the continuum is open there.
  - [I, R: SPEC K4] If the low-energy theory is GR, its kinetic form in the minimal gauge is G₋½, so the (6,4) fibre
    follows. K-a does not apply, but only conditionally on an uncomputed effective action.
- **Q2 (K-b): applies.** No paper read computes, or even poses, the orientation of an internal condensate.
  - Internal gauge symmetries come from compactifying extra dimensions (Wetterich: 12 of 16 dimensions internal, e.g.
    S⁹ × S² for SO(10) × SO(3)) — the Kaluza–Klein class the record has closed or graded model building (null-direction
    KK, KK repair, Test KS).
  - Diakonov speculates that mean fields break SO(16) to SO(4) and Standard Model subgroups, with no derivation.
  - So the hoped-for link (metric condensate and Majorana condensate from one four-fermion dynamics) is not in the
    literature read. Building it would be new model building, with the orientation set by free four-fermion couplings.
- **K-c:** not reached. Wetterich's 16- and 18-dimensional models use one Majorana–Weyl spinor; whether strict K2 can
  hold after compactification was not examined.
- [I] An aside worth recording: in Wetterich 2004 the vacuum condensate also selects the spacetime *signature*
  (the vector representation exists only for one time direction). That is a vacuum-selection mechanism of the kind the
  record looks for, but for the signature, not for the internal orbit.

**Verdict: MODEL-BUILDING (K-b).** Pregeometric spinor gravity can plausibly supply Q1, but the literature read does not
connect it to the internal vacuum, and doing so would declare the orientation in new couplings. Together with §2, no
joint-emergence programme on the list passes Q2. The IKKT-type look (§3.1) is not run; it carries the strict-K2
conflict. *13 Nov: run (`../upstream_frameworks_check_2026-11-13/NOTE.md` §2, Check M; refereed once, its `DISPOSITIONS.txt` takes precedence): CLOSED under strict K2 (bosons and fermions are both in the adjoint of U(N), so gauge-neutral fermion states exist on any background); MODEL-BUILDING without it (the internal space and the brane multiplicities are declared). The emergent theory has volume-preserving diffeomorphisms with a higher-spin extension, not full Diff; the kinetic form on the metric modes was not examined.*

## 6. Proposed next step (not run)

The author's choice:
- the one-day literature look at pregeometric spinor gravity (§3.2), with its kill condition fixed in advance; or
- both looks, spinor gravity first; or
- record the screen only and stop here.
