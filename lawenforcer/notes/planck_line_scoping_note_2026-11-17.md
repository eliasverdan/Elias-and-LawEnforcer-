# Scoping PL: metric emergence, gauge fields and the Planck scale, after Tests RV, MM and SD (17 Nov 2026)

**REFEREED 18 Nov (MAJOR on wording and four grades). `DISPOSITIONS_PL.txt` takes precedence over this note: E4,
E7, the species counts of §2, rows 2, 10, 14 and 17 and the counts in §0 are corrected there; no row reopens.**

Author, 17 Nov: "linking metric emergence, gauge fields and the planck scale/quantum fluctuations seems likely to be
where any deeper progress might lie", then "do 1&2" (2 = "write down what a substrate must supply given today's
results, and check it against the closed candidates to see whether any gap is left").

**Status: scoping, refereed twice on 18 Nov (`working/REFEREE_PL.txt`, `working/REFEREE2_PL.txt`); body revised
after each report, the second revision not re-read; nothing computed here.** Tags: [R] the record, with the file; [I] my inference;
[L] literature from memory, not re-read. Where a refereed note has a DISPOSITIONS file, that file takes precedence
over what is quoted here. Internal note: the author's view that the answer lies in this direction is not a claim
of any paper.

## 0. Short answer

- **No mechanism is left open by the record in this direction.** Twenty-six ways (twenty-one before refereeing) of linking the metric, the gauge
  fields and the Planck scale are listed in §3. None is an open mechanism specific to this construction: each is
  closed, model-building, a filter, conditional (row 17), or generic (rows 8, 24, 26). Today's three results
  (Tests RV, MM, SD) add requirements, not a mechanism.
- **The main obstacle is a scale, not an idea** (§2). Every dimensionful input the record still has to declare is decided
  at 10¹³·⁷–10¹⁵·² GeV (the family number and the hypercharge direction have no scale). That is three to five decades below the Planck mass, where gravity's quantum effects are of
  order 10⁻⁸. A Planck-scale origin has to cross that gap, and none of the three ways to cross it works without new
  declared content.
- **What is new is a sharper entry test for a framework not yet named** (§4): seven conditions, three of them from
  that day. Two of them cut against the usual candidates: the gauge fields are not the metric's own connection (and
  inducing them from the matter below the Planck mass is model-building in the record), and the place where metric fluctuations carry the gauge group is their unphysical
  part.
- **One question is cheap and was not in the record:** the dimension of spacetime. It was run today as Test SD
  (`../spacetime_dimension_2026-11-17/`).

## 1. What today's results add [R]

| # | statement | source | status |
|---|---|---|---|
| P1 | The internal space is the space of polarisations of one free graviton with its Feynman-gauge inner product. It is fixed once there is a massless, weakly coupled spin-two field with an irreducible gauge symmetry and a second-order operator. | Test RV (`../rival_viability_2026-11-17/`, DISPOSITIONS_RV); S8 Main Theorem B | refereed |
| P2 | Of its ten directions two are physical. The SU(2) × SU(2) half of the gauge group acts on the four negative-norm directions only; SU(4) acts on six positive ones, of which the two helicities are a part. For null momentum the spinor module is the Fock space of the four pure-gauge directions times a two-dimensional space: read literally as states of the graviton it is a ghost space. | `../gauge_sector_2026-11-17/NOTE.md` §4.4, `gs_clifford.py` | computed, unrefereed |
| P3 | Fermion parity is inside the gauge group (strict K2): no gauge-neutral fermion, so no gravitino and no supersymmetry; the fermion bundle does not factor. | SPEC K2; `../topology_cosmology_2026-09-29/SCOPING.md` | in the record since 29 Sep |
| P4 | Rank ten is the smallest rank at which the half-spin module is a complex anomaly-free representation; the graviton is one of three free theories that realise it; for the Pati–Salam group in the glued global form the 16 is the only such matter below dimension 32. | Test MM (`../minimal_matter_2026-11-17/`, DISPOSITIONS_MM) | refereed |
| P5 | The same holds for a single graviton only in spacetime dimension 4 mod 8. | Test SD (`../spacetime_dimension_2026-11-17/`) | run today; see its dispositions |
| P6 | The gauge fields have to exist as independent fields: the metric's own connection on the internal space gives no physical gauge field (P2), and connections always separate even though the fermion bundle does not. | `../gauge_sector_2026-11-17/NOTE.md` §0–4 | unrefereed |
| P7 | The hypercharge direction and the number of families are not fixed by any of this. | DISPOSITIONS_MM Major 2 | refereed |

*Referee S3, S4: P1 and P4 carry the premises of Theorem RV and Test MM (see their DISPOSITIONS files). In P2 the
statement about SU(2) × SU(2) and the four negative directions is K1's and needs an observer to define them; §4.4
of the gauge-sector note concerns the four null pure-gauge directions, which are a different space. P6 is
conditional (DISPOSITIONS_GS).*

## 2. The scale gap [R]

| scale | GeV | source |
|---|---|---|
| right-handed scale m_R | 4.5 × 10¹³ | `adjoint-parity` tests, benchmark |
| gauge couplings meet | 1.00–1.08 × 10¹⁵ | b1 scoping T4 |
| boundary scale Λ_b of the benchmark | 1.5 × 10¹⁵ | QG EFT statement (DISPOSITIONS_QGEFT) |
| proton-decay scale M_* | 5.1–6.5 × 10¹⁵ | proton-decay audit |
| (M_t, M_h) window for a Planck-type boundary | 10¹⁶·¹–10¹⁷·⁸ | QG boundary scoping |
| species scale, 386 states | 1.2 × 10¹⁷ | QG EFT statement |
| reduced Planck mass | 2.4 × 10¹⁸ | |

- Λ_b is 1623 times below the reduced Planck mass. There G_N Λ_b² = 1.5 × 10⁻⁸; graviton loops change couplings by
  parts in 10⁸ (an estimate; up to 10⁻⁶ counting all 386 states); "the first breakdown is the scalar sector's strong coupling, not gravity" [R: QG EFT statement].
- The declared inputs (the featureless start B1, no sextet B2, the small mass B3, the vacuum direction, the Higgs
  matching) are conditions at Λ_b [R: GL NOTE; gauge-origin re-screen]. "Λ_b/M_WR = 29–34 is an output, so the
  featureless start is not Planckian" [R: gauge-origin re-screen].
- Gravity has the right *property* for B1 (it couples to every field alike) and the wrong *scale*, by a factor
  10–100 (the species scale lies 49–83 times above the window) [R: `../gl_mechanisms_2026-11-06/NOTE.md` §2.1(a)].
- Three ways to cross the gap, all tried (items corrected after refereeing):
  1. **Set conditions at the Planck mass and run down.** Tests P, P′, Q, Q-Λ and the QG boundary scoping: closed on
     the singlet quartic (it turns negative at once) and on the (M_t, M_h) window lying below every Planck-type
     scale; radiative breaking from a flat Planck potential misses m_R by 1.9 × 10⁵.
     Not all of this line is dead: Test P′ is INCONCLUSIVE, Test M is PASS-SHARP, and M-Σ survives in
     10¹⁵·²⁵–10¹⁷·² GeV, overlapping the gauge-loop window. The blueprint grades that MODEL-BUILDING.
  2. **Bring gravity's scale down to Λ_b.** Needs about 2.6 × 10⁶ species at Λ_b (6 × 10⁴ at 10¹⁶ GeV) against
     144–412 [R: b1 scoping]; the Kaluza–Klein
     and flux routes of 27 Sep all fail.
  3. **Make Λ_b fundamental and gravity derived.** The record has no separate species count for induced gravity (the b1
     scoping's 0.9–2.6 × 10⁶ belongs to item 2); the Pati–Salam field as sole Planck source is closed (QG bundle scoping).

## 3. The screen

Grades: CLOSED (by the record), MB (model-building: works only with new declared content), FILTER (true, removes
candidates, supplies nothing), GENERIC or OPEN-GENERIC (not specific to this construction; open only as a generic
idea), CONDITIONAL / REFORMULATION (holds under a stated extra premise, or restates the problem),
CLOSED-BY-RECORD (closed by an earlier record row, here an unrefereed one). Rows 23 and 26 carry my inference,
marked [I].

| # | link | what it would give | record | grade |
|---|---|---|---|---|
| 1 | Gravity induced by the Pati–Salam fields (Sakharov) | Planck mass from the gauge sector | the Pati–Salam field as sole Planck source is closed (QG bundle scoping); matter-induced curvature² fails R6. The record has no species count for induced gravity (§2 item 3) | CLOSED |
| 2 | Gauge fields induced by fermion loops or as a composite connection | gauge sector from matter | Test HLS: composite connection CLOSED (needs ≥ 13 extra vectorlike families); induced vectors EXTENSION-ONLY (with three carrier pairs the poles sit at 10¹⁸·⁴⁰–10¹⁸·⁴⁷ GeV, "D-FAIL with the edge flag set"); re-screen U1/U2 MB | CLOSED (composite) / MB (induced) |
| 3 | Gauge fields as the metric's own connection on the internal space | gauge sector from the metric | ghost reading (P2); retired frame mechanism (`../vertical_spinor_bundle_2026-11-17/`); soldering field theory CLOSED | CLOSED |
| 4 | Gauge fields from extra dimensions of the metric bundle (Kaluza–Klein, null-direction, flux, hybrids) | gauge sector and its scale | 27 Sep series, Y¹⁴ reduction | CLOSED |
| 5 | Both from one fermion substrate (spinor gravity, pregeometry) | metric and gauge sector together | joint emergence §5a: MODEL-BUILDING, the orientation is a free coupling; deeper theories 0 of 40 | MB |
| 6 | Both from matrices (IKKT type) | same | closed under strict K2 (Check M, 13 Nov) | CLOSED |
| 7 | Both from one Dirac operator (spectral action) | same | closed four ways; sign lock | CLOSED |
| 8 | Causal fermion systems; discrete gravity; tensor models; group field theory; string nets; Fermi point | same | joint emergence §2 with the 13 Nov additions | CLOSED / GENERIC |
| 9 | Double copy (graviton = gauge ⊗ gauge) | gauge sector upstream of gravity | double-copy scoping: the match is numerology tied to D = 4; today's comparison found no conflict and no mechanism | CLOSED |
| 10 | Asymptotic safety: gravity's fixed point sets couplings | values at the Planck scale | Tests P and P′ inconclusive; "index-blind"; Test M PASS-SHARP and M-Σ surviving in 10¹⁵·²⁵–10¹⁷·² GeV; the joint fixed point CLOSED-BY-RECORD (deeper theories A7, unrefereed) | MB |
| 11 | Scale-free gravity (agravity, R6) with an induced Planck mass | one scale | QG bundle scoping, QG-I (NEEDS-D5-EXTENSION; the scalaron inflaton is excluded on ACT DR6 chains), QG-S (coexists as model-building; unrefereed) | MB |
| 12 | Fermions as the Dirac square root of the superspace (Wheeler–DeWitt) operator | matter from metric fluctuations | superspace scoping: needs gravitini, against P3; canonical split gives so(5) ⊕ so(3), no colour | CLOSED |
| 13 | The gauge group as gravity's constraint (BRST) sector | gauge sector from the unphysical modes | door H9 CLOSED by theorem; constraint-sector scoping | CLOSED |
| 14 | A phase in which all ten metric components propagate (massive or Diff-broken graviton) | the gauge group acting on physical states | doors H4/H7 (Lemmas G and F; Diff-breaking closed on data); H7b MODEL-BUILDING | CLOSED / MB |
| 15 | Signature change or emergent time as the source of the complex structure | the vacuum direction | Scoping EMJ CLOSED; signature transition "never a limit" | CLOSED |
| 16 | Primordial anisotropy (shear) selecting the vacuum | same | Test LSB: CLOSED at tree level | CLOSED |
| 17 | Gravity's contour or the wave function of the universe | the vacuum, Λ | QG structure tests G (conditional, lapse contour not fixed), U (reformulation) | CONDITIONAL / REFORMULATION |
| 18 | Swampland-type conditions (no global symmetries, cobordism, completeness) | consistency conditions from quantum gravity | blueprint l.789–790: anomalies and cobordism "a filter, not a selector", swampland "CLOSED-NEW as a selector"; weak gravity OPEN-GENERIC; parity and the Z₃ gauged on this basis | FILTER |
| 19 | A number relating g to G_N from the internal space's metric | a coupling | soldering numbers: none; λ line closed by the author | CLOSED |
| 20 | Dual or magnetic origin at Λ_b; one strong sector for gauge fields and scalars | gauge sector at Λ_b | gauge-origin re-screen §6: not formulable without supersymmetry; MODEL-BUILDING | MB |
| 21 | Larger internal space from gravity plus spectators (rank 14: graviton + four scalars, Spin(10) × Spin(4)) | unification with families | Test MM: passes the criterion but minimality excludes it; Spin(7,7) closed twice | CLOSED as a selector |
| 22 | Gauge fields first: connection-only gravity with an enlarged group (added 18 Nov) | metric composite, gauge fields from the centraliser | `../gauge_first_composite_2026-11-17/` with DISPOSITIONS_GF: exists as kinematics for the complex linear theory only (E1); E4 met in its timing half only; parameters free; no route found for fermions inside the connection, and separate-field fermions are not shown to extend to an enlarged group | MB |
| 23 | Gauged Weyl symmetry (added 18 Nov) | conformal mode, a gauge vector and the Planck mass together | the record's only earlier word is "SILENT / MODEL-BUILDING, unscreened by name"; MB as a source of the scale is recorded (constraint-sector note l.46). The rest is my assembly [I], gauge-sector note §7 and DISPOSITIONS_GS: the record says "Diff × Weyl has no solution" (SPEC l.93–94); the traceless sector has inertia (6,3) with a vector-like 16; the Weyl vector is non-compact and Pati–Salam-neutral | CLOSED as an origin [I]; MB as a source of the scale [R] |
| 24 | Thermodynamic / entanglement gravity; holographic emergence (added 18 Nov) | the metric from matter's entanglement | joint emergence note l.45–46 | OPEN-GENERIC / GENERIC |
| 25 | Species-scale saturation (added 18 Nov) | the gap from the number of states | deeper theories A8 (unrefereed) | CLOSED-BY-RECORD |
| 26 | Tower "emergence proposal" (added 18 Nov) | gauge kinetic terms from a tower at the species scale | not screened by name in the record; my inference [I] from row 2 (induced vectors: EXTENSION-ONLY in Test HLS) with a tower; gauge-sector note §7 | MB, GENERIC [I] |

**Reading.** [I]
- Rows 1–4 are the two-way statement the author asked about: the metric does not make the gauge fields, and the
  record's attempts to induce either from the other are closed or model-building. With P6 (conditional) the working
  requirement is: both are elementary there, or both emerge together at or above it.
- Rows 5–8 are "both emerge together". The record's finding is the same each time: the substrate either has the
  gauge group as an input or leaves the vacuum direction to a free coupling.
- Rows 12–14 are the literal versions of "the gauge structure lives in the metric's quantum fluctuations". P2 says
  why they fail in the same way: the part of the fluctuation space that carries SU(2) × SU(2) has negative norm, so
  making it physical makes ghosts, and removing it removes the group.
- Nothing in rows 1–21 uses P4 or P5 as input, because both are consequences of P1. They do not reopen a row.

## 4. The entry test for a new framework, as it now stands

A framework linking the metric's emergence to the gauge sector has to meet all of these. E1–E3 and E7 were in
SPEC and the 15 Nov stock-take; E4–E6 are sharpened or new today.

- **E1** It has a regime with a massless, weakly coupled spin-two field with full diffeomorphism invariance.
  Otherwise the internal space, the signature and the group type do not arise (P1; SPEC K1, K4).
- **E2** No gauge-neutral fermion at any scale (P3). This removes every supersymmetric and every type II or type I
  string starting point [R: K2 UV screen].
- **E3** It couples to the *direction* of the Pati–Salam vacuum, not only its size, without that being declared
  (joint emergence Q2; "blindness").
- **E4** In the regime of E1 the gauge fields are independent elementary fields with the glued global form (P6,
  rows 1–4), or are induced there with new declared content (row 2, MB). If they are emergent without such content,
  they emerge no later than the metric does.
- **E5** It does not rely on the fermions being states of the metric's fluctuation space, and it does not make the
  negative-norm directions physical (P2, rows 12–14).
- **E6** It supplies, or leaves room for, what P4 and P5 do not fix: the minimality of the rank (or the absence of
  spectator fields), the hypercharge direction and the number of families (P7).
- **E7** It fixes at least one declared input by its own consistency (deeper-theories spec T1). The dimensionful
  inputs sit at Λ_b, not at the Planck mass (§2); that placement is my inference, and the family number and the
  hypercharge direction of E6 have no scale.

**What E4 and E7 say together.** [I] A Planck-scale origin of the gauge fields is compatible with everything in the
record: the record treats them as elementary below the Planck mass, with induced vectors graded model-building,
not excluded. The dimensionful inputs still open are not gauge fields; they sit three to five decades lower. A
theory of metric and gauge emergence at the Planck mass would explain the kinematics that S8 already
characterises and, as far as I can infer, would leave the count of declared inputs where it is unless it also
fixes one of them. That the conditions sit at Λ_b is my inference, not a result (DISPOSITIONS_PL P2).

## 5. Possible next steps

None is a known open mechanism. In order of cost:

1. **Test SD** (done today): the dimension of spacetime under the criterion of Test MM.
2. **Referee this note** (done 18 Nov) against the record, since the grades in §3 are quoted from memory files and notes, not
   re-derived. Half a day.
3. **The off-shell reading as a paper remark.** P2 is a clean statement about where the gauge group sits in the
   graviton's fluctuation space. It is in S8 as the Clifford remark; it could be stated as a short proposition with
   the helicity table. No new computation.
4. **A substrate question that is concrete.** [I] E4 asks for gauge fields and metric to appear together. One
   untried way to pose it: start from a theory with a Spin(6,4)-type or Pati–Salam gauge field and *no* metric,
   and ask whether a composite spin-two field built from the gauge sector's own stress tensor can have the
   Feynman-gauge inner product on its symbols. Weinberg–Witten forbids this in a Lorentz-covariant theory with a
   conserved stress tensor [L], and the loop-induced version is row 1, so the expected
   answer is no. It would take a day to state precisely and is listed only because it is the one form of "joint
   emergence" in which the gauge fields come first.
   *Done the same evening: `../gauge_first_composite_2026-11-17/NOTE.md`, refereed 18 Nov. The expectation was
   wrong as kinematics. Connection-only gravity with an enlarged group meets E1 for the complex linear theory and
   E4 in its timing half; no route was found for fermions inside the connection; the grade is MODEL-BUILDING
   (row 22).*

## 6. Limits

- Nothing was computed. The grades are the record's except in rows 23 and 26, read from notes and memory files on
  17 Nov; a referee should
  check rows 10, 11, 14 and 17 at source, where I relied on summaries. *Done 18 Nov: all four were partly
  supported and are corrected above.*
- P2 and P6 are from unrefereed notes of today.
- "Not in the record" claims rest on grep, with the terms: swampland, species, square root, Teitelboim, mod 8,
  spacetime dimension. The 28 Oct lesson applies: a grep miss is not proof of absence.
- The screen covers named programmes. A framework not yet named is untested by definition.
