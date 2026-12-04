# Scoping PL: metric emergence, gauge fields and the Planck scale, after Tests RV, MM and SD (17 Nov 2026)

**REFEREED 18 Nov (MAJOR on wording and four grades). `DISPOSITIONS_PL.txt` takes precedence over this note: E4,
E7, the species counts of §2, rows 2, 10, 14 and 17 and the counts in §0 are corrected there; no row reopens.**

Author, 17 Nov: "linking metric emergence, gauge fields and the planck scale/quantum fluctuations seems likely to be
where any deeper progress might lie", then "do 1&2" (2 = "write down what a substrate must supply given today's
results, and check it against the closed candidates to see whether any gap is left").

**Status: scoping, unrefereed, nothing computed here.** Tags: [R] the record, with the file; [I] my inference;
[L] literature from memory, not re-read. Where a refereed note has a DISPOSITIONS file, that file takes precedence
over what is quoted here. Internal note: the author's view that the answer lies in this direction is not a claim
of any paper.

## 0. Short answer

- **No mechanism is left open by the record in this direction.** Twenty-one ways of linking the metric, the gauge
  fields and the Planck scale are listed in §3. Each is closed, model-building, or a filter. Today's three results
  (Tests RV, MM, SD) add requirements, not a mechanism.
- **The main obstacle is a scale, not an idea** (§2). Everything the record still has to declare is decided at
  10¹³·⁷–10¹⁵·² GeV. That is three to five decades below the Planck mass, where gravity's quantum effects are of
  order 10⁻⁸. A Planck-scale origin has to cross that gap, and each of the three ways to cross it has failed on
  numbers.
- **What is new is a sharper entry test for a framework not yet named** (§4): seven conditions, four of them from
  today. Two of them cut against the usual candidates: the gauge fields cannot be made from the metric or from the
  matter below the Planck mass, and the place where metric fluctuations carry the gauge group is their unphysical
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
  at most 10⁻⁸; "the first breakdown is the scalar sector's strong coupling, not gravity" [R: QG EFT statement].
- The declared inputs (the featureless start B1, no sextet B2, the small mass B3, the vacuum direction, the Higgs
  matching) are conditions at Λ_b [R: GL NOTE; gauge-origin re-screen]. "Λ_b/M_WR = 29–34 is an output, so the
  featureless start is not Planckian" [R: gauge-origin re-screen].
- Gravity has the right *property* for B1 (it couples to every field alike) and the wrong *scale*, by a factor
  10–100 at best [R: `../gl_mechanisms_2026-11-06/NOTE.md` §2.1(a)].
- Three ways to cross the gap, all tried:
  1. **Set conditions at the Planck mass and run down.** Tests P, P′, Q, Q-Λ and the QG boundary scoping: closed on
     the singlet quartic (it turns negative at once) and on the (M_t, M_h) window lying below every Planck-type
     scale; radiative breaking from a flat Planck potential misses m_R by 1.9 × 10⁵.
  2. **Bring gravity's scale down to Λ_b.** Needs about 6 × 10⁴ species against a few hundred; the Kaluza–Klein
     and flux routes of 27 Sep all fail.
  3. **Make Λ_b fundamental and gravity derived.** Induced gravity needs 0.9–2.6 × 10⁶ species against 144–412
     [R: b1 scoping]; the Pati–Salam field as sole Planck source is closed (QG bundle scoping).

## 3. The screen

Grades: CLOSED (by the record), MB (model-building: works only with new declared content), FILTER (true, removes
candidates, supplies nothing), GENERIC (not specific to this construction).

| # | link | what it would give | record | grade |
|---|---|---|---|---|
| 1 | Gravity induced by the Pati–Salam fields (Sakharov) | Planck mass from the gauge sector | species count, §2 item 3; matter-induced curvature² fails R6 | CLOSED |
| 2 | Gauge fields induced by fermion loops or as a composite connection | gauge sector from matter | Test HLS: induced scales 10²³–10⁴¹ GeV; needs ≥ 13 extra vectorlike families | CLOSED |
| 3 | Gauge fields as the metric's own connection on the internal space | gauge sector from the metric | ghost reading (P2); retired frame mechanism (`../vertical_spinor_bundle_2026-11-17/`); soldering field theory CLOSED | CLOSED |
| 4 | Gauge fields from extra dimensions of the metric bundle (Kaluza–Klein, null-direction, flux, hybrids) | gauge sector and its scale | 27 Sep series, Y¹⁴ reduction | CLOSED |
| 5 | Both from one fermion substrate (spinor gravity, pregeometry) | metric and gauge sector together | joint emergence §5a: MODEL-BUILDING, the orientation is a free coupling; deeper theories 0 of 40 | MB |
| 6 | Both from matrices (IKKT type) | same | closed under strict K2 (Check M, 13 Nov) | CLOSED |
| 7 | Both from one Dirac operator (spectral action) | same | closed four ways; sign lock | CLOSED |
| 8 | Causal fermion systems; discrete gravity; tensor models; group field theory; string nets; Fermi point | same | joint emergence §2 with the 13 Nov additions | CLOSED / GENERIC |
| 9 | Double copy (graviton = gauge ⊗ gauge) | gauge sector upstream of gravity | double-copy scoping: the match is numerology tied to D = 4; today's comparison found no conflict and no mechanism | CLOSED |
| 10 | Asymptotic safety: gravity's fixed point sets couplings | values at the Planck scale | Test P inconclusive, P′ dead; "index-blind", scale too high by 10–100 | CLOSED |
| 11 | Scale-free gravity (agravity, R6) with an induced Planck mass | one scale | QG bundle scoping, QG-I (needs a new coupling), QG-S (no open outcome) | MB |
| 12 | Fermions as the Dirac square root of the superspace (Wheeler–DeWitt) operator | matter from metric fluctuations | superspace scoping: needs gravitini, against P3; canonical split gives so(5) ⊕ so(3), no colour | CLOSED |
| 13 | The gauge group as gravity's constraint (BRST) sector | gauge sector from the unphysical modes | door H9 CLOSED by theorem; constraint-sector scoping | CLOSED |
| 14 | A phase in which all ten metric components propagate (massive or Diff-broken graviton) | the gauge group acting on physical states | Test KS (ghosts), Test FPS (unitarity lost at 4–5 m), H7b MODEL-BUILDING | CLOSED / MB |
| 15 | Signature change or emergent time as the source of the complex structure | the vacuum direction | Scoping EMJ CLOSED; signature transition "never a limit" | CLOSED |
| 16 | Primordial anisotropy (shear) selecting the vacuum | same | Test LSB: CLOSED at tree level | CLOSED |
| 17 | Gravity's contour or the wave function of the universe | the vacuum, Λ | QG structure tests G (conditional, lapse contour not fixed), U (reformulation) | no source |
| 18 | Swampland-type conditions (no global symmetries, cobordism, completeness) | consistency conditions from quantum gravity | blueprint l.789–790: "a filter, not a selector"; parity and the Z₃ gauged on this basis | FILTER |
| 19 | A number relating g to G_N from the internal space's metric | a coupling | soldering numbers: none; λ line closed by the author | CLOSED |
| 20 | Dual or magnetic origin at Λ_b; one strong sector for gauge fields and scalars | gauge sector at Λ_b | gauge-origin re-screen §6: not formulable without supersymmetry; MODEL-BUILDING | MB |
| 21 | Larger internal space from gravity plus spectators (rank 14: graviton + four scalars, Spin(10) × Spin(4)) | unification with families | Test MM: passes the criterion but minimality excludes it; Spin(7,7) closed twice | CLOSED as a selector |

**Reading.** [I]
- Rows 1–4 are the two-way statement the author asked about: below the Planck mass neither sector makes the other.
  With P6 this is now a positive requirement: both are elementary there, or both emerge together at or above it.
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
  rows 1–4). So if they are emergent, they emerge no later than the metric does.
- **E5** It does not rely on the fermions being states of the metric's fluctuation space, and it does not make the
  negative-norm directions physical (P2, rows 12–14).
- **E6** It supplies, or leaves room for, what P4 and P5 do not fix: the minimality of the rank (or the absence of
  spectator fields), the hypercharge direction and the number of families (P7).
- **E7** It fixes at least one declared input by its own consistency, and the conditions it fixes sit at Λ_b, not
  at the Planck mass (§2; deeper-theories spec T1).

**What E4 and E7 say together.** [I] A Planck-scale origin of the gauge fields is compatible with everything in the
record (they are elementary below it, so they may be anything above it). But the inputs still open are not gauge
fields; they are scalar-sector conditions three decades lower. A theory of metric and gauge emergence at the Planck
mass would explain the kinematics that S8 already characterises and would leave the count of declared inputs where
it is, unless it also produces the scalar sector's boundary conditions at Λ_b. That is the specific thing to ask of
any new idea in this direction.

## 5. Possible next steps

None is a known open mechanism. In order of cost:

1. **Test SD** (done today): the dimension of spacetime under the criterion of Test MM.
2. **Referee this note** against the record, since the grades in §3 are quoted from memory files and notes, not
   re-derived. Half a day.
3. **The off-shell reading as a paper remark.** P2 is a clean statement about where the gauge group sits in the
   graviton's fluctuation space. It is in S8 as the Clifford remark; it could be stated as a short proposition with
   the helicity table. No new computation.
4. **A substrate question that is concrete.** [I] E4 asks for gauge fields and metric to appear together. One
   untried way to pose it: start from a theory with a Spin(6,4)-type or Pati–Salam gauge field and *no* metric,
   and ask whether a composite spin-two field built from the gauge sector's own stress tensor can have the
   Feynman-gauge inner product on its symbols. Weinberg–Witten forbids this in a Lorentz-covariant theory with a
   conserved stress tensor [L], and row 1's species count applies to the loop-induced version, so the expected
   answer is no. It would take a day to state precisely and is listed only because it is the one form of "joint
   emergence" in which the gauge fields come first.
   *Done the same evening: `../gauge_first_composite_2026-11-17/NOTE.md`. The expectation was wrong as
   kinematics (pure-connection gravity with an enlarged group meets E1 and E4); the grade is MODEL-BUILDING.*

## 6. Limits

- Nothing was computed. The grades are the record's, read from notes and memory files on 17 Nov; a referee should
  check rows 10, 11, 14 and 17 at source, where I relied on summaries.
- P2 and P6 are from unrefereed notes of today.
- "Not in the record" claims rest on grep, with the terms: swampland, species, square root, Teitelboim, mod 8,
  spacetime dimension. The 28 Oct lesson applies: a grep miss is not proof of absence.
- The screen covers named programmes. A framework not yet named is untested by definition.
