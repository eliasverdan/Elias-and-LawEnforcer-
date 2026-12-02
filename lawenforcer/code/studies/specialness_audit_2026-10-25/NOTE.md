# How special is the kinematic match? A specialness audit (25 October 2026)

*Exploratory. Refereed on 29 Oct 2026 (`working/referee.txt`: 3 MUST-FIX, 8 SHOULD-FIX and 12 MINOR items, all
accepted; §5). Added the same day: the answers to §4's "Not done" items (§6) and a closing section (§7). §§0–4 are
kept as written on 25 Oct, with dated post-referee notes where they changed; the main correction is the parity
reading (§3). Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed.*
- *Committed 29 Oct, on its own, after both referee passes (§5, §8.6). START_HERE lists it under "Not entered".*
- *The author's question:* "we dont just get pati salam, but a generation of fermions with correct quantum numbers
  etc. this is also true of spin(10)/so(10) models to a certain extent so again, it might not actually be so special?"
  The follow-up: "lets do this work now if it would make the kinematic result stronger".
- *Scripts and outputs:* `working/audit.py` (inertia table and spinor content), `working/parity.py` (how 4D parity
  and time reversal act), and `working/gl4_conformal_output.txt` (the gl(4) and so(2,4) checks).
  - *29 Oct:* `gl4_conformal_output.txt` has no script; `referee_checks.py` reproduces its numbers (S3).
    `parity.py`'s verdict strings are superseded by `referee_checks.py` part D; its determinants stand (S4).
  - *Added 29 Oct, each with its `_output.txt`:*
    - `referee_checks.py`, the referee's recomputation (57 PASS / 0 FAIL);
    - `nonblock_embeddings.py` (11/11, §6.1), `natural_objects.py` (11/11, §6.2), `vl2_family_check.py` (13/13,
      §6.2a), `centraliser_check.py` (7/7, §6.4) and `look_elsewhere.py` (§7.2);
    - `prior_art_2026-10-29.txt` (§6.3), with the two literature reports it draws on, `prior_art_agent_*.txt`;
    - `referee.txt`;
    - for §8: `naturality_check.py` (11/11), `naturality_postreferee.py` (10/10), `naturality_literature.txt` and
      `referee_naturality.txt`.
- *Tags:* [C] computed here; [A] short algebra; [R] the record; [I] inference; [L] literature.

## 0. Short answer

1. **The quantum numbers of one family are not independent evidence.** [A] Restrict the chiral half-spinor of a
   10-dimensional quadratic space to a block so(6) ⊕ so(4). It contains exactly one family, (4,2,1) ⊕ (4̄,1,2), with
   no mirrors, only when nothing is left over:
   - the fibre is exactly 10-dimensional;
   - the signature is (6,4), (4,6), (10,0) or (0,10).

   Any leftover dimension m gives equal numbers of families and mirror families (2^{m/2−1} each for even m, 2^{(m−1)/2}
   for odd m). Hypercharges then follow from the PS embedding. So everything the author listed is one fact: **a
   10-dimensional internal quadratic space of signature (6,4), or definite.**

   - *29 Oct, post-referee:*
     - The counts were a closed formula ([A], not [C]). They are now computed from spinor weights for m = 0..8, and
       they agree (m1).
     - The fact no longer needs the block restriction. For N = p + q ≤ 13 and any embedding of su(3) ⊕ su(2) ⊕ u(1)
       in a compact subalgebra, one chiral family with no mirrors occurs exactly for N = 10 with signature (6,4),
       (4,6) or definite. The hypercharge is then unique up to signs (§6.1).
2. **That fact is not unique to the metric fibre.** [C] On a 4D Lorentzian base, three natural objects give it:
   - Sym²(T*X) with the DeWitt metric at λ < −¼ (the record's construction);
   - the de Sitter algebra so(1,4), with its Killing form (the gauge algebra of MacDowell–Mansouri and Cartan
     gravity);
   - the anti-de Sitter algebra so(2,3), with signature (4,6).

   [A] This is no accident of four dimensions. dim so(1,n) = n(n+1)/2 = dim Sym²(ℝⁿ), and both have inertia
   (n(n−1)/2, n) in every n (DeWitt at λ < −1/n: restatement Rem., (n(n−1)/2, n)). As quadratic spaces the DeWitt
   fibre and the de Sitter algebra are isometric in every dimension. They differ only in how the Lorentz group and
   the discrete spacetime symmetries act.

   - *29 Oct, post-referee:*
     - The three objects are two Lorentz modules (S7, §6.2):
       - Sym²T*;
       - Λ¹ ⊕ Λ² = ℝ^{1,3} ⊕ so(1,3). This one module is so(1,4), so(2,3), the Poincaré algebra and the symmetric
         bilinears of a Majorana spinor. Every nondegenerate Lorentz-invariant form on it has signature (6,4) or
         (4,6), not only the Killing forms.
     - The "(6,4)" of so(1,4) is minus the Killing form (compact = positive); the Killing form itself is (4,6) (S1).
     - The inertia (n(n−1)/2, n) is Schmidt's formula: Schmidt 1990, Eq. (24), and Gil-Medrano–Michor–Neuwirther
       1992 (M3, S2). The restatement states it only at λ = −½ (prop:gaugestructure (iv)) and for n = 4
       (prop:inertia).
     - The isometry is not Lorentz-equivariant (§6.2).
3. **What is special, and how strong it is.**
   - **(a) Four dimensions, robustly.** Of the gravity-natural tensor spaces checked, only n = 4 gives a
     10-dimensional one (Sym² or so(1,n)). For n = 5, 6 the same objects give 4 + 4 or 32 + 32 families and mirrors
     (vector-like, not chiral). [C]
     *29 Oct:* this holds for every embedding, not only block ones: N = 15 and 21 are odd, so the spinor is
     self-conjugate (m5).
   - **(b) The sign window.** On Sym², PS needs λ < −¼; λ > −¼ gives (7,3), which has no PS block. The record
     characterises λ = −½ but does not derive it (forced only under AX-KIN). [R]
     *29 Oct:* (7,3) admits no PS embedding at all (rank), and no embedding that gives one SM family (§6.1; m6).
   - **(c) Parity: the one Sym²-specific discriminator.** [C] On Sym², spacetime parity and time reversal both act as
     the standard **P-type** left–right parity, (4,2,1)_L ↔ (4,1,2)_R, and PT acts trivially, as prop:parity states
     [R]. On so(1,4), parity acts as a **C-type** left–right symmetry, (4,2,1) → (4̄,1,2), and time reversal is
     inner. On so(2,3) the roles of P and T are swapped. Both P-type and C-type left–right models are viable today
     (Maiezza–Nemevšek–Nesti–Senjanović 2010), so this distinguishes the constructions but not against data yet.
     - *29 Oct, post-referee (M1): corrected.* The determinants are right; the reading is not.
       - A spacetime reflection reverses the base chirality. So it preserves one chiral family only if it acts on the
         fibre with determinant −1.
       - On Sym² every reflection does, since det Sym²A = (det A)⁵. So P and T are compatible, are P-type, and PT is
         trivial, as prop:parity states.
       - On so(1,4) and so(2,3) none does: every automorphism of a 10-dimensional semisimple algebra has determinant
         +1. So neither P nor T is compatible with one chiral family, however the Lorentz group is embedded. Only PT
         is, and it acts as the C-type map (4,2,1) ↔ (4̄,1,2).
       - Corrected table in §3.
     - *29 Oct (S6):* MNNS 2010 treats both types as allowed options; the current bounds are not re-checked here.
4. **Net effect on the kinematic claim.**
   - Stronger in one respect: the "4D spacetime → one chiral 16 → PS" link does not depend on a single construction.
     The two most natural 10-dimensional objects of 4D gravity both give it.
   - Weaker in another: the claim that *the metric bundle* is singled out reduces to the λ window plus P-type parity.
     The record should say so, and should cite the de Sitter coincidence as a competitor (a novelty and prior-art
     check is §4's first item).
   - *29 Oct:* with M1, what singles out the metric fibre is the λ window plus the determinant with which spacetime
     reflections act on the fibre. §7.1 states the claim, §7.2 estimates the look-elsewhere effect and §7.3 proposes
     wording.

## 1. The criterion

- Fermions are the chiral half-spinor S⁺ of the internal quadratic space (p,q), as in the record (`prop:spinps`, the
  Cl(6,4) module). The base spinor factor is spacetime chirality and is not counted as a mirror.
- The compact type is so(p) ⊕ so(q). Pati–Salam enters as a **block** embedding: so(6) on six coordinates of one
  factor and so(4) = su(2)_L ⊕ su(2)_R on four coordinates of one factor. The rest, of dimension m = p + q − 10, is a
  commutant (family) block.
- Content [A]: S⁺ = (4,2,1)⊗R₊ ⊕ (4̄,1,2)⊗R₊ ⊕ (mirrors: (4,1,2), (4̄,2,1))⊗R₋, where R± are the half-spinors of the
  leftover block. For m = 0, R₊ = 1 and R₋ = 0. For even m > 0, dim R₊ = dim R₋. For odd p + q there is no chirality.
- **Scope limit.** Non-block embeddings were not searched: for example su(3) ⊂ G₂ ⊂ so(7), or su(2) ⊕ su(2) from two
  so(3) blocks. They cannot help the m > 0 cases, which already fail on mirrors. A non-block embedding inside a
  10-dimensional (7,3) or (8,2) space is not excluded here.
  - *29 Oct (S5): answered in §6.1.*
    - Non-block embeddings cannot help when N is odd or divisible by 4, because the spinor is then self-conjugate.
      That covers every m > 0 row of §2 except Sym²₀ at n = 5 (N = 14), which is not examined.
    - In ten dimensions they are excluded: (7,3), (8,2), (9,1) and (5,5) carry no chiral SM family under any
      embedding.

## 2. The table [C: `working/audit_output.txt`, `working/gl4_conformal_output.txt`]

| object | base | dim | inertia | one clean family? |
|---|---|---|---|---|
| Sym², λ < −1/n | Lorentzian n = 2, 3 | 3, 6 | (1,2), (3,3) | no |
| **Sym², λ < −¼** | **Lorentzian n = 4** | **10** | **(6,4)** | **yes: PS** |
| Sym², λ > −¼ | Lorentzian n = 4 | 10 | (7,3) | no |
| Sym², λ > −¼ | Euclidean n = 4 | 10 | (10,0) | yes: SO(10) (v50's reading) |
| Sym², λ < −¼ | Euclidean n = 4 | 10 | (9,1) | no |
| Sym², λ > −¼ | (2,2) base | 10 | (6,4) | yes: PS (unphysical base) |
| Sym²₀ (TDiff) | Lorentzian n = 4 | 9 | (6,3) | no (vector-like 16, as `rem:volume` says) |
| Sym², either λ | Lorentzian n = 5, 6 | 15, 21 | (10,5), (11,4); (15,6), (16,5) | no: 4 + 4, 32 + 32 families and mirrors |
| Λ² = so(1,3) | Lorentzian n = 4 | 6 | (3,3) | no |
| **so(1,4) (de Sitter), Killing** | 4D gauge algebra | **10** | **(6,4)** | **yes: PS** |
| **so(2,3) (anti-de Sitter), Killing** | 4D gauge algebra | **10** | **(4,6)** | **yes: PS** |
| so(5), Killing | Euclidean | 10 | (10,0) | yes: SO(10) |
| so(2,4) (conformal) | 4D | 15 | (7,8) | no |
| gl(4), tr(A g⁻¹ Bᵀ g⁻¹) + λ trA trB | Lorentzian n = 4 | 16 | (9,7), (10,6) | no: 4 + 4 |
| T*X of a 10D spacetime | Lorentzian / Euclidean | 10 | (9,1) / (10,0) | no / yes: SO(10) |

Reading [I]:
- Every hit is a 10-dimensional space of signature (6,4), (4,6) or definite.
- On a 4D Lorentzian base the PS hits are Sym² (λ < −¼), so(1,4) and so(2,3). The definite (SO(10)) hits need a
  Euclidean base or a compact algebra.

*29 Oct, post-referee:*
- *Convention (S1):* the so(p,q) rows use minus the Killing form, which is positive on the compact generators.
- *Recomputed exactly* (`referee_checks.py` B): every inertia in the table agrees.
  - The gl(4) row needs tr A = g^{μν}A_μν (S3).
  - `gl4_conformal_output.txt` has no script, but its numbers reproduce.
- *Every embedding (m4):* the rows with N odd or divisible by 4 fail for every embedding, not only block ones: Sym²
  at n = 5 and 6, Sym²₀ at n = 4, so(2,4) and gl(4).

## 3. Parity [C: `working/parity.py`, `working/parity_output.txt`; R: prop:parity]

On the fibre, an isometry has determinants (det₆, det₄) on the 6- and 4-dimensional blocks. With the base chirality
flip that a spacetime reflection always carries, these determinants decide what it does:
- **(+1, −1):** total determinant −1, so the fibre chirality flips; su(2)_L ↔ su(2)_R; su(4) is untouched. That
  gives (4,2,1)_L → (4,1,2)_R: **P-type left–right parity.**
- **(−1, −1):** the fibre chirality is kept, so with the base flip the total module flips unless combined with charge
  conjugation; 4 ↔ 4̄ and L ↔ R. That gives (4,2,1) → (4̄,1,2): **C-type** left–right symmetry.
- **(+1, +1):** inner; no left–right exchange.

| construction | parity P | time reversal T | PT |
|---|---|---|---|
| Sym², λ = −½ and λ = −1 | (+1, −1): P-type | (+1, −1): P-type | trivial |
| so(1,4) | (−1, −1): C-type | (+1, +1): inner | C-type |
| so(2,3) | (+1, +1): inner | (−1, −1): C-type | C-type |

**Only the metric fibre turns spacetime parity into the standard P-type left–right parity with PT trivial.** That is
the record's prop:parity, now seen to be a discriminator against the gauge-algebra competitors.

### Post-referee note (29 Oct): the parity reading corrected (M1)

[C: `working/referee_checks.py` parts D and E, with explicit Cl(6,4) and Cl(1,3) matrices; A: the determinant
identities]
- **The rule.** A spacetime reflection has an odd Pin lift on the base, so it reverses γ₅. The one-family module has
  fixed total chirality γ₅ ⊗ γ_F. So a reflection preserves the family only if its fibre lift reverses γ_F, that is,
  only if its fibre isometry has determinant −1. PT has an even base lift and needs determinant +1.
- **Why the constructions split.**
  - det Sym²A = (det A)⁵ = det A, so every reflection acts on Sym² with determinant −1.
  - det Λ²A = (det A)⁴ = 1 for every A ∈ O(5). More generally, every automorphism of a 10-dimensional semisimple Lie
    algebra has determinant +1: such an algebra is of type B2, which has no outer automorphisms.
- **Corrected table** (the class of the fibre isometry, and whether the reflection is compatible with one chiral
  family):

| construction | parity P | time reversal T | PT |
|---|---|---|---|
| Sym², λ = −½ and λ = −1 | (+1, −1), P-type: compatible | (+1, −1), P-type: compatible | trivial: compatible |
| so(1,4) | (−1, −1): **not compatible** | (+1, +1): **not compatible** | (−1, −1), C-type: compatible |
| so(2,3) | (+1, +1): **not compatible** | (−1, −1): **not compatible** | (−1, −1), C-type: compatible |

Notes on the table:
- "Not compatible": the reflection maps the left-handed 16 into a right-handed 16 that the theory does not contain.
- On so(1,4) and so(2,3), P and T have determinant +1 for all four extensions A ↦ diag(A, ε(A)) of O(1,3). PT is
  C-type for ε = 1 or det A, and trivial for ε = sgn A₀₀ or det A · sgn A₀₀.
- Charge conjugation does not repair it. A Clifford-compatible antilinear J_base reverses γ₅ and J_F reverses γ_F, so
  J_total preserves the total chirality. An internal reflection of the fibre does repair it, but the result is then
  P-type (reflection in a 6-block vector) or the colour-conjugation class (a 4-block vector), not C-type.
- Cross-check by representations [E]. On one 16 of left-handed fermions:
  - a unitary P and an antiunitary T must act by a class that sends 16 to 16̄ (σ_LR or colour conjugation);
  - an antiunitary PT must act by one that fixes 16 (the identity or σ_D).

  The table fits.

What follows:
- **The discriminator, restated.**
  - Only on the metric fibre are spacetime parity and time reversal compatible with one chiral family. They act there
    as P-type parity, with PT trivial.
  - On the gauge algebras only PT is compatible, and it acts as the C-type map. Since CPT acts trivially on PS, a
    compatible PT of that class is a symmetry exactly when the internal D-parity is [I].
  - So from spacetime the gauge-algebra constructions carry at most a C-type left–right symmetry. A P-type one needs
    an extra internal reflection.
- **`parity.py`'s labels.** Its verdict strings ("(−1,−1): LR PARITY", "(+1,−1): ... leaves the 16") do not match
  this reading. The second is false, since that lift exchanges the two halves. The strings are superseded; the
  determinants stand (S4).
- (+1, +1) is inner on PS, but for a reflection it is not compatible either (m3).

## 3a. Prior-art search (25 Oct; web, five searches, abstracts and snippets only) [L]

- **The DeWitt fibre gives PS and one 16: prior art.** Austermann, "Pati–Salam gauge unification from the Lorentzian
  DeWitt metric", Phys. Lett. B (2026), [ScienceDirect](https://www.sciencedirect.com/science/article/pii/S037026932600300X).
  It is the record's "Austermann PLB 2026"; it appears in search results with its Zenodo series
  ([zenodo.org/records/18883457](https://zenodo.org/records/18883457)). It states signature (6,4), compact
  SO(6) × SO(4) = PS, and a 16 of Spin(10) ⊃ SO(6,4). Its three-generation claim (a spin^c index on a K3 base) is his,
  not the record's. Nothing found compares the DeWitt fibre with so(1,4).
- **The 14-dimensional relative.** Nesti–Percacci, "Chirality in unified theories of gravity" (PRD 81, 025010; arXiv
  [0909.4537](https://arxiv.org/abs/0909.4537)), classify SO(p,q) with p + q = 14 that contain Lorentz ⊕ PS, and keep
  SO(3,11) or SO(1,13). That route is "Lorentz plus a chosen internal SO(10)", not a 10-dimensional (6,4) space
  arising from gravity; it is already cited in the design report. GraviGUT follow-ups (e.g. arXiv
  [2510.11674](https://arxiv.org/abs/2510.11674); the 2017 review [1712.03061](https://arxiv.org/abs/1712.03061)) use
  SO(1,13), SO(1,9) or SO(2,16).
- **The de Sitter and anti-de Sitter algebras: no prior statement found.** No source found notes that so(1,4) or
  so(2,3) with its Killing form has PS compact type with one chiral 16 on its Clifford module, nor that the DeWitt
  fibre at λ < −1/n is isometric to so(1,n). The (6 compact, 4 non-compact) split of so(1,4) is textbook, and
  Stelle–West/MacDowell–Mansouri gauge it as gravity, but nobody we found reads it as an internal PS space.
- **Limits.** Five searches, abstracts and snippets only; no full texts read; no arXiv full-text or INSPIRE citation
  search. "Not found" is weak evidence. Before any paper uses the observation, check the Stelle–West and
  Cartan-geometry literature and Austermann's companion papers.
- *29 Oct, post-referee (M3): incomplete against the record.*
  - The inertia count is Schmidt 1990 (Brno proceedings; gr-qc/0109001, Eq. (24)) and Gil-Medrano–Michor–Neuwirther
    1992 (Lemma 3.4). The superspace scoping note (§6) records both.
  - The step (6,4) → Spin(6) × Spin(4) = PS is in Weinstein's Geometric Unity draft (2021; 2013 lectures), before
    Austermann (same note).
  - Austermann's companion Paper 3 v8 derives h_L = h_R from the invariance of the DeWitt metric under the exchange
    of two spatial indices, which maps L to R. That is a partial precursor of prop:parity.
  - The fuller search is §6.3.

## 4. What this changes, and what to do [I]

- **A claim the papers can make, and defend.** "On a four-dimensional Lorentzian base, the 10-dimensional quadratic
  spaces natural to gravity (the DeWitt fibre at λ < −¼, and the de Sitter and anti-de Sitter algebras) all have
  compact type Pati–Salam and carry exactly one chiral family. Among them, the metric fibre alone realises spacetime
  parity as P-type left–right parity." This is sharper than "the metric bundle gives PS", and harder to attack as a
  coincidence.
  - *29 Oct (S8):* superseded by §7.1 (the claim) and §7.3 (proposed wording). The parity half changes with M1.
- **Prior-art check before using it.**
  - so(1,4)'s compact so(4) ⊕ so(6) sits inside de Sitter gauge gravity, and graviweak (Nesti–Percacci,
    arXiv:0909.4537, already cited in the design report) uses an enlarged frame group. A search is needed for
    whether anyone has noted that so(1,4) and so(2,3) as quadratic spaces carry one PS family.
  - The DeWitt ≅ so(1,n) isometry is elementary (both are ℝ^{n(n−1)/2, n}), but it should be stated.
    *29 Oct:* the inertia is Schmidt's (§6.3); the isometry is not Lorentz-equivariant (§6.2; m10).
- **The discriminators.**
  - **The λ window.** If λ < −¼ could be derived rather than characterised, the Sym² route would gain the most.
  - **Parity type.** P-type gives Hermitian Dirac Yukawas; C-type gives symmetric ones. Each gives definite
    relations between the left and right quark mixing matrices (MNNS 2010). A future measurement of V_R would decide
    which construction nature uses. This is the first observable difference between the bundle and a competing
    origin, but it does not distinguish the bundle from an ordinary P-symmetric left–right model.
    - *29 Oct, post-referee (M1, M2): reworded.*
      - Spacetime parity gives a P-type symmetry on the metric fibre. On the gauge algebras it gives no symmetry of one
        chiral family; their geometric left–right symmetry is C-type, through PT.
      - V_R (Hermitian against symmetric Yukawas, MNNS 2010) would discriminate between the two constructions as
        models, as it does between P- and C-symmetric left–right models in general.
      - Like the rest of the record, this stays a statement about the constructions tested.
- **Not done.**
  - Non-block embeddings.
  - Other natural objects: spinor bilinears, jet bundles, and Λ²₊ with a complex structure.
  - Anything beyond the content, such as the zero centraliser and the gauge planes, which are Sym²-specific results
    [R] and might add further discriminators.
  - Not refereed.
  - *29 Oct:* done.
    - The first two items and the prior-art check are answered in §6.1–§6.3.
    - The third is answered in part (§6.4): the zero centraliser is shared, so it is not a discriminator; the gauge
      planes are not compared.
    - Refereed (§5).

## 5. Referee and dispositions (29 Oct)

*An independent referee pass covered:*
- *the NOTE, its scripts and its outputs, read against the record:*
  - *restatement prop:inertia, prop:gaugestructure, rem:volume, prop:compact, prop:unitary, prop:sixteen,
    prop:hypercharge, prop:parity and prop:real;*
  - *`lambda_from_geometry_2026-10-10/NOTE.md`;*
  - *the superspace scoping note §6;*
- *a rerun of both scripts, with identical output;*
- *a recomputation of every decisive claim by a different method (`working/referee_checks.py`, 57 PASS / 0 FAIL).*

*Report: `working/referee.txt`. All items are accepted.*

| items | finding | disposition |
|---|---|---|
| M1 | On so(1,4) and so(2,3), P and T are not C-type: neither is compatible with one chiral family (determinant +1). PT is the C-type one. J does not repair this; an internal reflection gives P-type | corrected table and text in §3; dated notes at §0 item 3(c) and §4; §7.1 |
| M2 | "which construction nature uses" and "the first observable difference" are claims about nature | §4 note: V_R would discriminate between the constructions as models |
| M3 | prior art the record already holds: Schmidt 1990 and Gil-Medrano–Michor–Neuwirther 1992 for the inertia, Weinstein's GU draft for (6,4) → PS, and Austermann's Paper 3 v8 for L ↔ R | §3a note; §6.3 |
| S1 | "Killing" in §2 is minus the Killing form | §2 note |
| S2 | the citation for the inertia (n(n−1)/2, n) | §0 item 2 note |
| S3 | `gl4_conformal_output.txt` has no script, and its tr A is undefined | §2 note and file list; reproduced |
| S4 | `parity.py`'s verdict strings contradict the reading | superseded by `referee_checks.py` D; the originals are kept |
| S5 | §1's claim that non-block embeddings cannot help when m > 0 | §1 note; §6.1 |
| S6 | "viable today" on a 2010 source | §0 note |
| S7 | the three objects are two Lorentz modules; the fact holds for every form on Λ¹ ⊕ Λ² | §0 item 2 note; §6.2 |
| S8 | §4's proposed claim | superseded by §7 |
| m1–m12 | tags, dead code, the (+1,+1) case, every-embedding remarks, citations, the header, memory | applied as `referee.txt` words them, except m2 (left as is) and m7 (no change needed) |

## 6. The §4 items, answered (29 Oct)

### 6.1 Non-block embeddings (§4, first item) [C: `working/nonblock_embeddings.py`, 11/11; A]

- **Method.**
  - A compact gauge algebra lies in a maximal compact so(p) ⊕ so(q) (Cartan). So an embedding is a 10-dimensional
    real orthogonal representation V₊ ⊕ V₋ of the algebra.
  - All faithful representations of that kind are enumerated, as multisets of real irreducibles, together with the
    signatures their invariant forms allow. S⁺ is then computed from weights.
  - Each real irreducible summand of a compact algebra carries one invariant symmetric form up to scale, and that form
    is definite.
- **Pati–Salam.**
  - Its only faithful 10-dimensional real representation is (6,1,1) ⊕ (1,2,2), the block embedding.
  - PS has rank 5. So it does not embed at all in (7,3), (8,2), (9,1) or (5,5), whose compact algebras have
    semisimple rank at most 4.
- **The Standard Model algebra su(3) ⊕ su(2) ⊕ u(1).** This covers both examples of §1: su(3) ⊂ G₂ ⊂ so(7), and
  su(2) from an so(3) block. su(3) ⊕ su(2) has exactly two faithful 10-dimensional real representations.
  - **E1 = (3,1) ⊕ (1,2).** Its invariant forms allow only (10,0), (6,4), (4,6) and (0,10). Its S⁺ is one family,
    with hypercharge Y = T_3R + ½(B − L), unique up to signs.
  - **E2 = (3,1) ⊕ (1,3) ⊕ (1,1).**
    - Here su(2) is an so(3) block, and su(3) sits in u(3) ⊂ so(6) or in G₂ ⊂ so(7). Both restrict to
      7 = 3 ⊕ 3̄ ⊕ 1, so they are the same embedding of su(3).
    - E2 allows (9,1) and (7,3). But it fixes a vector, so its S⁺ is the restriction of the self-conjugate spinor of
      so(9): (3,2) ⊕ (3̄,2) ⊕ 2(1,2). That is vector-like for every hypercharge.
  - (8,2) and (5,5) admit no faithful su(3) ⊕ su(2) at all.
- **Answer: no.** No embedding, block or not, gives one chiral SM family in (7,3), (8,2), (9,1) or (5,5).
- **Every internal dimension below 14.**
  - The (half-)spinor of so(N) is self-conjugate unless N ≡ 2 mod 4 (checked on weights for N = 3, …, 22), and so(N)
    has rank below 4, the rank of the SM algebra, for N ≤ 7.
  - So for N ≤ 13 and every embedding, one chiral family with no mirrors occurs exactly for N = 10, with signature
    (6,4), (4,6) or definite.
  - Not examined: N = 14, 18, … with non-block embeddings.
  - *29 Oct (§8.2): under the net-chirality reading (one family plus vector-like pairs), the lemma of §8.2 gives
    N = 10 for every N and every embedding, so these dimensions are no longer open.*

### 6.2 Other natural objects (§4, second item) [C: `working/natural_objects.py`, 11/11]

Each object is built as an explicit so(1,3)-module. Tensors are subspaces of tensor powers of T*, cut out by their
symmetries and traces; spinors come from a real Majorana module. For each object the script computes:
- its Lorentz content;
- the space of all its invariant symmetric forms, and the signatures of the nondegenerate ones (sampled);
- det P and det T.

| object | N | Lorentz content | signatures of the invariant forms | det P, det T | one chiral family? |
|---|---|---|---|---|---|
| Sym²T* (the metric fibre; also the Ricci tensors) | 10 | (1,1) + (0,0) | (7,3), (6,4), (4,6), (3,7) | −1, −1 | on the λ < −¼ class only |
| Λ¹ ⊕ Λ²: so(1,4), so(2,3), the Poincaré algebra | 10 | (½,½) + (1,0) + (0,1) | (6,4), (4,6), for every form | +1, +1 | yes, for every form |
| Sym² of a Majorana spinor (sp(4,ℝ) ≅ so(2,3)) | 10 | (½,½) + (1,0) + (0,1) | (6,4), (4,6); natural form (4,6) | +1, +1 | yes |
| Weyl tensors | 10 | (2,0) + (0,2) | (5,5), for every form | −1, −1 | no |
| Riemann tensors (2-jets of the metric modulo diffeomorphisms) | 20 | (2,0) + (0,2) + (1,1) + (0,0) | (12,8), (11,9), (9,11), (8,12) | +1, +1 | no: N ≡ 0 mod 4 |
| Λ² (= Λ²₊ with the complex structure ∗) | 6 | (1,0) + (0,1) | (3,3) | −1, −1 | no: rank |
| Λ² of a Majorana spinor | 6 | 2(0,0) + (½,½) | (5,1) to (1,5) | +1, +1 | no: rank |
| torsion Λ² ⊗ T* (also the Lorentz connection coefficients) | 24 | 2(½,½) + (3/2,½) + (½,3/2) | (14,10), (12,12), (10,14) | +1, +1 | no: N ≡ 0 mod 4 |
| its irreducible part | 16 | (3/2,½) + (½,3/2) | (8,8) | +1, +1 | no: N ≡ 0 mod 4 |
| Sym³₀T* | 16 | (3/2,3/2) | (10,6), (6,10) | +1, +1 | no: N ≡ 0 mod 4 |
| first jets of the metric (Christoffel symbols), Sym²T* ⊗ T* | 40 | 2(½,½) + (3/2,½) + (½,3/2) + (3/2,3/2) | (24,16) to (16,24) | +1, +1 | no: N ≡ 0 mod 4 |
| T* ⊗ T* = gl(4) | 16 | (0,0) + (1,0) + (0,1) + (1,1) | (10,6), (9,7), (7,9), (6,10) | +1, +1 | no: N ≡ 0 mod 4 |
| Sym²T* ⊕ T* | 14 | (0,0) + (½,½) + (1,1) | (10,4) to (4,10) | +1, +1 | block embeddings give mirrors; non-block not examined |

Reading [I]:
- **Three natural ten-dimensional modules.** On a 4D Lorentzian base there are three, and two of them carry the one
  fact:
  - Sym², conditionally on the sign of 1 + 4λ;
  - Λ¹ ⊕ Λ², unconditionally.

  The Weyl tensors do not.
- **No new competitor.**
  - Spinor bilinears give Λ¹ ⊕ Λ² again.
  - Jets, torsion and connection coefficients have N ≡ 0 mod 4.
  - Λ²₊ with its complex structure is just Λ², with N = 6.
- **The determinant column is §3's discriminator in one line.** Of the two hits, only Sym² has det P = det T = −1.
- **The isometry is not Lorentz-equivariant.** Sym² ≅ so(1,4) as quadratic spaces, but Sym² = (1,1) + (0,0) while
  so(1,4) = (1,0) + (0,1) + (½,½) (`referee_checks.py` C2).

### 6.2a The parent session's inference on V ⊕ Λ², graded (29 Oct) [C: `working/vl2_family_check.py`, 13/13]

*An unrefereed inference from the session that commissioned this pass, passed on at the author's request. It was
checked like any other item, over a grid of the form's coefficients (α, a, b) with b ≠ 0 included, and with
block determinants and explicit Pin lifts as in `parity.py` and `referee_checks.py` D.*

| claim | grade | evidence |
|---|---|---|
| 1. Every invariant form on V ⊕ Λ² is α·η on V plus a·⟨,⟩ + b·ε on Λ² | **confirmed** | the space of SO⁺(1,3)-invariant symmetric forms is exactly that 3-dimensional span; under O(1,3) it is 2-dimensional (b = 0) |
| 2. Every nondegenerate one has signature (6,4) or (4,6), so PS with one family holds with no window | **confirmed** for n = 4 | 116 nondegenerate grid forms, including b ≠ 0 and the pure ε form; Λ² alone is (3,3) for every nonzero form |
| 2'. "In n dimensions the same count gives (n(n−1)/2, n)" | **corrected** | only for the sign choice matched to so(1,n). At n = 5 the invariant forms are 2-dimensional and give (10,5), (8,7), (7,8) and (5,10); N = 15 is odd anyway |
| 3. b ≠ 0: P is not an isometry | **confirmed**, and also T and every single reflection | the ε term is odd under reflections. PT is an isometry for every form, and is (−1,−1) |
| 3. b = 0: the four (det₆, det₄) rows, none (+1, −1) | **confirmed** as fibre data | the rows reproduce exactly. A = −D and B = −C as forms, so the four cases are two classes up to overall sign: the so(1,4) class and the so(2,3) class. Every reflection has det₆ · det₄ = +1, since the module determinant is (det A)⁴ = 1 |
| 3. Labels "C-type" and "inner" for P and T | **superseded by M1** | with explicit Pin lifts, P, T and a single reflection reverse the total chirality in all four cases, so none is compatible with one chiral family. The C-type action belongs to PT, which keeps the total chirality for every form, b ≠ 0 included |
| 3. Conclusion: P-type parity singles out the metric fibre across the whole V ⊕ Λ² family | **confirmed, in M1's stronger form** | across the family no spacetime reflection is compatible with one chiral family at all: it has determinant +1 for b = 0, and it is not an isometry for b ≠ 0. Sym² has (+1, −1) for P and T, with PT trivial (`referee_checks.py` D1) |

Net [I]: the inference agrees with §3's post-referee note and §7.1 item 3. It adds the grid evidence that the
parity distinction holds for every invariant form on the competitors' module, not only for their Killing forms.

### 6.3 Prior art (§4, the prior-art check) [L: `working/prior_art_2026-10-29.txt`]

- **How it was done.**
  - Two delegated literature passes: web search, with full texts read through ar5iv where they were open; about 45
    web queries and 20 INSPIRE or arXiv queries. Their reports are kept beside the summary file.
  - Direct re-checks of Schmidt, Pavšič and Maiezza–Nesti.
  - Austermann's eight local texts and Weinstein's local GU draft, searched in full by keyword.
- **so(1,4) and so(2,3) as (6,4) and (4,6) quadratic spaces carrying PS and one 16: not found.**
  - Every source read uses them as the gauge algebra of gravity, with the Killing form giving only the Minkowski
    metric on the translations. That covers MacDowell–Mansouri, Stelle–West, Wise (CQG 27 (2010) 155010, the Cartan
    reading), Westman–Zlosnik, Freidel–Starodubtsev, Chamseddine–Mukhanov (2010, 2013), Randono, and the review by
    Krasnov–Percacci.
  - Only the group skeleton appears: a (6,4) factor with compact part PS, next to the Lorentz group inside SO(8,8) or
    SO(7,7). Sources:
    - Pavšič (arXiv:2105.11808), from a decomposition he chooses;
    - Krasnov (NPB 936 (2018) 36);
    - Maiezza–Nesti (EPJC 82 (2022) 491);
    - Nesti–Percacci (PRD 81 (2010) 025010), who name SO(7,7) and set it aside.
  - Weak point: MacDowell–Mansouri, Stelle–West, Townsend and Pagels were read at abstract level only.
- **The DeWitt fibre ≅ so(1,n).**
  - The inertia is in the literature. Schmidt 1990 (gr-qc/0109001, Eq. (24)) gives the negative count Θ + s(n − s)
    for any base signature; Gil-Medrano–Michor–Neuwirther 1992 has it too.
  - The comparison with so(1,n): not found.
- **The (6,4) → PS → 16 chain.**
  - Weinstein's GU draft (2021; eq. (3.9), §§3.5, 4.2, with the trace sign chosen by hand) is earlier than
    Austermann's PLB (2026).
  - An anonymous Zenodo series of March–April 2026 makes the same claims; its provenance is not established here.
  - Records under the author's name state the chain too; they are the programme's own deposits.
- **Parity.**
  - Austermann's Paper 3 v8 obtains L ↔ R from a reflection (h_L = h_R). Beyond that, prop:parity's full statement
    is not found.
  - Maiezza–Nesti 2022 build left–right parity as spatial inversion composed with an internal gauge rotation, glued by
    the vierbein vev. They contrast it with the C-type symmetry that SO(10) supplies. That is the context in which a
    geometric origin of P-type parity matters.
  - No source read discusses how P or T acts on the 10-dimensional adjoint in de Sitter gauge gravity.
- **Use.** The so(1,4)/so(2,3) reading and the so(1,n) comparison may be described as "not found in the sources read"
  (with the list in the summary file), never as new.

### 6.4 Beyond the content [C: `working/centraliser_check.py`, 7/7]

- **The zero centraliser is shared.**
  - The centraliser of the Lorentz algebra in so(V, G) is zero for so(1,4) and so(2,3), as it is for Sym².
  - In gl(V) it is abelian in all three: of dimension 2 for Sym², and 3 for the gauge algebras.
  - So prop:centraliser does not discriminate. The separation argument of mt:separate applies to the gauge-algebra
    readings in the same way.
- **The internal 16 as a Lorentz module**, under the fibre's Lorentz action lifted to the spinor module:
  - Sym²: (3/2,½) ⊕ (½,3/2);
  - so(1,4) and so(2,3): (½,0) ⊕ (0,½) ⊕ (1,½) ⊕ (½,1).

  In both, the Lorentz group acts on the would-be internal family with spin-3/2 components. For the module, this
  restates why the gauge bundle must be separate.
- **so(1,4) acts irreducibly on the 16** when it acts on itself by ad and the action is lifted to Cl(6,4). This is
  Kostant's ρ-decomposition (Adv. Math. 125 (1997); not opened here) for B2, where dim V_ρ = 16.
- **Not compared:** the gauge planes and thm:gauge. They describe Sym² as the target of the diffeomorphism symbol, and
  no counterpart has been defined on Λ¹ ⊕ Λ².

## 7. Closing (29 Oct)

### 7.1 The strongest kinematic claim the record can defend [I, on §§1–6]

Within the constructions tested:
1. **One fact, not several.**
   - Take any embedding of the Standard Model algebra in a compact subalgebra, and any internal dimension N ≤ 13. A
     (half-)spin module then carries one chiral family without mirrors exactly when N = 10 and the signature is
     (6,4), (4,6) or definite. The hypercharge is then fixed up to signs (§1, §6.1).
   - So the Pati–Salam type, the one family and its hypercharges are a single fact.
   - *29 Oct: under the net-chirality reading this holds for every N, not only N ≤ 13 (§8.2's lemma).*
2. **Where it holds on a four-dimensional Lorentzian base.** It holds on two of the three natural ten-dimensional
   Lorentz modules:
   - Sym²T*, on the branch λ < −¼ (the branch thm:gauge characterises at λ = −½, and AX-KIN forces [R]);
   - Λ¹ ⊕ Λ², the Lorentz module of the de Sitter, anti-de Sitter and Poincaré algebras, for every invariant form.

   It does not hold on the Weyl tensors (§6.2).
3. **What separates the fibre from the gauge algebras.** Spacetime reflections act on Sym² with determinant −1. They
   act on Λ¹ ⊕ Λ², and on every ten-dimensional semisimple Lie algebra, with determinant +1.
   - So the metric fibre is the only one of them on which spacetime parity and time reversal are compatible with one
     chiral family. There they act as P-type left–right parity, with PT trivial (prop:parity).
   - On the gauge algebras only PT is compatible, and it acts as the C-type map (§3, post-referee note).
4. **What does not separate them:** the zero centraliser, the dimension count and the complex half-spin modules
   (§6.4). Not compared: thm:gauge and the gauge planes.
5. **What the claim is not.**
   - It is kinematic. No gauge field, vacuum or dynamics follows (mt:separate; the dynamics blueprint §9).
   - The one fact is no evidence for the metric bundle against the gauge-algebra competitors (§7.2).
   - The λ window is characterised, not derived.
   - P-type against C-type would show only as the difference between P- and C-symmetric left–right models, for
     example through V_R (MNNS 2010). An ordinary left–right model has that difference too.

### 7.2 A rough look-elsewhere estimate [C: `working/look_elsewhere.py`; I]

- **The question.** How surprising is the one fact (a ten-dimensional internal space of signature (6,4), (4,6) or
  definite) for an object natural on a four-dimensional Lorentzian base?
- **The null ensembles.**
  - **E1, natural Lorentz modules.** Every real SO⁺(1,3)-module made of distinct irreducible tensorial summands with
    N ≤ 30: 114 modules, each with every signature class its invariant forms allow.
    - The fact holds for 4 of 347 (module, signature) pairs (1.2 %). Among modules with at most two summands it holds
      for 3.6 %.
    - P(N = 10) = 3/114 ≈ 2.6 %.
    - Given N = 10, it holds for 4 of 7 pairs (0.57): Sym² 2 of 4, Λ¹ ⊕ Λ² 2 of 2, Weyl 0 of 1.
  - **E2, the constructions over every base signature,** with 2 ≤ n ≤ 8: 95 rows.
    - N = 10 occurs only at n = 4, where 9 of the 12 rows hit.
    - The hits are Sym² on one sign class for each base signature, Λ¹ ⊕ Λ² on every base, and all three real forms of
      so(5).
  - **E3, a random signature for a ten-dimensional space.** The fact holds with probability 4/11 ≈ 0.36, or
    2/9 ≈ 0.22 among the indefinite signatures.
  - **E4, ten-dimensional semisimple real Lie algebras.** All are of type B2, since 3a + 6b + 8c = 10 has no solution,
    and all three real forms hit: probability 1.
- **The estimate [I].**
  - Per natural object the chance is a few per cent, and almost all of that is the chance that N = 10. Given
    N = 10 it is about one half; for Lie algebras it is certain.
  - A four-dimensional base offers at least three natural ten-dimensional objects, and their hits are correlated:
    n(n + 1)/2 = 10 at n = 4 makes Sym² and so(1,4) ten-dimensional together. So, after look-elsewhere correction,
    the chance that some natural object of four-dimensional gravity shows the one fact is of order one.
  - The one fact therefore carries no weight for the metric bundle against its competitors.
  - Its residual surprise comes from two older facts, neither specific to the bundle: the numerology
    n(n + 1)/2 = 10 at n = 4, and the observation (1974–75) that one family is a half-spinor of a ten-dimensional
    quadratic space.
  - What is specific to the bundle is not a coincidence count. The reflection determinant is a theorem about the
    modules; the λ window is a characterised premise.
- **Limits.**
  - The ensembles are choices. E1 weights large reducible modules equally with Sym², E2 counts the constructions the
    record chose, and none weights an object by how natural it is.
  - The numbers fix an order of magnitude, no more.

### 7.3 Proposed wording for the restatement's kinematic claim (not applied)

*Paper edits wait for the author. These are proposals only; `restatement.tex` is not edited.*

(a) **Abstract**, after "... the finite algebra of the noncommutative Pati–Salam model.":
> These follow from one fact, a ten-dimensional internal space of signature (6,4), which the de Sitter and anti-de
> Sitter algebras share; among the spaces we tested, the fibre is the only one on which spacetime reflections are
> compatible with a single chiral family, and there they act as left–right parity.

(b) **Main Theorem A**, after "... and the two su(2) factors.":
> Among the ten-dimensional spaces of signature (6,4) natural on a Lorentzian base, the fibre is the only one with this
> property: on the de Sitter and anti-de Sitter algebras no spacetime reflection is compatible with one chiral family
> (Remark~\ref{rem:special}).

(c) **A new remark after prop:parity:**
```latex
\begin{remark}[How special the match is]\label{rem:special}
The features of Theorem~\ref{mt:type} are not independent. For every embedding of
\(\su(3)\oplus\su(2)\oplus\mathfrak u(1)\) in a compact subalgebra of \(\so(p,q)\) with \(p+q\le13\), a (half-)spin
module carries one chiral family without mirrors exactly when \(p+q=10\) and \((p,q)\) is \((6,4)\), \((4,6)\) or
definite; the hypercharge is then fixed up to signs. On a Lorentzian base this holds for two of the three natural
ten-dimensional Lorentz modules: \(V=\Sym^2(T_x^*X)\) with \(\lambda<-1/4\), and \(\Lambda^1\oplus\Lambda^2\), the Lorentz
module of the de~Sitter, anti-de~Sitter and Poincar\'e algebras, for every invariant form. It fails for the Weyl
tensors, whose invariant forms have signature \((5,5)\). The two modules differ in how spacetime reflections act.
Since \(\det\Sym^2A=(\det A)^5\), every reflection reverses the fibre chirality and, with the base chirality, preserves
one chiral family (Proposition~\ref{prop:parity}). On \(\Lambda^1\oplus\Lambda^2\), and on every ten-dimensional
semisimple Lie algebra, every reflection acts with determinant \(+1\). Neither \(P\) nor \(T\) is then compatible with
one chiral family; only \(PT\) is, acting by
\((\mathbf4,\mathbf2,\mathbf1)\leftrightarrow(\bar{\mathbf4},\mathbf1,\mathbf2)\). The inertia of
Proposition~\ref{prop:inertia} is the case \(s=1\) of Schmidt's formula \cite{Schmidt1990,GMN1992}. These statements
are checked in (A32).
\end{remark}
```
The remark needs two bibliography entries:
- Schmidt1990: H.-J. Schmidt, *The metric in the superspace of Riemannian metrics and its relation to gravity*, in
  *Differential Geometry and its Applications* (Brno 1989), World Scientific, Singapore 1990, pp. 405–411,
  arXiv:gr-qc/0109001.
- GMN1992: O. Gil-Medrano, P. W. Michor, M. Neuwirther, *Pseudoriemannian metrics on spaces of bilinear structures*,
  Quart. J. Math. Oxford 43 (1992) 201–221, arXiv:math/9201258.

A new check (A32) would carry `referee_checks.py`, `nonblock_embeddings.py` and `natural_objects.py`.

(d) **"What is not claimed, and prior work"**, one sentence:
> We do not claim that the signature \((6,4)\) singles out the fibre: the de~Sitter and anti-de~Sitter algebras have
> it too (Remark~\ref{rem:special}). Among the constructions we tested, the fibre is distinguished by the action of
> spacetime reflections and, within the DeWitt family, by the sign of \(1+4\lambda\).

(e) **Prior work.** This one is the author's decision, since the GU audit is uncommitted.
- The step from (6,4) to Pati–Salam also appears in Weinstein's Geometric Unity draft (2021), with the trace sign
  chosen by hand.
- For context: Maiezza and Nesti (EPJC 82 (2022) 491) seek a gauge origin for P-type left–right parity, as against the
  C-type parity that SO(10) supplies.

## 8. A naturality characterisation (29 Oct, at the author's request; refereed the same day)

*After §7 the author asked what work could be done upstream of the premises behind the identification. This section
asks whether "the internal space is the space of metrics" can be replaced by a premise that does not name the metric
fibre. It was refereed the same day (`working/referee_naturality.txt`: 1 MUST-FIX, 6 SHOULD-FIX, 11 MINOR, all
accepted; §8.6); the text below is the corrected version.* [C: `working/naturality_check.py`, 11/11, and
`working/naturality_postreferee.py`, 10/10; L: `working/naturality_literature.txt`; A]

### 8.1 The statement

Premises:
- **(N1)** The internal quadratic space is the fibre of an irreducible natural vector bundle E of the four-manifold.
  - "Natural" is in KMS's sense: a vector bundle functor (14.8), built from the manifold alone, so that every local
    diffeomorphism acts on it.
  - The form is built from the metric. At each metric g it is a nondegenerate, O(g)-invariant symmetric form, and the
    assignment from g to the form is natural (GL(4)-equivariant).
- **(N2)** The net chiral content of a (half-)spin module of the fibre is one SM family (the 16, or the 15).
  - This holds under some embedding of su(3) ⊕ su(2) ⊕ u(1) in a compact subalgebra, with vector-like pairs allowed.
  - It is the observed family, read through the framework's premise that the fermions form a half-spin module of the
    internal space (§1).
- **(N3)** At the section of E defined by the metric, the form vanishes on the symbol planes of the diffeomorphism
  action at every null covector, and it gives the graviton polarisations positive norm.
  - The section exists once (N1) and (N2) have identified E (§8.2).
  - This is the record's condition (P): thm:gauge (a) in the restatement, with cor:conformalsign.

Then:
1. **The rank is 10, for every rank and every embedding** (the lemma, §8.2) [A; C: B1–B3].
2. **E is a bundle of symmetric 2-tensors** [L, A; C: 1a, 1c]: E = Sym²T* ⊗ |Λ⁴T*|^{2s} ⊗ o^ε or
   Sym²T ⊗ |Λ⁴T*|^{2s} ⊗ o^ε. Here s is real, o is the orientation line, and the metric section is |g|^s g or
   |g|^s g^{−1}.
3. **The form.** At every non-unimodular weight, (P) has a one-dimensional solution space [C: 3a, 3c, 3d; D1].
   - The solution is the image of G_{−1/2} under the reparametrisation Φ_s(h) = h + s tr(g^{−1}h) g (covariant), or
     Ψ_s(h) = −g^{−1}hg^{−1} + s tr(g^{−1}h) g^{−1} (contravariant).
   - In the bundle's own variables this image is again a DeWitt form G_{λ(s)}, with λ(s) = −1/4 − 1/(4(1 + 4s)²)
     (covariant) or −1/4 − 1/(4(1 − 4s)²) (contravariant). So λ(s) < −1/4, and the signature is (6,4).
   - At the unimodular weights (|g|^{−1/4} g and |g|^{1/4} g^{−1}), (P) has no nondegenerate solution. All 19
     solutions have rank at most 2 and vanish on the traceless 9-plane [C: 3b, C1]. These weights see only the
     conformal class: this is K1's Diff × Weyl case ("no solution"), not its TDiff case, where (P) is vacuous [R]. So
     (N1) and (N3) exclude them.
   - (P) differs from the volume Hessian, whose λ depends on the field variables (rem:volume; Test VH).
     - In the variables |g|^s g the Hessian is proportional to G_{−1/(2(1+4s))}, of the (7,3) class for |s| > 1/4.
     - (P) gives (6,4) in every non-unimodular variable, the inverse metric included, because it uses only the
       linearisation of the reparametrisation [C: D1; referee m11].
4. **So the compact type is Pati–Salam, and spacetime reflections act on the fibre as P-type left–right parity.**
   On every one of these bundles they have block determinants (+1, −1), and PT is trivial [C: 4a, E1; §3].
   - With the orientation twist, the metric section g ⊗ o needs an orientation, and a reflection maps it to its
     negative. ρ(P) = −Sym²(P) is still an isometry of the form, with (+1, −1).

In words: given (N1)–(N3), the identification of the internal space with the space of metrics follows. It is not an
extra premise beyond them, and neither are its DeWitt metric, its λ sign and its parity behaviour. λ keeps the record's
status, "characterised, not derived", since (N3) is thm:gauge's characterising condition taken as a premise.

### 8.2 The steps

- **The lemma: net one family needs N = 10** [A; proposed by the referee, checked here: C B1–B3].
  - If N is odd or divisible by 4, the (half-)spin module is self-conjugate, so its net chiral content is zero (§6.1).
  - If N = 2m with m odd, then on a compact subalgebra S⁻ is the conjugate of S⁺. On the hypercharge line exp(iyY),
    χ(S⁺) − χ(S⁻) = ∏_{j=1}^{m} 2i sin(y w_j/2), where the w_j are the hypercharges of a polarisation of the
    fibre ⊗ ℂ. This vanishes identically, or to order exactly m in y.
  - The family side is 2i Σ_F sin(yY). It vanishes to order exactly 5: tr_F Y = tr_F Y³ = 0 (anomaly freedom), but
    tr_F Y⁵ = 5/9.
  - Hence m = 5 and N = 10. At N = 10, on the embedding E1 of §6.1, both leading coefficients are ±y⁵/108 [C: B2].
  - The lemma uses only the hypercharge, so it holds for every embedding of the SM algebra and every rank. Its novelty
    is not checked; the ingredients are elementary.
- **Finite order [L].** Every natural bundle has finite order (Palais–Terng 1977; Epstein–Thurston 1979; KMS
  Theorem 22.1). Only finiteness is used.
- **Vector bundles and jet-group modules [L].** Natural vector bundles of order r on m-manifolds correspond bijectively
  to G^r_m-modules (KMS 14.8).
- **Irreducible means first order [L, A].**
  - KMS Corollary 13.15: an irreducible G^r_m-module that is completely reducible as a GL(m)-module is an irreducible
    GL(m)-module, and the kernel B₁ of G^r_m → GL(m) acts on it trivially. GL(m) has modules that are not completely
    reducible (KMS 34.1), so the hypothesis matters.
  - It can be dropped [A].
    - The Euler element E of gl(m) acts on the Lie algebra b₁ with negative degrees (KMS 13.5–13.6). So for X ∈ b₁,
      ρ(X) strictly lowers the real parts of ρ(E)'s generalised eigenvalues, and is nilpotent.
    - By Engel's theorem the vectors killed by b₁ form a nonzero subspace. It is invariant, since b₁ is an ideal, so
      irreducibility makes it all of V.
    - B₁ is connected (KMS 13.12), so it acts trivially, and V is an irreducible GL(m)-module.
    - This step is presumably known (Terng 1978, not read).
- **The GL(4) count [C: 1a, 1c; A1].**
  - Real irreducible GL(4,ℝ)-modules are of two kinds:
    - real type, V_λ ⊗ |det|^s ⊗ sgn^ε with s real, of dimension dim V_λ;
    - complex type, the realification of V_λ ⊗ |det|^{a+ib} with b ≠ 0, of dimension 2 dim V_λ.
  - Rank 10. By Weyl's formula the real-type modules are Sym²V and Sym²V* ⊗ det², with their twists. A complex-type
    module would need a 5-dimensional V_λ, and there is none.
  - *Correction (M1).*
    - The first draft said "GL(4,ℝ) is split, so every complex irreducible has a real form of the same dimension". It
      filtered only real-type modules, and concluded "rank below 50".
    - That is wrong. Complex density weights give complex-type modules. The realified adjoint
      sl(TX) ⊗ |Λ⁴T*X|^{a+ib}, of rank 30, carries nondegenerate O(1,3)-invariant forms ((18,12), (15,15), (12,18)),
      and its spinor is not self-conjugate [C: A1, A2].
    - The lemma excludes it, along with every other rank ≠ 10, so no rank bound is needed. With real density weights
      only, the first draft's bound was right.
- **Other base dimensions [C: 1b].**
  - Rank-10 irreducible natural bundles exist only for n ∈ {2, 3, 4, 5, 10}. Of real type they are Sym⁹, Sym³, Sym²,
    Λ² or Λ³, and vectors. Complex type adds the realified Sym⁴ ⊗ |det|^{a+ib} at n = 2 and V ⊗ |det|^{a+ib} at n = 5
    (referee m3).
  - So the de Sitter algebra so(1,4) = Λ²ℝ^{1,4} is the natural object of a five-dimensional space, not of the
    four-manifold.

### 8.3 Where the competitors fail

- **Reducible.**
  - As GL(4)-modules, so(1,4), so(2,3) and the Poincaré algebra are T ⊕ Λ²T, or one of its mixed versions (T or T*,
    Λ²T or Λ²T*). They are reducible, so (N1) excludes them.
  - The symmetric Majorana bilinears are not a natural bundle of the bare manifold at all. They need a spin structure,
    and their identification with T ⊕ Λ²T uses the metric (Fierz).
- **Not natural as algebras [C: 5a, 5b, F1].**
  - In all four realisations, the brackets [Λ², Λ²] → Λ² and [Λ², T] → T have no GL(4)-equivariant version, even
    with density twists. They need the metric. The sl(4) reason: 6 ⊗ 6 = 1 + 15 + 20′ contains no 6, and
    6 ⊗ 4 = 4̄ + 20 contains no 4.
  - [T, T] → Λ² is natural. Its normalisation against the other brackets is the de Sitter scale.
    - Its sign separates so(1,4) from so(2,3), and zero gives the Poincaré algebra.
    - The magnitude means something only once a length scale is fixed.
- **The Weyl tensors** need a conformal structure even to be defined.
  - More strongly [A]: no natural vector bundle of rank 10, irreducible or not, has Lorentz content (2,0) + (0,2).
  - Its composition factors are irreducible GL(4)-modules of dimension at most 10: 1, 4, 6 or 10 of real type, 2 or
    8 of complex type.
  - Their Lorentz contents are (0,0), (½,½), (1,0) + (0,1), (1,1) + (0,0), 2(0,0) and 2(½,½).

### 8.4 What this does and does not do

- **It moves the premise upstream.**
  - The record's premise "the internal space is the space of metrics" becomes (N1): the internal space is an
    irreducible natural bundle of the four-manifold.
  - With the family (N2) and full diffeomorphism invariance (N3), the rest follows, in every non-unimodular choice of
    variables: the space of metrics, its DeWitt metric, the λ sign and the parity behaviour.
- **It does not derive (N1).**
  - Irreducibility is a simplicity assumption. A reducible natural bundle (T ⊕ Λ²T, or Sym² plus trivial summands) is
    excluded by it, not by a theorem.
  - Why internal structure should be a natural bundle of spacetime at all is the programme's starting premise.
- **(N2) and (N3) are the record's.** (N2) is the observed family in the framework's reading, with the fermions as a
  half-spin module. (N3) is thm:gauge's condition, so λ stays characterised, not derived.
- **Scope.**
  - Every rank, by the lemma.
  - "Natural" in KMS's sense.
  - Any nondegenerate form built from the metric, with (N3) selecting one.
  - A strict reading of (N2), exactly one family and nothing else, is implied by the net reading.
- **It is kinematic.** No gauge field, vacuum or number follows. The separation of the gauge bundle (mt:separate) and
  the dynamics closure (blueprint §9) are unchanged.
- **Novelty [L].**
  - The finite-order and reduction theorems and Weyl's formula are textbook. The reduction without complete
    reducibility is presumably known.
  - The combination with the one-family criterion, and the net-chirality lemma, were not found in the record or in the
    literature checked for §6.3. No search was made for them specifically.
- **Beyond §8.** Under the net reading, the lemma also settles §6.1's open dimensions N = 14, 18, …, so the "N ≤ 13"
  of §7.1 and §7.3 can be dropped (dated notes at §6.1 and §7.1).

### 8.5 Proposed wording (not applied)

For the restatement, after rem:special (§7.3 (c)), the following, from the referee (S6):
> Among irreducible natural vector bundles of a four-manifold \cite{KMS}, those whose half-spin modules carry the net
> chiral content of one family, for some nondegenerate Lorentz-invariant form and some embedding of
> \(\su(3)\oplus\su(2)\oplus\mathfrak u(1)\) in a compact subalgebra, are exactly the bundles of symmetric two-tensors,
> \(\Sym^2T^*X\) or \(\Sym^2TX\), up to a density weight and the orientation character. On each, the condition of
> Theorem~\ref{thm:gauge}(a), imposed on its own gauge planes, has a nondegenerate solution only away from the
> unimodular weight, and there it fixes the form, up to a positive factor, to the image of \(G_{-1/2}\), of signature
> \((6,4)\).

It needs one bibliography entry: KMS, I. Kolář, P. W. Michor, J. Slovák, *Natural Operations in Differential
Geometry*, Springer, Berlin 1993.

### 8.6 Referee and dispositions (29 Oct)

*An independent referee covered:*
- *§8 with its script and literature file, the KMS items used, and the restatement;*
- *its own checks (scratchpad, outside the repo): it recomputed the GL(n) count, derived the density symbols
  symbolically, and checked the brackets, the rank-30 module and the lemma.*

*Report: `working/referee_naturality.txt`: 1 MUST-FIX, 6 SHOULD-FIX, 11 MINOR. The decisive items were re-checked
here (`working/naturality_postreferee.py`, 10/10). All items are accepted and applied in §§8.1–8.5.*

| items | finding | disposition |
|---|---|---|
| M1 | complex-type modules omitted; rank 30 (the realified sl(TX) twisted by a complex density) defeats "rank below 50"; the "split" sentence is false | lemma adopted (S2); rank bound removed; correction recorded in §8.2; checked A1, A2 |
| S1 | unimodular weight: no nondegenerate solution; K1's Diff × Weyl case, not TDiff | §8.1 item 3; checked C1 |
| S2 | (N2) imprecise; the net-chirality lemma makes the result rank-free | (N2) in the net reading; lemma in §8.2; checked B1–B3; dated notes at §6.1 and §7.1 |
| S3 | (N3) presupposes the metric section; the orientation twist | (N3) reworded; §8.1 item 4 |
| S4 | contravariant reparametrisation misstated | both maps and the closed forms λ(s) in §8.1 item 3; checked D1 |
| S5 | overclaims ("need not be chosen", "(N2) is data", λ's status) | reworded in §8.1 and §8.4 |
| S6 | the 8.5 sentence | replaced by the referee's text |
| m1–m11 | Engel wording; order bound unused; complex-type rank 10 at n = 2, 5; block determinants; notation; mixed realisations; Weyl tensors; the de Sitter scale; terminology; (N1)'s form; the volume-Hessian contrast | applied as `referee_naturality.txt` words them; block determinants checked E1, mixed realisations F1 |
