# What could hold the separate gauge bundle, or carry it intrinsically: a survey (14 October 2026)

*Written at the author's request of 14 Oct 2026: "we should do a deep survey for what mechanisms might hold the
seperate gauge bundle (or have it intrinsically like the spectral action)".*

*Exploratory, not pre-registered. Three read-only survey agents worked from a shared brief (`working/BRIEF.txt`).
Their starting point was the 13 Oct survey of 28 gauge-bundle routes
(`../dynamics_options_2026-10-13/working/C_gauge_bundle.txt`), so they covered only classes that survey did not.
This note is my synthesis and check of their reports. Labels: [R] record, [L] literature, [I] inference,
[C] computed.*

- `working/A_intrinsic.txt`: frameworks that carry a gauge bundle intrinsically with a non-spectral action (script
  `A_gg_signatures.py`).
- `working/B_holding.txt`: principles that hold an external bundle (script `B_checks.py`).
- `working/C_uv_k2prime.txt`: UV completions under K2′, and the K2′ algebra (scripts `C_k2prime_algebra.py`,
  `C_frvg_model2_k2prime.py`).

On 14 Oct I re-ran all four scripts with the Codex 3.12 interpreter. Each reproduces its saved output; the FRVG
output differs only by one blank line.

## 0. Short answer

1. **Nothing found singles out the bundle.** None of the 30-odd mechanisms surveyed selects or forces any of the
   bundle-specific levers: the Pati–Salam type, LR parity, λ = −½, the (6,4) signature, the spin–Pati–Salam
   gluing, or one 16 per family beyond Pati–Salam representation theory.
   - The strongest true statements are generic. Quantum-gravity and emergence arguments call for *some* gauged
     B−L-type element equal to (−1)^F, not for Pati–Salam.
2. **Nothing found carries the bundle intrinsically with working dynamics.**
   - Every intrinsic framework either is already closed in the record, or keeps the spectral action for its dynamics.
   - Generalised geometry is new to the record, and it closes.
   - The one framework whose gauge group really is the output of a non-spectral action is causal fermion systems. It
     is left UNCLEAR with a low prior, because every worked example breaks SU(4) and LR parity at the Planck scale.
   - *16 Oct:* the planned reading closes it: CLOSED-NEW (`../door0_cfs_2026-10-16/NOTE.md`, refereed). Every worked vacuum with
     observed chirality carries a gauge-neutral ν_R, which strict K2 forbids. Without that asymmetry, CFS's own
     (declared) selection rule returns exactly the Pati–Salam group with a vector U(1), left–right symmetric with
     g_R = g_L, which data exclude. Nothing in it is specific to the bundle (S4).
3. **K2′ readmits nothing useful.**
   - The 13 Oct algebra is correct (verified by script). But as a constraint on content, K2′ in supersymmetry is
     exactly Martin's 1992 gauged matter parity, which generic SUSY GUTs satisfy (screen S4).
   - The super-no-scale heterotic Pati–Salam lead (13 Oct item C2) is closed by computation.
   - Type 0′ is closed as a numbers layer: the literature has no 4D Minkowski or de Sitter dilaton stabilisation.
   - **Strict K2 is the only version with content specific to the bundle.** It should be adopted as the programme's
     statement.
4. **Prior art.** The record's G2 ("triplet content forced") is in Martin, hep-ph/9207218 (read in full): every order
   parameter must have even SU(4) quadrality. The write-up must cite it. The programme's own contributions are only:
   - the *origin* of the gluing (the Cl(7,7) fibre fermions);
   - the strict all-states version (no superpartner, gravitino or gauge-neutral fermion at any mass).

Overall: the survey strengthens the 13 Oct conclusion. The separated reading, with an elementary, declared
Pati–Salam connection, is the programme's answer. No framework surveyed turns the bundle's kinematics into dynamics.

## 1. Intrinsic frameworks (survey A)

| mechanism | verdict | reason |
|---|---|---|
| A1 Causal fermion systems (Finster) | CLOSED-NEW (16 Oct; was UNCLEAR, leaning CLOSED) | Its gauge group comes from the causal action Σ\|λ\|² − (1/2n)(Σ\|λ\|)², which is not a single trace. Per generation it has a 16 in C³² with a (16,16) form. But the vacuum kernel is input, so D5 moves there. Every worked example uses a lepton-specific chiral regularisation at the Planck scale that breaks SU(4) and LR parity, and per the 2024 introduction (2411.06450, read in full) gravity needs it. *16 Oct (`../door0_cfs_2026-10-16/NOTE.md`):* without the neutrino asymmetry, CFS's own selection rule returns exactly Pati–Salam with a vector U(1), and the gravity claim is contested by two 2026 preprints |
| A2 Generalised geometry / DFT / heterotic Courant algebroids | CLOSED-NEW | See the note on the majorant coset below. Pati–Salam would be composite and SU(4) the R-symmetry; there are 10 abelian vectors, healthy only through the majorant; any gauging has dimension ≤ 10 < 21. The heterotic gauge group is input data |
| A3 Tautological / Berry / Wilczek–Zee | CLOSED-BY-RECORD | Narasimhan–Ramanan makes any connection a pull-back. The map is either built from the metric (naturality theorem), an aether field (time-direction note), or a composite field (Trap 2) |
| A4 BF / Cartan / MacDowell–Mansouri / Smolin | CLOSED-BY-RECORD | The BF form only makes the coset vectors non-propagating (missing_ingredients P3 C1). Hosting Lorentz × PS needs the groups of rows 5, 13, 14 |
| A5a Globally non-trivial almost-commutative manifolds | OPEN-GENERIC (kinematic) | An NCG home for the spin-G_F gluing on non-spin X. The topology is a choice and the dynamics is still the spectral action |
| A5b–f Connes–Lott, Pfaffian, random NCG, Lorentzian NCG, quanta of geometry | CLOSED-BY-RECORD | `A_spectral_action.txt` T7, T8, L8, L9, T34 |
| A6 Twistor (Woit) | CLOSED-BY-RECORD | The self-dual split needs complexification (so(4) soldering theorem) |
| A7 Octonion / Jordan, fuzzy extra dimensions, Atiyah algebroid | CLOSED-BY-RECORD / OPEN-GENERIC | Kinematic only. The one octonion dynamics claim (2403.00360) runs through A1 |

**A correction to A2's wording [I, mine].** Survey A calls SO(6,4)/(SO(6)×SO(4)) "the fibre coset". The fibre
GL(4)/O(1,3) has dimension 10; the coset has dimension 24. The coset is the space of **majorants** of the (6,4)
DeWitt form on a tangent space of the fibre, i.e. the record's observer majorant. The correct statement is:

- the space of majorants of the DeWitt form is the scalar manifold of 4D N=4 supergravity with four vector
  multiplets.

That is the side result worth recording: the observer majorant has a known physical home, and there Pati–Salam is a
composite local symmetry, not a gauge field. The vector-count bound (gaugings of dimension ≤ 10) is from memory;
it needs about two hours against Schön–Weidner §2 before it is cited.

[C] `A_gg_signatures.py`: the DeWitt signature is (7,3) at λ = 0 and (6,4) at λ = −½, and the O(4,4) coset metric
on (g, B) has signature (10,6).

## 2. Mechanisms that hold an external bundle (survey B)

| mechanism | verdict | reason |
|---|---|---|
| B1 Swampland / cobordism (McNamara–Vafa 1909.10355, read in full) | CLOSED-NEW as a selector; OPEN-GENERIC as "why gauge B−L" | Ω₁^Spin = Z₂ must be killed. Pin⁺ topology, codimension-2 defects and a spin^c-type gauge element all do it. G_F uses the third way above m_R and its own Z₂ strings (cor:spinps-strings) below |
| B2 Bordism / Z16 for G_F | CLOSED-BY-RECORD (topology note §6.4; Wan–Wang q=2) | [C] Strengthened: G_F contains a Spin-Z4 structure. The Z16 anomaly is 16·N_gen ≡ 0, so N_gen stays free |
| B3 Symmetric mass generation | OPEN-GENERIC | G_F does not obstruct gapping a mirror 16bar; the channel is the menu's own 10 |
| B4 Emergence (Levin–Wen; edge modes; tensor networks) | OPEN-GENERIC | A bosonic UV forces emergent fermions to couple to a gauge field: a second "why" for the gluing, independent of swampland arguments, giving only a weak K2′ |
| B5 Holography | CLOSED-BY-RECORD (HLSL (c)) | Adds only a dictionary entry: bulk G_F ↔ boundary global symmetry containing (−1)^F *13 Nov (`../upstream_frameworks_check_2026-11-13/NOTE.md` §3 c): holographic composite-Higgs models do compute a vacuum alignment, from declared bulk embeddings, masses and boundary terms; the grade is OPEN-GENERIC at best (OA l.85).* |
| B6 2-groups / non-invertible | CLOSED-NEW | The gluing is an ordinary central quotient, not a 2-group (that needs an abelian factor; PS is semisimple above m_R). Córdova–Koren 2212.13193 (full text grepped): PS is one of four allowed unification patterns, and their inequality is met automatically, so it gives no number |
| B7.1 Gauged LR / D-parity | UNCLEAR, leaning OPEN-GENERIC | m_R = 4.52e13 GeV needs exact P. Quantum gravity forbids exact global symmetries (Harlow–Numasawa 2311.09978, abstract), so P must be gauged. Gauged CRT acts as C₄, so D = C₄∘LR is gauged too, matching the soldering route's forced PS × D. A generic exact-P LR model gets the same |
| B7.2 Weak gravity / Festina Lente | OPEN-GENERIC | Uniform in the gauge group |

**Results B computed [C], all checked by me against the reports.**
- **Abelian extensions.** Among a(B−L)+bY, the element works iff a ≠ 0, and pure hypercharge never works. This
  confirms and sharpens the record's "U(1)_{B−L} alone would do" (C_gauge_bundle §4 item 1).
- **Spin-Z4 inside G_F.** z = (i·1₄, 1, −1) ∈ SU(4)×SU(2)×SU(2) acts as i on the whole 16. On (4,2,1) it gives i;
  on (4̄,1,2) it gives (−i)(−1) = i. And z² = c. So G_F contains García-Etxebarria–Montero's Spin-Z4 structure.
- **Pin types.** Inside G_F the pin⁺/pin⁻ distinction collapses: a real J ∈ SU(4) with J² = c turns a reflection r
  into rJ with (rJ)² = r²·c.

## 3. UV completions under K2′ (survey C)

**The K2′ algebra (`C_k2prime_algebra.py`): correct, with three qualifications.**
- **P_M = c holds exactly on every PS-charged state.** 3(B−L) ≡ quadrality mod 2, checked on every weight of the
  menu irreps. On PS singlets it holds only by convention.
- **R_p = (−1)^F·P_M holds for the gravitino and gauginos.** It is the definition of R_p.
- **The Z₄ extension does not split.** With a Z₂ h the group is the product form, which confirms the record's
  29 Sep statement.

The qualifications:
1. **The precise statement.** K2′ in supersymmetry holds iff R_p lies in a gauged R-symmetry (or a KK/winding U(1))
   outside Pati–Salam.
2. **Lee et al. 1009.0905 (read in full).** Their Z₄^R does this only if every chiral superfield has (−1)^R = c. It
   needs Green–Schwarz, and its only example is MSSM-like, not Pati–Salam. ⟨W⟩ breaks it to a Z₂ acting as (−1, c),
   so below roughly 10¹³ GeV the global form is the product form.
3. **Content.** As a constraint on content, K2′ with h = R_p is Martin's gauged matter parity. It fails S4.

| item | verdict | reason |
|---|---|---|
| Super-no-scale heterotic PS (Florakis–Rizos–Violaris-Gountonis 2110.06752, Model 2) | CLOSED-NEW [C] | `C_frvg_model2_k2prime.py`: a GF(2) certificate shows no central element of the hidden group (with or without the SU(2)_L×SU(2)_R centres) satisfies K2′. The heavy Higgs (4,1,2) has the same central character mod 2 as the (4̄,1,2) family fermion. Separately [I], the massive gravitino is neutral. This closes 13 Oct lead C2 |
| Asymmetric-orbifold and S-model heterotic PS (Detraux–Faraggi–Percival 2026; FMP) | CLOSED-BY-RECORD | The PS breaker is a level-1 would-be superpartner (4̄,1,2) (K2 note §5) |
| Abel–Dienes–Mavroudi PS; Banks–Zaks vacua | CLOSED-NEW | The breaker is a would-be squark, and the vacuum is metastable AdS |
| Higher-level (k ≥ 4) non-SUSY heterotic PS | OPEN but EMPTY (record row 27) | Never built. *16 Oct result, propagated 20 Oct* (`../heterotic_level4_count_2026-10/NOTE.md` §0, §7): under strict K2, FEASIBLE, narrowly (a level-matching theorem excludes level 4; OPEN only through diagonal breaking at odd total levels; EMPTY). Under K2′, recorded there only as secondary information, a hidden h lifts the parity condition: equal level 4 reaches h(10,1,3) ≥ 23/24 and (4; 8, 8) 7/8, numbers that do not reopen the route for the specification |
| Type 0′ dilaton | CLOSED-NEW (literature) | No 4D Minkowski/dS stabilisation is known. A Maldacena–Núñez-type no-go applies (Basile–Lanza 2007.13757, seen through a 2026 review). Banks–Zaks needs a small one-loop term, but type 0′ has a disc-level, sign-definite tadpole. Do not start D2: the Dudas–Mourad rebuild fixes the closed tachyon, not the dilaton |
| M-theory on G₂; F-theory PS | CLOSED-NEW | They have a gravitino, and the E₈ branching gives no 126, so J2 fails (from general results; no PS model read in full) |
| Warped gauge–Higgs SO(11) (1504.03817) | CLOSED-NEW | A brane 16 scalar (a c = −1 boson) and bulk 11 fermions violate K2, and PS breaks on the Planck brane |
| SUSY with gauged Z₄^R or Scherk–Schwarz R-parity | OPEN-GENERIC in field theory; CLOSED-NEW in strings | No (10,1,3) in strings. On S¹/(Z₂×Z₂′) the twist leaves only KK parity, which is the vacuous Z₂ case |

## 4. What this changes in the record

These are write-up items, not tests. None is applied yet. *Status 15 Oct: item 1 is recorded provisionally in `../dynamics_blueprint_2026-10/SPEC.md`, the author having left the choice open (15 Oct); items 2 and 3 are applied (the restatement and the K2 screen note cite Martin; the 13 Oct leads are closed in the options note's addendum); item 4 is not applied.*

1. **Adopt strict K2** as the programme's statement of the global form. Record K2′ as "gauged matter parity,
   generic (Martin 1992)". This settles the 13 Oct pivotal question: K2′ is admissible but carries no content
   specific to the bundle.
2. **Cite Martin, hep-ph/9207218 for G2** (K2 screen note §8; restatement cor:spinps-strings and the triplet-content
   remark). Cite García-Etxebarria–Montero §4.3.1 for the Spin-Z4 structure.
3. **Close the 13 Oct leads** C2 (super-no-scale heterotic), D1 and D2 (type 0′ as a numbers layer).
4. **Optional remarks for the papers:**
   - the majorant coset is the N=4 supergravity scalar manifold (after the two-hour check of the vector-count bound);
   - the Levin–Wen "why" for the gluing;
   - gauged B−L is necessary and sufficient among abelian extensions;
   - the spin-G_F almost-commutative lemma (A5a).

## 5. What is left open, all with low priors

| item | cheapest decisive check | prior |
|---|---|---|
| A1 causal fermion systems | Read Finster 1605.04742 Chs. 4–5 (2–3 days). For a vacuum with four identical blocks (leptons as the fourth colour), LR-symmetric regularisation and ν_R, ask whether (a) it satisfies the Euler–Lagrange equations, (b) it gives chiral SU(4)×SU(2)×SU(2), (c) it still yields the Einstein equations. If gravity or chirality needs the lepton asymmetry, it closes. **Done 16 Oct: CLOSED-NEW** (`../door0_cfs_2026-10-16/NOTE.md`) | low |
| B7.1 gauged D-parity | Find the Pin type of the fibre parity on the 16 from the record's Cl(7,7) real structure (hours). Then compute or look up Ω₅ of Pin⁺ ×_{Z₂} (G_PS ⋊ Z₂) on one 16 (1–2 days). Only an anomaly that fires at N_gen = 1 would be the first bundle-specific constraint | low |
| Higher-level heterotic PS (k ≥ 4) | Feasibility count, 2–3 days: with SU(4)₄ ⊂ SO(15)₁ and SU(2)₄ ⊂ SU(3)₁, does the central-charge budget (c = 23/2 for the PS factors) and the twisted-sector weights leave room for a hidden h, three chiral 16s and a massless (10,1,3) with h = +1? If not, the class closes, and with it every known string route. **Done 16 Oct (propagated 20 Oct): FEASIBLE, narrowly** (`../heterotic_level4_count_2026-10/NOTE.md` §0, §8 item 2; run under strict K2, so with no hidden h): even k₄ is excluded by a level-matching theorem, so level 4 is dead, and SU(4)₄ ⊂ SO(15)₁ is realised by no orbifold and no Higgsing; OPEN only through diagonal breaking at odd total levels, a thin window on weights; EMPTY (nothing built) | about 10% |

My recommendation:
- Do item 1 of §4 and the citation fixes now.
- Treat §5 as optional. None of the three would change the answer unless it succeeds, and each success would still
  supply structure, not numbers.
- The higher-level heterotic count is the only one that could reopen the UV route.
  - *16 Oct result, propagated 20 Oct* (`../heterotic_level4_count_2026-10/NOTE.md` §0, §8 item 2): the count left
    the route open only on weights and central charge, through diagonal breaking at odd total levels (FEASIBLE,
    narrowly); nothing is built, so strict K2 with J2 and a stable vacuum still leaves no known string class.

## 6. Not verified

- **A:** causal fermion systems read only through the 2024 introduction (1605.04742 at abstract level). *Superseded
  16 Oct:* the door-0 note read 1605.04742 (Chs. 3–5), 1502.03587, 2403.00360 and four 2026 preprints. The N=4
  facts, Freidel–Starodubtsev, Wise, Narasimhan–Ramanan, Boeijink–van Suijlekom and Cacic are from memory.
- **B:** Harlow–Numasawa, Levin–Wen, Brennan and Córdova–Dumitrescu–Intriligator at abstract level. The Discrete-Z₄
  failure on CP² is from memory.
- **C:** the FRVG table was transcribed by hand from pdftotext, and only Model 2 was tested. One sign in Table 8 is
  unreadable; the obstruction does not depend on it. The G₂/F-theory screens rest on general results. No
  Dai–Freed or Green–Schwarz computation was done for (Spin × G_PS × Z₄^R)/Z₂.
- **Mine:** I checked the Spin-Z4 element and the A2 dimension correction by hand, and re-ran the scripts. I did not
  re-read the literature.
