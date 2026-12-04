# A classicality principle for the vacuum bit: a screen (30 October 2026)

*Exploratory screen, not pre-registered, not refereed. Nothing here edits the record.*
- *The author's question: could a classicality principle, choosing the vacuum as the most classical state rather than
  the lowest-energy one, select D5 (a product, highest-weight state on C⁸ = C⁴ ⊗ C²) over its rivals?*
- *Tags: [R] record (file, line), [L] literature, [A] short algebra, [C] computed here (`working/`), [I] inference.
  Every statement concerns the constructions tested, never nature. Strict K2 throughout. No λ, window, contour or
  matter-window test is proposed.*
- *Abbreviations: NC = `../necessary_conditions_2026-10-28/NOTE.md`; TGT = `../vacuum_bit_loop_2026-10/TARGET.md`;
  DN = `../door_h22_sector_selection_2026-10/NOTE.md`; SPEC/BP = `../dynamics_blueprint_2026-10/SPEC.md`/`NOTE.md`;
  LR = `../dynamics_last_round_2026-10-27/NOTE.md`; BS = `../brainstorm_dynamics_2026-09-28/BRAINSTORM.md`;
  NAS = `../nonadditive_spectral_2026-10/NOTE.md`; SO10 = `../creative_round_so10_2026-10-29/NOTE.md`.*

## 0. Short answer

- **No candidate survives as a selector.** Grades: (1) coherent-state / minimal-uncertainty **CLOSED** [C + A];
  (2) geometric quantisation / classical limits **CLOSED** [A + I]; (3) decoherence / einselection with the gauge
  fields as environment **CLOSED-BY-RECORD** (BS l.439, DN l.408–410), sharpened here [A]; (4) factorisation /
  low-entanglement **CLOSED** (it is candidate 1's functional) [A]; (5a) "maximise the moment map" (the Kirwan top
  stratum) **MODEL-BUILDING**; (5b) minimal-orbit / maximal-stabiliser **CLOSED-BY-RECORD** (LR l.161–162, l.185).
- **The one useful fact** [C]. "Most classical" has two standard meanings, and on the strict-K2 carrier
  Sym²(C⁸) = (10,1,3) ⊕ (6,1,1) they disagree:
  - *maximal moment-map norm* |μ_G|²/‖H‖⁴ (the top of the Kirwan–Ness stratification) is maximised exactly at D5,
    for every positive su(4):su(2) weight tested, globally over unit Sym²(C⁸), cone included;
  - *minimal invariant uncertainty* (Perelomov's criterion, Δ = ⟨C₂⟩ − |μ|²) is **not** minimised at D5: the
    highest-weight state of the colour sextet (6,1,1) has Δ = 2 against D5's 4 (equal weights), i.e. it selects the
    V₊ sextet, the anti-D5 side.
- **Why the surviving meaning is not a principle** [A + R]. Maximal |μ|² is exactly the reverse of Kempf–Ness (NC l.53,
  N5). As a *non-energetic* selector it fails N6 (NC l.54): it must choose among local minima, and D5 is a local
  minimum only if η_eff > 0, which is the bit itself (circular). As an *energetic* term, −c|μ_G|² is attractive
  adjoint-channel exchange, the record's "ferromagnetic" shape (NC l.27–31, l.57–60), which is declared (TJ; TGT l.91–92)
  and loses on depth (VLU). That is H13 with a declared sign: MODEL-BUILDING, input count unchanged (R5). *2 Nov:
  with LR parity a (1,1,3) alone makes the potential unbounded along the light doublet; only on the cone without its
  parity partner does D5 win (OA gap sweep Part 2). The grade stands.*
- **The split is not put in by hand, but it is not supplied by classicality either** [I]. Every candidate breaks U(8)
  only because it is built from the gauge group G_PS's generators, not U(8)'s; with respect to U(8) every nonzero
  vector of C⁸ is highest weight, so classicality w.r.t. U(8) is blind (orbit-blindness lemma, LR l.153–160). Using
  G_PS is legitimate (it is the construction's group), but then the same input gives the energetic route, which the
  record has already scored.
- **Cheap test worth proposing: none.** The one computation that could have been decisive (does any classicality
  measure pick D5 globally on the carrier?) is done here (§2), and its answer reduces to a record question.

## 1. Setting and the record

- **D5 vs E** [R: `../rankone_orientation_2026-10/NOTE.md` l.4]. On the linear arena H ∈ Sym²(C⁸), the rank-one
  orbit splits into D5 = vvᵀ with v = a ⊗ b a product, and the maximally entangled point E; the bit is sign(η_eff)
  (TGT l.68–72; NAS l.29–36). The accidental U(8) of Sym²(C⁸) must be broken: the source "must … see the colour ⊗
  weak split" (TGT l.82).
- **Record obstructions used here.**
  - N3: the bit is set by a coupling, not a frame (NC l.51); LR's orbit-blindness lemma (LR l.153–166).
  - N5: D-terms / moment maps prefer the polystable (entangled) orbit, Kempf–Ness (NC l.53).
  - N6: history (any non-energetic selector) cannot rescue a saddle (NC l.54).
  - NAS Fact 1: any functional of spec(D_F) is U(8)-invariant (NAS l.21–24).
  - H22†'s standard (S-i)–(S-v) (TGT l.97–107); SPEC R1–R6 (SPEC l.371–400).
- **Grep of the record** for "entangl", "classical", "coherent", "decoher", "pointer", "Segre", "highest weight":
  - decoherence/einselection: BS l.439 ("favours coherent (pure) states but cannot stabilise a saddle"); DN l.408–410,
    (f6) CLOSED; BP l.785 [R];
  - highest-weight orbit: NC l.26 (the SM vacuum is "a product, highest-weight state"); heterotic gate l.216, l.260
    (Kostant quadrics cut out D5's cone) [R];
  - Segre: only `../fst_result.md` l.53 (Majorana line on the Segre orbit, a count) [R];
  - entanglement-gravity (Jacobson-type): LR l.183, OPEN-GENERIC, unrelated to the bit [R];
  - **no** record entry screens coherent-state, geometric-quantisation, tensor-network or "most classical vacuum"
    principles as such. Candidates 1, 2, 4 and 5a are new here; 3 and 5b are in the record.

## 2. The computation [C]

`working/kirwan_check.py` (output `kirwan_check_output.txt`) and `working/minvar_check.py` (output
`minvar_check_output.txt`). G = SU(4) × SU(2) acts on H ∈ Sym²(C⁸) by H ↦ XH + HXᵀ, generators normalised
tr TₐT_b = ½δ, weights w₄, w₂ on the two factors.

| state | |μ|² (1,1) | Δ (1,1) | |μ|² (1,0.2) | Δ (1,0.2) | |μ|² (1,5) | Δ (1,5) |
|---|---|---|---|---|---|---|
| D5 = vvᵀ, v = e₁⊗f₁ | **2.5** | 4.0 | **1.7** | 3.2 | **6.5** | 8.0 |
| E = vvᵀ, v maximally entangled | 0.5 | 5.0 | 0.5 | 3.8 | 0.5 | 11.0 |
| S6 = hw of (6,1,1) | 0.5 | **2.0** | 0.5 | **2.0** | 0.5 | **2.0** |
| global max |μ|² over unit Sym²(C⁸) | 2.5000 | | 1.7000 | | 6.5000 | |

- Max |μ|² equals D5's value to 4 d.p. in every case (12 BFGS restarts each), and along the rank-one Schmidt-angle
  scan it falls monotonically from D5 (θ = 0) to E (θ = π/4) [C]. Global min |μ|² ≈ 10⁻⁸: polystable points exist [C].
- Δ = ⟨C₂⟩ − |μ|² [A]. With weights (w₄, w₂): on (10,1,3), C₂ = (9/2)w₄ + 2w₂; on (6,1,1), C₂ = (5/2)w₄. The lower Casimir of the sextet
  outweighs D5's larger |μ|², so minimal uncertainty prefers S6, for every weight tested [C]. The global minimiser of Δ
  is recorded in `minvar_check_output.txt` (see §6 for status).
- **Reading** [A + L]. |μ|²/‖H‖⁴ is the Kirwan–Ness function; on P(V) its maximum lies on the closed G^C-orbit of a
  highest weight of the irreducible summand with the largest ⟨λ, λ⟩, its minimum on the polystable set [L: Ness 1984;
  Kirwan 1984]. D5 is the highest weight of (10,1,3) and that summand wins here, so the result is group theory, not
  dynamics.

## 3. The candidates

### 3.1 Coherent states, minimal uncertainty (Perelomov) — **CLOSED** [C + A]

- **U(8) or split?** Perelomov coherent states are defined for a group. For U(8) on C⁸, every nonzero vector is a
  highest-weight vector, and on Sym²(C⁸) every rank-one vvᵀ is; D5 and E are in one coherent-state orbit [A]. So the
  principle is blind unless the group is G_PS. With G_PS it is not circular (the gauge group is the construction's),
  but the choice of group is the whole content [I].
- **Selects D5?** On C⁸ alone (fundamental), the G_PS-coherent states are the Segre variety P³ × P¹, and D5's form
  follows up to a gauge rotation (G_PS acts transitively on the Segre) [A]. On the actual strict-K2 carrier
  Sym²(C⁸), which is reducible, minimal uncertainty selects the (6,1,1) highest weight, not D5 (§2) [C]. Perelomov's
  criterion is defined irrep by irrep; on a reducible carrier it compares Casimirs, and the sextet wins. Restricting
  to (10,1,3) by hand would be declaring the bit.
- **H22† / SPEC.** Fails (S-i) (wrong winner); not an energy, so N6 applies (§3.5a). R5: no input removed.

### 3.2 Geometric quantisation, classical limits — **CLOSED** [A + I]

- Geometric quantisation turns a coadjoint orbit (phase space) into an irrep; the highest-weight orbit is the
  classical phase space *of* that irrep (Kirillov–Kostant–Souriau; Berezin) [L]. It describes, it does not select:
  every point of the phase space is "classical" [A].
- A classical limit needs a family Sym^k with k → ∞, where coherent states become sharp [L: Berezin 1975; Lieb 1973].
  The carrier is fixed at k = 2 (strict K2 content); there is no k to send to infinity [I].
- The vev H is already a classical field value. D5 and E are both classical field configurations; "entanglement" of
  v ∈ C⁴ ⊗ C² is its Schmidt rank, a group-theory label, not quantum entanglement of a state [I]. A classical-limit
  principle therefore has nothing to choose between.
- H22†: no output (fails S-i). R5: unchanged.

### 3.3 Decoherence, einselection, gauge fields as environment — **CLOSED-BY-RECORD** (BS l.439; DN l.408–410) [R]

- Record: decoherence "favours coherent (pure) states but cannot stabilise a saddle" (BS l.439); it explains why a
  sector is definite, not which (DN l.410).
- Sharpened here [A].
  - The gauge fields couple through the current jₐ = H†TₐH. In a field coherent state around the vev, the
    current's noise is ⟨H|ΣₐTₐ²|H⟩ = Σ_irreps C₂ · ‖H_irrep‖²: shot noise sees only the Casimir weights, the same
    group theory as Peskin–Preskill gauge alignment, which the record scores with the wrong sign (DIAGNOSIS l.117; TGT
    l.88) [R + A].
  - Einselection (Zurek's predictability sieve) picks *pointer bases* for fluctuations within a branch; branches
    labelled by different classical vevs are already decohered. The choice of vev among degenerate or competing
    minima is not an einselection output [I; L: Zurek 2003, Rev. Mod. Phys. 75, 715].
- Breaks U(8) only through G_PS's Casimirs (not circular); wrong sign; N6 applies.

### 3.4 Factorisation, tensor-network, low-entanglement principles — **CLOSED** [A]

- For v ∈ C⁴ ⊗ C² with reduced state ρ_w = tr_colour vv†, the su(2) moment-map norm is
  |μ_su2|² ∝ tr ρ_w² − ½ and the su(4) one is ∝ tr ρ_c² − ¼; tr ρ_c² = tr ρ_w² (Schmidt) [A]. So every purity,
  Schmidt-rank or Rényi-entropy measure on rank one is a monotone of |μ|²: the same functional as 3.1/5a, with D5 the
  maximum (§2 θ-scan) [C].
- **Factorisation**: product w.r.t. which split? Only G_PS's (4,2) gives one; U(8) does not, so the split comes from
  the gauge group, not from the principle [A].
- Off rank one (the cone, (6,1,1) admixtures) "entanglement" of H ∈ Sym²(C⁸) is not defined without a further
  choice; the natural extension is |μ|² (§2), which is 5a [I].
- Tensor networks / area laws concern spatial entanglement of a many-body state, not the internal index of a vev [I].
  No output for the bit.

### 3.5 Other ideas

**(5a) Maximise the moment map, "the vacuum sits at the top of the Kirwan stratification" — MODEL-BUILDING** [C + A + R]
- It is the one classicality functional that picks D5, globally, cone included, for every positive weight (§2),
  and D5's exact form follows (G_PS orbit of the (10,1,3) highest weight) [C + A].
- It is the mirror image of N5's Kempf–Ness obstruction [A]: a D-term V = +g²|μ|² prefers polystable points; a
  principle preferring max |μ| is a D-term with the wrong sign.
- **As a selector (non-energetic)**: under H22† (S-ii) it passes (not an energy) and (S-iii) it uses no SM datum,
  but N6 (NC l.54; DN (c)) applies: a non-energetic selector picks among local minima. Whether D5 is a local minimum
  of the actual potential is sign(η_eff) (TGT l.68–72) — the bit itself. Circular [I].
- **As an energy**: −c|μ_G|² with c > 0 is attractive adjoint-channel exchange. The record has it: a heavy (1,1,3)
  gives ΔV = −c_T(q − t²/2), c_T ≥ 0 sign-free but declared (NC l.57–60; TGT l.91–92); the (15,1,1) alone does not
  (NC l.59); it loses on depth to the tuned top doublet (NC l.29–31; VLU); *2 Nov: see the note on the energetic term
  above*. R5: one declared field (or one declared
  principle) for one bit, net zero. R2 not triggered (not fermion-induced). Strict K2 respected (no supercharges).
- Hence MODEL-BUILDING, not OPEN: the only content is a sign the record already knows how to declare.

**(5b) Minimal orbit / maximal stabiliser / Haar-volume weighting — CLOSED-BY-RECORD** [R]
- "Most classical = smallest orbit" in P(V) under G^C is the closed (highest-weight) orbit, i.e. 5a again [A]. Under
  compact G or G-invariant measures it is Michel's maximal-stabiliser question, which anti-selects D5 (LR l.161–162,
  l.185; missing_ingredients ADDENDUM_2026-09-23b) [R].

**(5c) Minimum Fisher information / maximum predictability of the vev — CLOSED** [I]
- The quantum Fisher information of a pure state for G-rotations is 4Δ (§2 variance) [L: Braunstein–Caves 1994].
  Minimal Fisher information = minimal uncertainty = 3.1, which picks S6 [C].

## 4. Checklist per candidate

| # | breaks U(8) without the split by hand? | H22† (S-i)–(S-v) / SPEC (R5) | selects D5 over all rivals? | lowers inputs? | grade |
|---|---|---|---|---|---|
| 1 coherent / min Δ | only via G_PS generators (legitimate); blind w.r.t. U(8) | fails S-i (S6 wins); R5 no | no: S6 on Sym²(C⁸); Segre only on C⁸ | no | CLOSED |
| 2 geometric quantisation | n/a: describes orbits, no selection | fails S-i | no output | no | CLOSED |
| 3 decoherence / pointer | via G_PS Casimirs; wrong sign | fails S-i; N6 | no | no | CLOSED-BY-RECORD |
| 4 factorisation / low entanglement | split from G_PS only | = 1/5a on rank one | rank one: yes (= 5a); cone: undefined | no | CLOSED |
| 5a max |μ_G|² | via G_PS (legitimate) | S-ii, S-iii pass; N6 → circular as selector; as energy = declared adjoint exchange | yes, globally (§2) | no (net zero) | MODEL-BUILDING |
| 5b min orbit / max stabiliser | — | — | anti-selects D5 | no | CLOSED-BY-RECORD |
| 5c min Fisher information | = 1 | = 1 | no | no | CLOSED |

- Product w.r.t. which factorisation: in every case only the (4,2) of G_PS supplies one; the principle supplies none
  [A]. That is not circular, but it shows the selecting information sits in G_PS's group theory, which the record's
  energetic routes already use.

## 5. What this adds to the record [I]

- The record's N5 says moment maps prefer the entangled orbit. This screen adds the converse: the *only* standard
  classicality notion that prefers D5 on the strict-K2 carrier is "maximal moment map", and it is an energy with the
  ferromagnetic sign or a selector that presupposes the bit (N6). The other standard notion (minimal uncertainty)
  prefers the colour-sextet highest weight, the anti-D5 side.
- "Classicality" therefore does not escape the energetic framing: it maps onto the record's two existing columns
  (Kempf–Ness reversed = declared adjoint exchange; minimal uncertainty = Casimir weighting, Peskin–Preskill side).
- No cheap test is proposed. Every candidate's decisive question is either answered by §2 or is the record's open
  H13 question (a rigid source of the ferromagnetic sign), which classicality does not supply.

## 6. Files and status

- `working/kirwan_check.py`, `working/kirwan_check_output.txt`: |μ|² and Δ for D5, E, S6; global max/min of |μ|²;
  rank-one Schmidt scan; three weight choices.
- `working/minvar_check.py`, `working/minvar_check_output.txt`: global minimum of Δ over unit Sym²(C⁸). Result [C]:
  the global minimum is Δ = 2.0000 for all three weightings, at a rank-4 state lying entirely in (6,1,1) (weight
  1.000), i.e. the S6 orbit. Minimal uncertainty selects the sextet highest weight, never D5.
- Not refereed. Nothing committed.
