# A state-selection rule for the vacuum bit: scoping (3 November 2026)

*Draft scoping note. Not pre-registered, not refereed. Nothing in the record is edited, and nothing is committed.*
- *The author's question: the record's clearest pointer is that the missing piece is a rule for choosing a state, not a
  new action. How could such a rule be identified and formalised, and screened against SPEC and N1–N8?*
- *Aliases (paths from this folder): AS = `../anti_selection_audit_2026-10-31/` (REPORT.txt; DISPOSITIONS.txt takes
  precedence); CL = `../classicality_screen_2026-10-30/NOTE.md`; NC = `../necessary_conditions_2026-10-28/NOTE.md`;
  SPEC/BP = `../dynamics_blueprint_2026-10/SPEC.md` / `NOTE.md`; VBL = `../vacuum_bit_loop_2026-10/`;
  LR = `../dynamics_last_round_2026-10-27/NOTE.md`.*
- *Tags: [R] record, [A] short argument made here (unrefereed), [L] literature, [I] inference. Strict K2 throughout.
  Every statement concerns the constructions tested, not nature.*

> **Status after task A (3 Nov).** O5 (`../o5_wb_stability_2026-11-03/NOTE.md`) finds W_B plausibly long-lived
> (STABLE-PARAMETRIC). But D5 is the unique minimum inside the sector, so case 2's rule would have to choose the sector.
> That is door H22†. All its cases are closed for K = L(3,1): sub-case (g) CLOSED 15 Oct (refereed,
> `../door_h22_g_cs_parity_2026-10-15/`), and the energetic route NO WINDOW (`../ng_v5_sector_energetics_2026-10-15/`).
> *Corrected after the referee (below).* No class DN screened selects the sector on L(3,1). The claim that D5 is the
> unique minimum inside W_B is [I]: TS gives one invariant zero-mode orbit and perturbative stability, not Min(V_eff)
> over the sector. The S⁵/ℤ₃ case is covered by `../o1_s5z3_scoping_2026-11-03/NOTE.md`. Task B is not pre-registered.
>
> **Referee (3 Nov, `working/referee.txt`: 1 MUST, 3 SHOULD, 3 MINOR; all accepted).** These override the text below.
> - MUST: "the direction is closed via (W3)" is withdrawn. DN is a screen of seven named classes, not an exhaustion
>   theorem, and DN's class (f) vacuum uniqueness is REFORMULATION, not CLOSED. Read instead: "no screened class
>   selects the sector, conditional on D5 being the unique minimum in W_B [I]".
> - SHOULD: (D) is not a dichotomy as stated. Sector, projection or boundary data (such as W_B) change Min(V_eff)
>   without adding an action term. That is a third branch, and (W3) is widened to "any datum that changes Min(V_eff)".
> - SHOULD: one more way out, (W4). By N6's own threshold, a saddle with |η| ≲ 10⁻²⁰ is long-lived, so a tuned
>   magnitude of η is an out (a tuning, hence an input).
> - SHOULD: "fixed couplings" and "unitary evolution" are not N6's own premises (NC l.62). They come from OA (NC l.86,
>   l.167) and from N4/H0a. §1's attribution is corrected to that.
> - MINOR: LR l.153–160 is the orbit-blindness lemma, which is what §0 means by "U(8)-built rules are blind".
> - (D) stands as an [A] heuristic with these fixes.

## 0. Short answer

- **What "state, not action" means in the record.** AS's Theorem T (refereed with the 31 Oct scopings, grade PARTIAL;
  its "exceptions lemma" corrected in DISPOSITIONS.txt) shows that D5's PS orbit is the unique maximiser, on the unit
  sphere of Sym²(C⁸), of every strictly convex Ad-invariant function of the PS moment map: the preimage of the extreme
  coadjoint orbit of the moment polytope [R]. D5 is therefore distinguished *kinematically*, as the purest highest-weight
  state, while the actions of the class point the other way. That is the pointer. It characterises; it does not select
  (AS §5 (i)).
- **The obstacle any state rule must pass** [A, from NC N3, N5, N6 and CL §0]. A rule that picks a state is of one of two
  kinds:
  - *energetic*: it adds a term to the effective potential. Then it is an action after all. The one that picks D5,
    −c|μ_G|², is declared ferromagnetic exchange, H13 with a declared sign: MODEL-BUILDING (CL §0; NC l.27–31) [R];
  - *non-energetic*: it chooses among states without changing which are minima. Then by N6 it can choose only among
    local minima, and under the record's dynamics D5 is a saddle unless η_eff > 0, which is the bit itself (CL §0) [R].
  So **a non-energetic rule can only work in a framework where D5 is already a local minimum.** That turns "find a state
  rule" into two separable tasks: (A) a mechanism making D5 metastable, and (B) a principled rule choosing it among the
  minima.
- **Task A has one candidate in the record**: the W_B sector, where D5 is metastable (NC l.173; Test S-nu). Its own
  stability is untested (VBL seam O5; RS l.2519–2523: "the sector's own stability is not tested") [R]. W_B replaces the
  datum by further declared inputs, so A alone lowers nothing; but with B it could trade input (i) for W_B's inputs, and
  only a count can say whether that is a reduction.
- **Task B: the standard meanings of "choose a state" are mostly closed already** (§2). What remains open is a rule that
  is (i) non-energetic, (ii) built from G_PS data, since U(8)-built rules are blind (LR l.153–160), (iii) not Perelomov's
  minimal uncertainty, which picks the anti-D5 sextet (CL §0), and (iv) not the moment-map maximum asserted as a
  principle.
- **Recommendation.** Do A first: compute W_B's stability (O5), about a day. If W_B fails, every non-energetic rule is
  dead by N6, and this direction closes with a theorem-shaped argument (§1). If it passes, pre-register task B with the
  template in §4.
- **Prior.** Low. A dead O5 is the more likely outcome, and it would still be progress in the record's sense: it would
  close the whole state-rule direction, not one candidate.

## 1. The dichotomy, stated carefully [A, unrefereed]

*Claim (D).* Let R be a rule that assigns to the construction a state ω in the Majorana arena (the unit sphere of
Sym²(C⁸), or the cone) modulo G_PS. Suppose ω is to be the vacuum of a unitary theory with fixed couplings (N6's
premise). Then either:
1. R changes the effective potential's local minima: it is energetic, and its D5-selecting form is −c|μ_G|² or another
   declared sign (CL §0, AS E5), so H13 or a declared coupling; or
2. R does not: then ω must be a local minimum of V_eff, by N6 (shape-mode decay in about 10⁻²⁷ s for |η| ≳ 10⁻²⁰), and
   R selects only within the set Min(V_eff).

*Consequences.*
- With the record's dynamics, Min(V_eff) does not contain D5 in the spectral-action class (lock theorem, N4; Schur
  convexity) [R]. So case 2 needs a framework in which D5 ∈ Min(V_eff).
- N3 ("frames, observers, measures and relational principles act within orbits") is consistent with this: a
  non-energetic rule cannot move between orbits that are not both minima.
- Ways out of (D), each named so it can be tested:
  - (W1) drop "fixed couplings": a relaxion scans η (NC l.86, l.167: relaxation is MODEL-BUILDING, EU I2);
  - (W2) drop "vacuum of a unitary theory": ω is a boundary or initial condition preserved by the dynamics, which again
    needs D5 to be stable (back to case 2), or a non-unitary state rule, which H0a excludes;
  - (W3) a D5-metastable sector: W_B (task A).
- *To referee:* that N6's premises are exactly "fixed couplings" and "unitary evolution from the chosen state"; that
  (W1)–(W3) exhaust the ways out; that CL's energetic reading of |μ_G|² covers every energetic D5-selector of class T.

## 2. Candidate rules for task B, against the record

| Class | Standard form | Record status |
|---|---|---|
| Coherent / minimal uncertainty | Perelomov: minimise ⟨C₂⟩ − \|μ\|² | **CLOSED** (CL 1): picks the sextet's highest weight, Δ = 2 against D5's 4 |
| Maximal moment-map norm | Kirwan top stratum, max \|μ_G\|² | **MODEL-BUILDING** (CL 5a): circular as a non-energetic selector (N6), declared as an energetic one |
| Geometric quantisation, classical limits | | **CLOSED** (CL 2) |
| Einselection by the gauge fields | | **CLOSED-BY-RECORD** (CL 3; BS l.439) |
| Low entanglement / factorisation | | **CLOSED** (CL 4): candidate 1's functional |
| Minimal orbit / maximal stabiliser | | **CLOSED-BY-RECORD** (CL 5b; LR l.161–162) |
| Maximum entropy given charges | Jaynes; microcanonical | **Not screened as a selector here.** The 15 Oct microcanonical notes show the outcome depends on the ensemble [R]; an ensemble choice is a declared input unless derived |
| Self-consistency (state ↦ induced theory ↦ state) | Hartree / bootstrap fixed point | **Not screened.** Likely many fixed points; a selector among them is again a rule |
| Modular / KMS condition | Tomita–Takesaki, with a privileged flow | **Not screened.** Needs a time or length scale, as door H3 and the QG-boundary route did [I] |
| Selection among minima by basin, tunnelling or measure | Coleman–De Luccia, measure problem | **Only meaningful after task A.** History among minima is allowed by N6 (NC l.173) |

- Of the open rows, only the last is compatible with (D) without new structure, and only once task A has a survivor.
  The entropy, self-consistency and modular rows must each first say which of (W1)–(W3) they use, or they are case 2
  rules with no D5 minimum to select.

## 3. Screens a candidate must pass before any computation

- **SPEC** K1–K4, J1–J9, R1–R5. In particular R5: an input traded for another input does not count as a reduction.
- **NC N1–N8**, with N3, N5 and N6 as the operative ones here.
- **The three traps** (BS): no hidden constant; no selection by knowing the answer; not a closed route renamed. The
  practical test of the second trap: the rule's statement and motivation must be written without D5, the SM or the
  photon's embedding (RS rem:principles: fixing (i) by the observed gauge group is circular).
- **Theorem T's lesson**: a rule built from convex functions of the moment map lands on D5 automatically, so landing on
  D5 is not evidence. Evidence is a reason for the convexity's sign and for the rule being non-energetic.

## 4. Pre-registration template for task B (to freeze after task A)

For each candidate, fixed before any output on D5 is computed:
1. The state space (unit Sym²(C⁸) mod G_PS, the cone, or the set of local minima of a stated V_eff) and the group used.
2. The rule, as a formula.
3. Its motivation, in words that do not mention D5, the SM or the competitors.
4. Which way out of (D) it uses: (W1), (W2) or (W3).
5. Positive control: a known case of state selection it must reproduce (for example the Kostant tree-level selection
   in the heterotic gate, HG rc3c/rc3d, or a textbook condensate).
6. Kill conditions:
   - it selects the rank-one, KB, LK or sextet states;
   - it needs a declared ensemble, scale, sign or coupling;
   - it fails an SPEC or N1–N8 screen;
   - it reduces to a row of §2 already graded.
7. The input count before and after, by R5.

## 5. What would be needed first

- **Task A, O5: the W_B sector's own stability** (bounce, the moduli of K), about one day. This decides whether case 2
  of (D) is available at all.
- **A referee pass on (D)** (§1), since the direction's closure would rest on it.
- Not needed: a new spectral-action computation (closed four ways), or new classicality functionals (CL).

## 6. Limits

- (D) is an argument here, not a refereed lemma. Its premises are N6's, which OA notes assume fixed couplings (NC l.86).
- The entropy, self-consistency and modular rows are named, not screened.
- Nothing here says whether the W_B trade would lower the input count; that needs task A's result and an R5 count.
