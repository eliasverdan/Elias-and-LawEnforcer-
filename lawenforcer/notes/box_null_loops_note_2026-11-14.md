# Test BNL: the box-null sector at one loop (14 November 2026)

*On 14 Nov the author asked:*

> *"if you think K2 is warranted, let's not loosen it. my goal is simply to find something, a principle or mechanism
> that allows us to make progress"*

*Strict K2 is kept. This note reports clue 1 of the requirements audit (`../requirements_audit_2026-11-13/NOTE.md` §6),
whose question is: does the one-loop spectrum at the Majorana vacuum D5 set input (ii), and the coloured part of
input (iv), at three families?*

- *Files (this folder):*
  - *`BRIEF.txt` was frozen at 10:03 UTC on 14 Nov, before any agent ran. `FREEZE_WITNESS.txt` holds the sha256 of its
    frozen prefix: 5fd8c763b786933d9a26ad9b804ef90c01631541d17df30c6e511ea25be15779.*
  - *`working/REPORT_A.txt`: Agent A, the one-loop Coleman–Weinberg Hessian (`working/A/`).*
  - *`working/REPORT_B.txt`: Agent B, the one-loop boundary betas with independent code, and clue 2 (`working/B/`).*
  - *`working/REFEREE.txt`: the referee's report, built on its own engine (`working/REF/ref_lib.py`), which shares no
    loop code with A or B.*
  - *`DISPOSITIONS.txt` takes precedence over the reports where they differ.*
- *Refereed on 14 Nov:*
  - *MUST: none. SHOULD: S1–S5. MINOR: m1–m5. All were accepted and are applied below.*
  - *Every decisive number of A and B that the referee recomputed agrees to the printed digits, in 12 F cases and
    2 V cases.*
- *Tags: [R] record; [C] computed here (the script and output are named in the reports); [I] inference.*
- *Nothing outside this folder was edited. §7 lists record lines for the author to decide on.*

## 0. Short answer

**Verdict under the frozen rule**
- **By the letter, BNL-UNCONTROLLED.**
  - The largest leading-log shift on N0 at t_R = −4 is 0.366 s_max for the default Majorana matrix, against a frozen
    line of 0.3.
  - Between 92 and 98 % of that shift is common to every N0 state, and it moves no ordering.
  - With the common part set aside, the letter gives BNL-REGULATOR, because the seven-scheme spread is wide.
- **In substance, BNL-WRONG** (referee S4). In the declared content F, the top doublet is never the lightest
  colour-singlet doublet at one loop:
  - in 18 of 18 cases (six neutrino textures × three Majorana matrices);
  - in all seven schemes (MS-bar at three scales, DR-bar, three positive cutoffs);
  - at t_R = −2, −4 and −6;
  - by two methods and the referee's own code, which agree to the printed digits.
  - The wide spread does not make the sign uncertain. It is the Casimir (Λ²) shift of the two non-top doublets, and in
    every scheme the gauge term is affine in f₁₅.
- **The count does not change.** Clue 1 is closed for F at one loop.

**Why: the top doublet is sandwiched** [C, found by A and B independently, confirmed by the referee]
- **The vector loops.** The D5-massive X bosons, W_R and Z′ act as the operator v₁(1 + 4 f₁₅) on the colour singlets,
  to 5 × 10⁻¹⁵. Here f₁₅ is a state's (15,2,2) fraction.
  - The octets get 2v₁, the (3,2)_{7/6} pair 3v₁ and the near-null (3,2)_{1/6} 7v₁.
  - The cutoffs' Λ² term follows C₂ = 3/2 + 4 f₁₅.
  - A Pati–Salam-invariant (15,2,2) mass δ, the form input (iv) takes, acts as δ f₁₅.
- **The scalar loop** is the same on every N0 state: 13.8967 per unit of t_R/16π², for the seesaw matrix with Y_ν = 0.
  Two separate facts make it so (referee S1):
  - The s-channel through the H masses and the t/u channel are blind to U(7), the stabiliser of the D5 direction. This
    holds because the Majorana content is the whole of Sym²(C⁸) = (10,1,3) + (6,1,1).
  - The s-channel through the Dirac masses is blind to T3R in F, because F's box-coupled sector has no R-up quark rows.
  - The exact test: the top doublet and its exact SU(2)_R image give 13.89671 and 13.89671. In F there is no T3R-odd
    one-loop term on box-null states. The only one is P2's box asymmetry scaled by the residual box, at most 1.5 % of
    the vector split.
- **The doublets.** N0's colour-singlet doublets have f₁₅ = 1 (a down-type doublet of the (15,2,2)), ¼ (the top doublet)
  and 0 (the b–τ doublet of the (1,2,2)).
- **The consequence.** A function affine in f₁₅ is lowest at f₁₅ = 0 or 1. So in every scheme, and for every (iv) mass,
  the top doublet lies between two down-type doublets. The one exception is a band 0.1–13 % wide around a single
  crossing value of δ.

**What failed in the hypothesis** (BRIEF §3, mine)
- The up/down asymmetry in P2's one-family loop table (+37.16 against +10.51) belongs to states that carry the box.
  On box-free states in F nothing carries it over.
- The hypothesis rested on D5 sitting in the "up–up slot". Removing the (6,1,1) does make the H loop T3R-odd, with the
  hypothesis's sign, but (a) still fails (S2):
  - That loop favours R-down lepton rows most (8.03), ahead of R-up quark rows (5.73) and R-down quark rows (1.15).
  - So the lepton-heavy (15,2,2) down doublet stays lowest: 15.59 against the top's 15.26.
  - My reading [I]: D5 sits in the lepton–up slot (ν_R ν_R), and its loops pull lepton-coupled states down before
    up-type ones.

**The control arena V**, the full inner-fluctuation span (referee §7.4)
- In the generic textures, N0's colour singlets are only the top doublet D1_q and its SU(2)_R image. Both have f₁₅ = ¼.
  - The scalar loop puts D1_q lowest, by 0.0004–0.005 s_max, in every scheme. The whole split sits in the Dirac-mass
    s-channel, 4.8034 against 4.7193, because V's box-coupled colour-universal (1,2,2) carries R-up quark rows.
  - The (3,2)_{7/6} pair ends 0.0028 below D1_q, and an octet is degenerate with it. A (iv) mass above δ ≈ 0.004 s_max
    lifts both.
  - But D1_q is quark-only, so y_ττ = 0: no charged-lepton masses.
- In the textures where box-null doublets carry lepton couplings (T0, Y_ν = rY_u, Y_ν = 0), a doublet rich in (15,2,2)
  enters N0 and the top doublet loses, as in F. For Y_ν = 0 a τ-like doublet with f₁₅ = 0.95 is lowest by 0.0055.
- So in V, "top doublet lowest" and "light doublet couples to leptons" fall in different textures [I, on the cases
  computed].

**Clue 2** (B §4; the referee agrees): **BOUND-ONLY.**
- With no tachyon, the Φ–Σ₁₅ mixing bounds the colour-singlet Σ₁₅ entries from below: S_kk ≥ |ε_k|²/A_kk.
- A coloured (15,2,2) state lies above the light doublet only if its internal splitting satisfies Δ_c > −S_kk. That is
  a condition on free Σ–Σ–carrier quartics.
- GL-S's running and these loops both violate it for the (3,2)_{1/6}.

**Outside the frozen N0** (S3)
- A near-null (3,2)_{1/6} leptoquark lies inside F's 10⁻³ band but outside the brief's N0. It is 12 real directions, of
  the down-column (d_R, ℓ_L) type.
- It carries vector weight 7v₁ and ends lowest of all, in every case.
- Without (iv) the one-loop low space breaks colour. A PS-invariant (15,2,2) mass cannot lift this state relative to the
  (15,2,2) down doublet. It is the state GL-S also finds lowest.

**What an outside theory must now supply for (ii)** [I]
- A splitting odd in T3R on the box-null doublets that favours quark-up rows over lepton rows, and that is larger than
  the one-loop f₁₅ spread (1–3 % of s_max in F).
- Neither the gauge loops (affine in f₁₅) nor D5's own loops (which favour lepton rows) can supply it. This sharpens
  BIG's open item, "a bosonic term, not induced by fermions, that … keeps a light up-type doublet at a stable D5".

## 1. Design (BRIEF §§4–5)

- **Arena.**
  - The record's linear arena at D5, with three families, Hermitian Yukawas, and the Peccei–Quinn phase broken by the
    Yukawas.
  - F, the declared content of BIG's ledger (128 real; one bidoublet and one (15,2,2)), decides. V (136 real) is the
    control.
  - The Majorana field H has 72 real components, all of Sym²(C⁸).
  - Boundary values are the spectral ones: P2's fermion-induced quartic, the tree kinetic form, and II-3F's CCM
    normalisation with g = 0.5408.
- **N0**, the low space at tree level:
  - in F, the colour-singlet doublets within 10⁻³ s_max of the lowest, plus the 64 octet and 24 (3,2)_{7/6} real
    directions;
  - in V, the box-null space.
- **Method A:** the one-loop Coleman–Weinberg Hessian on N0, taken with the Daleckii–Krein derivative.
  - Leading log at t_R ∈ {−2, −4, −6}.
  - Full one loop in MS-bar at μ ∈ {m/2, m, 2m}, in DR-bar, and with three positive cutoffs from the bidoublet-tilt
    test.
- **Method B:** the boundary betas 16π² dλ_{ab,ww}/dt on N0. They come from P2's engine, generalised to three families,
  and are split into scalar, vector, fermion-box and leg pieces.
- **Frozen rule:**
  - (a) the top doublet is lowest, beyond the regulator spread;
  - (b) the coloured states lie above it;
  - (b′) failing (b), a window for the (iv) mass at least a factor 2 wide;
  - (c) bottom and tau couplings within ×10 of data;
  - (d) (a) holds in every non-T0 texture;
  - perturbative control: the shift on N0 stays below 0.3 s_max at t_R = −4.
- **Priors (frozen):** COMPUTES-ii 12 %, COMPUTES-BOTH 3 %, WRONG 30 %, UNCONTROLLED 10 %.

## 2. Results in F

A's run 2: MS-bar at μ = m, t_R = −4, in units of s_max. B and the referee agree.

| | F1 seesaw (default) | F2 random | F3 quasi-degenerate |
|---|---|---|---|
| lowest N0 doublet | (15,2,2)_d, −0.274 (y_bb 0.31, y_ττ 0.94) | (15,2,2)_d, −0.258 | (15,2,2)_d, −0.215 |
| top doublet (y_tt 0.624) | −0.266 | −0.239 | −0.194 |
| (1,2,2)_d doublet | −0.263 | −0.232 | −0.187 |
| lowest octet | = top (to 10⁻⁴) | ≈ top | = top |
| lowest (3,2)_{7/6} | 0.003 below top | 0.007 below top | 0.007 below top |
| top − lowest non-top | +0.0088 | +0.019–0.021 | +0.021 |
| spread, mass-independent / all seven schemes | 0.003 / 1.4 | 0.006 / 3.3 | 0.007 / 3.5 |
| max N0 shift, leading log / MS-bar | 0.366 / 0.274 | 0.31 / 0.26 | 0.24 / 0.22 |

- For each matrix the five non-T0 textures agree to 10⁻⁴. In T0 the top doublet lies outside N0 for F1 and F3; for F2
  it fails (a).
- The per-state betas of A, B and the referee agree to every printed digit. For Y_ν = 0 with the seesaw matrix they are
  14.4506 (the (15,2,2) down doublet), 14.1182 (top) and 14.0075 (the (1,2,2) down doublet).
- Every scheme gives the same sign for (a). Under the cutoffs the (1,2,2) b–τ doublet is lowest instead, and (b) holds
  against it. (a) still fails, as the sandwich requires.
- Breakdown of the top − lowest non-top split (F1):
  - vector +0.0088 (of which the log gives 0.0084 and the finite part 0.0004);
  - scalar at most 2 × 10⁻⁴; fermion at most 3 × 10⁻⁶; legs at most 2 × 10⁻⁵; tree at most 6 × 10⁻⁵.
- (b) is not reached, since (a) fails. (b′) fails: windows exist only around δ* = 4v₁|t_R|/16π² and span a factor
  1.001–1.13, never 2.
- (c) fails: the lowest doublet's y_bb is 49 times the data value and its y_ττ 96 times.
- Beyond N0 (S5): the top doublet mixes at one loop with the box-coupled doublet (|V| = 0.034 s_max). The second-order
  effect is +6 × 10⁻⁴ or −8 × 10⁻⁴ s_max, at most 10 % of the margin. An RG-improved or two-loop treatment would move
  the margin here first.

## 3. The sandwich lemma

**Statement** (refereed). In the declared content F, at the Majorana vacuum D5 and at one loop, every term on the
colour-singlet box-null doublets is one of three kinds:
- a constant;
- affine in the (15,2,2) fraction f₁₅ (the gauge loops in every scheme, the legs' gauge part, a PS-invariant (15,2,2)
  mass);
- or smaller than 1.5 % of the f₁₅ term (the residual box asymmetry, generic Y_ν).

Since N0 holds down-type doublets at f₁₅ = 0 and 1 and the top doublet at ¼, no one-loop effect makes the top doublet
the lightest.

**Why the vector term is affine** (referee, one line per boson):
- W_R: Σ_i |T_R^i K|² = |K|²/2.
- Z′: [T15, K] = 0 and |T3R K|² = |K|²/4, so the term is universal.
- X: [E_c4, K] = E_c4 ⊗ (t_l − t_q) W₁₅, so Σ_X |[T_X, K]|² ∝ f₁₅ |K|². SU(3) forces m_X² ∝ 1.
- The X bosons are degenerate with W_R, and Z′ has m² = 5 m_{W_R}².

**Why the scalar term is universal:** see §0 (S1). Two different facts, one for the H loop and one for the Dirac-mass
loop.

**Why F has both endpoints:**
- In F each field's down column is an independent doublet, so box-null down-type doublets exist at both f₁₅ = 0 and
  f₁₅ = 1.
- The top doublet is box-null only as diag(1,1,1,0) = ¾·1 + ¼·(the T15 direction).

**Scope:**
- One loop, leading log and finite parts, in the linear arena with the full Sym²(C⁸).
- Not covered: the RG-improved flow (it needs about 12.8 GB), two loops, and the composite cone.

## 4. The control arena V

The numbers are in §0. The structural difference from F:
- In V the columns are tied by the fixed family matrices of the fluctuation span. For generic Yukawas, a pure
  down-column doublet is not a field direction.
- The box therefore lifts every direction except the quark-only bidoublet.
- The colour-universal (1,2,2) that carries the box has R-up quark rows, so the Dirac-mass s-channel can read T3R.
- That is the hypothesis's mechanism, and in V it works for top against bottom.
- The light state it selects is quark-only, so it fails the SM test (c). V is the control, not the decisive arena. Read
  under the rule, it would give BNL-TEXTURE or BNL-NO-SM.

## 5. Clue 2 (B §4; referee §7.2)

The answer is BOUND-ONLY.
- The lower bound on the colour-singlet Σ₁₅ entries is exact linear algebra: the 2 × 2 principal minors of a positive
  matrix.
- Where the coloured states sit depends on the Σ–Σ–carrier structures l_L, l_R and l_LR besides the universal one.
  These are free declared quartics.
- So (iv)'s colour part becomes a condition on declared couplings, not a consequence. The count would not fall.

## 6. Referee

The referee's report is `working/REFEREE.txt`; its dispositions are in `DISPOSITIONS.txt`.
- The referee found no MUST.
- S1–S5 are applied in §§0, 2 and 3. They cover:
  - the lemma's two reasons, with the exact SU(2)_R test;
  - the dependence on the (6,1,1);
  - the near-null (3,2)_{1/6};
  - both labels;
  - the mixing with the box-coupled doublet.
- MINOR items:
  - m1: X at m², not 5m².
  - m2: (b) is "not reached" when (a) fails.
  - m3: A's disclosure compromises nothing.
  - m4: B 4.5 stays as [I] context.
  - m5: 92–98 %, not "about 95 %".

## 7. Record lines (proposed 14 Nov; applied the same day at the author's instruction, "let's apply the proposed changes")

**Applied** (by hand; git holds the text before; builds clean, page counts unchanged; not re-refereed):
- BIG: the (ii) paragraph of §`led:sub:declared` ("Loops were not computed" replaced by the one-loop result) and the
  (ii) row of Table `led:tab:inputs`; logged in `big_paper/README.md`; 115 pp.
- RS, both copies: one sentence after the II-3F summary in `sec:doublet`, plus a new bibliography entry `BNL`; logged in
  `restatement_paper/README.md` and `submission_draft_2026-10-22/CHANGES.md`; 44 pp.
- SHORT: the (ii) sentence of the inputs paragraph ("at one loop the top doublet is never the lightest"), citing BIG
  §22.1; logged in `short_paper_2026-11/README.md` and `SOURCES.txt`; 16 pp.
- SPEC J3: a dated [C] block with the result and the sharpened requirement.
- The audit NOTE: §0 item 4, §5 (the pair (ii)–(iv) examined at one loop) and §6 (clue 1 CLOSED for F at one loop;
  clue 2 BOUND-ONLY).
- START_HERE and the context packs were updated by the record session (dynamics-construction-3), which also holds
  PAPERS.md.

The proposals as written before applying:

1. **BIG**, the ledger row (ii) and the (ii) paragraph ("Loops were not computed").
   - Replace with: "At one loop in the declared content the top doublet is never the lightest: gauge loops in every
     scheme, and the (15,2,2) mass of (iv), are affine in the (15,2,2) fraction, while the box-null doublets include
     down-type ones at fractions 0 and 1 and the top doublet at 1/4; the scalar loop has no T3R-odd part there
     (Test BNL)."
   - Keep "the splitting remains an input".
2. **RS l.2004-2005** (the three-family sentence): the same clause, shorter.
3. **The audit NOTE §6.**
   - Clue 1: CLOSED for F at one loop (Test BNL, BNL-UNCONTROLLED by the letter, BNL-WRONG in substance).
   - Clue 2: BOUND-ONLY.
4. **SPEC J3**, the light up-type doublet at D5.
   - Add the requirement on an outside theory: a T3R-odd splitting on the box-null doublets that favours quark-up rows
     over lepton rows and exceeds the one-loop f₁₅ spread.
   - Add that the gauge loops and D5's own loops cannot supply it.
5. **The audit's input graph:** the pair (ii)–(iv) is now examined. At one loop they act along independent directions,
   T3R and f₁₅, so they have no common origin there.

## 8. How this was done

- **Process.** The brief was frozen and hashed before any agent ran. A and B worked in parallel without contact, and the
  referee ran after both.
- **Controls** passed in all three codes:
  - P2's one-family loop table was reproduced exactly (37.1616 / 10.5056, 0.4704, −1.2544 / 0, −5.6448 / 0);
  - II-3F's F tree levels were reproduced to every printed digit;
  - V's box-null dimensions (112 / 100 / 96) were reproduced.
- **Side finding** (A and B). P2's complex-bidoublet Dirac Yukawa (p2_t3_ew.py, part B) is 1/√2 of the CCM
  normalisation: ΓY = 2g² against 4g². In P2's normalisation the perturbative control passes (0.22–0.24 s_max) and the
  order is unchanged.
- **Disclosures:**
  - A ran one timing case before writing its operational definitions D1–D3 (m3: nothing compromised).
  - B ran P2's engine as a byte copy, because the original writes into the record (B, D1).
  - B's coarse δ grid missed the narrow (b′) windows; its fine scan found them.
  - A's read-out fix between runs changed only the V read-outs.
- **Cost.** About 1.66 M subagent tokens: A 0.60 M, B 0.55 M, referee 0.51 M. Three agents, at most two at a time.
