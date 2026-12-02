# Premise audit of the dynamics line, and what relaxing strict K2 to K2′ reopens (25 October 2026)

*Read-only synthesis from the record; nothing computed and nothing refereed. Nothing here edits a paper, canon/,
START_HERE.md or PAPERS.md. Committed 9586362 (26 Oct).*
- *The author's request: "go through every closure on the dynamics line, list the premises each kill depends on, and
  count how many routes reopen if strict K2 is relaxed to K2′."*
- *Tags: [R] the record (file and section), [I] inference here.*
- *Aliases: BP = `../dynamics_blueprint_2026-10/NOTE.md`; SPEC = `../dynamics_blueprint_2026-10/SPEC.md`;
  GBM-C = `../gauge_bundle_mechanisms_2026-10-14/working/C_uv_k2prime.txt`; K2N = `../k2_uv_screen_2026-10-11/NOTE.md`;
  HLC = `../heterotic_level4_count_2026-10/NOTE.md`; CFS = `../door0_cfs_2026-10-16/NOTE.md`;
  DC = `../double_copy_scoping_2026-10/NOTE.md`; NAS = `../nonadditive_spectral_2026-10/NOTE.md`;
  H22N = `../door_h22_sector_selection_2026-10/NOTE.md`; OPT = `../dynamics_options_2026-10-13/OPTIONS.md`.*

## 0. Short answer

1. **A correction to the chat of 25 Oct.** That chat said the choice between strict K2 and K2′ "has never been
   settled". It was settled. GBM-C did the physics on 14 Oct, and **the author decided on 16 Oct to keep strict K2**
   (SPEC §0; BP §8). The chat's advice came from an out-of-date memory line ("strict K2 vs K2′ pivotal", 13 Oct).
2. **The premise map already exists.** BP §1.3 and §3.1 hold it: 27 hypotheses, 32 doors, kept current to 24 Oct.
   Those doors stand at closed 16, MODEL-BUILDING 8, OPEN-GENERIC 4 and UNTESTED 4. §2 adds what BP does not cover: a
   tally of which premise does the killing, including the kills outside the bundle that BP's table leaves out.
3. **Relaxing to K2′ reopens no route in a way specific to the bundle.** It touches 13 items (§3):
   - 8 stay closed, each on another reason that does not depend on K2. That reason is J2, the vacuum, genericity (S4),
     or data.
   - 3 reopen as OPEN-GENERIC: N = 1 SUSY field theory, the elementary-X cone arena, and matter-parity dark matter.
     None of them uses the bundle.
   - 1 widens without reopening: the higher-level heterotic window gains equal level 4, but nothing is built either
     way.
   - 1 is a loss: the falsifiers (item 4).
4. **The cost of K2′ is the programme's only falsifier.** Strict K2 is the one statement with content specific to the
   bundle that can be tested: no superpartner, gravitino or gauge-neutral fermion at any mass. K2′ is Martin's 1992
   gauged matter parity, which generic SUSY GUTs already satisfy (GBM-C C1; SPEC K2).
5. **Under K2′ the killing moves to J2.** That is a four-dimensional Pati–Salam phase down to m_R ≈ 4.5 × 10¹³ GeV,
   broken by a (10,1,3) or larger. No string class supplies it:
   - E8 branching gives no 126;
   - open strings carry two indices;
   - at level 1 Pati–Salam breaks at the string scale.

   J2 rests on data and on K1's left–right parity (Test LR), not on K2.

## 1. Where the closures sit

- **Inside the bundle (target Tg, gauge fields; Tv, vacuum; Tm, magnitudes).** Every closure is a row of BP §3.1,
  with its premise named as the hypothesis Hk that the door drops. The rows are not repeated here; §2 tallies them.
- **Outside the bundle (the outer theory).** These are screened against SPEC K1–K4 and J1–J9:
  - the string classes and their UV cousins (K2N; GBM-C; HLC);
  - door 0 (IKKT, causal fermion systems, generalised geometry, the fourteen directions);
  - the double copy (DC);
  - the vacuum line of 18–21 Oct, inside the bundle's declared arena.

## 2. Which premise does the killing

Each kill is assigned to the premise that its verdict names as decisive. Where a verdict names several, each is
listed. [I] on the grouping; [R] on every verdict.

| premise | what it kills | how solid |
|---|---|---|
| **H0a, health (no ghosts or tachyons; unitary gauge action)**, directly or via Trap 1 (NG-G3) | H2 (gauged SO(6,4), SO(7,7), Spin(7,7)), H8 for the minimal rep, the majorant coset, H9, Test KS (ghost KK fields, a tachyonic spin-2), CM ghosts, the su(16) ordering flip through the L–R block, the Y^14 GU connection, the Schur-convexity wall, the Freund–Rubin instability | the widest killer. Dropping H0a itself is CLOSED (tested) (BP §2.9) |
| **H1 + H3, a Lorentzian base and metric naturality (NG-G1)** | every natural compact connection (trivial or flat), Euclidean and signature-change readings, the non-local rules (CLOSED (data), given 𝒦) | theorem; non-local rules refereed only in their own note |
| **H6 via H7, the spin-2 theorems (charged graviton)** | PS acting on the fibre V; the identified reading; Trap 3 throughout | **H7 is UNTESTED** (BP §3.2 item 3). H6's closure rests on it |
| **H13/H14/H15, the spectral trace and the lock** | the spectral action, four ways; Y^14; the non-additive functionals on the linear arena (Fact 1) | thm:lock and the f₀ lock refereed; **the partner-slope lemma (H14) is still unrefereed** (OPT §4 step 2) |
| **Data (GW170817, M_t, W_R mass, hierarchy)** | H0b observer fields, Test A (M_t 181.7), the finite-Higgs hybrid (M_t 186.2), mirror-symmetric CFS (light W_R), H18, the λ_s squeeze, the CW scale | robust |
| **Strict K2** | SUSY (field theory and strings), type II/I branes, level-1 heterotic breakers, the elementary-X cone, CFS's ν_R, double copies with adjoint fermions, SUSY towers in H8 | the author's decision (16 Oct); see §3 for what K2′ changes |
| **J2, a 4D PS phase down to m_R with an admissible breaker** | every known string class with the global form, at level 1 and in SUSY strings; CFS (no dynamics ends the PS phase); the warped GHU | rests on Test LR and LR parity (K1) |
| **A stable vacuum** | type 0′ (dilaton and complex-structure runaway; no known 4D Minkowski/dS mechanism), Freund–Rubin, Banks–Zaks (AdS only), FVS | literature plus record |
| **Genericity S4** (demotes rather than kills) | every OPEN-GENERIC verdict: the separated reading, IKKT branes, H12†, H8 fermions, deconstruction, the double copy, SO(10) field theory | a screen, not a theorem; it only stops a route from counting as derived from the bundle |
| **Declared inputs as the residue** (MODEL-BUILDING) | H11†, H13, H14′ (31 Oct: CLOSED (theorem), the partner lock: `../untested_corners_2026-10-31/NOTE.md` §0 item 1), H16, H19, H21, H22†, H23; the vacuum line (the orbit sign and the light doublet are two inputs) | the residue, not a kill |

*28 Oct (obstruction audit, `../obstruction_audit_2026-10-28/NOTE.md`, refereed):*
- *Row H13/H14/H15: the partner-slope lemma was refereed later on 25 Oct (§2 (a) below), so H14 is now CLOSED
  (theorem).*
- *Row J2: J2 is the one-step form; see §4's 28 Oct note.*

**The reading [I].**
- H0a and the Lorentzian-naturality theorem kill the most. Neither can be dropped: health is tested, and the
  Lorentzian base and naturality are data plus a theorem.
- Strict K2 does real work only outside the bundle. There, J2, the vacuum or S4 kills every route it kills a second
  time (§3).
- **Option 1 ("we overlooked something") has four concrete places to look.** In each, a closure rests on an argument
  rather than a refereed theorem (BP §3.2, "closed only by an argument"):
  - (a) **the partner-slope lemma** (H14), unrefereed and hours of work. If it fails, elementary gauge fields reopen
    the spectral wall, though three other closures of the spectral action stand;
    *25 Oct, later: recorded and refereed (`../partner_slope_lemma_2026-10-25/NOTE.md`).*
    - The lemma holds exactly for one sector, so H14's closure stands.
    - The record's extension "closed for any added fermion trace" is false on the cone, for a sector whose (10,1,3)
      Yukawa differs from the 16's. Ghost-free examples exist below 2m_R, with the vacuum at the cutoff scale.
    - On the linear arena it holds: at least 42 tachyons for every f₂ > 0.
      *28 Oct (obstruction audit §3 item 2): proved for added sectors y_B(H − cP₆H) on the 16's own index space, i.e.
      extra (4̄,1,2)-type fermions, not for any added fermion.*
    - So H16's fermion door moves to MODEL-BUILDING on the cone and stays closed on the linear arena. Option 1 gains no
      route.
  - (b) **H7**, untested. Massive or higher-derivative PS-charged spin-2 multiplets. Low value, since the observed
    graviton is massless and neutral;
  - (c) **H4, H10 and H17**, untested, all with low priors;
  - (d) **H15**, closed through scans; RS open problem (a) is still open.

## 3. The strict-K2 kills, one by one, under K2′

K2′: (−1)^F = c·h, with h central in a gauge group outside Pati–Salam (K2N §0).

| # | kill under strict K2 | other reasons on record | under K2′ | source |
|---|---|---|---|---|
| 1 | N = 1 SUSY field theory (PS/SO(10) with 126) | none decisive | **reopens, OPEN-GENERIC**: it needs R_p in a gauged R-symmetry (Martin); the Z4^R form survives only above ⟨W⟩ | GBM-C C1, C5f |
| 2 | SUSY strings: type II/I branes, F-theory, M on G2 | the neutral gravitino also violates K2′ for branes; no 126/(10,1,3) from E8 branching or open strings, so no J2 | stays closed (J2) | GBM-C C5a–b; K2N §6 |
| 3 | level-1 non-SUSY heterotic (FMP, FRVG, DFP 2026, ADM) | a GF(2) certificate on FRVG Model 2 (no central h); a neutral massive gravitino; would-be-sfermion breakers; PS breaks at M_s | stays closed (K2′ fails itself; J2) | GBM-C C3 |
| 4 | higher-level heterotic | none built | **widens, still empty**: equal level 4 reaches h(10,1,3) = 23/24 (strict: odd levels only, (5; 5, 5)) | HLC §7 |
| 5 | type 0′ | no 4D vacuum mechanism; dilaton runaway | stays closed (vacuum); it carries K2′ anyway | GBM-C C4 |
| 6 | type 0B Ω orientifolds | closed tachyon; no J2 | stays closed (it carries strict K2 at Chan–Paton level) | K2N §6 |
| 7 | warped gauge-Higgs SO(11) | PS broken at the Planck brane (no J2) | stays closed (J2) | GBM-C C5e |
| 8 | causal fermion systems | the mirror-symmetric branch gives a light W_R (data); no dynamics ends the PS phase (J2); S4 | stays closed (data, J2, S4) | CFS §5 |
| 9 | double copies with adjoint fermions | S3 (Trap 1: 24 wrong-sign gluons), S4 everywhere, S5 supplies nothing | stays closed | DC §5–§6 |
| 10 | the elementary-X cone arena (the (4̄,1,2) precursor) | under strict K2 the cone is already admissible as a constrained rank-one S (H22N; TCS Prop. S3). Test S tested the elementary X locally in the product form: MARGINAL. On the cone the Li sign alone selects D5, but the Li term is D5 in quadratic form (σ₂ lead, 27 Sep). A (4̄,1,2) breaker is the textbook PS model | **reopens as an elementary field, OPEN-GENERIC**; its local physics is Test S's | NAS §1; H22N; Test S |
| 11 | SUSY towers in H8 | the fermion residue is OPEN-GENERIC already | no change of grade | H8N §5 |
| 12 | neutralino or matter-parity dark matter | dark matter is declared under either version | **reopens, generic** | SPEC K2; COS §0 |
| 13 | the falsifiers (any superpartner, gravitino or gauge-neutral fermion) | — | **lost**: K2′ predicts nothing beyond gauged matter parity | SPEC K2, §6; bundle predictions NOTE |

*28 Oct (obstruction audit §0 item 5(a)): row 10 takes the constrained-cone reading (H22N; TCS Prop. S3), but it also
cites NAS §1, which holds the cone excluded under strict K2 ("every route lands on the linear arena"). The record answers
both ways, so whether the cone is admissible is an open premise question for the author.*

**Count.** Of 13 rows, 8 stay closed (rows 2, 3, 5, 6, 7, 8, 9 and 11). Three reopen, all OPEN-GENERIC (rows 1, 10
and 12). One widens and stays empty (row 4). Row 13 is a loss, not a route. **Routes that reopen
in a way specific to the bundle: 0.**

## 4. What follows [I]

- Your 16 Oct decision to keep strict K2 stands on the physics: K2′ buys three generic routes and loses the falsifier.
- If anything is to unblock the UV route, it is J2, not K2. J2's input is the 4D Pati–Salam phase down to
  m_R ≈ 4.5 × 10¹³ GeV, which Test LR derives from g_L = g_R and the SM data. Relaxing J2 means giving up LR parity at
  low scales (K1) or the fit. Neither is a premise to drop lightly, and this audit does not recommend it.
  *28 Oct (obstruction audit §2): the sentence "Relaxing J2 means ..." is wrong in its logic. Test LR assumes one-step
  breaking.*
  - *A two-step chain PS → G_3221 → SM keeps the SM data and g_L = g_R along a line on which m_R falls as the SU(4)
    breaking scale rises: 4.5 × 10¹³ GeV down to 1.7 × 10⁶ GeV at 5 × 10¹⁷ GeV.*
  - *The upper segment, m_R from about 10¹⁰ to 4.5 × 10¹³ GeV, also keeps a g₄ = g_L = g_R point above M_C.*
  - *The weaker J2 opens only a narrow, costly twisted-sector heterotic variant, so the conclusion stands.*
- **The cheapest ways to test option 1** are the four places in §2: the partner-slope lemma first (hours, and already
  queued in OPT §4 step 2), then H7.
- Option 2 (the framework does not exist yet) is unchanged. The SPEC is its interface.

## 5. Not done

- Nothing recomputed; every verdict is the record's.
- The tally in §2 is by decisive premise, as each verdict names it. It is not a formal dependency graph.
- The vacuum line's premises (the su(8) and su(16) exchanges, the GW arena) are in START_HERE's "Where the vacuum line
  stands". Here they are counted under MODEL-BUILDING and H0a; they are not re-derived.
- Not refereed.
