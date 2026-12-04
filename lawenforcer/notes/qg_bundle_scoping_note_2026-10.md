# Quantum gravity from the bundle's ultraviolet rule (R6): a record-first scoping (20 October 2026)

*Brief (from the commissioning session, 20 Oct 2026): "Does the metric-bundle programme's own constraint on the
gravitational ultraviolet point to a consistent quantum gravity, can that gravity be classically scale invariant, and
is it compatible with the programme's Gildener-Weinberg vacuum mechanism?" Scoping only: no verdict-deciding
computation was run. The one script holds identities, a sign argument and order-of-magnitude estimates.*

**Status: scoping, refereed (one pass: 4 MUST-FIX, 9 SHOULD-FIX, 15 MINOR, all accepted, §7). Nothing committed; no
existing file edited.**

*20 Oct 2026, record turn (Test QG-I).* Route QG-I (§8) has been frozen, run and refereed as Test QG-I
(`../test_qg_i_2026-10/NOTE.md`): NEEDS-D5-EXTENSION. Its corrections U1–U3 and U5 (its §9) are added below as dated
notes in §0 item 4, §7 (U5) and §8 (route QG-I); the text they qualify is left as written. Its U4 and U6 went into
TCS §3.3 and its U5 into SPEC J9 the same day. This note's line citations of TCS and SPEC refer to their versions at
commit e859c6e. Both files gained dated notes later on 20 Oct (TCS §3.3; SPEC K2 and J9), which moved later lines.
*Offsets at 12:07, 20 Oct:* against e859c6e, add 2 to SPEC l.112-125, 10 to l.126-306 (covering
l.179-180, 282 and 285-286) and 20 to l.307-410 (the R6 citations, l.328-361, are now l.348-381); add 6 to
TCS l.378-387 and 11 from TCS l.388 (l.412-413 is now l.423-424). Lines above SPEC l.112 and TCS l.378 are unchanged.
If either file moves again, re-derive the offsets with `git diff e859c6e`.
*Later on 20 Oct:* door H8's dated line in SPEC R1 moved SPEC l.318-410 by 24, not 20, so the R6 citations (l.328-361)
are now l.352-385; l.307-317 keep 20, and l.411 on take 32. The heterotic count's dated notes moved two citations here:
CGB l.158-163 (the "field-theory completions" row) is now l.161-166, and K2N l.334 (the "supergravity" row) is now
l.345; the K2N table row it means ("any N = 1 supersymmetric completion") is l.346. Dated sentences added to the
QG-I NOTE's line pointer moved its chains addendum, cited below as l.20-37 (§0 item 4 and §8): it is the paragraph
headed "20 Oct 2026, chains addendum" (l.25-42 at 12:55).

- **Files** (all in `working/`):
  - `A_record_sweep.txt`: an agent's sweep of the record (questions Q1–Q10, with a closed/open table).
  - `B_literature_quadratic_gravity.txt`: Stelle, agravity, ghost treatments, fakeon inflation, current n_s and r data.
  - `C_literature_nonlocal_scale.txt`: BGKM, super-renormalisable and finite non-local gravity, scale generation,
    gravitational corrections to scalar masses.
  - `D_record_checks_main.txt`: this session's own record checks, with lines.
  - `qg_sanity_checks.py`, with `qg_sanity_checks_run4_output.txt` (final). Runs 1–3 are earlier versions; run 4 applies
    the referee's M4, S2–S4 and S6 (§7). Sections S1–S14 below refer to it.
  - `referee.txt`, with `referee_checks/` (`rc0` reruns this note's script; `rc1` is the referee's own code): the
    independent referee pass.
- **Tags:** [R] record (path:line), [L] literature (the agent reports' [V] items, with arXiv ids), [C] computed here,
  [I] inference.
- **Aliases.**
  - SPEC and BPN = `spectral_route_2026-09/notes/dynamics_blueprint_2026-10/{SPEC,NOTE}.md`.
  - EXT and EXT-L = `gauge_metric_paper/extension_2026-10-15/{REPORT.md, literature_D_report.txt}`; GMv4 =
    `gauge_metric_paper/gauge_metric.tex`.
  - SC249 = `gates/200-299/SPINOR_A4_STAROBINSKY_ASSEMBLY_v94.md`; REG =
    `spectral_route_2026-09/notes/vacuum_bit_loop_2026-10/working/B_closed_register.txt`.
  - GW, GWR, GWF = `spectral_route_2026-09/notes/vacuum_gw_2026-10/{NOTE.md, working/referee.txt, working/GW_FROZEN.txt}`,
    with GW at its version of 01:29, 20 Oct.
  - BPR = `spectral_route_2026-09/notes/bundle_predictions_2026-10/NOTE.md`; SH = `START_HERE.md`.
  - Under `spectral_route_2026-09/`:
    - QGB = `notes/qg_boundary_scoping_2026-10-10/NOTE.md`;
    - TCS = `notes/topology_cosmology_2026-09-29/SCOPING.md`;
    - COS = `notes/cosmology_2026-10-10/BRAINSTORM.md`;
    - MM = `notes/majorana_mechanisms_2026-09-27/` (SYNTHESIS.md, raw_agent_results.json);
    - CGB = `notes/dynamics_options_2026-10-13/working/C_gauge_bundle.txt`;
    - K2N = `notes/k2_uv_screen_2026-10-11/NOTE.md`;
    - STN = `notes/signature_transition_2026-10-13/NOTE.md`;
    - CFS = `notes/door0_cfs_2026-10-16/NOTE.md`;
    - testBAU = `RESULTS_2026-09-29_testBAU_baryogenesis.md`;
    - TM = `RESULTS_2026-09-25_mpp_parity_top_mass.md`;
    - CMT = `RESULTS_2026-09-27_cm_enlarged_tangent_group.md`;
    - KKR = `notes/kk_repair_2026-09-27/SYNTHESIS.md`.
  - GRA = `topics/GRAVITY_RENORM_AVENUES_v94.md` (the phase-I memo, historical).
- **Notation.**
  - In the record, f₀ and f₂ are spectral-action moments (A l.12-14). Here they are agravity's couplings:
    L ⊃ R²/(6f₀²) + (⅓R² − R_μνR^μν)/f₂² (Salvio–Strumia, arXiv:1403.4226 eq. 2). The two must not be matched.
  - m_χ and m_φ are Anselmi–Bianchi–Piva's spin-two and spin-zero masses. m_sc = f₀M̄√(1 + 6ξ)/√2 is the spin-0
    parameter of agravity's eq. 47, which calls it m_χ.
  - "c = −1" is the record's central character (SPEC l.92-94).
- **Inputs taken as given:** λ = −½ and R6 as recorded (the λ line is closed; nothing here tests λ, a window, a contour
  or a fixed point of λ), and strict K2.

## 0. Answer

1. **Does R6 point to a consistent quantum gravity?** It points into three known classes and picks one relation inside
   each. It does not make any of them more consistent, it does not choose between them, and it is itself a
   renormalisation condition, not a symmetry.
   - **Polynomial, four derivatives:** Stelle gravity, or agravity without an Einstein–Hilbert term, at f₀ = f₂.
     - It is renormalisable, and m₀ = m₂ changes neither renormalisability nor any ghost treatment [L].
     - The massive spin two is Stelle's ghost, present for every m₀ and m₂ (§3.1). Consistency needs a non-standard
       prescription. The fakeon (unitary, acausal at distances ~1/m) evades the record's ghost criterion. Donoghue–
       Menezes's unstable ghost would need its own argument against the Cline–Jeon–Moore exclusion the record cites
       (§5).
   - **Local, six or more derivatives:** G_μνP(□)R^μν. The spin-0 and spin-2 poles then coincide pairwise, generically
     as complex Lee–Wick pairs (§3.2) [L, I].
   - **Non-local:** BGKM's single form factor a(□) = c(□). It is ghost-free at tree level.
     - **Correction to the record's wording:** BGKM call a = c "a special class". Ghost freedom allows a ≠ c (their
       eq. 26), and with power counting it asks only that spin 0 and spin 2 share their ultraviolet asymptotics [L, I:
       C C1; verified by the referee].
     - Loop unitarity holds only with Euclidean-continued or fakeon definitions, and the dressed propagator's extra
       poles are disputed [L].
   - **R6 is not RG-invariant.**
     - Every matter field's one-loop counterterm has c(R²)/c(C²) ≥ 0, against R6's −⅓, so no matter content preserves
       it [C: S4].
     - The gravitational loops move it too: (4π)² d(f₀² − f₂²)/d ln μ = f⁴[104/5 + N_V/5 + N_f/20 + N_s/60 +
       Σ(1 + 6ξ)²/12] > 0 at f₀ = f₂ = f, so r = f₀²/f₂² = 1 is crossed, not fixed [L, C: S5].
     - The drift is 0.18–0.27 f² per e-fold for the PS content. R6 therefore holds to O(f²) wherever the
       four-derivative terms dominate, if f is small and the scale where it is imposed is stated.
     - The far ultraviolet of agravity flows to f₀/f₂ → ∞, which is conformal gravity, away from R6 [L: 1705.03896].
     - In the non-local and local higher-derivative classes, a = c is kept only as an RG initial condition at one
       scale, or by tuned killer operators [L]. The RG-initial-condition reading is "the analog of 1/137" (2306.09416
       §6.4, which argues that RG invariance then preserves the spectrum, eqs. 6.46-6.47).
   - **A refinement of the record's "m₀ = m₂".** SPEC l.336 already conditions it on the Einstein–Hilbert term. R6
     fixes the symbol, f₀ = f₂. That gives m₀ = m₂ with a fundamental Einstein–Hilbert term, or with a dilaton heavier
     than the scalaron. If the Planck mass is induced by a light dilaton of coupling ξ, then m₀/m₂ = √(1 + 6ξ)
     (agravity eq. 47) [L, C: S3, S3b].
2. **Can it be classically scale invariant?**
   - Polynomial class: yes. Agravity at f₀ = f₂ is scale-free, with the Planck mass from a dilaton vev.
   - Non-local class: not in any known construction. The Weyl-invariant versions use a pure-gauge compensator, which is
     equivalent to a fixed non-locality scale. A form factor in a physical scalar is unstudied [L: C C4].
   - There is also a structural tension [L, I]: a = c is exact only in a finite theory, and a finite theory has no
     running to transmute a scale.
3. **Is it compatible with the Gildener–Weinberg vacuum?**
   - **(a) Scale invariance.** The gravity side can be scale-free, but the whole theory fails to be scale-free on the
     matter side first.
     - GW's accepted item M3: holding the bidoublet at φ = 0 needs a declared bidoublet mass ≳ 8 × 10⁻³ μ₀², whose
       induced H mass is comparable to the GW depth.
     - So the test "does not show a scale-free declared sector that selects the Standard Model vacuum" (GW l.62-74)
       [R].
   - **(b) Protection.** The gravity side of X22 is harmless for small f.
     - With both of agravity's terms (eqs. 58, 61), the induced PS scalar mass stays below the vacuum test's tolerance
       (m_H² < 5.0 × 10⁻⁴ μ₀², GW l.295-297) if f₀ = f₂ ≲ 1.3 × 10⁻³ to 2.1 × 10⁻², i.e. M₂ ≲ 2.3 × 10¹⁵ to
       3.7 × 10¹⁶ GeV, depending on ξ_Φ, ξ_s and the log [L, C: S12].
     - For ξ_Φ < 0 the shift is negative and is compared with the GW depth instead.
     - At the inflationary value f ≈ 1.8 × 10⁻⁵ the shift is 5 × 10⁻¹³ to 4 × 10⁻⁸ of the tolerance.
     - The open part of X22 is the mediators (GW l.317-322), not gravity.
   - **(c) The Planck scale.**
     - **A separate PS-singlet dilaton** works and is K2-admissible, but it adds inputs.
       - A flat vacuum needs its quartic doubly critical at the vev, λ_s = β_λs = 0 (agravity eq. 44) [L]. Here λ_s = 0
         is the cosmological-constant condition, which also absorbs the PS sector's own GW vacuum energy.
       - β_λs = 0 needs negative Yukawa contributions. Under strict K2 these come from added fermions with c = −1
         [I].
       - It also needs a portal ≲ 8 × 10⁻¹¹ ξ_s.
     - **The PS-breaking field is CLOSED (argued) as the only source of the Planck mass** [C: S7, S13; I].
       - When it induces M̄, a Minkowski vacuum needs λ = β = 0 along D5 at the vev. The GW crossing has
         2B = 0.0572 ≠ 0 (GW l.218), so it is not a vacuum.
       - Gravity's own terms in β cannot cancel 2B, and running ξ drops out.
       - The only escape is a second ξ-coupled field, which is QG-S.
     - Neither route lowers the input count.
4. **What R6 adds that model building does not.** One relation (f₀ = f₂, or a = c), which is unobservable unless the
   R6 scalaron is the inflaton.
   - With a fundamental Einstein–Hilbert term and a fakeon spin two, m_χ = m_φ gives **r = 8/N² = 2(1 − n_s)²**
     (2.2–3.2 × 10⁻³ for N = 60–50) and n_T = −1/N², against Starobinsky's 3(1 − n_s)². n_s is unchanged at
     1 − 2/N [L: ABP 2005.10293 eq. 7.3; 2010.04739].
   - This is the one observable consequence of the closure premise, extended to the ultraviolet, that this scoping
     finds. It is not a bundle prediction in BPR's sense, because the premise is declared (BPR working/A_inventory.txt
     l.86-90).
   - Separating it from Starobinsky at 3σ needs σ(r) ≲ 4 × 10⁻⁴ [C: S14], below LiteBIRD's design target.
   - Its n_s is Starobinsky's, in dataset-dependent tension. Naive 1D pulls are 2.2–4.2σ against P-ACT-LB and
     0.4–2.4σ against CMB-SPA for N = 60–50; ACT's own 2D statement is "≳ 2σ" [L: B B7].
   - *20 Oct 2026, tested* (Test QG-I, `../test_qg_i_2026-10/NOTE.md` §0, §9 U1–U2; frozen, refereed):
     NEEDS-D5-EXTENSION.
     - At the record's conformal coupling D5 does not survive scalaron inflation. With the PS sector on the
       fundamental metric (the declared theory's frame), the conformal mass R_J/6 is about 80 times the GW tolerance
       at the pivot exit (X_J = 76–82), not §8's 1.02.
     - With N tied to the scalaron's own reheating (N_* = 50.3–52.2), P-ACT-LB-BK18 gives EXCLUDED at ABP's order
       and sits near the EXCLUDED/TENSION boundary with the exact Starobinsky spectrum; CMB-SPA gives CONSISTENT. The
       label follows BAO inclusion. Details in §8, route QG-I.
       - *Pointer added later on 20 Oct 2026* (Test QG-I's chains addendum, `../test_qg_i_2026-10/NOTE.md` l.20-37;
         post-run, no separate referee pass recorded; no frozen label changed). On ACT DR6's released chains EXCLUDED
         holds with the exact spectrum too, and without lensing and BAO the point is TENSION. Details in §8.
5. **Routes (§8).**
   - Ranked:
     1. QG-I, the R6 scalaron as the inflaton (2–3 days; more with the D5-during-inflation computation).
     2. QG-S, scale-free R6 agravity with the GW vacuum (5–8 days, after the vacuum test's bidoublet follow-up;
        generic under S4).
     3. QG-N, non-local a = c with a generated scale (not yet a test).
   - Closed before choosing:
     - the Planck mass from the PS field (QG-D, argued);
     - a fixed point at f₀ = f₂ (excluded by the closed λ line);
     - the spectral action's a₄, with or without a declared R² counterterm;
     - pure Weyl² gravity; matter-induced quadratic gravity;
     - asymptotic-safety boundary data; fakeons for the vacuum lock;
     - supergravity, and a strong-gravity Planck sector with a neutral adjoint fermion.
   - No route offers a test of the bundle's kinematics. QG-I offers the only test of R6, conditional on the closure
     premise in the ultraviolet and on the fakeon prescription.

## 1. What the record already says (task 1)

Read at source in this session (D) or by the record agent (A).

| item | what it says | where |
|---|---|---|
| R6 | G_{−1/2} is the minimal-gauge metric iff the curvature-squared terms are Gauss–Bonnet, G_μνR^μν ("m₀ = m₂" with an Einstein–Hilbert term) or one BGKM form factor a(□) = c(□); otherwise K4's reading fails where they dominate. No low-energy content; "The rule is conditional on the closure premise" | SPEC l.328-355 |
| Theorem D, D6, D6″ | minimal-gauge metric G_λ with (1 + nλ)/(1 + λ) = B/A at any order; λ = −(a + 4b)/(4b) for a·Ric² + b·R². The formula is known (Avramidi; de Berredo-Peixoto–Shapiro); the (P) reading is new. Degenerate Stelle gravity is in the literature but "not as the (P) point"; "Not taken in" to the paper | EXT l.242-263; EXT-L l.104-155; PAPERS.md l.317 |
| GMv4 Prop 7.4 | the volume Hessian is a DeWitt form whose parameter depends on the field variables (−½ in g, +½ in g⁻¹, −1 in frames). R6 cites it for the point that a derivative field redefinition makes the field-space metric non-ultralocal. The paper (v4) mentions the curvature-squared couplings only as one-loop measure terms (l.1158-1161) and has no statement about higher-derivative gravity as an ultraviolet theory | GMv4 l.1048-1066 (aux: 7.4), l.1088-1123; SPEC l.354-355; EXT l.256 |
| SC249 | the spectral action's a₄ is Weyl² + Gauss–Bonnet, no R²: no scalaron; "Any scalaron must come from beyond-a₄ input" | SC249 l.6-7, 36-52, 64-71 |
| an R² counterterm | correction C10 [AX/OPEN]: a finite c_R R_X² counterterm may be added; C11 [OPEN] | canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md l.32-33 |
| QG-boundary scoping | closed for the bundle. Asymptotic safety flattens the Planck potential and gives no additive quartic source. Radiative PS breaking from a flat Planck potential lands at 9.5 × 10¹⁸ GeV, 1.9 × 10⁵ m_R | QGB l.7-10, 41-98 |
| X21–X24 | X21: GW on the Majorana shape without the exchange, DEAD. X22: Majorana-direction criticality, MARGINAL, "classical scale invariance unprotected (~1e-5)", a tuning in the abandoned 12D hybrid; MM SYNTHESIS l.43: "a residual tuning of 1e-3 (gravity) to 1e-5 (KK vectors)". In the same hybrid the rank-1 (X17) critic estimated a gravity-only threshold of (M_KK/M̄)²/16π² ≈ 1.2 × 10⁻⁴ M_KK², leaving 1 part in 500. X23: the radiative reading fails. X24: asymptotic-safety boundary data are index-blind | REG l.77-92; MM SYNTHESIS l.9, 43; MM raw_agent_results.json l.108, 171-173 |
| X13, X52, H0a | gravity-induced double traces cannot orient (norm only). Fakeons and Lee–Wick do not evade the vacuum lock, which needs a Euclidean π_f < 0. Also, "A ghost Σ couples to healthy gluons, the bidoublet and gravity ... Ghosts with a Lorentz-conserving cutoff are excluded (Cline–Jeon–Moore)". H0a CLOSED (tested) | REG l.69-70, 149-150; BPN l.731-737 |
| neutral higher-derivative spin two, met before | as an obstacle, never as gravity's ultraviolet: the CM test (a Gauss–Bonnet tuning against the Stelle ghost), the KK repair ("Curvature-squared stabilisers. They bring spin-2 ghosts at M_KK"), the spectral Weyl² mode ("a Planckian ghost"), the monolith's a₄ truncation | CMT l.79-83; KKR l.224; COS l.365; GRA l.74-79, 147 |
| phase-I avenues | "HD-fakeon-krein (J = Anselmi fakeon projector) \| DEAD"; "CC-entire-kernel (entire ghost-free form factor) \| DEAD headline"; "AS-r2-coefficient ... scheme-fragile" (historical memo) | GRA l.10, 126-128 |
| Test M | PASS-SHARP with λ_h = λ_hs = λ_s = 0 and β_λh = 0 at M̄_Pl (the multiple-point condition on the light Higgs's quartic); FAIL at M_Pl (T4). Window 10^16.12–10^17.77 GeV, neither a Planck value nor Λ. Not robust to the covariant carrier (LD). H23 MODEL-BUILDING | TM l.12-13, 81; SH l.1133-1193; BPN l.801-802 |
| the GW vacuum test | INSIDE on the frozen arena (φ = 0), bands T1 [1.0331, 1.0963], T2 [1.0075, 1.1019]. Model building: exchange and scale invariance declared, and a bidoublet mass term needed on top (M3, accepted). Tolerable H mass 5.0 × 10⁻⁴ μ₀²; mediator thresholds not computed. Two referee passes, all items applied | GW l.7-9, 32-38, 62-74, 90-91, 235-301, 317-322, 347-353; GWR l.38-50, 124-178, 239-255 |
| inflation | "no inflaton" means no spectral scalar and no spectral R² inflates. An outer R² sector is OPEN (row 22; C10). An R² term at the inflationary scale "would need a dimensionless coefficient near 10⁹, far beyond what a spectral action or a loop supplies". A declared R² sector was judged "not about the bundle" | SPEC l.282; TCS l.101, 412-413; canon/PREDICTIONS_LEDGER_v94.md l.414; STN l.63-65, 533-534 |
| observability | nothing observable is bundle-only. R6's m₀ = m₂ is "the only spectrum-level statement tied to −1/2 in the record; conditional ...; not a bundle prediction" | BPR l.16-26; its working/A_inventory.txt l.86-90 |
| field-theory completions | "A strict-K2 field-theory completion, e.g. 4D asymptotically safe gravity + PS ... CLOSED as a numbers layer; open only as a consistency completion" | CGB l.158-163 |

What the record has never done (A, bottom line and table):
- in the spectral route, proposed, scoped or tested any quantum gravity as gravity's ultraviolet. That covers Stelle,
  agravity, fakeon or Lee–Wick gravity, Donoghue–Menezes, BGKM, conformal and critical gravity. Phase I's narrow
  fakeon-J and entire-kernel avenues are DEAD (historical, GRA l.126-128);
- applied R6 to a higher-derivative candidate. Its one use was on causal fermion systems: "Undetermined" (CFS
  l.516-520);
- taken a dilaton vev, or ξφ²R with the PS-breaking field, as the source of the Planck mass. Dilatons appear only as
  vacuum-shape tools (X50, X53);
- computed the protection of classical scale invariance for the GW sector.

The sister scoping `gw_derivation_scoping_2026-10/` did not exist when this note was written (last checked at 02:18 on
20 Oct), so there was nothing to stay consistent with.

## 2. The literature (task 2)

[L], from B and C; each item there carries [V] (read in the source) or [M]. The referee re-fetched the items that the
verdicts rest on (§7, and its CHECKS RUN).

| question | answer | source |
|---|---|---|
| renormalisability | Stelle: quadratic gravity is renormalisable. Power counting needs both 1/f₀² and 1/f₂² finite and nonzero, which f₀ = f₂ satisfies | B B1.1-B1.2; review 1804.09944 §3.1 |
| does m₀ = m₂ matter for unitarity or ghost treatment? | no, in every treatment checked: fakeons (1704.07728, 1801.00915, 1806.03605), Salvio–Strumia (1512.01237; 1902.09557), Donoghue–Menezes (1908.02416, 1908.04170), Lee–Wick (0704.1845), Kubo–Kugo (2308.09006), Holdom–Ren (1512.05305), PT (0706.0207). m₀ = m₂ sits at the φ → χ + graviton threshold, which matters only where ghosts can be produced. The one-loop widths differ, so the complex poles are not degenerate | B B4, B6(ii) |
| complex-pole (Lee–Wick) gravity | Modesto–Shapiro 1512.07600 and the fakeon treatment of complex poles (2503.01841) do not apply to the four-derivative R6 member, whose poles are real. They apply to the local six-or-more-derivative a = c class (§3.2) | B B4(e); C C3 |
| degenerate Stelle in the literature | 2106.04141 ("Maximal momentum GUP leads to quadratic gravity") and 2206.06756 ("The dominating mode of two competing massive modes of quadratic gravity") do treat m₀ = m₂: GUP phenomenology, not ultraviolet completions. Critical gravity (1101.1971) is the opposite limit (m₀ → ∞, m₂ → 0) | B B5 |
| what m₀ = m₂ does to observables | no gravitational slip: Φ = Ψ = −GM(1 − e^{−mr})/r at every r. 1809.05907 §2 states it for equal spin-0 and spin-2 form factors. Unobservable at m ≳ 10¹³ GeV | B B1.3-B1.4; S9 |
| RG of f₀/f₂ | not invariant. The one-loop fixed ratios sit at ω* = −5.47 and −0.0229 (ω = f₂²/(2f₀²)), i.e. on the tachyonic f₀² < 0 branch; none has f₀² > 0. In the ultraviolet f₂ → 0, while f₀ → ∞ or freezes near 4π: conformal gravity | B B3; 1705.03896; referee rc1 R4 |
| BGKM's a = c | "a special class of non-local models with f = 0 or equivalently a = c" (eq. 13). The general ghost-free a ≠ c form is their eq. 26. Biswas–Koshelev–Mazumdar allow a ≠ c with at most one healthy scalaron (1606.01250 IV.9-10). Ghost freedom with power counting needs common ultraviolet asymptotics of a and a − 3c | C C1; referee |
| non-local: what runs | only terms with ≤ 4 derivatives (and Λ, G). The divergences miss a = c: Stelle −13.3 against +7.5 at f₀ = f₂; the six-derivative model has C²:R² = −47.6 against −3. a = c is kept only as an RG initial condition (Modesto 1107.2403 eqs. 36-38; 2306.09416 §6.4) or by killer operators (1407.8036; 2104.13980) | C C2 |
| non-local unitarity | tree-level ghost-free. Loop unitarity holds with Euclidean-continued definitions (1803.08827) or fakeons (2503.01841) and fails with a Minkowski definition (2103.00353). Dressed-propagator poles are disputed (Shapiro 1502.00106). Gödel-type CTC vacua exist for many form factors (2605.01413) | C C3 |
| generating M_s | never from a physical vev. Weyl-invariant versions use a pure-gauge compensator and set M_s = M_Pl (1605.04173 §VI; 2306.09416 §6.5) | C C4 |
| generating M̄ | every perturbative route needs ξφ²R, one cosmological-constant tuning (agravity: λ_s = β_λs = 0 at the vev, eq. 44) and a light dilaton. Pure agravity cannot meet eq. 44, so s needs gauge or Yukawa couplings | C C5; B B2.4 |
| induced gravity from a GUT field | ξ = (M̄/v)², 5.9 × 10⁸ at v = 10¹⁴ GeV. Perturbativity of quadratic gravity needs f₀ξ ≲ 5. The radial mode couples with gravitational strength (van der Bij). Einhorn–Jones: a large ξ is incompatible with perturbation theory once gravity is quantised | C C6 |
| gravitational corrections to scalar masses | δm² ≈ (ξ_Φℓ M̄²/16π²)[5f₂⁴ + f₀⁴(1 + 6ξ_s)(1 + 6ξ_Φ)] (eq. 61, induced M̄) or [5f₂⁴ + f₀⁴(1 + 6ξ_Φ)] (eq. 58, fundamental M̄). Agravity's own Higgs-naturalness bound is M₂ ≲ 3 × 10¹⁰ GeV | B B2.5; C C7; referee M4 |
| fakeon inflation | consistency m_χ > m_φ/4; r = 24/(N²(2 + α)), α = m_φ²/m_χ²; n_s independent of m_χ at NLO; window 0.4 ≲ 1000r ≲ 3 at N = 60 | B B4(c), B7.3 |
| data | ACT DR6 P-ACT-LB: n_s = 0.974 ± 0.003 (2503.14452 abstract; 0.9743 ± 0.0034 to four digits via 2503.21030). P-ACT: 0.9709 ± 0.0038. SPT-3G D1 CMB-SPA: 0.9679 ± 0.0033 (2506.20707 v2 Table 1; Ellis et al. quote 0.9684 ± 0.0030). r < 0.036 (BK18). ACT puts Starobinsky "on the 2σ boundary of P-ACT-LB" | B B7; referee m14 |

ID corrections from the agents: arXiv:2112.01974 is Donoghue–Menezes, "On Quadratic Gravity" (the Ostrogradsky paper is
2105.00898). 1410.8513 is Einhorn–Jones, "Naturalness and dimensional transmutation…"; "Induced Gravity I/II" are
1511.01481 and 1602.06290 (B B4(d); C header).

## 3. What R6 does in each class [C, L, I]

### 3.1 Polynomial, four derivatives: Stelle gravity and agravity

- **The condition in four parametrisations** [C: S1, S2; L].
  - Modulo the Gauss–Bonnet density, Ric² − ½R² = ½C² − ⅙R², so R6 is c(R²)/c(C²) = −⅓.
  - Agravity: f₀ = f₂, and the quadratic Lagrangian is then −G_μνR^μν/f².
  - Theorem D: r = f₀²/f₂² = 1. Avramidi: ω = f₂²/(2f₀²) = ½ (as EXT-L l.133-134 found).
  - Anselmi–Bianchi–Piva: m_χ = m_φ, with a fundamental Einstein–Hilbert term (m_χ = M₂ = f₂M̄/√2, m_φ = M₀ = f₀M̄/√2).
- **The induced Planck mass** [C: S3, S3b; L: agravity eq. 47].
  - With a dilaton of coupling ξ and Einstein-frame curvature μ², the spin-0 masses are the roots of eq. 47, with
    m_sc² = ½f₀²M̄²(1 + 6ξ).
  - A heavy dilaton (μ ≫ m_sc) returns m₀² = ½f₀²M̄², so m₀ = m₂ at f₀ = f₂.
  - A light dilaton (μ ≪ m_sc, the tree-level flat direction of dimensional transmutation) gives m₀/m₂ = √(1 + 6ξ):
    2.6 at ξ = 1, 4 at ξ = 2.5, 35.5 at agravity's inflation example ξ ≈ 210 (B B2.2).
- **The massive residue, and whose ghost it is** [C: S8; referee M2].
  - At m₀ = m₂ the propagator is (P² − ½P⁰)[1/k² − 1/(k² + m²)]/M̄². At the massive pole the six rest-frame
    polarisations carry −G_{−1/2}, of signature (1,5).
  - The five spin-two states are the ghost: they are G_{−1/2}'s positive (traceless) directions, with the sign flipped
    by the partial fraction. G_{−1/2}'s negative (trace) direction propagates with positive norm, as the healthy
    scalaron.
  - The ghost is Stelle's. It is present at every m₀, m₂ (residue −P² at m₂), so it does not come from the fibre form's
    indefiniteness, and GR gives dynamics to the same form without a ghost. R6 neither creates nor cures it; it only
    makes the two massive residues one form.
- **No slip** [L, C: S9]. At m₀ = m₂ the two static potentials are equal at every r (B B1.4). This is unobservable at
  the masses of §4.
- **R6 is a boundary condition imposed at a stated scale** [C: S4, S5; L; referee rc1 R4].
  - Matter: every free field adds c(C²) > 0 and c(R²) ≥ 0 (heat-kernel a₂, field by field, which equals agravity
    eq. 34's matter terms). Its ratio is ≥ 0, so it moves −⅓ toward 0.
  - The same sign fact closes matter-induced (Sakharov-type) quadratic gravity as an R6 sector, with the spectral action
    (ratio 0, SC249) as one case.
  - Gravity: d ln r/d ln μ > 0 for every r > 0, so r = 1 is a crossing. At f₀ = f₂ = f the drift is 0.18–0.27 f² per
    e-fold for the PS content (GW sector plus a dilaton, with or without an L-partner of H). That is 6 × 10⁻¹¹ per
    e-fold at the inflationary f; at f = 10⁻² moving r by ln 2 takes 2.6–4.3 × 10⁴ e-folds.
  - In the far ultraviolet agravity leaves R6 for conformal gravity (B B3.4).

### 3.2 Local, six or more derivatives: G_μνP(□)R^μν [L: C C2-C3, B B4(e); I; referee S8]

- R6 at every derivative order with a polynomial form factor (for example the minimal six-derivative model of
  2104.13980 at x = ω_C/ω_R = −3) makes the spin-0 and spin-2 poles coincide pairwise. They are generically complex
  Lee–Wick pairs. Here Modesto–Shapiro (1512.07600) and the fakeon treatment of complex poles (2503.01841) apply.
- The divergences miss a = c: C²:R² = −47.6 against −3 at x = −3. The minimal finite six-derivative realisation sits at
  x = 15, not −3, unless one more killer is spent.
- Its scale problem is QG-N's (§8). No separate route is needed.

### 3.3 Non-local: BGKM's single form factor

- **a = c is a choice inside the ghost-free class** [L: C C1; referee].
  - BGKM's propagator is P²/(ak²) + P⁰ˢ/((a − 3c)k²). With a and a − 3c both entire and zero-free the spectrum is GR's,
    and nothing forces a = c. R6 selects the one-form-factor member.
  - The record's "BGKM's ghost-free condition" (SPEC l.338; EXT l.252) overstates this; see §7, U1.
- **It survives quantisation only by a condition or a tuning** [L: C C2].
  - In the super-renormalisable class only the terms with ≤ 4 derivatives run, and their divergences miss a = c.
  - a = c is then either an RG initial condition at one scale, or exact in a finite theory whose killer coefficients
    are tuned.
  - Even then, finite threshold parts of massive fields, such as the GW sector after breaking, differ between spin 0 and
    spin 2 (Shapiro).
- **Consistency is prescription-dependent** [L: C C3]: Euclidean-continued or fakeon definitions; the dressed poles and
  causality are open.
- **Scale** [L: C C4; I].
  - No construction generates M_s from a physical vev.
  - A field-dependent form factor exp H(□/(cφ²)) would trade M_s for a dimensionless c, but nothing is known about its
    consistency.
  - Finiteness, which keeps a = c, excludes the running that would generate a scale.

### 3.4 What R6 does not do

It does not choose between the classes, fix f, remove the ghost, or protect itself under running. It selects one
relation inside each class and is conditional on the closure premise extended to the ultraviolet (SPEC l.355).

## 4. Compatibility with the Gildener–Weinberg vacuum (task 3)

What the vacuum test needs and has [R]:
- no tree mass term for the PS scalars at μ₀ = Λ = 9.766 × 10¹⁴ GeV;
- classical scale invariance declared there, with its protection against the mediators not computed (GW l.317-322);
- D5 as the GW vacuum on the φ = 0 arena;
- a bidoublet mass term needed on top (GW l.62-74, 90-91);
- a tolerable H mass of m_H² < 5.0 × 10⁻⁴ μ₀², i.e. m_H < 2.2 × 10¹³ GeV, at κ_ref in T2 (GW l.295-297).

### 4a. Scale invariance

- The polynomial R6 gravity can be scale-free (§0, item 2); the non-local one has no known scale-free form.
- The whole theory is not scale-free, for a reason on the matter side (GW §6-§7):
  - the doublet that D5 leaves massless runs tachyonic;
  - holding φ = 0 needs a declared mass of PS size;
  - that mass induces an H mass of the order of the GW depth.
- Gravity cannot supply that mass without the same induced H mass. A dilaton portal λ_{φs}⟨s⟩² is a declared mass in
  scale-free form [I].
- The GW note names the follow-up that would decide the matter side (GW l.298-301). QG-S (§8) waits for it.

### 4b. Protection: the gravity side of X22

- **Size** [L, C: S12; referee M4]. In agravity the PS scalar mass is generated at one loop:
  - induced M̄ (eq. 61): δm² ≈ (ξ_Φℓ M̄²/16π²) f⁴[5 + (1 + 6ξ_s)(1 + 6ξ_Φ)] at f₀ = f₂ = f;
  - fundamental M̄ (eq. 58): the bracket is [5 + (1 + 6ξ_Φ)];
  - ℓ is a logarithm.
  - The scalaron term grows with ξ_s at fixed f, so with R6 and an induced M̄ it can dominate.
  - This has the form of the record's gravity-only threshold estimate in the 12D hybrid (MM json l.171-173).
- **Bound.** Requiring δm² below the GW tolerance gives (M₂ = fM̄/√2, GeV):

  | ξ_Φ, ℓ | fundamental M̄ | induced, ξ_s = 0.1 | ξ_s = 1 | ξ_s = 10 |
  |---|---|---|---|---|
  | 0.01, 1 | f < 2.1e-2 (M₂ < 3.7e16) | 2.1e-2 (3.6e16) | 1.8e-2 (3.1e16) | 1.2e-2 (2.0e16) |
  | 0.01, 10 | 1.2e-2 (2.1e16) | 1.2e-2 (2.0e16) | 1.0e-2 (1.7e16) | 6.5e-3 (1.1e16) |
  | 0.1, 1 | 1.2e-2 (2.0e16) | 1.1e-2 (2.0e16) | 9.4e-3 (1.6e16) | 5.9e-3 (1.0e16) |
  | 0.1, 10 | 6.6e-3 (1.1e16) | 6.4e-3 (1.1e16) | 5.3e-3 (9.1e15) | 3.3e-3 (5.7e15) |
  | 1, 1 | 5.7e-3 (9.8e15) | 5.3e-3 (9.1e15) | 3.9e-3 (6.7e15) | 2.3e-3 (4.0e15) |
  | 1, 10 | 3.2e-3 (5.5e15) | 3.0e-3 (5.1e15) | 2.2e-3 (3.8e15) | 1.3e-3 (2.3e15) |

- **Sign rule.** For ξ_Φ < 0, for example conformal coupling (−⅙ in agravity's sign), the shift is negative. It is then
  compared with the GW depth: |δm²|ρ*²/2 against 8.0 × 10⁻⁶ μ₀⁴.
  - At f = 0.01 it is 0.49 (ℓ = 1) or 4.9 (ℓ = 10) of that bound, so the bound on f is of the same size as the table's.
- **So the gravity side is harmless for f ≲ 10⁻³ to 10⁻²**, and trivially so at the inflationary f ≈ 1.8 × 10⁻⁵, where
  the shift is 5 × 10⁻¹³ to 4 × 10⁻⁸ of the tolerance over the table's parameters.
- **Strongly coupled gravity fails this bound by many orders** [I]: Holdom–Ren-type quadratic gravity, or any new
  gravitational states near M̄ with O(1) couplings. This includes the spectral action's own Weyl² sector made R6 by
  C10's counterterm (§8).
- **The dilaton portal** needs λ_{Φs} ≲ 8 × 10⁻¹¹ ξ_s [C: S12].
  - Gravity alone generates it at the size of the table's δm², so it is within the bound wherever the table's bound
    holds.
  - A small portal is therefore technically natural, but its value is still a declared input.
- **Not the gravity side's problem, but true** [L: B B2.5].
  - Agravity's own naturalness bound for the electroweak Higgs is M₂ ≲ 3 × 10¹⁰ GeV. At the inflationary
    M₂ ≈ 3 × 10¹³ GeV the gravitational shift of the light doublet is about 10⁸√ξ GeV.
  - That is far smaller than the PS-scale tachyon of GW §6. The record already carries the doublet splitting and two
    f₂Λ² tunings among its declared inputs (SH l.1292, 1297; GW l.288-289).

### 4c. The Planck scale

- **A separate PS-singlet dilaton s** [L: agravity eqs. 42-44; C C5].
  - It is K2-admissible: a gauge-neutral boson has c = +1.
  - A flat vacuum with M̄² = ξ_s⟨s⟩² needs λ_s = β_λs = 0 at ⟨s⟩, with dβ_λs/dt > 0.
    - λ_s = 0 is the cosmological-constant condition. It also absorbs the PS sector's own GW vacuum energy
      (−8.0 × 10⁻⁶ μ₀⁴ at κ_ref, T2) through λ_s(⟨s⟩) = 4|V_PS|/⟨s⟩⁴, which is numerically negligible.
    - β_λs = 0 is the extremum.
  - Pure agravity cannot meet this (its gravitational terms make β_λs > 0), so s needs Yukawa couplings to fermions.
  - Under strict K2 those fermions must have c = −1, for example vector-like (4,1,1) ⊕ (4̄,1,1) pairs [I; verified by
    the referee]. They are added fermions, a departure from BPN's H16 ("No fermions are added") and from SPEC's K3 (one
    16 per family), and they count as declared content. Agravity's mirror-sector example is not available.
  - The strong-gravity alternative of arXiv:1705.03896 §5 needs an adjoint Weyl fermion of a new group, under which the
    Higgs is neutral, to cancel its vacuum energy. That fermion has c = +1, so strict K2 excludes it [I; verified by the
    referee].
  - Inputs added: s, ξ_s, the Yukawa sector with its fermions, the portal and the tuning. The count rises.
- **The PS-breaking field as the only source of M̄: CLOSED (argued)**, as QGB closed its reading (QGB l.7-10) [C: S7,
  S13; L; I; referee S6].
  - *Premises:*
    - (i) the field is the only source of M̄: no fundamental Einstein–Hilbert term and no other ξ-coupled field;
    - (ii) a Minkowski vacuum;
    - (iii) classical scale invariance elsewhere.
  - *Argument:*
    - With M̄² = ξ_PSρ*², the Einstein-frame potential along the vacuum direction is M̄⁴λ_eff/(4ξ²). A Minkowski vacuum
      needs λ_eff = β = 0 at ρ*.
    - The GW crossing is a single zero with 2B = 0.0572 (GW l.218), so with the same field inducing M̄ it is not a
      stationary point. The Einstein-frame potential falls toward smaller fields.
  - *Why it is robust:*
    - ξ running drops out at λ = 0.
    - Gravity's own terms in β_λ at λ = 0, (ξ²/2)(5f₂⁴ + f₀⁴(1 + 6ξ)²), are ≥ 0, so they cannot cancel 2B.
    - A ξ = 0 sector of constant energy C would restore the flat-space GW condition only for C = βρ*⁴/16 > 0, and a
      classically scale-invariant sector has no stationary point with V > 0.
    - The only escape is a second ξ-coupled field, which is QG-S.
  - *Further costs:*
    - ξ_PS ≈ 0.7–2.6 × 10⁸ (S7).
    - Perturbativity of the quadratic sector, f₀ξ ≲ 5, gives M₂ ≲ 3 × 10¹⁰ (T2) to 1 × 10¹¹ GeV (T1).
    - Gravity's share of the PS quartic's running, separately, needs f ≲ 10⁻⁹ (S7).
    - The radial mode couples with gravitational strength. Einhorn–Jones call a large ξ incompatible with perturbative
      quantised gravity (C C6).
    - Trap 3: M̄² = ξ_PSρ*² ties two scales but tests nothing, because ξ_PS is free.
- **Test M's Planck-scale criticality** [I].
  - Agravity's dilaton condition (λ = β = 0 at ⟨s⟩) has the form of the multiple-point condition, but for the field that
    generates M̄.
  - Test M imposed the multiple-point condition on the light Higgs's quartic at M̄_Pl (TM l.12-13, 81).
  - Agravity therefore gives no reason for Test M's boundary condition, and Test M stays fragile (T4, LD).

## 5. The programme's screens (task 4)

| screen | polynomial R6 (agravity at f₀ = f₂) | local / non-local R6 (a = c) | dilaton for M̄ | PS field for M̄ |
|---|---|---|---|---|
| strict K2 (SPEC l.91-141) | passes: graviton, massive spin two, scalaron are neutral bosons (c = +1); no gravitino is needed | passes | passes; its Yukawa partners must have c = −1 (added fermions) | passes |
| H0a (BPN l.150-151, 731-737) | violated with Feynman's prescription; met in the fakeon reading (below) | tree-level ghost-free (non-local); complex pairs need a prescription (local); dressed poles contested | — | — |
| Trap 1 (R1) | not triggered by Trap 1's mechanism: the ghost is Stelle's, generic to quadratic gravity (§3.1); health rests on the prescription (H0a row) | — | — | — |
| Trap 2 (R2) | not triggered: gravity is shape-blind (X13: a norm term cannot orient) | same | the portal is a norm term | same |
| Trap 3 (R3) | m₀ = m₂ (or √(1 + 6ξ)) relates unmeasured masses, unless the scalaron inflates (QG-I: r = 2(1 − n_s)²) | no measured pair | — | hit (§4c) |
| S4 genericity | generic except the one relation f₀ = f₂ | generic except a = c | generic | generic |
| R5 input count | f is new (R6 removes the second coupling); M̄ needs §4c. In QG-I, 1/(6f²) ≈ 5 × 10⁸ is TCS l.412-413's "coefficient near 10⁹": a declared input, technically natural since β_f is O(f⁴); for inflation (J9) it replaces a declared inflaton by the R6 scalaron | M_s, the form factor's shape, and c if generated | up | flat at best (ξ_PS for M̄) |

- **H0a, read carefully** [R, I; referee S1].
  - The record closed "H0a dropped: accept ghosts" on more than the vacuum lock. BPN l.735-736 adds that a ghost
    coupled to gravity is an ingredient of vacuum decay, and that "Ghosts with a Lorentz-conserving cutoff are excluded
    (Cline–Jeon–Moore)". That bears on any negative-energy ghost coupled to gravity, the spin two included.
  - How each prescription fares against it:
    - A fakeon spin two is never on shell, so it evades vacuum decay. H0a's wording asks for no ghosts "among the
      propagating modes around the vacuum", and a fakeon is not one.
    - The indefinite-metric reading with positive energy (Salvio–Strumia) evades vacuum decay but not the unitarity
      problem.
    - Donoghue–Menezes's unstable ghost needs its own argument against Cline–Jeon–Moore before it can be offered.
  - This is a reading of the premise; the author may count any prescription-dependent ghost as a violation.
- **H7** (BPN l.173-178, 482-487, 784, 827-828) [referee M3].
  - R6's sector is the first higher-derivative spin two proposed as gravity's ultraviolet. Like the neutral massive spin
    two the record met before (§1: CM test, KK repair, the spectral Weyl² ghost, the monolith), it is neutral.
  - It drops one of H7's premises, BDGH's "at most two derivatives", but only for the neutral graviton. It supplies no
    Pati–Salam-charged spin two, which is what the door asks for: H6's second way needs PS acting on V, hence charged
    gravitons.
  - Its degenerate massive multiplet carries the indefinite form −G_{−1/2} on rest-frame tensors [C: S8]: a rotation
    and Lorentz multiplet, not a compact so(6) multiplet.
  - H7 therefore stays UNTESTED, of low value (proposed record line: §7, U4).

## 6. Scope and limits

- **Scoping only.**
  - S1–S3, S8, S9 and S13 are identities. S4 is a sign argument. S5 uses published coefficients.
  - S7, S10–S12 and S14 are order-of-magnitude estimates. Their coefficients (ℓ, normalisations) are bracketed, not
    computed.
- **Conditional throughout.** Everything that uses f₀ = f₂ or a = c inherits R6's dependence on the closure premise
  extended to the ultraviolet. Nothing here argues for that extension.
- **One loop, flat space.**
  - The RG statements are one-loop.
  - The masses and the residue are flat-space. On de Sitter the closure's O(Λ) terms are not isotropic (GMv4
    Rem 4.7(b)). That matters only inside QG-I, where ABP's treatment is used as published.
- **The vacuum test** is used as it stands at 01:29 on 20 Oct: two referee passes, all items applied, uncommitted.
- **Literature** comes from two agent reports. Only their [V] items are used for verdicts, and the referee re-fetched
  the ones this note relies on.
- **Out of scope:** the mediators' thresholds and the derivation of the exchange (the sister scoping's subject); the
  electroweak hierarchy beyond the remark in §4b.

## 7. Referee and dispositions

Referee: `working/referee.txt` (20 Oct), with `working/referee_checks/` (`rc0` reproduces this note's run 3 byte for
byte; `rc1` is the referee's own code, R1–R8). It found 4 MUST-FIX, 9 SHOULD-FIX and 15 MINOR items, all accepted.

| item | disposition |
|---|---|
| M1, QG-AS is a λ test (Theorem D makes ω = ½ ⟺ λ_eff = −½; SPEC l.179-180 files fixed-point selections of −½ as forms of the closure) | Accepted. QG-AS moved to the closed table as excluded by the closed λ line; dropped from §0; routes re-ranked. The perturbative fixed-ratio fact stays in §2 as literature. |
| M2, the massive residue is not "Trap 1"; the five ghost states are G's positive directions | Accepted. §3.1 rewritten: the ghost is Stelle's, present at every m₀, m₂; R6 only makes the two residues one form. §5 Trap 1 row changed. |
| M3, U4 contradicts the record (neutral higher-derivative spin two met before) | Accepted. U4 and §5's H7 bullet rewritten; §1 gains a row listing the earlier instances (CM test, KK repair, spectral Weyl², monolith). |
| M4, the protection bound dropped the scalaron term | Accepted. Run 4 adds eqs. 61 and 58 with both terms, and the sign rule for ξ_Φ < 0. The bound is now f ≲ 1.3 × 10⁻³ to 2.1 × 10⁻² (M₂ ≲ 2.3 × 10¹⁵ to 3.7 × 10¹⁶ GeV) (§0, §4b, QG-S). S12's comment is corrected. |
| S1, the H0a reading omitted Cline–Jeon–Moore | Accepted (§5, §1 row, §0 item 1). |
| S2, the λ_eff family bullet | Accepted. Deleted from §3.1; S2's printout reduced to the identity and Theorem D's stated special cases (run 4). |
| S3, QG-I's data test has little power | Accepted. The expected data label stated; one N rule and one statistic frozen in the sketch; the data prior raised (EXCLUDED is out of reach); "next generation" reworded with σ(r) ≲ 4 × 10⁻⁴ (S14). |
| S4, QG-I's history checks miss record criteria | Accepted. TCS's criteria added (2H² against the GW tolerance, H against M_s/2, T_max against m_R; S11); ξ per multiplet; T_RH ~ 5 × 10⁹ GeV is "untested", not failed; the D5-during-inflation computation re-costed; the history prior lowered. |
| S5, QG-S is generic under S4 | Accepted (§8 summary table and route). |
| S6, QG-D's premises and robustness | Accepted. Premises (i)–(iii) and the robustness facts stated (§4c, S13); labelled CLOSED (argued); the hybrid sent to QG-S. |
| S7, missing record entries | Accepted. The phase-I memo, C10 (with a closed-table row: R6 imposed by C10 puts m₀ = m₂ at f = √(10/3) g ≈ 1, failing §4b), TCS l.412-413 (§5 R5 row), and H16/K3 for the dilaton's fermions (§4c). |
| S8, the local six-derivative a = c class | Accepted (§0 item 1, §2, new §3.2). |
| S9, stale GW citations and the "declared input (ii)" wording | Accepted. Re-pinned to the 01:29 version; the record's wording adopted (SH l.1292, 1297); the second pass cited. |
| m1 | Accepted: the 1-in-500 gravity threshold attributed to the rank-1 (X17) critic in the same hybrid; X22's own figures quoted. |
| m2 | Accepted: ω* = −5.47 and −0.0229 with this note's ω. |
| m3 | Accepted: √1261 = 35.5. |
| m4 | Accepted: Test M's condition is on the light Higgs's quartic (TM l.12-13, 81). |
| m5 | Accepted: m_sc for agravity's eq. 47 parameter; m_χ kept for ABP's spin two; 1809.05907 described by its form factors. |
| m6 | Accepted: [L, I] on the asymptotics clause; the pulls marked naive 1D; "refinement" for U2; Calcagni et al.'s RG-invariance claim added. |
| m7 | Accepted: M₂ ≲ 3 × 10¹⁰ to 1 × 10¹¹ GeV from f₀ξ ≲ 5, kept apart from S7's f ≲ 10⁻⁹. |
| m8 | Accepted: λ_s = 0 named as the cosmological-constant condition, absorbing the PS sector's GW energy. |
| m9 | Accepted: U3 states that R6 is imposed at a stated scale, as a crossing; U5 adds "with a fakeon spin two". |
| m10 | Accepted: the k_tr = M₂ row is marked as this note's own idea, dismissed [I]. |
| m11 | Accepted: GMv4's measure-term mention noted (§1). |
| m12 | Accepted: "c = −1" throughout. |
| m13 | Accepted: QG-N has a kill condition and is called "not yet a test". |
| m14 | Accepted: data provenance in §2 and in QG-I's frozen inputs. |
| m15 | Accepted: aliases added; K2N's SUSY row cited as l.334. |

**Proposed record updates (not applied; a later record turn):**
- **U1 (BGKM's a = c).** SPEC l.338 and EXT l.252 call a(□) = c(□) "BGKM's ghost-free condition"; EXT-L l.149 says
  "Ghost-free class"; the brief said "the class of ghost-free infinite-derivative gravity". Proposed wording: "BGKM's
  'special class' with one shared form factor (their eq. 13). Ghost freedom alone allows a ≠ c (their eq. 26), and R6
  selects a = c" (C C1; verified by the referee).
- **U2 (fundamental against induced; a refinement).** SPEC l.335-337 and EXT l.251: add "with a fundamental
  Einstein–Hilbert term, or a dilaton heavier than the scalaron. With an induced Planck mass and a light dilaton,
  f₀ = f₂ gives m₀/m₂ = √(1 + 6ξ)" (§3.1).
- **U3 (R6 under running).** SPEC l.349-355: add "R6 is not RG-invariant and must be imposed at a stated scale:
  d(f₀²/f₂²)/d ln μ > 0, so f₀ = f₂ is a crossing, with a drift of O(f²/16π²) per e-fold. In the local and non-local
  higher-derivative classes it is exact only in a finite, killer-tuned theory, and otherwise an RG initial condition"
  (§3).
- **U4 (H7).** BPN l.482-487: add "R6's sector is the first higher-derivative spin two proposed as gravity's
  ultraviolet. Like the neutral massive spin two met before (CM test, KK repair, the spectral Weyl² ghost), it is
  neutral, so H7, which needs Pati–Salam-charged spin two, is unchanged."
- **U5 (inflation).** SPEC l.282 (J9): add a pointer saying that an outer R6 scalaron is OPEN and gives r = 8/N²
  conditionally, with a fundamental Einstein–Hilbert term and a fakeon spin two (§8, QG-I).
  - *20 Oct 2026: amended and applied* (Test QG-I, `../test_qg_i_2026-10/NOTE.md` §9 U5). "Is OPEN" became "is OPEN
    only with a PS curvature coupling away from the spectral conformal value (a declared input), PS broken during
    inflation by Hubble-induced terms (the D5-during-inflation computation, not done), and a leptogenesis history
    below 5 × 10¹⁰ GeV (not done)". The pointer is in SPEC J9 in that form, marked *20 Oct*. U1–U4 above are still
    not applied.

## 8. Routes, ranked (task 5)

Ranked by expected information per working day, after the screens of §5. "Prior" is my estimate that the frozen test
gives the outcome that keeps the route alive [I]. Costs include writing the protocol, the run and one referee pass.

**Closed or settled before any route is chosen:**

| idea | status | source |
|---|---|---|
| QG-D: the Planck mass from the PS-breaking field alone | CLOSED (argued): a field that induces M̄ needs λ = β = 0 at its vev; the GW crossing has 2B = 0.0572; premises and robustness in §4c. A one-day frozen check on the vacuum test's own potential could confirm it; not recommended, because the argument is general | §4c; S7, S13 |
| QG-AS: a fixed point of the curvature-squared couplings at f₀ = f₂ | excluded by the closed λ line: Theorem D makes ω = ½ ⟺ λ_eff = −½, and the record files fixed-point selections of −½ as forms of the closure. The perturbative answer (no fixed ratio with f₀² > 0) stays in §2 as literature | referee M1; SPEC l.179-180; B B3.2 |
| the spectral action's a₄ as gravity's ultraviolet | CLOSED: Weyl² + Gauss–Bonnet, no R² (f₀ = ∞), so λ_eff = −¼ and R6 fails | SC249 l.36-52; SPEC l.343-348; S2 |
| the spectral action plus C10's declared R² counterterm, tuned to R6 | closed by §4b [C, I]: c_R = −c(C²)/3 puts m₀ = m₂ at the spectral Weyl² scale, with f = √(10/3) g ≈ 1 (from α₀ = −3f₀/(10π²), f₀ = π²/(2g²)), far beyond f ≲ 0.02. The record has not fixed the Weyl² sign either | canon CONSTRUCTION_CORRECTIONS l.32; COS l.365; referee S7 |
| pure Weyl² (conformal) gravity | excluded by R6 itself (λ_eff = −¼; conformal direction null); also the far ultraviolet of agravity | SPEC l.340, 346-348; B B3.4 |
| matter-induced (Sakharov-type) curvature-squared terms | fail R6 for every content: ratio ≥ 0 against −⅓ | S4 [C] |
| asymptotic-safety boundary data; radiative PS breaking from a flat Planck potential | CLOSED (tested): λ_s squeeze; CW scale 1.9 × 10⁵ off | QGB l.41-98; X23, X24; H24† |
| fakeons or Lee–Wick to evade the vacuum-shape lock | CLOSED (tested); a different use from the gravitational ghost here | X52; BPN l.731-737 |
| phase-I gravity avenues (fakeon-J, entire kernel) | DEAD (historical) | GRA l.126-128 |
| supergravity, or any gravitino-carrying ultraviolet | CLOSED by strict K2 | SPEC l.103-106; K2N l.334 |
| a strong-gravity Planck sector with a neutral adjoint fermion (1705.03896 §5) | excluded by strict K2 [I; verified by the referee] | §4c |
| Test M's transition scale read as the R6 mass (k_tr = M₂, f ≈ 0.008–0.34) | this note's own idea, dismissed [I]: H23 is MODEL-BUILDING, Test M is fragile (T4) and not robust to the covariant carrier (LD), and agravity gives no reason for its condition (§4c) | SH l.1143-1193; BPN l.801; S10 |
| H7 through the R6 sector | no change: the sector is neutral (§5) | BPN l.482-487 |

**The open routes:**

| rank | route | prior | cost | establishes | genericity (S4) |
|---|---|---|---|---|---|
| 1 | QG-I: R6 scalaron inflaton, fundamental Einstein–Hilbert term | ~0.25 (data ~0.95, history ~0.25). *Tested 20 Oct 2026 (Test QG-I): NEEDS-D5-EXTENSION; see the route's dated notes.* | 2–3 days; +3–5 days with the D5-during-inflation computation | a registered r = 2(1 − n_s)², n_T = −1/N², and whether an admissible history exists | R6-specific in r; Starobinsky's in n_s |
| 2 | QG-S: scale-free R6 agravity + K2-admissible dilaton + GW vacuum | ~0.2 | 5–8 days, after the GW bidoublet follow-up | whether every scale can be generated with R6 gravity; best outcome MODEL-BUILDING | not a bundle test (generic except m₀/m₂) |
| 3 | QG-N: non-local (or local six-derivative) a = c with a generated M_s | < 0.1 | not yet a test: a construction of weeks comes first | a construction | generic except a = c |

### Route QG-I (rank 1): the R6 scalaron as the inflaton, with a fundamental Einstein–Hilbert term

- **Premises.**
  - R6 applied to an ultraviolet R + R² + C² sector, so m_χ = m_φ (§3.1);
  - the spin two is a fakeon (ABP), and the scalaron is the inflaton;
  - the Planck mass is a fundamental Einstein–Hilbert term, so the route is not scale-free.
- **Prior, about 0.25.**
  - The data part survives (~0.95). Its label is essentially known from S14: TENSION against P-ACT-LB, CONSISTENT
    against CMB-SPA. EXCLUDED is out of reach for N = 50–60 (ACT: "on the 2σ boundary").
    - *Correction, 20 Oct 2026* (Test QG-I, `../test_qg_i_2026-10/NOTE.md` §0, §3, §9 U2). With N tied to the
      scalaron's own reheating (T_RH = 1.7 × 10⁸ to 4.7 × 10¹⁰ GeV inside the Higgs window), N_* = 50.3–52.2.
      P-ACT-LB-BK18 then gives EXCLUDED at ABP's order (s = 3.3–3.7), but the point is near the EXCLUDED/TENSION
      boundary with the exact Starobinsky spectrum (2.9–3.3 inside the Higgs window); ACT's chains decide. CMB-SPA:
      CONSISTENT. The label follows BAO inclusion. EXCLUDED is reached because the scalaron's own reheating puts N_*
      at the low end of the N = 50–60 used here.
      - *Pointer added later on 20 Oct 2026* (Test QG-I's chains addendum: `../test_qg_i_2026-10/NOTE.md` l.20-37,
        `working/chains_addendum.txt`; post-run, no separate referee pass recorded). This is the chains evaluation the
        note above defers to. On P-ACT-LB-BK18, B1b has s = 3.81 ± 0.09 at ABP's order and 3.25–3.40 with the exact
        spectrum, so EXCLUDED holds; the frozen approximation was lenient by 0.2–0.25. Inside the Higgs window every
        point is EXCLUDED with a Gaussian tail (3.12–3.50); on the chains' measured shape B3 sits at the edge (3.005),
        and at the 1σ heavy-tail shape the s = 3 crossing is back inside the window (ξ_BD ≈ 0.27). Without lensing and
        BAO (P-ACT-BK18) B1b is TENSION (2.11–2.16), so only CMB-SPA, which has no released chain, gives CONSISTENT.
        No frozen label changes, and neither does the verdict.
  - The history part is narrow (~0.25; below).
- **What it would establish.**
  - A registered, R6-specific prediction, r = 2(1 − n_s)² against Starobinsky's 3(1 − n_s)², with n_T = −1/N².
    Separating the two at 3σ needs σ(r) ≲ 4 × 10⁻⁴ (S14), below LiteBIRD's design target (δr < 10⁻³). So it would be
    registered now and decided only beyond the next generation.
  - Inflation with one parameter, f ≈ 1.8 × 10⁻⁵ fixed by A_s, and no new field, where the record has "no inflaton".
- **Kill conditions.**
  - No admissible history (below);
  - later, a measured r away from 2(1 − n_s)².
- **Frozen kill-test sketch.**
  - *Inputs:*
    - ABP's eq. 7.3 (r, n_T) and n_s = 1 − 2/N at their stated order, with α = 1;
    - N from the frozen history's reheating temperature by the standard Starobinsky e-fold formula (one N rule);
    - the published 2D P-ACT-LB-BK18 (n_s, r) likelihood, with the version named (2503.14452/2503.14454); CMB-SPA
      (2506.20707 v2) reported;
    - one statistic: the confidence level of the predicted point.
  - *Checks:* reproduce ABP's window ends (α = 16, α → 0); reproduce Starobinsky's 1 − 2/N and 12/N².
  - *Labels:* CONSISTENT (< 2σ), TENSION (2–3σ), EXCLUDED (> 3σ). The expected label is reported in advance from S14.
  - *History checks* (the test's information; each with a pass condition; ξ fixed per multiplet: one for H, one for the
    bidoublet, whose doublet is the light Higgs):
    - **PS through inflation** (SPEC l.285-286; TCS l.92, 367-370).
      - With conformally coupled PS scalars (the spectral value, TCS l.368), the inflationary mass +2H² is 1.02 times
        the GW tolerance on the plateau (S11). A pre-inflation D5 vacuum therefore survives only marginally. TCS's
        cruder criterion, H < M_s/2 (TCS l.368-369), passes at H/(M_s/2) = 0.43, with M_s = 7.2 × 10¹³ GeV taken from
        the GW radial curvature (GW §6), not TCS's spectral value.
        - *Correction, 20 Oct 2026* (Test QG-I, `../test_qg_i_2026-10/NOTE.md` §0, §4a, §9 U1). With the PS sector
          on the fundamental metric (the declared theory's frame), the conformal mass R_J/6 is about 80 times the
          tolerance at the pivot exit (X_J = 76–82). D5 does not survive scalaron inflation at conformal coupling, and
          TCS's H < M_s/2 fails by a factor of about 3.8 (H_J/(M_s/2) = 3.76–3.88). The 1.02 above (S11's printout)
          compared the Einstein-frame H with an unrescaled tolerance, and the 0.43 used the Einstein-frame H.
      - With ξ of the destabilising sign (−12ξH² in agravity's convention, ξ > 0), PS breaks during inflation instead.
        The direction chosen is then a vacuum-selection computation (J3/H13) with Hubble terms: scoped out of the
        2–3 days, or +3–5 days.
    - **Reheating against the record's histories** (testBAU l.115-117, 262-267).
      - Scalaron decay gives T_RH ≈ 5 × 10⁹(1 + 6ξ) GeV (S11), with ξ the bidoublet's. At the conformal value the
        tree-level decay vanishes.
      - The record's passing histories were tested at T_RH = 10¹² GeV (H2) and with a thermal start at
        T_g = 3.5 × 10¹² GeV (H1). They are "declared, not a bracket of all histories" (testBAU l.267), so lower T_RH
        is untested, not failed.
    - **No restoration** (TCS l.355-365, 92): T_max = c(T_RH²HM̄)^{1/4}, c = 0.449, against m_R (S11).
      - T_RH = 10¹² GeV (ξ ≈ 34, H2-like) gives T_max = 0.67 m_R: passes.
      - T_RH = 3.6 × 10¹² GeV (ξ ≈ 120, the H1 start) gives 1.27 m_R: fails unless T_c is computed.
      - The admissible window is therefore narrow, near ξ ≈ 30–35.
        - *Correction, 20 Oct 2026* (Test QG-I, `../test_qg_i_2026-10/NOTE.md` §4b, §4d, §9 U3). ξ ≈ 30–35 lies
          outside the record's Higgs window (TCS §3.3, "The Higgs through inflation and reheating": ξ_BD ∈ [0.1, 1.7],
          conformal at +1/6) in both signs: ξ_BD ≈ −33 makes the Higgs tachyonic during inflation, and ξ_BD ≈ +33.5
          exceeds the upper end. Inside the window T_RH ≤ 4.7 × 10¹⁰ GeV, below every tested leptogenesis history.
    - **The ℤ₂ strings:** with PS broken before or during inflation they are diluted, so BPR's conditional defect handle
      is absent in this history.
  - *Cost:* 2–3 days without the D5-during-inflation computation; +3–5 days with it.
- **Screens.**
  - K2 ✓.
  - H0a only in the fakeon reading.
  - S4: R6-specific in r.
  - R5: down for J9 only; 1/(6f²) ≈ 5 × 10⁸ is a declared input (TCS l.412-413).
- **Scale-free variant (not proposed separately).** With a light dilaton, α = 1 + 6ξ_s. If ABP's single-field bound
  carries over to the two-field case, which is unchecked, it needs ξ_s < 2.5 (S14). That belongs in QG-S.

### Route QG-S (rank 2): scale-free R6 agravity with a K2-admissible dilaton and the GW vacuum

- **Premises.**
  - Agravity at f₀ = f₂, imposed at M₂, where the drift is negligible;
  - M̄ from a PS-singlet dilaton s, whose Yukawa partners are added fermions with c = −1 (strict K2);
  - the PS sector without tree masses, as in the vacuum test;
  - the spin two a fakeon.
- **Prior about 0.2.**
  - The gravity-side protection should pass for f ≲ 10⁻³ to 10⁻² (§4b).
  - The obstacles are GW's bidoublet (M3) and the K2-restricted dilaton sector.
- **What it would establish.**
  - Whether "every scale is generated" can hold with an R6 quantum gravity, with the gravity side of X22 closed by
    numbers.
  - **Not a bundle test under S4** (SPEC l.359-361). Its R6 content, m₀/m₂ = √(1 + 6ξ_s), is unobserved, and each
    label would be the same for generic agravity with PS. The best outcome is MODEL-BUILDING: a consistency check.
- **Kill conditions.** Any one of:
  - no K2-admissible content in which the dilaton's double criticality (λ_s = β_λs = 0, dβ/dt > 0) exists with
    perturbative couplings;
  - induced PS masses outside the tolerance (both terms of eq. 61, with the sign rule) for every admissible
    (f, ξ_s, ξ_PS);
  - the GW bidoublet follow-up shows no scale-free resolution of M3;
  - if the scalaron/dilaton system inflates, ξ_s ≥ 2.5 (only if ABP's bound transfers).
- **Frozen kill-test sketch.**
  - *Inputs:*
    - agravity's one-loop RGEs (eqs. 21-34, copied in B B2.3), with the dilaton sector added to the vacuum test's
      engine (`rankone_orientation_2026-10/working/ro_common.py`, used unchanged);
    - scans: f ∈ [10⁻⁶, 10⁻¹], ξ_s ∈ {0.1, 1, 10}, ξ_PS ∈ {conformal, 0, 1};
    - a minimal Yukawa sector for s with c = −1 partners.
  - *Runs:* from M̄ down to μ*.
  - *Outputs:*
    - δm_H², δm_φ² and λ_{Φs} at μ*;
    - D5 first flat, and the GW point with the gravitational terms added;
    - existence of the dilaton's double zero.
  - *Labels:* COMPATIBLE (MODEL-BUILDING), PROTECTION-FAILS, NO-DILATON-VACUUM, BLOCKED-BY-M3.
  - *Cost:* 5–8 days. Start only after the vacuum test's bidoublet follow-up (GW l.298-301).
- **Screens.**
  - K2 ✓, with the c = −1 partners.
  - H0a in the fakeon reading.
  - S4 generic.
  - R5 up.

### Route QG-N (rank 3): non-local or local higher-derivative a = c with a generated scale

- **Premises:** a = c (BGKM, or the local six-derivative class), with the scale tied to the GW vev through a
  field-dependent form factor, M_s = √c⟨Φ⟩.
- **Prior below 0.1.** There is a structural tension: a = c needs finiteness or an RG initial condition, while a
  generated scale needs running. Nothing is known about the consistency of a physical-field form factor (§3.3).
- **What it would establish:** a tree-level ghost-free (non-local) or Lee–Wick (local), R6-compliant, scale-free
  gravity. Expected outcome: MODEL-BUILDING, because a = c is held by a condition or a tuning.
- **Kill condition:** no physical-field form factor with tree-level ghost freedom whose one-loop divergences respect
  a = c without tuned killer coefficients.
- **Not yet a test.** The first step is the construction, the one-loop structure with a field-dependent form factor,
  which takes weeks. Not recommended before QG-I and QG-S.
