# The total one-loop tilt of η_eff on the rank-one orbit, mass-independent reading

*18 Oct 2026. Brief (from the commissioning session): "Compute, as a frozen test, the TOTAL one-loop tilt of eta_eff on the
rank-one orbit (D5 vs the maximally entangled point E) in the mass-independent reading: the spectral action taken as an
MS-bar boundary condition at the cutoff Lambda, with no Lambda^2 terms."*

- **Files.**
  - Frozen protocol: `working/RO_FROZEN.txt`. Besides the frozen text it holds:
    - the pre-freeze observations O1–O4 and the pre-run corrections C1–C3;
    - two reported-only additions, A1 and A2;
    - the post-run notes N1–N4 and the post-referee notes R1–R6.
  - Common module: `working/ro_common.py`. P2's engine class is copied verbatim; the only addition is a `bare` switch.
  - Cited runs, all run 1. Each has `*_run1_output.txt` and `*_run1.json`:

    | script | checks | note |
    |---|---|---|
    | `working/ro_q1_structure.py` | 32/32 at the script's tolerances | 31/32 at the frozen ones (R2) |
    | `working/ro_q2_fixed_order.py` | 7/7 | |
    | `working/ro_q2b_flip.py` | addition A1 | |
    | `working/ro_q3_rg.py` | 2/3 | the step-halving tolerance failed (N1) |
    | `working/ro_q3b_quat.py` | addition A2 | |

  - Referee: `working/referee.txt`, with checks r1–r8 in `working/referee_checks/`.
- **Origin.** The bidoublet-tilt note (`notes/bidoublet_tilt_2026-10/NOTE.md` §6, l.273-282). In a mass-independent
  reading, "The sign of that total is not known" (l.279).
- **Tags:** [R] record, [C] computed here, [C, ref] computed by the referee, [A] derived here, [I] inference.

## 0. Result

- **Verdict (frozen rule): POSITIVE** [C; C, ref]. In the mass-independent reading the total one-loop tilt on the
  rank-one orbit favours D5.
  - **Fixed order** (the verdict quantity), at Test M's scales:
    - η_eff > 0 in all 12 frozen cases: matching scale μ₀ = Λ/2, Λ or 2Λ; bidoublet base mass a = 0 or σ; w = M_N or
      w = m_R;
    - the values run from +0.027 to +0.075 (0.06–0.17 b);
    - at the reference point (μ₀ = Λ, w = M_N, a = 0), η_eff = +0.0426 = 0.097 b;
    - the referee reproduced all 12 values to 5e-17 with its own generators and its own D_E.
  - **RG-improved check**: positive at both frozen points, in both coordinate choices and for both base masses.
    - At (t_M, w = M_N) the values are +0.038 to +0.051; at (t_R, w = m_R), +0.060 to +0.083.
    - The renormalised run is the consistent one-loop resummation. It lies 19–35% above the fixed order (§4).
  - **D5 is the minimum of the whole orbit.** In all 12 cases the one-loop V(δ) increases strictly from D5 to E.
- **The gauge sector carries the sign** [C; A; C, ref].
  - **In Landau gauge, the vector box.** At the reference point the vector box gives +0.0258 (61%) and the bidoublet box
    +0.0167 (39%).
  - **Gauge independence.** In R_ξ the shares of vectors, eaten Goldstones and ghosts change strongly with ξ, but their
    sum is ξ-independent to 1e-15 for ξ = 0–10 [C, ref r6].
  - **It is positive on its own in every case.**
    - It rests on a group-theory inequality at log level, tr m⁴_V(D5) = 33/64 > tr m⁴_V(E) = 15/64. The leading log is
      (27/512π²) ln(μ₀²/w²), with a positive finite part of +0.0057.
    - It changes sign only if the U(8)-symmetric boundary condition sits below 0.59 w. The total changes sign below
      0.54 w (a = 0) or 0.68 w (a = σ). At Test M, Λ = 6.6 M_N = 22 m_R.
  - **So the sign does not need the complex bidoublet.** A quaternionic bidoublet gives no φ tilt (bidoublet NOTE §7).
    The total is then the gauge sector alone: +0.0258 at fixed order, or +0.0376 in the renormalised RG run (A2).
- **The mass split and the legs cancel at the vacuum** [A; C; C, ref].
  - **They are one field rescaling.** P2's favourable decuplet–sextet split (T2(a)) and the unfavourable gauge legs
    (T2(b); "the legs oppose the vector box", P4 l.301-302) both come from H's Casimir operator, one in the mass term and
    the other in the quartic.
  - **Why they cancel.** A field rescaling leaves V unchanged at a stationary point. On the linear arena every radially
    stationary rank-one point is stationary, because the gradient of a U(8)-invariant potential at a rank-one H is
    proportional to H.
  - **So** η_split = −η_legs, with 16π² dη_legs/dt = 48 g² Q for any U(8)-invariant tree potential, in any gauge.
    - Checked here on five quartics.
    - The referee checked six, including a non-polynomial one.
    - An exactly rescaled flow reproduces the renormalised one to 3e-14, so the cancellation holds to all orders
      [C, ref r8].
  - **Each is the largest single piece**: ±0.072 (±0.16 b) at the reference point with the spectral Q = b.
  - **P2's renormalised bookkeeping left out the mass term.** P2's "entangled by 1%" (l.187-188) compared the quartic at
    fixed norm without it; here that bookkeeping gives −0.029. P2's bare-coordinate answer, "the vector box alone
    decides" (l.188-189), is the vacuum answer.
- **The fermion and pure-H loops are U(8)-invariant at the boundary** [C; C, ref].
  - At Λ their β pieces do not depend on δ (to 5e-16).
  - At the tree vacuum the H-Hessian spectrum and the Majorana singular values are the same at D5 and E (to 8e-16).
  - Below Λ the pure-H loop of the running potential tilts at next-to-leading log, by at most 1e-2 with either sign. It
    is reported, not added (N3, N4, R4).
- **The bidoublet box, read as one RG step, matches the bidoublet note** [C; C, ref].
  - With the record's normalisation, the 80-field engine's φ loop gives 16π² dV/dt = t²/4 + 2|G_(1,3)|² on random H of
    rank 1–8 (to 7e-16).
  - That is δc₃ = L/16π² and δγ = −L/128π² (bidoublet NOTE §0), and 16π² dη/dt = −1.
- **A normalisation finding** [C; A; C, ref].
  - **The slip.** P2's complex-bidoublet engine kept yD = g/√2 from its quaternionic basis (`p2_t3_run.py` l.44, l.47;
    `p2_t3_ew.py` l.131, l.134). The record's φ kinetic term needs yD = g.
    - With yD = g the record's D_E reproduces the engine's spectrum to 1e-15. The referee's continuous fit gives
      yD/g = 1.0000000000.
    - With g/√2 no mapping works; the best is off by 3.5–4%.
  - **Consequences.**
    - That engine's portal is half the record's: tree up-type mass² w²/4, not w²/2.
    - So the bidoublet-tilt referee's M11 is wrong about P2's 0.56 (bidoublet NOTE l.106).
    - The bidoublet note's own numbers used the record's σ and are unaffected. The 76-field quaternionic engine is
      correctly normalised.
- **The cutoff reading is unchanged** [C; C, ref]. Under a positive momentum-space cutoff the Λ² gauge term, −0.414
  (−0.95 b) at Test M, still dominates. Including the cutoff's own log-level vector term, the total is −0.377.
- **What it means** [I].
  - **The setting.** The rank-one orbit of the linear arena, with the declared sector at its U(8)-symmetric point and
    its mediators heavy (M_X ≫ w).
  - **Each reading has a definite answer.** Ordinary one-loop gauge dynamics orients the vacuum to D5 in the
    mass-independent reading and to E under a positive momentum cutoff.
  - **So at that point the bit is the choice of reading**, a single matching datum, as P2 said ("a scheme-dependent UV
    datum", l.40-42). The reading used in ordinary NCG phenomenology gives the SM orientation.
  - **Size.** The loop's tilt is about 0.1 b. A declared tilt of the opposite sign that is larger would override it.
  - **Not addressed:**
    - rank-one selection (the Li sign; conditions (ii)–(iii));
    - boundedness (iv);
    - the cone arena;
    - three families and the (15,2,2);
    - two loops.

## 1. What was frozen

- **The quantity** [R; A]. η_X := 4[V_X(E) − V_X(D5)]/w⁴ at the tree vacuum, for each piece X (RO_FROZEN D2). This is the
  bidoublet note's normalisation (BT_FROZEN D5).
  - H is mass-valued, and w is the Takagi value at D5.
  - δ = x²y², with ‖P_(6,1,1)H‖² = δ|H|² (ITER_04 l.422-425).
  - b = 1/(8g²).
  - η > 0 selects D5: the window theorem's condition (i) (ITER_05 l.244).
  - V_X(δ) is also tabulated on δ ∈ {0, 1/40, …, 1/4}.
  - **Why the vacuum.** The window theorem states its conditions at fixed norm with a U(8)-universal mass (ITER_05
    l.242-247). Once the masses run the mass term depends on δ, so the coordinate-invariant generalisation of (i) is
    the vacuum comparison [A; C, ref r1].
- **The reading** [A].
  - MS-bar, with the spectral boundary condition at μ₀: the tree H potential is U(8)-invariant (spectral b tr G², plus
    any declared U(8)-symmetric term), and the H masses are PS-universal (P2 l.181-182).
  - There is no Λ² term.
  - Landau gauge is used for the Coleman–Weinberg (CW) terms and for the legs/1PI split, as in P2's engine.
- **The pieces** (D3):
  - **split**: the running decuplet–sextet mass difference, (m_6² − m_10²)δw², converted with the radial stationarity
    w² = −m²/(2Q);
  - **vec**: the vector CW term (3/64π²) Σ M⁴(ln M²/μ₀² − 5/6), with the masses from the a₄ kinetic term b tr|DH|²;
  - **legs**: H's anomalous dimension acting on the tree quartic at fixed norm;
  - **φ**: the bidoublet note's B0 in MS-bar (σ = w²/2 at a₄), with a ∈ {0, σ};
  - **F, H**: the Majorana-fermion and pure-H loops.
- **The coordinates and comparisons** (D4):
  - renormalised: P2's engine as is;
  - bare: the scalar anomalous dimension removed from β_λ, β_m² and β_Y;
  - fixed-norm: the quartic alone at unit norm (P2's V_prod/V_ent);
  - vacuum: for each δ, the radially stationary point of the tree potential.
- **The scales.** Test M (RESULTS_2026-09-25_mpp_parity_top_mass.md l.245):
  - Λ = 9.766e14 GeV, M_N = 1.479e14 GeV, m_R = 4.431e13 GeV;
  - g = 0.53513 at Λ, so b = 0.4365;
  - w/Λ = 0.1514 (w = M_N) or 0.0454 (w = m_R).
- **The decision rule.** POSITIVE needed all of:
  - (a) η > 0 in all 12 fixed-order cases;
  - (b) engine fidelity (Q1a), the normalisation check (Q1b) and the identity (Q1e) pass;
  - (c) the RG-improved total positive at (t_M, w = M_N) and (t_R, w = m_R), in both coordinate choices, for a ∈ {0, σ}.

  NEGATIVE needed the opposite sign throughout; anything else is SCHEME-DEPENDENT. A failed fidelity or normalisation
  check would have been STRUCTURE-FAILED.
- **What the protocol already held before any script ran** (O1–O4):
  - the normalisation question;
  - the conversions;
  - the identity, and its application to P2's printed trajectory, which already favoured D5 (§2).

  So this was not a blind test of the sign. The frozen rule could still fail on:
  - the finite parts;
  - the matching scale;
  - the reading of w;
  - the next-to-leading-log RG run.
- **Departures found by the referee** (R1, R2). Both are logged; neither touches the decision rule.
  - Q3's bare rows took their CW from the bare state, not from renormalised-mode quantities as frozen. Both readings are
    given in §4.
  - Q1g's declared-window case ran at 1e-7, not the frozen 1e-10.

## 2. The identity: the split and the legs are one rescaling [A; C; C, ref]

- **Statement.** Let V = Σ_r m_r²‖P_r H‖² + V₄(H), with V₄ U(8)-invariant and PS-universal masses at the boundary.
  - **One operator, both pieces.** In one step, the H anomalous dimension Γ (16π²Γ = Yukawa part − 3g²C₂ in Landau
    gauge) generates both:
    - the decuplet–sextet split, 16π² d(m_6² − m_10²)/dt = 2(γ_6 − γ_10)m²;
    - the quartic legs, ⟨∇V₄, ΓH⟩.
  - **Together they vanish at a stationary point.** The total one-step change is ε⟨∇V, ΓH⟩, which is zero wherever
    ∇V = 0.
  - **Every radially stationary rank-one point is stationary.** For U(8)-invariant V₄ and rank-one H, ∇V₄ is
    proportional to H, so radial stationarity implies ∇V = 0.
  - **What this gives.** There the δ-dependent parts cancel. With Q := V₄(D5)/w⁴:
    - η_split = 2Q(m_6² − m_10²)/|m_10²|;
    - η_split = −η_legs;
    - 16π² dη_legs/dt = 48g²Q, since 16π²(γ_6 − γ_10) = 12g².
- **In any gauge** [A; C; C, ref r1(d)].
  - By the gauge invariance of λ, the pair (vertex) form of the λg² and m²g² terms reduces to the single-leg Casimir
    form: Σ_a g_a²(θ_a q)·Hess·(θ_a q) = (C₂q)·∇V₄. This is checked to 2e-16 here (Q1f) and to 7e-14 by the referee.
  - In Landau gauge the legs are the whole −3g² ΣC₂ λ term, because the scalar–gauge vertex is killed by the
    transverse propagator at zero external momentum.
- **Checks** (Q1e; 80 fields at Test M's g).
  - **Stationarity.** Every radially stationary D5 and E point is stationary in all 80 directions: |∇V|/|∇V₄| ≤ 1e-12.
  - **The cancellation.** One step gives η_split + η_legs = 0 (to rounding) and η_legs = 48g²Q, for five quartics:
    - the spectral one (Q = b = 0.4365);
    - spectral plus the declared window exchange at c = 1.07 b (Q = 0.0278);
    - three random a₁ tr G² + a₂ (tr G)² (Q = 0.50–0.71).
  - **The control.** At 1.1 r* the change is nonzero.
  - **The referee's checks** [C, ref r1, r8].
    - Six potentials, including tr G³/tr G and a singular-value function, at D5, E and four random rank-one points. A
      radially stationary rank-two point is the control (0.076).
    - The two-direction toy built from the test's own boundary data shows the renormalised flow and its exact
      field-rescaled image giving identical vacuum energies to 3e-14 at every t.
- **The one-step rates at Λ** (Q1c, Q1d). These are per unit t = ln(μ/Λ), so a negative rate favours D5 as μ runs down:

  | piece | 16π² dη/dt | check |
  |---|---|---|
  | vector box | −27/16 | P2's 0.9702 vs 0.441 (l.186-187) in mass units [O2]; exact |
  | bidoublet box (φ loop) | −1 | the bidoublet NOTE's δc₃, δγ; exact |
  | legs (fixed norm) | +48g²Q = +6.000 at Q = b | P2's −9.7216 vs −7.84 |
  | split (at the vacuum) | −48g²Q | 16π² d(m_6² − m_10²)/dt = −24g²\|m²\| = −6.873 at equal masses |
  | pure-H loop, fermion box | 0 (5e-16) | U(8)-invariant |

- **At leading log, in vacuum bookkeeping,** η = (27/16 + 1)|t|/16π² = 43 L_w/(512π²) plus finite parts, with
  L_w = ln(μ₀²/w²).
- **Why P2's two answers differ** [A].
  - P2's renormalised comparison kept the legs (∝ Q) and dropped the mass term. Its bare comparison dropped both.
  - Only the second is a vacuum-energy difference.
  - On P2's printed 76-field trajectory (O4) the vacuum combination is +0.0088 at t = −0.75 and +0.0481 at t = −4. That
    is the vector box's leading log (+0.0080, +0.0428) plus a small positive remainder. This arithmetic was done by
    hand; the referee checked it.

## 3. The fixed-order one-loop total (Q2) [C; C, ref r2, r3]

- **Vector masses**, as m²/w². The engine's θ and the direct a₄ formula agree to 8e-16; the referee's own generators,
  rotated by a random SO(15), agree too.

  | point | massive vectors | spectrum | tr m² | tr m⁴ |
  |---|---|---|---|---|
  | D5 | 9 | 1/8 ×8 (6 leptoquarks, W_R^±), 5/8 (Z′) | 13/8 | 33/64 |
  | E | 12 | 1/16 ×8, 1/8, 1/4 ×3 | 11/8 | 15/64 |

  - On the orbit tr m⁴ = 33/64 − (11/8)δ + δ², which falls monotonically towards E (exact to 1e-14).
  - P2's 8.25, 6.56, 4.69 and 3.75 (l.169-174) are 16 times these.
- **The 12 cases** (η in mass units; b = 0.4365; the referee reproduces every entry to 5e-17):

  | w | μ₀ | η_vec (LL + finite) | η_φ, a = 0 | η_φ, a = σ | total, a = 0 | total, a = σ | total/b |
  |---|---|---|---|---|---|---|---|
  | M_N | Λ/2 | 0.0184 (0.0128 + 0.0057) | 0.0123 | 0.0085 | 0.0308 | 0.0269 | 0.062–0.070 |
  | M_N | Λ | 0.0258 (0.0202 + 0.0057) | 0.0167 | 0.0129 | 0.0426 | 0.0387 | 0.089–0.097 |
  | M_N | 2Λ | 0.0333 (0.0276 + 0.0057) | 0.0211 | 0.0173 | 0.0543 | 0.0505 | 0.116–0.125 |
  | m_R | Λ/2 | 0.0313 (0.0256 + 0.0057) | 0.0199 | 0.0161 | 0.0513 | 0.0475 | 0.109–0.117 |
  | m_R | Λ | 0.0387 (0.0331 + 0.0057) | 0.0243 | 0.0205 | 0.0631 | 0.0593 | 0.136–0.144 |
  | m_R | 2Λ | 0.0461 (0.0405 + 0.0057) | 0.0287 | 0.0249 | 0.0749 | 0.0711 | 0.163–0.171 |

- **The bidoublet intercept.** 32π²η_φ − ln(μ₀²/σ) is +0.807 at a = 0 and −0.396 at a = σ. The a = 0 value is the
  MS-bar value 3/2 − ln 2 implied by BT_FROZEN S1.
- **Variants** [C].
  - The DR-bar vector constant (3/2) raises η_vec by +0.0036 in every case. The constant multiplies
    −(tr m⁴_E − tr m⁴_D5), which is positive.
  - The heat-kernel σ (s(w) instead of w²/2) lowers η_φ by about 2% at most (2.10%).
  - All 12 cases stay positive under both.
- **Where the sign would flip** [C, A1; C, ref r2].
  - η_vec = 0 at μ₀ = 0.588 w in MS-bar, or 0.421 w with the DR-bar constant. With μ₀ = Λ, a flip would need a vector
    scheme constant c < −4.0, against 5/6 in MS-bar and 3/2 in DR-bar.
  - The total is 0 at μ₀ = 0.542 w (a = 0) or 0.678 w (a = σ).
  - So a flip needs the U(8)-symmetric boundary condition below the heaviest vector mass, 0.79 w at D5. As in the
    bidoublet note §3, that is a different boundary condition, not a different scheme.
- **Fermion and H loops at μ₀** (Q1g). At the tree vacuum the pure-H Hessian spectrum and the Majorana singular values
  are equal at D5 and E.
  - The spectral quartic: to 8e-16.
  - With the declared window quartic: to 3.5e-10. That case had a finite-difference Hessian and used a looser tolerance
    (R2).

  So η_F = η_H = 0. The referee found the Landau H spectra equal to 1e-14 [C, ref r6(b)].

## 4. The RG-improved check and the rerun of piece 1 (Q3, A2) [C; C, ref r5]

- **Set-up.**
  - 80 fields, with the complex bidoublet at the record's normalisation (yD = g); g = 0.53513 at Λ.
  - P2's boundary conditions: the spectral quartic, and equal masses −1 on all fields.
  - RK4 to t_M = ln(M_N/Λ) = −1.8875 in 4 steps, then to t_R = ln(m_R/Λ) = −3.0929 in 3 steps.
  - Run in renormalised and in bare mode.
  - At each step the CW at μ = e^t Λ is added: running vector masses, the running portal, and B0's base mass a.
- **Results at the frozen points** (mass units):

  | mode | point | split/\|m_10²\| | η_split | η_fixed-norm | η_tree,vac | η_CW,vec | η_CW,φ (a = 0; σ) | η_RG (a = 0; σ) |
  |---|---|---|---|---|---|---|---|---|
  | renormalised | t_M, w = M_N | 0.0929 | +0.0552 | −0.0159 | +0.0391 | +0.0068 | +0.0046; +0.0013 | +0.0506; +0.0472 |
  | bare | t_M, w = M_N | 0.0133 | +0.0064 | +0.0248 | +0.0304 | +0.0067 | +0.0038; +0.0009 | +0.0409; +0.0381 |
  | renormalised | t_R, w = m_R | 0.1605 | +0.0870 | −0.0150 | +0.0713 | +0.0074 | +0.0046; +0.0013 | +0.0833; +0.0801 |
  | bare | t_R, w = m_R | 0.0335 | +0.0133 | +0.0412 | +0.0518 | +0.0073 | +0.0034; +0.0008 | +0.0625; +0.0598 |
  | quaternionic, renormalised (A2) | t_M, w = M_N | 0.0912 | +0.0540 | −0.0233 | +0.0307 | +0.0068 | +0.0001 | +0.0376 |

  - **The frozen bare reading.** With the CW taken from renormalised-mode quantities, as frozen (R1), the bare η_RG are
    +0.0419 and +0.0385 at t_M, and +0.0638 and +0.0605 at t_R.
  - **For comparison**, the fixed-order totals are 0.0426 and 0.0387 (M_N, Λ), and 0.0631 and 0.0593 (m_R, Λ).
- **Piece 1, rerun with the complex bidoublet.**
  - At t_M the renormalised split is 0.0929 |m_10²|. With the quaternionic bidoublet at the same g and steps (A2) it is
    0.0912.
  - So the complex bidoublet changes the split by +1.8%, at next-to-leading log: its box feeds the mass running through
    the λ-contraction.
  - P2's own 76-field run at g² = 0.28 interpolates to 0.089 at t_M, or 0.091 after rescaling by g². This is hand
    arithmetic; the referee reproduced it.
  - In bare mode, where no legs act, the split still reaches 0.0133 |m_10²| at t_M: the feed-down of the U(8)-breaking
    quartic through the λ-contraction.
- **The two modes beyond leading log** [C, ref r1(e), r5, r8; S1].
  - **Leading order agrees.** The first-step slopes agree with the one-step rates: η_tree,vac −2.69 (renormalised) and
    −2.62 to −2.66 (bare), against −2.6875.
  - **Beyond that, bare mode is a different truncation.** D4's bare mode keeps unit scalar propagators, with no Z factors
    on the 1PI terms. In β_Y it drops only the Yukawa part of the scalar leg. So beyond O(t) it is a different
    truncation, not the field-rescaled image of the renormalised flow (R3).
    - The renormalised-minus-bare difference has no linear term. It is +0.0087 at t_M and +0.0195 at t_R.
    - It is not a residue of the cancelling pair: under an exact field rescaling the pair cancels to all orders
      (referee r8).
  - **What the coordinate choice itself does.** An exact rescaling moves the rank-one vacuum comparison only at second
    order, which bounds the coordinate dependence:
    - −0.0011 at t_M (−0.0029 at t_R) for the spectral quartic, whose rank-one points are saddles;
    - +8e-5 (+2e-4) for the window quartic, whose rank-one points are minima.
  - **So the renormalised values**, 19–35% above the fixed order, are the consistent one-loop resummation of the leading
    logs. The bare values carry no extra evidence. Every one of them is positive.
- **The renormalised fixed-norm quartic** alone is −0.0159 at t_M: P2's sign, for P2's reason.
- **Health of the bidoublet** (N2; referee r5(e)).
  - The running portal drives the down-type φ entry at D5 slightly negative: −0.042 w² at t_M, renormalised. This is
    P2's Q8 effect at the record's normalisation; the up entry, 0.388 w², stays above it, so P2's "no crossing" survives.
  - So the a = 0 rows have a tachyonic down doublet, and their CW is the real part. That term contributes only +0.0002.
  - The a = σ rows are healthy, with minimum φ mass² 0.32–0.39 w².
- **The pure-H loop at μ < Λ** (N3, N4, R4). The diagnostic pure-H CW term of the running tree potential is:
  - +2.2e-3 and +4.7e-3 at the two frozen points (renormalised);
  - −0.8e-3 and −1.2e-3 (bare);
  - at most 1e-2 in magnitude over all rows.

  Adding it keeps every case positive.
- **Step halving** (N1; referee r5(d)).
  - The 4-step and 8-step values of η_tree,vac at t_M differ by 2.3e-4 relative, which fails the script's own 1e-4
    tolerance.
  - Every quoted Q3 number comes from the 4-step run. Its error is 6e-6 to 1.4e-5 absolute, below the last quoted digit.
    The 8-step error is 4e-7 to 9e-7.
- **Caveat** [R]. On the spectral quartic alone the linear arena is unbounded past t ≈ −2.25 (P2 l.160-161). The t_R
  rows are formal, as P2's were.

## 5. Diagnostics (Q4; reported, not deciding) [C; C, ref]

- **P2's renormalised fixed-norm bookkeeping**, at μ₀ = Λ: vec + φ + legs(Q), with the split left out.

  | w | Q | a = 0 | a = σ |
  |---|---|---|---|
  | M_N | b (spectral) | −0.0292 | −0.0330 |
  | M_N | window, c = 1.07 b (Q = 0.064 b) | +0.0380 | +0.0342 |
  | m_R | b | −0.0545 | −0.0583 |
  | m_R | window | +0.0556 | +0.0518 |

  - P2's sign comes from the spectral Q = b in the legs.
  - With a declared window quartic the legs are 16 times smaller, and even this bookkeeping is positive.
  - The vacuum total is the same for every Q.
- **The cutoff reading** (a positive momentum-space cutoff).
  - **The Λ² gauge term** is −3/(32π²w²): −0.414 at w = M_N and −4.61 at w = m_R, that is −0.95 b and −10.6 b.
  - **The frozen Q4 total** adds the hard-cutoff bidoublet (+0.0136 and +0.0212). It is −0.40 and −4.59.
  - **The full total.** The frozen total leaves out the same cutoff's log-level vector term, +0.0241 and +0.0370
    [C, ref r2]. Including it, the full hard-cutoff totals are −0.377 and −4.556.
  - The wrong sign either way, as in the bidoublet note §6.
- **P2's yD normalisation.**
  - The bidoublet box's rate would be −1/4 instead of −1.
  - P2's tree up/down masses are (w²/4, 0) instead of (w²/2, 0).

## 6. What it means for the vacuum bit [I]

- **The question this answers.** Bidoublet NOTE §6 asked whether, in a mass-independent reading, ordinary one-loop
  physics orients the rank-one orbit. It does, towards D5.
  - **The pieces.** In Landau-gauge bookkeeping the vector box supplies about 60% and the bidoublet box about 40%.
    Only the gauge-sector sum and the bidoublet share are gauge-independent.
  - **P2's two halves.** P2's mass split and gauge legs are one rescaling and cancel at the vacuum. P2 had both halves,
    the favourable split in T2(a) and the opposing legs in T2(b), but never combined them there.
- **The reading decides, at the declared sector's U(8) point.** P2's "scheme-dependent UV datum" (l.40-42) becomes
  sharper:
  - under a positive momentum cutoff the orbit tilts to E (the Λ² Casimir term);
  - in the mass-independent reading it tilts to D5 (the log-level gauge sector).

  So with the declared sector at its U(8)-symmetric point, the bit on the rank-one orbit is the choice of reading, not a
  free sign inside either reading. Off that point, η_decl is a free signed input of the same size.
- **P2's orientation input I1′** ("a heavier sextet … is also needed to orient the rank-one orbit", l.365-366) is not
  needed in the mass-independent reading if the declared sector sits at its U(8) point or tilts the same way. It is
  still needed under a positive momentum cutoff.
- **Against declared tilts.**
  - The window theorem's declared tilt is η_decl = c₁ + c₃/2 − (3/2)c₁₃ (ITER_04 l.425).
  - The loop's 0.06–0.17 b is of the same order as the referee's strict-window value, η_eff ≈ +0.05 b (ITER_04 l.441).
  - So a declared sector off its U(8) point can override the loop.
- **Rank-one selection is unchanged.**
  - The Li sign and conditions (ii)–(iii) still need declared currents (bidoublet NOTE §6, l.287-289).
  - The loop's bidoublet piece also tightens boundedness (iv) (bidoublet NOTE §0, l.85).
  - This test touches only condition (i).
- **Proposed record updates** (not applied; this session commits nothing):
  - **Bidoublet NOTE.**
    - §6, l.273-282: the sign of the total in the mass-independent reading is now known: positive.
    - §1, l.105-106, and its referee's M11: the match with "P2's 0.56 w²" is off by a factor 2. P2's
      complex-bidoublet engine has yD = g/√2 where the record needs g.
  - **P2 T3** (the one-step table and RG flow, l.243-270, and Q8, l.339). They used the half-strength portal. At the
    record's normalisation the qualitative "no crossing" survives (§4).
  - **P2 T2(b) and P4 R2-Q3** ("the legs oppose the vector box"): true at fixed norm. At the vacuum the legs cancel
    against T2(a)'s split.
  - **P2's I1′**: not needed in the mass-independent reading at the declared sector's U(8) point; still needed under a
    positive momentum cutoff.

## 7. Scope and limits

- **The arena and the orbit.** The linear arena (H ∈ Sym²(C⁸)) and its rank-one orbit, for condition (i) only.
  - The declared sector is a tree-level local term at its U(8)-symmetric point, and any declared η_decl adds to the
    loop's.
  - On the cone the question does not arise (P4 R2-Q3).
- **The declared mediators are assumed heavy** (M_X ≫ w) [C, ref r6(c)].
  - The su(8) adjoint fields (15,1,1) + (1,1,3) + (15,1,3) would take VEVs ∝ G₀ if they were dynamical near w. Those VEVs
    add PS vector masses that pull towards E: tr m⁴ = 0.219 at E against 0.125 at D5, per ε².
  - At ε² = 0.1 (M_X ≈ 3w) η_vec falls by 7%. At ε² = 1 (M_X ≈ w) it falls to +0.0012.
- **The order.**
  - One loop at fixed order decides.
  - The RG run sums leading logs with one-loop β functions. It gives the next-to-leading-log size, not a two-loop
    result.
  - The RG run uses the spectral quartic, whose rank-one points are radially stationary saddles. The identity holds
    there too.
- **Gauge.** The total is ξ-independent in R_ξ to 1e-15 [C, ref r6(a)], which is the Nielsen statement at a stationary
  point. The Landau-gauge split into pieces is not gauge-invariant.
- **Normalisation and dressing.**
  - The magnitudes, though not the sign, rest on b = 1/(8g²) with the three-family-normalised g of RS l.1690, while the
    arena is one family.
  - With b = κ/(8g²), η_vec(Λ, M_N) is 0.0035 at κ = 1/3 and 0.180 at κ = 3. The flip scale moves to 0.588 √κ w, so a
    flip at Test M needs κ > 126 [C, ref r2].
  - A toy O(w²/Λ²) dressing of the H kinetic term beyond a₄ moves η_vec by ±5% [C, ref r6(d)].
- **The bidoublet base mass.**
  - η_φ > 0 while m_max ≲ μ₀: a/σ < 21, 87 and 348 at μ₀ = Λ/2, Λ and 2Λ (w = M_N).
  - The total stays positive even at a/σ = 1e3 in non-decoupled MS-bar: +0.006 to +0.030 [C, ref r3(d)].
- **The model.**
  - a₄ kinetic terms set the vector and bidoublet normalisation; MS-bar constants are used, with DR-bar checked.
  - Constant fields and flat space.
  - One family, with the colour-universal complex (1,2,2) at the record's normalisation. A quaternionic bidoublet gives
    η_φ = 0, and the total is then the gauge sector alone, still positive.
  - The (15,2,2) and three families are not included. The gauge sector depends only on H and PS, not on the Dirac
    arena.
- **Scales.** Test M's scales and its g at Λ. The sign holds for any matching scale above 0.68 w.

## 8. Runs

| script | run | outcome |
|---|---|---|
| `ro_q1_structure.py` | 1 | 32/32 at the script's tolerances (31/32 at the frozen ones, R2); 413 s. Includes P2's 76-field trajectory rerun to t = −1.0, identical to P2's JSON |
| `ro_q2_fixed_order.py` | 1 | 7/7 checks; criterion (a) holds, minimum +0.0269 |
| `ro_q2b_flip.py` | 1 | addition A1, reported only |
| `ro_q3_rg.py` | 1 | 2/3 checks; criterion (c) holds; the step-halving check failed its script tolerance (N1); 1493 s |
| `ro_q3b_quat.py` | 1 | addition A2, reported only; 4 steps |

- No run crashed or stalled, and no script was edited after a cited run. The referee checked the file times (referee.txt
  l.48-62).
- One edit came before the first run: Q1's declared-quartic Hessian was split into an exact tensor part and a numerical
  part, for speed.
- Errata in the working files, logged rather than edited:
  - R5: the Engine class's line range in RO_FROZEN and in ro_common.py's docstring;
  - R6: the "3 digits" label of Q2's P1 cross-check.

## 9. Referee and dispositions

The referee (`working/referee.txt`, 18 Oct) found 0 MUST-FIX, 4 SHOULD-FIX and 15 MINOR items. Its checks r1–r8 are in
`working/referee_checks/`, with its own module `r0_ps.py`. Three of its own failed runs are kept, renamed to say why: r6
run 1 and r8 runs 1–2. It reproduced every decisive number independently, and all items were accepted.

| item | disposition |
|---|---|
| S1, what the bare mode is | Accepted. The renormalised-minus-bare spread is called a truncation effect of D4's bare mode, not a residue of the pair. The renormalised run is called the consistent resummation; the exact-rescaling bound (−0.0011 / +8e-5) and the referee's r8 are added; "within 4%" is removed; A2 is marked renormalised-only (§0, §4, R3). |
| S2, the U(8) qualifier | Accepted. The qualifier is now inside the sentence, and the I1′ update is rephrased (§0, §6). |
| S3, the declared mediators | Accepted. "Assumed heavy (M_X ≫ w)" is added with the r6(c) numbers (§0, §7). |
| S4, two departures | Accepted. Both are logged (R1, R2). The frozen bare reading of Q3 is given (§4), and Q1 is reported as 31/32 at the frozen tolerances (§1, §3, §8). |
| M1, rounding | Accepted. The §3 table is regenerated from the JSON; 0.097 b (§0, §3). |
| M2, the intercept's source | Accepted. It is cited as the MS-bar 3/2 − ln 2 implied by BT_FROZEN S1 (§3). |
| M3, which step-halving error | Accepted. The 4-step error is quoted (§4). |
| M4, N4's bound | Accepted. R4 is appended. |
| M5, the Engine line range | Accepted. Erratum R5. |
| M6, the "3 digits" label | Accepted. Erratum R6. |
| M7, "at most 2%" | Accepted. Now "about 2% at most (2.10%)" (§3). |
| M8, the full cutoff total | Accepted. −0.377 / −4.556 added, with "positive momentum-space cutoff" (§0, §5, §6). |
| M9, the κ normalisation | Accepted. Added (§7). |
| M10, kinetic dressing | Accepted. ±5% added (§7). |
| M11, the base-mass scope | Accepted. Added (§7). |
| M12, hand arithmetic | Accepted. Marked as such, with the referee's reproduction (§2, §4). |
| M13, the (iv) citation | Accepted. Now bidoublet NOTE §0, l.85, with §6, l.287-289 for (ii), (iii) and Li (§6). |
| M14, Landau-gauge bookkeeping | Accepted. "The gauge sector (in Landau gauge, the vector box)"; r6 cited for Nielsen (§0, §6, §7). |
| M15, more record updates | Accepted. P2 T3 l.243-270 and Q8 l.339 added; "no crossing" survives; the 76-field engine is unaffected (§0, §6). |
