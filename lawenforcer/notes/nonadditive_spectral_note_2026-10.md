# Non-additive spectral functionals: a scoping (18 October 2026)

*Exploratory scoping, not pre-registered. Nothing here edits the record; propagating it is a separate turn.*
- *The author's brief: "Scope non-additive spectral functionals: candidates from the literature and the record,
  screened against the record's closed list, with survivors tested against the window theorem (negative single trace,
  positive double trace, the U(8)-breaking sign)."*
- *Inputs:*
  - *`working/A_record.txt`: the record check. It covers the four closures, 79 closed variants, and the bimodule
    question.*
  - *`working/B_literature.txt`: a web survey, 15 candidates with arXiv numbers.*
- *An independent referee checked the facts, the rows and four literature claims at source (`working/referee.txt`,
  with checks in `working/referee_checks/`, c1–c4). It found 3 MUST-FIX, 6 SHOULD-FIX and 10 MINOR items, all accepted
  (§6). Its corrections narrowed the argument to Fact 1, and it found one new lead (§4).*
- *Tags: [R] record, [L] literature, [A] short algebra, [I] inference, [C, ref] computed by the referee.*

## 0. Short answer

- **On the strict-K2 linear arena no candidate fixes the vacuum bit, and the reason is Fact 1.**
  - Any functional of the finite Dirac operator's spectrum, additive or not, sees H only through its Takagi values. It
    is therefore U(8)-invariant, and can at best supply the rank-one (Li) sign, never η_eff (§2.1).
  - That holds under stated conditions: the Dirac blocks off, constant fields, no PS gauge background.
- **The other two arguments are weaker than first drafted.**
  - **Fact 2** holds for one family and for traces of the full D. Family-graded weights and finite-only traces escape
    it (§2.2). Both escapes are U(8)-invariant, so Fact 1 still closes them on the linear arena, and both are declared.
  - **Fact 3** (the natural signs) is not established (§2.3). An unrenormalised one-loop pair term even has the Li sign
    (toy, [C, ref] c2).
- **The cone arena is no escape.** Under strict K2 the cone is the image of an excluded precursor, so every route lands
  on the linear arena (§1).
- **What remains** is to make a Pati–Salam-specific structure break U(8) with a definite sign (§4). Three structures
  could:
  - the gauge connection, whose loop tilt has a regulator-dependent sign;
  - the Dirac block, through the Higgs bidoublet's own loop. This is new: the record never computed it;
  - fixed Dirac Yukawas, which are declared.

## 1. The target

- **The window theorem** (ITER_05 §4, refereed). On the linear arena H ∈ (10,1,3) ⊕ (6,1,1), with su(8)-aligned
  couplings, D5 is the strict global minimum at fixed norm if and only if:
  - 2c₁ + c₃ > 3c₁₃, which is η_eff > 0;
  - c₃ + 3c₁₃ > 4b;
  - c₁ + c₁₃ > 2b.

  Boundedness adds 3c₁ + c₃ + 3c₁₃ + 8d < 8(b + γ).
- **The scope of that decomposition** [R]. A net negative single trace, a positive double trace and η_eff exhaust the
  problem for U(8)-invariant quartics (P2 l.17-19) and for su(8)-aligned couplings (ITER_05 l.231-247). General
  PS-invariant quartics need not decompose that way (ITER_05 l.287-300; the (35,1,5) of ITER_04).
- **The cone arena is excluded** [R]. On the composite cone a U(8)-invariant Li sign alone would select D5
  (prop:shapes; ITER_04 §3).
  - But the cone is the image of the precursor X, a (4̄,1,2) boson that strict K2 excludes at every mass: "The
    excluded field is the elementary (4-bar,1,2) carrier" (RS l.1548-1553; SPEC l.107).
  - Under strict K2 the arena, classical and quantum, is the linear field (TARGET l.68; AUD l.52).

## 2. Three facts, as they stand after the referee

### 2.1 Fact 1: functionals of spec(D_F) are U(8)-invariant [A; R; C, ref]

- **The conditions.**
  - Every Dirac-type (LR) block vanishes: φ = 0, and the (15,2,2) too.
  - The fields are constant.
  - There is no non-trivial PS gauge background. A flat holonomy breaks U(8) through class weights (rem:lockscope (ii));
    gravity and SU(2)_L backgrounds do not.
  - H enters as M = T H Tᵀ. A Clebsch-weighted embedding with independent Yukawas breaks U(8) (P4 l.338-350).
  - The LL block may be switched on; the symmetry is then U(8)_L × U(8)_R.
- **The statement.** Under these conditions spec D_F is {±σ_k} plus sixteen zeros (RS l.1627-1630). H → UHUᵀ preserves
  it, so every functional of it is U(8)-invariant (c1: D5 and the entangled rank-one point are isospectral to
  2 × 10⁻¹⁶).
- **The consequence.** On the linear arena η_eff, the bit near U(8) (PP l.186), needs data that see the colour ⊗ weak
  split (TARGET l.68-71). At φ = 0 only Pati–Salam-specific structure breaks U(8):
  - the gauge connection;
  - the restricted, colour-universal Dirac block. The complex bidoublet's mass form sees H's weak marginal: at D5,
    up −28.22 and down −32.00, four of each; at the entangled point, −30.11 eight times (c1, T6);
  - fixed Dirac Yukawas.
- **For an ensemble over φ** [A; c1 T7]. The full LR menu (1,2,2) + (15,2,2) with a unitarily invariant weight is still
  U(8)-invariant, since Σ → Σ U^† compensates. The restricted span and fixed Yukawas are not.
- *29 Oct (the indefinite-trace lemma, `../indefinite_trace_lemma_2026-10-28/NOTE.md` §2(a)–(c), refereed): Fact 1
  also holds for traces with a PS-invariant weight, whether complex, non-Hermitian, or operator-valued on a commuting
  extra factor whose spectrum has either sign. P1 already had the real sector weights. It fails for functionals built
  from the PS generators, such as Σ_a Tr(T_a D T_a D) (the lemma's §2(b)).* *31 Oct (Test PSG, `../untested_corners_2026-10-31/NOTE.md` §2): that class is tested: its quadratic members are Li-blind (theorem), the gauge sector's own trace is CLOSED (the vector-supertrace lock), and the wider generator-insertion class selects D5 only through declared quartic combinations (MODEL-BUILDING).*

### 2.2 Fact 2: functions of spectral traces, for one family [A; R]

- **The identity** [A, referee S2]. Let W = Φ(S₁, …, S_n), with S_i = Tr f_i(D²) traces of the full D (one family,
  gauge-invariant sector weights). At a₄ and at any constant background, the chain rule gives
  ∂W/∂q |_t = Σ_i ∂_iΦ(S(H)) b_i = (1/8) K_R(H).
  - Here K_R is W's SU(2)_R kinetic coefficient at that background. This is the f₀ lock (P1 l.79-81) composed.
  - With SU(2)_R healthy at the vacuum, the slope along q is positive there. Rank one sits at the top of
    t²/8 ≤ q ≤ t², so it is not even a local fixed-norm minimum. Double traces enter only ∂W/∂t.
- **Beyond a₄** [A]. With the exact flat densities, rank one is locally preferred at H* iff ∫₀^M f_eff < 0, where
  f_eff = Σ ∂_iΦ(S(H*)) f_i.
  - thm:lock then gives π_{f_eff} < 0 on (0, 4M]: a gauge ghost at the vacuum.
  - The global comparison carries path-averaged weights, so it is not a ghost statement.
- **Two escapes** [R; A, referee M1].
  - **Family-graded weights.** ε = 1 ⊗ W_f is a gauge-invariant weight. It decouples the Majorana quartic,
    2 tr(W_f (KK†)²), from the gauge kinetic coefficient, 16 tr W_f.
    - P1's example has the Li sign with every kinetic term healthy (P1 l.105-110). A Φ'' double trace then bounds it
      [A].
    - But it is U(8)-invariant at φ = 0, so Fact 1 closes it on the linear arena.
    - As a Li-sign source it is model building: a declared family basis and signs, a tuned window, and a Majorana ghost
      for hierarchical spectra (P1 l.107-117).
  - **Finite-only traces.** These induce no gauge kinetic term, so no lock applies. Q9 = −c₁ Tr D_F⁴ + c₂ (Tr D_F²)²
    has the Li sign by declaration (BCR X8).
- **Scope of the locality remark** [A]. Within one spectral trace at tree level, a local double trace needs a factorised
  finite space. Loops and heavy exchange make local double traces otherwise: P2's two-loop IR term, and the adjoint
  exchange −c(q − t²/8).

### 2.3 Fact 3: signs, where known [R; L; C, ref]

- **One-loop pair term** (A3). The formula ½ Σ log f′[λ_k, λ_l] is derived here [I] from van Nuland–van Suijlekom's
  propagator (L: 2107.08485, whose ensemble is all finite Hermitian matrices). The paper itself does no
  effective-potential analysis.
  - The record already flags this reading: "A3's inference is OVERSTATED until the scheme is matched"
    (A4_critic l.332-335).
  - Unrenormalised, for f = g x² + x⁴, the term is Γ₁ = const + 128 t/g − (128 q + 12 t²)/g² + O(H⁶). That is a
    negative single trace: Li's sign, with a negative double trace (c2). Rank one wins at equal norm in all 32 runs.
  - The concavity of log always adds a negative single trace at quartic order. Higher Taylor terms enter with the
    sign of f⁽⁶⁾(0)/f″(0).
  - After the single-trace counterterms the finite remainder's sign is scheme-dependent [I].
  - So the pair structure does not fix the sign. And by Fact 1 the term is U(8)-invariant anyway.
- **Connes–Lott** (A7) is shape-blind in the record's own test, which behaves "like the double trace (eta = 0 on the
  cone)" (P4 l.79-80). It also has V = 0 at its input vacuum by construction (L: Besnard 1911.01100).
- **The one-particle Gibbs purity** (A5) changes its preferred shape with βM (c3). Maximising the full-D purity gives
  rank one only with an SU(2)_R ghost [A], so Fact 2 closes it for one family.
- **Two signs are verified:**
  - fermion determinants in two-sided ensembles repel eigenvalues (L: KPV 2405.05056);
  - the CFS causal action is minimised by equal moduli (record, door 0).
- **The record's H17 expectation**, wrong sign, stays a speculation [S]. The measure's repulsion is one effect; c2 shows
  the fluctuation determinant can pull the other way. *31 Oct (Test DE, `../untested_corners_2026-10-31/NOTE.md` §1, refereed): for finite Dirac ensembles repulsion makes typical spectra less equal (so the [S] is wrong as worded) and suppresses the rank-one stratum (21 of the 28 powers of ε); no weight or coupling tested puts weight near rank one.*

## 3. The candidates, screened

| candidate | non-additive how | verdict | reason |
|---|---|---|---|
| A1 multi-trace Dirac-ensemble actions (Azarfar–Khalkhali) | products of traces | closed on the linear arena | Fact 1; coefficients declared. Fact 2 applies only to full-D traces; products of finite traces are Q9-type, declared |
| A2 a function of one trace (fuzzy induced action) | one trace | closed | a function of Tr D_F² sees H only through t, so it is shape-blind outright |
| A3 one-loop effective action ½ Σ log f′[λ_k, λ_l] | pair | closed on the linear arena (Fact 1) | its single-trace sign is undecided: an unrenormalised toy gives Li's sign (c2); A4_critic's scheme question is open |
| A4 Tsallis entropy of the CCvS state | one trace, pseudo-additive | closed | Fact 2 for one family; q declared; Fact 1 |
| A5 one-particle Gibbs purity or variance | ratio of traces | closed | Fact 1. The full-D version is locked (maximal purity gives rank one only with an SU(2)_R ghost); the finite-only version (β free) is declared |
| A6 Heisenberg-defect penalty (Glaser–Stern) | norm squared, needs Y | not applicable | constrains the geometry, not the Majorana vacuum; the penalty form is chosen |
| A7 Connes–Lott junk-projected action | variance in the Yukawa data | closed | shape-blind in the record's test (P4 l.79-80); V = 0 at the input by construction; CLE closed |
| A8 canonically normalised couplings (CCM) | ratios | not a functional | a reparametrisation of fixed couplings |
| A9 CFS causal action | pair, variance | closed in the record | door 0, CLOSED (tested) |
| A10 constraints, Legendre transforms, global multipliers | Legendre-type at large N | closed | KKT: a constrained rank-one minimiser has F_h′(0) ≥ 0 for h = f − μg, so thm:lock on h gives π_h < 0, a ghost when the multiplier multiplies a full-D trace. A finite-only constraint is declared, and the CCM axiom is D5 itself |
| A11a a declared positive double trace alone | double trace | closed | it gives no strict rank-one minimum with the spectral single trace (X10) |
| A11b a flipped single trace plus a double trace | both | declared | Q9 / X8: "a compression of sec9, not a supplier" |
| B1 fuzzy (Barrett) action, one-matrix types | pairwise spectra | not applicable as it stands | needs a two-sided Majorana action. Its single trace, +2N tr H⁴, is positive (c4; Barrett–Glaser), so no Li sign; Fact 1. Multi-matrix types carry commutator-type single traces |
| B2 composite spectral PS (CCvS) | pair in spec(ΔΔ†) | closed in the record | rem:local and A16: its reported minimum is a saddle at the physical hierarchy; the composite cone keeps the wrong shape (P4 l.352) |
| B3 fermion determinants | pair | closed | for the record's one-sided action the determinant is the completely monotone spectral action, closed by thm:lock as a theorem; KPV's repulsion is for two-sided D = [H,·] |
| B4 Sitarz fermionic spectral action | products of fermion bilinears | not analysed | f declared; the fermion-induced reading under thm:lock is [I] |

## 4. What stays open, and what it would have to do

- **Every route needs Pati–Salam-specific U(8) breaking with a definite sign** (Fact 1). The routes:
- **Non-perturbative Dirac ensembles** (door H17, its loop clause).
  - The record leaves them untested (BCR O8). *31 Oct: tested for finite ensembles and averaged geometries (Test DE): CLOSED (tested), with the declared deviation D1 (as registered INCONCLUSIVE: one check was mis-designed). On the restricted span the bidoublet favours D5 at every coupling for the Barrett–Glaser weight; a supplementary, unregistered check finds that it leaves the Li gap.*
  - Integrated over the full LR menu with a unitarily invariant weight they stay U(8)-invariant (§2.1). So they need a
    U(8)-breaking measure, menu or gauge input, which merges them with the next route.
  - Random NCG is an existing framework (Barrett–Glaser and successors). This would be an untested computation in it,
    not a new framework.
- **PS-specific U(8) breaking inside the spectral framework** (door H13 together with H17's U(8) clause). Three
  carriers:
  - The gauge connection. Its loop tilt has a regulator-dependent sign (P2 Q3; ITER_06 I6-02).
  - **The colour-universal Dirac block, through the bidoublet's own loop. This is new.** The bidoublet's H-dependent
    masses see H's weak marginal (c1, T6), so its one-loop potential tilts the rank-one orbit.
    - Its sign and size are uncomputed, and the P2 audit has no entry for it. It is presumably regulator-dependent, like
      the gauge tilt [I].
    - *Added later on 18 Oct.* Computed in `notes/bidoublet_tilt_2026-10/` (frozen, refereed). The guess was wrong.
      - **The sign** is right, D5, and regulator-independent: for every positive regulator, and for MS-bar matched above
        the bidoublet's mass.
      - **The size** is small, 1–7% of b. The gauge loop's cutoff tilt is far larger and of the wrong sign.
      - **"No entry"** means P2 never extracted this block. Its 80-field complex engine computed the full beta tensor but
        printed only the bidoublet-mass block.
  - Fixed Dirac Yukawa data, which carry the colour half (P2: u(4)) but are declared.
- **A different finite geometry** (door H16, touching K3).
  - The representation itself must break U(8): a U(8)-covariant two-sided action, {H,·} or [H,·], leaves η_eff missing
    [A].
  - The record's one U(8)-breaking representation is A28 / X45: an extra fermion with independent Yukawas to the
    (10,1,3) and the (6,1,1). It is Li-shaped at c = −3, "a Wilson-coefficient sign", and it is model building.

## 5. What this means for an adapted spectral theory

- Making the trace non-additive is not enough. On the strict-K2 linear arena the finite spectrum cannot carry η_eff
  (Fact 1).
- So an adapted spectral theory must make a Pati–Salam-specific structure break U(8) with a definite, principled sign:
  the gauge connection, the Dirac block or the representation itself.
- Routes 2 and 3 amount to new frameworks. Route 1 is a computation inside random NCG, and it merges with route 2.
- **The cheapest new computation is the bidoublet loop's tilt of η_eff** (§4). It would show whether the Dirac block
  supplies a definite sign or, like the gauge tilt, a regulator-dependent one.

## 6. Referee and dispositions

Referee: `working/referee.txt` (18 Oct), with checks c1 (10/10), c2 (run 2, 3/3), c3 (run 2, 3/3) and c4 (PASS) in
`working/referee_checks/`; failed first runs are kept. It found 3 MUST-FIX, 6 SHOULD-FIX and 10 MINOR items. All were
accepted.

| item | disposition |
|---|---|
| M1, Fact 2's scope | Accepted. Stated for one family and full-D traces; the family-graded and finite-only escapes added, with what closes them (Fact 1; declared). §0 rewritten. |
| M2, the cone arena | Accepted. The cone is the image of the K2-excluded precursor; every route lands on the linear arena (§0, §1, §4, §5). |
| M3, Fact 3 | Accepted. Demoted to "signs, where known". The vNvS formula is retagged [I]; A3's sign is undecided (toy c2 gives Li's sign); A7 is shape-blind; the H17 expectation is tagged [S]. |
| S1, Fact 1's conditions and consequence | Accepted. Conditions written out; the consequence names three carriers (gauge connection, colour-universal Dirac block, fixed Yukawas); the full-menu ensemble statement added. |
| S2, Fact 2's proof | Accepted. Pointwise chain-rule identity at any background, the local beyond-a₄ version, and the path-averaged global weights. |
| S3, row A10 | Accepted. KKT argument; "Legendre-type at large N". |
| S4, row A5 | Accepted. The βM dependence and the SU(2)_R ghost of maximal full-D purity; P_U distinguished. |
| S5, labels | Accepted. H17; H13 with H17's U(8) clause; H16 (and K3). "New framework" restricted to routes 2 and 3; "no candidate" scoped to the linear arena by Fact 1. |
| S6, route 3 | Accepted. The representation itself must break U(8); A28 / X45 cited. |
| m1-m10 | Accepted: +2N and one-matrix types (B1); A11 split; "BCR O8"; A2 shape-blind; locality remark scoped; cone vs linear-arena citations; the decomposition's scope; B3's two closures; B2's rem:local and A16; B4 tagged. |
