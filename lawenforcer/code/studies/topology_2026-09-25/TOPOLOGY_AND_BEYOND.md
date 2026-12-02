# Topology, and mechanisms beyond the pure metric bundle (25 September 2026)

*Exploratory review written at the author's request: "in our work on the monolith, we explored topological factors
that might influence how the gauge fields propagate and exist, or how the symmetry breaks, or how the dynamics work.
maybe we need to do this again. we should also explore other similar concepts outside the pure metric bundle to find
the mechanisms we're looking for." Not a frozen protocol: no verdict here counts under the programme's rules until it
is re-run under one. Scripts, logs and the three agent reports are in `working/`.*

Tags: **[C]** computed in this session (script named), **[A]** from an agent report in `working/` (checked where stated),
**[I]** argument or inference, **[L]** literature (see §6 and `working/agent_A3_literature_map.txt`), **[S]** speculative.

## 0. Bottom line

1. **Topology does not supply the missing sign.**
   - The lock theorem extends to every flat-connection background: any fundamental group, abelian or not, the
     broken SU(4), SU(2)_R and B−L directions included, and either spin structure. A constant finite Dirac operator must
     commute with the holonomy. The spectral action with a completely monotone cutoff is then a *positively weighted
     sum of single traces, one per holonomy class* (§2) [I].
   - So within each class rank one is still the fixed-norm maximum. A holonomy can reweight a class or remove it; it
     can never flip the shape sign inside one.
   - This closes, for flat backgrounds, what `SYNTHESIS.md` §6(3) called "the last in-class place" and the
     restatement paper's open problem (b). Test B had covered only gravity and SU(2)_L backgrounds
     (`working/agent_A2_topology_verdict_trail.txt` §3).
   - Fifth-dimension walls behave the same way [C]. The index theorem puts one chiral zero mode on a PS-invariant
     kink, and that zero mode carries the Majorana mass as an ordinary 4D mass. Its single trace dominates, and the
     lock holds for every wall height and slab width tested (§5).
2. **What topology can do is projection.** It removes the competitors from the vacuum arena instead of out-competing
   them (§3) [C, `topo_projection_scan.py`].
   - **Wilson lines.** Up to conjugation and the centre, exactly one holonomy, of any order, commutes with
     SU(3)×SU(2)_L, keeps a Higgs zero mode and leaves only leptonic components of the (4,1,2) precursor X (§3). It is
     W_B = exp(2πi(B−L)) = exp(4πiY) = (diag(ω,ω,ω,1), I, I), of order 3: the Z3 in the centre of the SM group (the
     monolith's class B-I-I).
     - On the cone (S = XXᵀ) it makes the SM orbit the unique zero-mode vacuum orbit.
     - It removes the colour-triplet leptoquark that is degenerate with the Higgs on the (1+15,2,2) arena, and the
       sextet.
     - The monolith's own "SM Wilson line" B-I-ω acts on ν^c with phase ω². It is incompatible with the ν_R condensate
       [A1 C2; confirmed by the scan].
   - **No-go (charge bit).** No holonomy or flux, for any π₁, keeps SU(3)×SU(2)_L and a (1,2,2) zero mode while
     separating ν_Rν_R from ν_Re_R and e_Re_R. On the linear arena, the core of D5 ("the Majorana mass conserves
     electric charge") survives every holonomy.
   - **Families.** No SU(4)-breaking holonomy keeps complete bulk families: quarks lose their zero modes. Families
     must be brane-localised, or compensated by internal Z3 characters (the monolith's K3/APS machinery).
   - **Orbifolds.** S¹/(Z2×Z2′) with parities (P, P′) = (colour–lepton, SU(2)_R) and free intrinsic parities does
     everything at the zero-mode level:
     - gauge zero modes SU(3)×SU(2)_L×U(1)_{B−L}×U(1)_R;
     - a single ν_R-line field;
     - a single Higgs doublet, of either type by choice (doublet splitting);
     - no leptoquark and no sextet.

     The two involutions are Ad(J₊) and Ad(J₋), the framed observer's complex structures.

     But the doublet and charge parts need the *free* intrinsic parities of field theory. The spectral-triple
     implementation U = uJuJ⁻¹ fixes them, and with it no Higgs zero mode survives any SU(2)_R-breaking parity [C]. The
     canonical survivor is the cone plus W_B.
   - **Rank.** No automorphism of Pati–Salam fixes Y without fixing B−L and T3R. The last rank reduction always needs
     the ν_R condensate (or a Stueckelberg-type abelian mass).
3. **Dynamics does not choose that topology** (§4) [C + A].
   - On a circle, bosons prefer the trivial holonomy, and periodic fermions drive the B−L angle to the SU(4) centre
     (SU(4) unbroken), never to W_B.
   - On the actual S³/T* and L(3,1) we used the monolith's exact equivariant Casimirs, reproducing its SM 527 and
     competitor 536. The energy is monotone in the number of twisted weights, in both statistics orientations:
     - the committed orientation selects the trivial vacuum;
     - the textbook orientation selects the maximally twisted D-ω-ω, which breaks colour and SU(2)_L.
   - B-I-I wins only in the monolith's lens-proxy table, with 2×45 adjoint fermions and the textbook sign, a proxy the
     monolith itself calls wrong for S³/T*.
   - The Z3 sector stays an input, as the monolith's ledger entry A4 already says.
4. **Net.** The topological route re-expresses vacuum inputs as discrete topological data:
   - on the cone, one Z3 holonomy sector replaces the D5 bit and the leptoquark sign;
   - with orbifold parities, the doublet splitting can be included too.

   These data are robust, ghost-free and technically natural, but they are still inputs. They cost an internal space
   with the right π₁, brane-localised families, and a sector that the one-loop energy does not prefer. §6 lists the
   concepts beyond the metric bundle; §7 ranks what is worth doing.

## 1. What the monolith did with topology, and where each piece ended

Sources: `working/agent_A1_monolith_topology_inventory.txt` (the manuscript, line-referenced) and
`working/agent_A2_topology_verdict_trail.txt` (the verdict trail through canon, gates, audits and the 14 Sep reports).
Both are agent reports; the points used below were spot-checked against the monolith (`paper/…standalone_clean.tex`
l.11234–11620, l.25160–25290) and script 232.

| mechanism (monolith) | what it was for | final status | decisive reason |
|---|---|---|---|
| Z3 Wilson line W = (diag(ω,ω,ω,1), I, diag(ω,ω²)) on a spherical space form (thm:Wilson, l.11301) | PS → rank-5 breaking; colour = ω²-eigenspace of W₄ on R⁶₊ | INPUT (A4, "chosen rather than selected", l.823) | trivial vacuum lower (thm:trivial-stable); and the class is incompatible with a ν_R vev (A1 C2, §3 here) |
| fibre topology as the source of Z3 | a discrete datum from the bundle | DEAD | fibre ≃ S³ or ℝP³: π₁ ∈ {0, Z2}; Z2 cannot break SU(4) → SU(3)×U(1) (prop:Z2-fail) |
| K3/ADE sector (E8 ⊃ A2×E6, E6 cap, link S³/T*, deck Z3) | explain the Z3; select T* | AXIOM D1-ADE (design report: decoration) | coercivity fails (Gate 529); colour as collapsed cycles dead (G_geom) |
| families from Z3 characters / APS units / threefold cover | N_gen = 3 | AXIOM (GEN3-COV, GEN3-FAC) | rank not forced (Gate 584); the mod-3 anomaly selector gives 3∣n, not n = 3 (l.15597) |
| Hosotani selection with 3×16 + 2×45 | pick the SM class | DEAD as derivation; 45s an INPUT | trivial lower in the committed sign; SM best only among non-trivial sectors |
| statistics-orientation bit | sign of the one-loop functional | INPUT (principle S) | textbook Euclidean/KMS sign is the opposite of the committed one (scripts 233, 244, 245) |
| orbifold S³/T*×S¹/Z2 "centre resolution" | make the non-trivial sector win | DEAD as derivation (Gate 537) | needs fixed-point data the trace direction lacks; its ΔV < 0 uses the textbook sign the manuscript rejects elsewhere (A1 C1) |
| trace-direction interval, trace reversal, geodesic inversion | a natural S¹/Z2 | DEAD (Gates 752/756) | no reflection isometry; the degenerate locus is at infinite DeWitt distance |
| fractional instantons on S³/T* | m_b/m_t, generation hierarchy | DEAD (Gates 731/733) | 8.85–22.65× short; deck grading exact perturbatively |
| L↔R bit via orientation, η phases, Dai–Freed Ω₅^spin(BZ3) | SM rather than mirror | INPUT, certified irreducible | every real trace invariant is blind to it |
| two-interval Spin(5)/Spin(4) Wilson-line Higgs (S2) | EW breaking | DECORATION (Gate 758: "not metric-bundle-derived") | chord and transparent-parent theorems: symmetric endpoints win |

Two agent observations matter for what follows, and both were checked here:
- **A1 C2.** The monolith's W acts on the SM-singlet ν^c with phase ω², so a homogeneous ν_R vev has no constant mode.
  The only Z3 class compatible with the ν_R condensate is the colour part alone, B-I-I.
  - The scan (§3) confirms it and adds that B-I-I is exactly the SM centre element.
- **A2 item 9 / §3.** Test B of 24 Sep checked the lock on flat ℝ⁴, round S⁴ and S¹×ℝ³ with a common fermion twist.
  - Those backgrounds act trivially on the right-handed slots.
  - The broken-direction holonomies where the monolith's Wilson lines live were never covered. §2 covers them.

## 2. The lock on topologically non-trivial backgrounds (class-weighted lock) [I]

**Setting.**
- (M, g): a Riemannian four-manifold, compact or of bounded geometry, with a spin structure.
- A: a flat Pati–Salam connection with holonomy ρ: π₁(M) → PS.
- D = D_{M,A} ⊗ 1 + γ_M ⊗ D_F, with D_F constant.

**Step 1: the cross term vanishes.** Write D_{M,A} = D_M ⊗ 1 + γ^μ ⊗ A_μ. The cross term in D² is γ^μγ_M ⊗ [A_μ, D_F].
- It vanishes iff D_F is covariantly constant, i.e. iff D_F commutes with ρ(π₁(M)).
- A constant (zero-mode) finite Dirac operator on a space with holonomy must satisfy this.
- Then D² = D_{M,A}² + 1 ⊗ D_F².

**Step 2: split into classes.** Decompose H_F into isotypic components H_c of ρ. D_F² preserves each H_c.
Write H_c = V_c ⊗ K_c, with V_c the irrep of ρ and K_c its multiplicity space, on which D_F² acts. Then

  Tr e^{−tD²} = Σ_c τ_c(t) · Tr_{K_c} e^{−t D_F²|_c},   τ_c(t) = Tr e^{−t D²_{M,ρ_c}} > 0.

Here D_{M,ρ_c} is the Dirac operator twisted by ρ_c, and τ_c is positive because it is the trace of a positive
operator.

**Step 3: completely monotone cutoffs.** For F(x) = ∫e^{−tx}dν(t) with ν ≥ 0:

  Tr F(D²/Λ²) = Σ_c ∫dν(t) τ_c(t/Λ²) Σ_{j∈c} e^{−t s_j/Λ²},   s_j the eigenvalues of D_F² in K_c.

- Each class contributes a single trace of a convex function with a positive weight. So the functional is
  Schur-convex in the spectrum of each class separately.
- Rank one inside a class is the fixed-norm maximum: the lock, class by class.

**Consequences.**
- Holonomies and spin structures enter only through the class weights τ_c. On S¹×ℝ³ these are Jacobi theta functions
  of the class twist, positive for every twist and either spin structure.
- A holonomy can make one class cheaper than another (orientation imprinting), or remove a class from the constant
  modes (projection, §3). It cannot give the Li sign inside a class.

**Scope.**
- Covered: every flat connection, including broken-direction ones, and every spin structure.
- Not covered: non-flat broken-direction backgrounds (fluxes, instantons) beyond quadratic order, non-constant
  condensates with twisted profiles, the Lorentzian/Krein setting, and non-CM healthy cutoffs. Test B found that
  non-CM cutoffs flip only at the cutoff scale.

## 3. Projection: holonomies and orbifolds [C, `working/topo_projection_scan.py`, log `…_run1_output.txt`]

**Method.** The scan enumerates Pati–Salam torus elements of order ≤ 12 up to Weyl symmetry. For each, it lists the
components with a constant mode (integer weight) of:
- X (4,1,2), the cone precursor;
- the linear Majorana arena Sym²(C⁸) = (10,1,3)⊕(6,1,1);
- the Higgs arena (1,2,2) and (15,2,2);
- the sextet, the gauge fields and one family.

Orbifold pairs of commuting inner parities are treated with their free intrinsic phases.

**Wilson lines (flat connections).**
- 488 classes commute with SU(3)×SU(2)_L and break SU(4); 62 of them keep a (1,2,2) zero mode.
- **No-go (charge bit).** In 0 of the 62 is ν_Rν_R the only invariant Majorana component, and in none is the leptonic
  triplet split at all.
  - Proof: a (1,2,2) zero mode with SU(2)_L unbroken forces 2c ∈ ℤ, so ν_Rν_R, ν_Re_R and e_Re_R all carry the phase
    e^{−12πiα}.
  - The non-abelian version: an SU(2)_R element fixing a doublet vector up to the SU(2)_L-centre sign is central.
  - The flux version: the Higgs components carry T3R = ±½, so a Higgs zero mode needs zero SU(2)_R flux.
- **The unique colour projector.** 4 of the 62 classes (one up to conjugation and the centre, i.e. B-I-I) leave only
  leptonic X components. For these:
  - S keeps only the leptonic triplet (3 components);
  - no leptoquark, sextet or quark–lepton Majorana component survives;
  - one family keeps 4/16 zero modes (the leptons).

  This class is W_B = exp(2πi(B−L)). On Pati–Salam representations exp(4πiT3R) = 1, so W_B = exp(4πiY): the order-3
  centre element of the SM group, colour triality.
  - The four are all solutions, of any order.
  - With a = (α,α,α,−3α) and b ∈ {0, ½}, a Higgs zero mode forces c ∈ {0, ½}.
  - An invariant leptonic X component then forces α ∈ ⅙ℤ, and non-invariant quark components leave exactly
    α ∈ {⅓, ⅔} (b = c = 0) or α ∈ {⅙, ⅚} (b = c = ½, the same class times the kernel of SU(4)×SU(2)×SU(2) → PS).
  - Non-abelian holonomies reduce to this case, because the Higgs zero mode makes the SU(2)_R part central.
- **Cone.** With W_B the invariant arena is X = e₄⊗b, b ∈ C².
  - U(2) = SU(2)_R×U(1)_{B−L} acts transitively on the sphere |b| = r, with stabiliser U(1)_Y. So the SM orbit is the
    only vacuum orbit at every radius; only the radial condensation question (the f₂Λ² tuning) remains.
  - The degenerate lightest multiplet of the referee's general arena (`P4_referee.md` l.28–32) is a colour-singlet
    doublet plus a (3,2) leptoquark doublet. W_B projects the leptoquark (phase ω^{±1}) and keeps the doublet.
  - The (8,2,2) and the second (1,2,2) inside the (15,2,2) keep their constant modes. Whether they are light is the
    separate Q7-route question (`P4_referee.md` l.64–69).
- **Families.** 0 classes keep a Higgs zero mode and all 16 bulk fermion zero modes while breaking SU(4). A Wilson
  line that splits quarks from leptons in SU(4) necessarily lifts bulk quarks.
  - Witten's 1985 Calabi–Yau mechanism evades this by pairing twisted components with internal harmonic modes of
    compensating character. That is the job the monolith's Z3 characters and APS units were doing.

**Orbifolds S¹/(Z2×Z2′).**
- With P = CL (colour–lepton parity) and P′ = R (SU(2)_R parity), or the combinations (CL, CL·R) and (R, CL·R):
  - the gauge zero modes are SU(3)×SU(2)_L×U(1)_{B−L}×U(1)_R (6 SU(3) roots, no leptoquark vectors, only the SU(2)_R
    Cartan);
  - with intrinsic phases (½, ¾) for X, X keeps a single ν_R-line component;
  - with (0, ¾) the Higgs keeps a single doublet, R-up (or R-down with (0, ¼));
  - the (15,2,2) loses its leptoquark components (octet and singlets remain);
  - the sextet can be removed.
- Bulk fermions split into quark-only and lepton-only multiplets, the standard orbifold-GUT feature. Complete families
  sit on the PS-preserving fixed point.
- Z2 parities cannot isolate ν_Rν_R on the linear arena. The colour–lepton parity gives qq and ℓℓ pairs the same sign,
  so the zero-mode S always contains quark–quark components with ν_Rν_R. The cone (or a Z3 twist) is needed there.
- **Dictionary.** The two parities are Ad(J₊) on so(6), with commutant u(3), and Ad(J₋) on so(4), with commutant
  su(2)_L⊕u(1)_R. J₊ and J₋ are the programme's framed-observer complex structures (F3: (3,2)-forced complex
  structures give U(3)×U(2)). An orbifold is a physical home for J as a boundary condition, where the separated reading
  had left it as a gauge label [I].
- **Rank.** Inner automorphisms of SU(4)×SU(2)_L×SU(2)_R act factor by factor, so fixing Y = (B−L)/2 + T3R forces fixing
  B−L and T3R separately. The outer automorphisms (charge conjugation of SU(4), L↔R) send Y to −Y or to
  (B−L)/2 + T3L. No boundary condition leaves exactly G_SM; the rank-5 → 4 step needs the X_ν condensate [I].

**The spectral-triple version takes the freedom away** [C, `working/topo_ncg_orbifold_lift.py`].
- In an almost-commutative spectral triple an orbifold parity is an algebra automorphism Ad(u), with
  u = (u_R, u_L, u_4) ∈ H_R ⊕ H_L ⊕ M_4(C), implemented canonically by U = uJuJ⁻¹.
- The only residual freedom is central: the fermion-number phase from the centre of M_4(C), and signs on H_R and H_L.
- Result, for every choice of that freedom:
  - Every SU(2)_R-breaking parity (u_R a unit imaginary quaternion) with SU(2)_L unbroken gives all Higgs components
    the phases ±i. No Higgs zero mode survives.
  - Keeping the Higgs forces u_R = ±1, and then ν_Rν_R, ν_Re_R and e_Re_R share one parity.
  - The colour–lepton parity keeps the Higgs and removes the leptoquark, but it gives qq and ℓℓ the same parity. The
    fermion-number phase only toggles which Majorana sector survives, uniformly.
- So the free intrinsic parities that make the field-theory orbifold work are exactly what the canonical structure
  does not supply. Inside the programme's own formalism the charge-bit no-go of the Wilson lines persists for
  orbifolds too.
- Holonomies need no intrinsic phases: they act through the gauge representation. So the combination that survives
  canonically is **the cone plus the Z3 colour-centre holonomy W_B**. The Z2 colour–lepton parity leaves a lepton branch
  and a quark branch of the cone (X → −X is invisible in S = XXᵀ). The Z3 phase ω² ≠ 1 removes the quark branch.

**Exchange rate.** Each column shows which input the topological datum removes. The Wilson line W_B is one datum; the
orbifold needs one intrinsic phase per bulk field.

| input (option a, `ADDENDUM_2026-09-23_other_side.md` §4) | Wilson line W_B | orbifold (CL, R) |
|---|---|---|
| D5 (Majorana shape), cone | removed | removed (the X intrinsic phase) |
| D5, linear arena | reduced to the charge bit | not removed (qq with ℓℓ) |
| (15,2,2) leptoquark sign | removed | removed (its intrinsic phase) |
| doublet splitting | no | removed (the H intrinsic phase) |
| PQ breaking / m_b | no | no |
| new inputs | an internal space with π₁ ⊇ Z3; the W_B sector; brane or character families; M_KK ≳ 3m_R | an S¹/(Z2×Z2′) orbifold; one intrinsic phase per bulk field; brane families |

The projection is enforced at tree level by the gradient term |D_yX|². Twisted components pay (1/3R)² per unit norm,
so it beats the Schur-convex quartic preference when the compactification scale is a few times m_R [I].

## 4. Can the dynamics choose the topology? [C, `topo_hosotani_z3.py`, `topo_tstar_orientation.py`; A]

**S¹ (continuous holonomy along B−L)** [C]. Use the standard Poisson form: a boson with twist φ contributes
−Σ cos(wφ)/w⁵, a periodic fermion +Σ cos(wφ)/w⁵, and an antiperiodic fermion the alternating sum. At W_B:
- the bosonic twisted degrees of freedom number N_B^tw = 84: leptoquark vectors 18, X colour 12, (15,2,2) leptoquarks 48,
  sextet 6;
- with families on a brane, bosons alone give V(W_B) − V(1) = +130 (trivial lower);
- antiperiodic fermions act like bosons (weight 0.94);
- adding k periodic bulk 4-plets makes V(W_B) < V(1) for k > 7, but the true minimum along the line is then
  θ = 3π, where W = −1, the SU(4) centre: SU(4) is unbroken and every fermion component in the 4 is maximally
  twisted;
- W_B is never the minimum on S¹.

**Actual quotients, both orientations** [C]. The monolith's exact per-weight equivariant Casimirs are:
- S³/T*: e_s = 7/9, e_v = −2/9;
- L(3,1): e_s = 1/18, e_v = −4/9 (script 232, re-run).

In both cases the sector energy is a positive combination of the numbers of twisted fermion and gauge weights, with an
overall sign fixed by the orientation. The weight counts here reproduce script 232 exactly (SM F = 73, G = 8,
V9 = 527; A-I-ω 536).

| space | orientation | content | minimum |
|---|---|---|---|
| S³/T* | committed (principle S) | any | trivial A-I-I; SM best non-trivial (527) |
| S³/T* | textbook (KMS, Euclidean) | 3×16 + 2×45 | D-ω-ω (700), which breaks colour and SU(2)_L |
| S³/T* | textbook | 3×16 | C-I-I |
| L(3,1) | committed | any | trivial |
| L(3,1) | textbook | 3×16 (± 2×45) | D-ω-ω; B-I-I ranks 12th (9th with the 45s) |
| lens proxy (uniform r = 25/106) | textbook | 3×16 + 2×45 | **B-I-I (−13.4)**, then A-I-ω (−12.3) [A1 C3, re-checked] |
| lens proxy | textbook | 3×16 | A-ω-ω |

- On the actual spaces the energy is monotone in twisting: one orientation picks "no twist" and the other "maximal
  twist". Neither the SM class nor B-I-I can be selected.
- The one encouraging line, B-I-I in the lens proxy, needs the 2×45 input and a proxy that script 232 itself
  supersedes on S³/T*.
- So the holonomy sector is an input: the monolith's A4 verdict stands, now for the one class that is compatible with
  the ν_R condensate as well.
- The "topological superselection" reading is not topological. SU(4) bundles over three-manifolds are trivial and the
  monolith computes a bounce between sectors (A2 item l). It is the choice of a metastable state.

## 5. Walls and a fifth dimension: the two-region test, rotated [C, `topo_domain_wall_toy.py`, `topo_domain_slab_toy.py`]

**Why this looked promising.**
- Stage 3 found that a J-compatible chiral bag makes the boundary part of Tr F(D²) the Schur-concave mirror of the bulk,
  but only on a doubled Hilbert space.
- The two-region test then failed because no Γ-odd mass on H_F is Pati–Salam invariant, and because the boundary term
  is area-suppressed.
- A fifth dimension supplies the doubling: a 5D Dirac fermion in the 16 carries both 4D chiralities in the same PS
  representation. Its bulk mass is PS-invariant and Γ-odd, the SM fermions are the Jackiw–Rebbi/Kaplan zero modes, and
  the 4D world is the wall.

**Toy.**
- After Takagi reduction, one flavour block with Takagi value σ: chi₁ = ψ_L, chi₂ = (ψ_R)^c, and the symmetric mass
  operator [[σ·profile(y), Qᵀ], [Q, 0]] with Q = ∂_y + m(y) (forward difference, no doublers). The lattice is periodic,
  600–1200 sites, box 60–120/Λ.
- The test compares rank one with spread at equal norm for the CM cutoffs (1+x)^{−3} and (1+x)^{−2}.
- The flat 4D lock (D > 0, spread) is reproduced by the zero-mode control.

**Results.**

| geometry | index | D (rank one − spread) | verdict |
|---|---|---|---|
| sharp kink, Majorana coupling on the wall (M = 0.5–4 Λ, widths 0.2 and 1/Λ) | 1 | > 0 at every heat-kernel time | lock |
| slab, massless inside with uniform σ, kink outside (M = 1, 4 Λ; d = 0.25–5/Λ) | 1 | > 0 at every t, both cutoffs | lock |
| slab, same-sign mass outside (no zero mode) | 0 | D(t) < 0 in a window of intermediate t that moves to larger t as d grows. The CM mixtures turn negative only for d ≲ 0.5/Λ and only for (1+x)^{−3}; \|D\| ≲ 1e−4 | mixed, cutoff-scale |
| constant mass, wall-localised σ (no zero mode) | 0 | ~ ±1e−4 | mixed |

- The box size has no effect, and halving the lattice spacing changes magnitudes by about 15% and no signs
  (`topo_domain_slab_toy_resolution_check.txt`).

**Reading** [I].
- The index-protected chiral zero mode, the physical SM fermion, carries the Majorana mass as an ordinary 4D mass. Its
  contribution is the flat single trace, and it dominates the bag corrections at every thickness.
- The Schur-concave boundary effect of stage 3 appears only when there is no chiral zero mode, only for cutoff-thin
  slabs, and only for some cutoffs.
- So the topological protection of chirality protects the lock as well.
- This toy is one flavour block with no gauge field. It is a strong hint, not a theorem.

## 6. Beyond the pure metric bundle: a map

Source: `working/agent_A3_literature_map.txt`. Every arXiv ID there was resolved on arXiv, and every pre-arXiv item on
INSPIRE. Items marked "(ours)" in that file are the scout's own derivations; those used below were re-derived here.
Wall labels:
- W1: Majorana orientation / D5.
- W2: doublet splitting, leptoquark, PQ.
- W3: N_gen.
- W4: the top-mass sum rule.
- W5: how the separate PS bundle exists and propagates.

| concept (outside the pure bundle) | what it would supply | against our walls | verdict for the programme |
|---|---|---|---|
| **6.1 Boundary conditions and holonomies**: orbifold GUTs (Kawamura hep-ph/9902423, /0012125; Hebecker–March-Russell hep-ph/0106166, /0107039; Hall–Nomura hep-ph/0103125); Wilson lines (Witten NPB 258 (1985) 75); F-theory flux (Beasley–Heckman–Vafa 0802.3391; Donagi–Wijnholt 0808.2223); PS versions (Dermisek–Mafi hep-ph/0108139; Fukuyama–Okada 0803.1758; Abe et al. 1211.4317; Cvetič–Li–Liu hep-th/0403061) | projection of the vacuum arena; doublet–triplet splitting | W1 on the cone, W2 leptoquark, W2 doublets (orbifold only); never the last rank step (§3). Every PS/SO(10) model found finishes PS → SM with a Higgs or a Dirichlet condition, which is a Higgs at infinite vev (Csaki et al. hep-ph/0305237, /0308038) | re-expression of inputs; needs an internal space; §3–4 |
| **6.2 Bypassing the condensate**: Stueckelberg/Green–Schwarz-massive B−L plus a non-perturbative e^{−U}ν_Rν_R (Ibáñez–Uranga hep-th/0609213; Blumenhagen–Cvetič–Weigand hep-th/0609191); topological BF mass (Allen–Bowick–Lahiri 1991) | the ν_R Majorana mass as an explicitly SM-invariant operator, with no condensate orientation at all | the only logic in which W1 disappears instead of being decided | needs a 2-form or axion and a B−L-violating non-perturbative source. With ν_R, B−L is anomaly-free, so gauge instantons cannot supply it; stringy instantons can. The Stueckelberg charge vector ⊥ Y is the D5 datum in integer form |
| **6.3 Gauge–Higgs (grand) unification**: Hosotani; Hosotani–Yamatsu SO(11) 1504.03817; Furui–Hosotani–Yamatsu 1606.07222; Haba–Hosotani–Kawamura–Yamashita hep-ph/0401183 | the Higgs as A_y (one (1,2,2), no colour partner); a finite potential | avoids W2 by leaving the (15,2,2) arena. W1 untouched: PS → SM by a brane 16 whose ν_R direction is chosen "without loss of generality". W4: m_t is set by bulk masses | the programme's S2 was such a model (decoration); nothing new |
| **6.4 Anomalies and cobordism**: García-Etxebarria–Montero 1808.00009; Wang–Wen–Witten 1810.00844; Davighi–Gripaios–Lohitsiri 1910.11277; Wang 2312.14928 (c₋ = 24); Dobrescu–Poppitz hep-ph/0102010 | ν_R (Z16); N_gen mod 3 | for PS with one 16 per family, no perturbative, global or Dai–Freed anomaly constrains N_gen. The mod-3 results need an exact baryon triality (Z9), a 6D bulk, or Wang's framing hypothesis | W3 stays an input. The fibre's 16 already meets Z16 |
| **6.4′ Spin-PS structure**: Wang–Wen–Witten §5.1.3 | Spin(10) on (Spin(4)×Spin(10))/Z2 needs no spin structure and is anomaly-free: (−1)^F is identified with the gauge centre | the structurally relevant fact for a construction in which Lorentz spinors and PS spinors come from one Clifford module: a *global* tie between the frame bundle and the PS bundle (w₂ matching), which the charged-graviton argument (a *local* statement) does not forbid | cheap kinematic check (§7 item 4) |
| **6.5 Symmetric mass generation**: Tong 2104.03997; Razamat–Tong 2009.05037; Wang–You 2204.14271; Wang–Wen 1809.11171 | gaps anomaly-free mirror or doubled sets PS-symmetrically | produces no order parameter, so nothing for W1. §5 adds that index-protected chiral zero modes keep the lock anyway. Relevant instead to the Krein doubling and the finite Krein-form decision | not a vacuum mechanism |
| **6.6 Flux and index theorems**: Cremades–Ibáñez–Marchesano hep-th/0404229; Abe–Kobayashi–Ohki 0806.4748; Abe et al. 1501.02787; Nielsen–Olesen NPB 144 (1978) | N_gen = flux quanta; Yukawa hierarchies from overlap integrals; Higgs from L–R bifundamentals; flux tachyons | W3 and W4-flavour as topological integers and overlaps; W2 avoided by leaving the arena. Witten (1983): pure-metric KK gives no chirality | re-expression (N_gen becomes an input integer); needs a U(1) flux on an internal space |
| **6.7 Composite and induced gauge fields**: hidden local symmetry (BKUYY 1985); CP^{N−1} (D'Adda–Lüscher–Di Vecchia 1978; Witten 1979); induced gauge theory; Andrianov–Lizzi 1001.2036 | the PS connection as a pull-back (tautological) connection | W5, kinematically. Andrianov–Lizzi: the spectral action *is* an induced action, so heavy-top outcomes (W4) are the generic compositeness failure (cf. Bardeen–Hill–Lindner) | [I] the natural target is the polarisation Grassmannian SO(6,4)/(SO(6)×SO(4)), whose nonlinear sigma model is healthy (Killing form positive on the (6,2,2) tangent space; the 54′ ghost belonged to the linear model), with 24 (6,2,2) pseudo-Goldstones to lift. No vacuum dynamics |
| **6.8 Chamseddine–Mukhanov normal bundle**: 1602.02295, 1308.3199 | the normal-bundle part of an enlarged tangent-group connection is an independent gauge field with no spin-2 partner | the closest precedent for W5 that is free of charged gravitons by construction | test: is the PS connection the normal-bundle connection of a soldered frame inside the fibre's (6,4) structure? (§7 item 4) |
| **6.9 Spinor and twistor unification**: Woit 2104.05099; Krasnov 1912.11282, 2104.01786; Nesti–Percacci 0909.4537; Chamseddine–Connes–Mukhanov 1409.2471 | G_SM as the commutant of complex structures / pure spinors; PS × Lorentz from one Spin(p,q) | kinematic parallels of the programme's kinematic core (SM = stab(R, J, ℓ)); none has vacuum dynamics | cite as the kinematic family; no mechanism |
| **6.10 Vacuum selection**: Li PRD 9 (1974); Peskin/Preskill 1980–81; Witten PRL 51 (1983); MAC; Cordova–Ohmori 1910.04962; GPY 1981; Myers–Ogilvie 0707.1869 | Li sign; alignment; anomaly-matching phases; holonomy double traces | alignment is the only positivity-backed Li-type sign, but with all of PS gauged at one coupling it favours (6,1,1)/Sp(4) (5 broken generators against 9). It helps only after a reduction such as W_B. Holonomy double traces mirror W1: bosons concentrate eigenvalues, periodic adjoint fermions spread them | nothing topological supplies the sign; live: heavy tree exchange (test J), alignment after a topological reduction |
| **6.11 Lorentzian-metric topology**: Finkelstein–Misner 1959; Finkelstein–Rubinstein 1968; Friedman–Sorkin 1980; Torre gr-qc/9411014; Gibbons–Hawking PRL 69 (1992) | the kink number (π₃ of the fibre core); fermionic kinks; geon spin | one abelian charge (Torre: the only local one) plus finite geon groups; no PS, no N_gen, no vacuum | closed for W1–W3. Pin± distinguishability (Carlip–DeWitt-Morette 1988) bears on the J±/χ± reading choices |

**The axion (W2), with a caveat worked out here** [I].
- The PS/SO(10) axion literature puts PQ charge on the Majorana multiplet so that the axion becomes invisible, with
  f_a ~ m_R (Mohapatra–Senjanović Z. Phys. C17 (1983) 53; Holman–Lazarides–Shafi PRD 27 (1983) 995; Ernst–Ringwald–
  Tamarit 1801.04906; Di Luzio 2005.00012).
- But with only the ν_R condensate at m_R and the two doublets at v, the Goldstone bookkeeping is fixed:
  - the gauge Goldstones span {(x, −y v_u, y v_d)} in the normalised phases (Δ, H_u⁰, H_d⁰);
  - so the physical axion is (0, v_d, v_u) whatever the PQ charges are;
  - the Z′ eats the condensate's phase.
- The axion is invisible only if a second field with an independent phase and PQ charge gets a vev at m_R. So the doublet
  wall's axion is not cured by a charge assignment alone. It needs one more high-scale field.

## 7. What this changes, and what is worth doing

**What changes.**
- The question "can topology supply the dynamics?" now has a precise answer.
  - **No, for the sign.** The class-weighted lock covers every flat-connection background. The wall toys show that
    index-protected chiral zero modes keep the lock, and the literature finds no topological Li-type sign.
  - **Yes, for projection.** One Z3 holonomy class, the SM's own centre element, makes the SM orbit the unique vacuum
    orbit on the cone and removes the leptoquark. Field-theory orbifolds can also project the doublets, but only with
    free intrinsic parities, which the spectral-triple implementation does not supply.
- Topology changes the *form* of the open decision's option (a), not its content. The vacuum becomes a discrete,
  stable, ghost-free boundary datum instead of a hard constraint on a potential. The price is an internal space and
  brane (or character-compensated) families. And the sector must be declared, because the one-loop energy prefers the
  trivial or the maximally twisted one.
- The monolith's topological sector carries specific errors worth recording (not editing: the monolith is frozen):
  - its SM Wilson class B-I-ω is incompatible with the ν_R condensate;
  - its "centre resolution" uses the orientation it rejects elsewhere;
  - on its own actual quotient the textbook orientation selects D-ω-ω;
  - A1's C4 (two values of η on S³/T*) and C5 (the orbifold parity count 12+9 should be 13+8) are unverified here.

**Ranked next steps.**
1. **Write up three short, general results** (hours, plus an independent check). They are statements about spectral
   Pati–Salam models in general, like the lock theorem itself:
   - (a) the class-weighted lock, which closes the flat part of the restatement's open problem (b). A2 notes that
     RST l.1734–1735 already claims "any curved or compact background", beyond what test B proved; with (a) the
     broader wording holds for flat connections and CM cutoffs;
   - (b) the charge-bit no-go for holonomies and fluxes, and its survival in the spectral-triple orbifold;
   - (c) "topology projects, it does not select": W_B = exp(4πiY) as the unique canonical colour projector.
2. **If option (a) is taken**, decide whether to state the vacuum datum as the W_B holonomy sector on the cone instead
   of D5 as a hard constraint. It is one canonical datum that also removes the leptoquark sign. But it needs an internal
   space with π₁ ⊇ Z3 and brane or character families, so it is cheaper only if an internal space is wanted for other
   reasons. Otherwise keep D5.
3. **If a dynamical sign is still wanted**, the only source found anywhere remains non-fermion-induced: heavy
   tree-level exchange (test J's (1,1,3) triplet), or gauge alignment *after* a topological reduction (6.10). Topology
   does not add a new candidate. The remaining untested places in the fermion-induced class are:
   - non-flat broken-direction backgrounds: instantons, at e^{−8π²/g²} ~ 1e−123 and negligible; fluxes, which project
     as holonomies do;
   - Lorentzian/Krein signature.
4. **Two cheap kinematic checks for W5** (how the separate PS bundle exists):
   - (i) does the fibre-spinor construction define a (Spin(1,3) × Spin(6,4))/Z2 "spin-PS" structure (Wang–Wen–Witten
     §5.1.3)? That would be a global (w₂-matching) tie between the frame bundle and the PS bundle that the
     charged-graviton argument allows;
   - (ii) is the PS connection a Chamseddine–Mukhanov normal-bundle connection of a soldered frame in the fibre's (6,4)
     structure?

   Neither gives vacuum dynamics. Both bear on "how the gauge fields exist".
5. **W2's axion.** An invisible PS axion needs a second high-scale PQ-charged field. The doublet wall is not cured by a
   PQ charge on the (10,1,3) alone (§6, axion caveat).
6. **Not recommended:**
   - further Hosotani or holonomy *selection* (dead on S¹, S³/T* and L(3,1) in both orientations);
   - SMG or boundary states for W1;
   - metric kinks or geons for W1–W3;
   - fifth-dimension walls as a sign source (the index-protected zero mode keeps the lock).

## 8. Files and caveats

- `working/topo_projection_scan.py`: holonomy and orbifold zero-mode scan. Outputs: `…_run1_output.txt` and
  `topo_projection_scan.json`.
- `working/topo_hosotani_z3.py`: one-loop S¹ energies, W_B versus trivial, and the B−L line scan.
- `working/topo_tstar_orientation.py`: the Z3 sectors on S³/T* and L(3,1) with the monolith's exact Casimirs, in both
  orientations. It reproduces script 232's 527/536.
- `working/topo_domain_wall_toy.py` and `working/topo_domain_slab_toy.py`: the fifth-dimension wall toys, with a
  resolution check.
- `working/agent_A1_…`, `agent_A2_…`, `agent_A3_…`: agent reports, read-only, line-referenced. Treat their
  [inferred] items as unverified except where this note says it re-checked them.
- **Caveats.**
  - Nothing here is pre-registered.
  - The class-weighted lock is a short argument. It should be written up and refereed before it is cited.
  - The wall toys have no gauge fields and one flavour block.
  - The S¹ Hosotani numbers use the standard flat-space Poisson form with on-shell degree-of-freedom counting and no
    brane terms.
  - The scan treats only abelian torus holonomies of order ≤ 12. The non-abelian extension of the no-go is an
    argument, not a scan.
