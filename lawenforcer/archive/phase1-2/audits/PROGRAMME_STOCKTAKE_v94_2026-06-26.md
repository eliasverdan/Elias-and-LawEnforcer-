# v94 Metric-Bundle ToE — Whole-Programme Stock-Take (post audit+fix session, 2026-06-26)

## 1. The two headline claims

**The DEFENSIBLE claim (what the paper actually earns).**
*Given four explicit structural inputs (I1–I4 below), the kinematic chain from "the configuration space is the bundle of Lorentzian metrics" to "one chiral Pati-Salam generation in the **16**, with gauge group SU(4)×SU(2)\_L×SU(2)\_R, broken to the SM by a unique minimal Z₃ Wilson line, with a parameter-free generation count of three carried by a K3/E8 lattice index" is a chain of representation-, Lie-, Clifford- and lattice-theory theorems, each verified by a committed script.* In addition, a small number of genuine **parameter-free ratios and signs** drop out: the cosmological-constant **sign** (de Sitter, from `R_F=-36`), the Witten-gap ratio `M_X = sqrt(189) Λ`, the KK ratio `a = sqrt(135) e^{-57/4}`, the conformal-desert `b₀(SU(4))=0`, the Georgi–Jarlskog ratio-of-ratios `=9`, and the (n\_s,r)≈(0.964,0.004) Starobinsky shape. This is a substantial, honestly-stratified result.

**The UNSUPPORTED claim (what the paper must NOT be read as asserting, and does not).**
*A full parameter-free derivation of the Standard Model.* The paper does **not** derive: (i) the absolute mass scales — `Λ_det = 4.970e14 GeV` is explicitly a **calibrated** 4-digit number resting on a back-solved `D_CW = e^{-1.03}`, with the honest forward output only a factor-2 band `[3.2,6.4]e14 GeV`; (ii) the flavour structure — every CKM/PMNS/mass-ratio number is a **data-anchored ledger** consuming measured anchors (`m_s/m_d=20`, `|V_us|=0.2257`, the neutrino splittings); (iii) the neutrino spectrum — ordering, `m_3=0`, and absolute scale rest on unrefereed companion notes; (iv) the CC **magnitude** — unsolved, residual `~10^100–10^105` orders. Three generations itself is now correctly labelled an **input realised geometrically**, not an output (`rem:colour-period-sources`: "no-mixing ⟺ E₈ local singularity ⟺ the index-three chiral generations exist").

## 2. The unconditional core (rep/lattice theory, given I1–I4, script-verified)

This is the paper's genuine spine. All results below are pure algebra given the inputs, with committed passing scripts.

**Kinematic spine.**
- Bundle `Y14→X4`, fibre `Sym²(T*X)=R^10`, vertical-horizontal split (`prop:splitting`).
- DeWitt form `G_λ`, signature `(7,3)` for λ>−1/4 and `(6,4)` for λ<−1/4 (`prop:sig`, script 01); uniqueness of the one-parameter family (`thm:unique`).
- Max compact `K = SO(6)×SO(4) ≅ SU(4)×SU(2)_L×SU(2)_R` = Pati-Salam (`prop:maxcompact`).
- **16** → `(4,2,1)⊕(4̄,1,2)` = one chiral SM generation incl. ν\_R (`thm:branching`); exactly one generation from Δ⁺ (`thm:one-gen`).
- Trace-reversal involution distinguishes λ=−1/2 as the GR value (`lem:Tprops`).

**Two status changes this session strengthened the core:**
- `thm:n45-multiplicity`: `n₄₅=2` now correctly pinned by **rank-2 Clifford-bilinear selection** (Σ^A span Λ²(10)=45), not the erroneous Spin(10)-Schur appeal — which fails because under the actual structure group `K=Spin(6)×Spin(4)` the SU(4)-adjoint has multiplicity **two** in 16×16̄ (footnote at L16356; scripts 27, 28).
- `prop:gauge-signature`: Euclidean fibre corrected to `(9,1)/SO(9,1)` (was an erroneous `(10,0)/SO(10)`); the conformal mode keeps `sgn(1+4λ)<0` in every base signature, so a Wick rotation gives total `(13,1)` not `(14,0)`. **The "SO(10) GUT restoration / B-L unification" black-hole narrative is RETRACTED.**

**Gauge-reach skeleton (the load-bearing negative results).**
- Metric Levi-Civita activates only 6 of 21 PS directions (`prop:holonomy-obstruction`).
- `n`-decomposition `(2,1)+(1,2)+(1,1)` (`thm:n-decomposition`, script 18); order-3/4/odd-order reach theorems and no-gos (scripts 19–26); the **permanent 3-dim j=1 residual** not closable by any discrete symmetry, anomaly, topology, or parabolic-Levi argument (Path-A/B/C/D all closed negative).
- Wilson-sector AHS rigidity `H¹=0` (`prop:ym-wilson-rigidity`, script 61); χ-ν adjoint-spinor map (`thm:chi-nu-reduction`, script 27).

**K3/ADE lattice arithmetic (the three-generation plumbing).**
- Primitive A₂-in-E8 ⇒ E6 complement; discriminant glue `A_{A2}=A_{E6}=Z3` (`thm:k3-ade-wilson-link`, scripts 89–91, 96).
- E6 Du Val link `S³/T*`, `H₁=T*/Q8=Z3` = the Wilson Z₃ (`cor:z3-boundary-discriminant`).
- Nikulin embedding uniqueness (`rem:root-summand-hypothesis`, script 96).
- Sector-triple index identity summing to `ind_{K3}=3` (`thm:regular-z3-k3`, script 91); period-fixed selection with `A≥8`, mixed-root minimisers (`thm:period-fixed-selection`, script 92); period-tilt stability for ε≤1/20 (`prop:period-stability`, script 94).
- **External Austermann attribution WITHDRAWN this session** (`rem:austermann-provenance`); `c1²=8` now carried internally by scripts 91–96.

**Wilson / EW group theory.**
- Z₂ cannot break SU(4)→SU(3)×U(1) (`prop:Z2-fail`); the unique minimal Z₃ Wilson line breaks PS to the SM (`thm:Wilson`, `prop:Z3-minimal`); spherical-space-form classification (`thm:topology-classification`).
- `(2,2)` of R4⁻ → SM-Higgs quantum numbers `(1,2)_{1/2}` (`prop:R4-decomp`); tree coset potential `V_tree=0` (`prop:flat-potential`); no propagating Higgs in the coset (`cor:no-Higgs`).

**Flavour no-go stack (the genuinely strong flavour content).**
- Flavour-blindness `y_ij ∝ δ_ij` to all orders, in PT, under any T*-invariant potential (A₄-Schur), in the spectral action, and under gauge instantons — "the generation index is not a gauge quantum number" (`thm:pert-nogo`, `thm:a4-schur`, `thm:spectral-nogo`, `thm:inst-nogo`).
- Z₃ Yukawa texture ⇒ b–τ unification (`prop:z3-texture`); Georgi–Jarlskog `=9` (`prop:GJ-factor`).

**Neutrino textures.**
- Rigid 2+1 M\_R texture (pseudo-Dirac + Majorana singlet) and generalised-permutation m\_D, both from the Z₃ selection rule (`prop:MR-texture`, `eq:mD-texture`); seesaw block structure with θ₂₃=π/4 algebraic (`eq:nu-eigenvalues`). **Resonant leptogenesis VANISHES** — the pseudo-Dirac CP asymmetry is identically zero (`prop:MR-texture`, script `verify_resonant_leptogenesis_Z3.py`, 7/7).

**Cosmology — the one parameter-free output.**
- CC **sign** positive (de Sitter) from `R_F=-36` under λ<−1/4 (`eq:Lambda-geom`); conformal desert `b₀(SU(4))=0` (`sec:conformal-desert`); DM mass `m_ρ3=(7/2)M_3` and Z₂⊂Z(Q8) stability (`sec:dark-matter`).

## 3. The conditional superstructure (by layer)

**Layer-A (local spectral-action / heat-kernel positivity).**
- Single-functional unification of the **bosonic** sector via the a₂ Seeley–DeWitt coefficient (`thm:single-functional-unification`) — explicitly Layer-A, and **bosonic-only**.
- Compact-sector restriction `A^m=0` via Killing-form ghost argument + symmetric-pair/Goldstone reading (`thm:compact-reduction`, script 98) — conditional on committing to Ad-invariant YM dynamics.
- Trace-determinant factor `D_tr=189^{-1/11}` (`thm:trace-sector-zeta-weight`, script 106); CW character identity `χ_R(W₄)−dim R=−9` (`thm:Dvac-CW-identity`, script 107).
- Higgs Morse-trace threshold `λ(Λ_PS)=0.0176`, closing to `m_H≈125–126 GeV` (`prop:higgs-morse-trace-threshold`, scripts 59,60). **Rebased this session** from the old `λ=0` diagnostic; **the m\_H entry is now labelled CALIBRATED/conditional.**
- Hosotani closure `{3,4}→3` for the generation count; E6-vs-lens-cap SA preference (scripts 100,101) — **upgraded this session** to Layer-A.
- Starobinsky (n\_s,r) shape; `M_S` geometry-fixed to factor 1.34 of A\_s.

**Layer-B (Wick / Krein J-trace on the compactified (13,1) at the vacuum).**
- Harish-Chandra Plancherel definition of the Wick-rotated fibre trace on SL(4,R)/SO(4), provably convergent (`prop:Zreg-convergent`, app:plancherel, script 88); the non-perturbative remainder is `≤0` and `<<10^{-10}` at physical cutoff — a **genuine negative result** severing the Δ\_PS≈3.9 match from "non-perturbative content."
- Krein/Pontryagin J-trace carrying the correct local a\_2n (`thm:krein-jtrace`, conditional on H1–H3, verified in script 88).
- **(7,7)→(13,1) bridge (this session):** shift-mode slaving + exact vacuum factorisation (`lem:shift-mode-slaving`, `lem:vacuum-factorisation`, `thm:seven-seven-vacuum-jtrace`, script 103, 19/19) — conditional on vacuum (V), compactness (C), ultrastatic frozen-slice (S).
- `D_rest=1` BRST exhaustion (`thm:trace-brst-exhaustion`); colour-period condition (`thm:colour-period-root-summand`).

**Layer-C (Lorentzian non-perturbative absolute trace — weakest).**
- Absolute cutoff central value `Λ_det=4.970e14 GeV` and downstream `M_3, m_ρ3, M_X` (`thm:conditional-det-cutoff-closure`) — **4-digit value is target-calibrated**; honest forward band `[3.2,6.4]e14` (`rem:lambda-det-forward-vs-calibrated`, script 104).
- Finite determinant-sector CC normalisation (`thm:cc-determinant-normalisation`, scripts 67–70) — a subtraction theorem, **not** a CC magnitude prediction.

**Branch-anchor ledgers (data-anchored, not parameter-free — paper's own label).**
- Schur-A₄ CKM/PMNS leading matrix and ±1/12 sub-leading cells: θ₁₂, |V\_cb|, |V\_ub|, δ\_CKM=arccos(1/3) (`thm:schur-a4-ckm-pmns`, `prop:subleading-a4-orientation-blocks`, scripts 52–57) — consume `m_s/m_d=20` and `|V_us|=0.2257`.
- `m_c/m_u` exponent and the `F_CKM=exp(1.12)` bridge (`prop:mass-formula`, `rem:mass-hierarchy-status`) — the factor-2.6 residual is a calibrated prefactor.
- Inverted neutrino spectrum, `m_3=0`, Σ=0.1004 eV, m\_ββ band (`eq:nu-io-minimal-spectrum`) — built from NuFIT splittings.
- `D_req` pinning identity (`prop:required-full-determinant-pinned`, script 104); η\_B and DM–baryon concordance bands.

**Note-dependent (unrefereed companion notes).**
- PMNS=I strict identity + Banks-Seiberg breaking (SeesawLowScaleNote).
- `M_R~10^10` GeV, y\_M-independence, Resolution-2 `y_D^(3)~3e-3` (OrbifoldNote, SeesawLowScaleNote).
- Center-resolution Wilson vacuum selection (OrbifoldNote); `R_fibre=-36` companion cross-check (script 108); the seven-avenue CC survey (CosmoConstNote).

## 4. The structural inputs (the explicit short list the whole edifice rests on)

- **I1** — positive graviton energy ⇒ λ<−1/4 ⇒ fibre `(6,4)`. *Load-bearing physics; the Hamiltonian constraint is delegated to GHP1978, so "(6,4) from positive energy" is equivalent-to-input, not self-contained.*
- **I2** — spinor-as-matter; the **bundle of Lorentzian metrics** (not a frame/vierbein bundle) is fundamental; minimal-SM fermion content.
- **I3** — colour = primitive A₂-in-E8 placement (no-mixing) = three chiral generations exist (geometrically realised as the E8 singularity).
- **I4** — order-three Z₃ caps / Wilson line.
- Plus: selection of the **maximal compact** K over other real forms of SO(6,4) (a YM-unitarity choice folded into "unconditional"); the imported **compact K3 spin^c index**; the Pati-Salam **vacuum** ε=I; the **ultrastatic frozen-slice** (S) for the Wick value-lift; spacetime **orientation** (fixes L↔R / which SU(2) is weak); and the **calibration anchors** for absolute scale and flavour.

## 5. Open gaps, ranked

**Foundational.**
1. **Single-functional matter-kinetic theorem.** The full action is constructed **term-by-term**; only the bosonic sector is one functional (a₂). Inner fluctuations of a Connes triple produce bosons, not fermion reps, so the adjoint ψ in the **45** is not recoverable from an almost-commutative Dirac operator. *Closability: hard.*
2. **Absolute non-compact (7,7) trace.** Drop compactness and the negative index diverges as `Λ^10` (script 103 Part 3); no definitizable operator, no Lorentzian spectral action in indefinite signature. *Likely-unclosable.*
3. **CC magnitude.** Residual `~10^100–10^105` orders; the 186=186 emergent-SUSY cancellation is retracted; only Avenue D gives partial brane-piece closure (`f_cancel≈0.83`). Sign is parameter-free; magnitude is an external datum. *Likely-unclosable.*
4. **Three generations is an input, not an output.** `no-mixing ⟺ E8 singularity ⟺ three chiral generations`; the static determinant actually **disprefers** enhancement (script 101). The single dynamical selection question (does the stable saddle drive K3 to the E8 locus?) is open. *Hard.*
5. **Absolute scale rests on calibrated determinant factors.** `Λ_det` 4-digit precision = back-solved `D_CW=e^{-1.03}`; first-principles CW (script 107) pins only `|V_CW|=O(1)` and a representative evaluation **returns the opposite sign**. *Major; the sign of `V_CW^dim` is the single most actionable referee target — likely-closable.*

**Major (non-foundational).**
- Propagating 125 GeV Higgs vs algebraic order parameter (the metric section is spin-2 geometry, not a scalar; the actual propagating Higgs is reassigned to the ν-field at ~10⁸ GeV). *Hard.*
- |H|⁴ EFT-matching of the Morse-trace threshold rests on a "conformal weight four" assertion, not a Wilsonian match. *Likely-closable.*
- The Schur-A₄ θ₁₃/Cabibbo "derivation" is post-diction: the exp(1/12) cell was identified **because** it ≈ the required 1.08636. The off-diagonal Cabibbo mechanism (gravitational instanton zero modes) is an explicit open problem. *Hard.*
- PMNS=I and TeV breaking depend entirely on unrefereed SeesawLowScaleNote; internal tension with the main-text maximal-θ₂₃ derivation is unreconciled. *Likely-unclosable / likely-closable respectively.*
- EW hierarchy reduced ~32→~7.5 orders but **unsolved**.

**Integrity flag (script surface).**
- Three scripts cited for the neutrino/DM/cosmology sectors do **not** exist in `v94/scripts/`: `77_tstar_neutrino_hierarchy_audit.py` (the `77_*.py` slot is occupied by `77_rho_endpoint_starobinsky_bridge.py`), `verify_lepto_dm_concordance.py`, `verify_dm_instanton_decay.py`. Also absent: `verify_spectral_remainder.py`, `verify_kappa_first_principles.py`, `verify_seesaw_low_scale.py` (the latter lives with its note). So the session memo's "verified by committed scripts is now literally true" holds for the **numbered 01–108 core** but is **FALSE for these neutrino/DM concordance claims** ("11 PASS" is currently unbacked in-repo). *Likely-closable — either commit the scripts or downgrade the claims.*

**Falsifiable tests (genuine predictions a referee can use to kill the model).**
- `m_3=0` inverted ordering: excluded if JUNO/DUNE establish normal ordering or push Σ below the IO floor.
- Proton decay: `M_X≈6.2–6.8e15 GeV` ⇒ `τ_p(p→K⁺ν̄)≈(3.0–5.9)e33 yr`, upper end at the current Super-K limit; Hyper-K non-detection pressures the cutoff band.
- Starobinsky (n\_s,r)≈(0.964,0.004): LiteBIRD / CMB-S4.
- δ\_CKM=arccos(1/3)=1.231 rad vs global-fit ≈1.20; GJ `=9` vs 10.3 (15%).
- TeV Banks-Seiberg scalar S (FC top decays) at HL-LHC.
- Black-hole B-L violation, no remnants, Hartle-Hawking, info preservation — survive the (9,1) correction but are **kinematic and conditional** on an underived dynamical signature-crossing.

## 6. Integrity status

- **Companion-note dependence is real and concentrated** in the neutrino/seesaw, PMNS, orbifold-Wilson-selection, CC-avenue, and fibre-curvature claims (SeesawLowScaleNote, OrbifoldNote, HiggsHierarchyNote, CosmoConstNote, ConnectionFromFermionNote). These are the softest layer and a referee should treat anything resting solely on them as unverified.
- **Script-verification surface:** the numbered `01–85, 88–108` core (+ 89, 90 reconstructed + `verify_resonant_leptogenesis_Z3.py`) is committed and passing — "verified by committed scripts" is now literally true **for the core**. The exception is the three missing neutrino/DM-concordance scripts above; this is the one place where the session's completeness claim does not hold and should be corrected before submission.
- **What this audit+fix session changed (net honesty improvement):** (i) `n₄₅=2` re-justified via Clifford rank-2, removing a false Spin(10)-Schur step; (ii) Euclidean fibre corrected `(10,0)→(9,1)`, retracting the SO(10)-GUT-restoration narrative; (iii) resonant leptogenesis **retracted** (CP asymmetry vanishes) → standard hierarchical DI; (iv) `Λ_det` 4-digit value and `m_H` relabelled **CALIBRATED**, with an honest factor-2 forward band; (v) three generations relabelled an **input realised geometrically**, with the static determinant shown to disprefer enhancement; (vi) the 186=186 CC cancellation retracted; (vii) Austermann external attribution withdrawn, the index carried internally. Every change is a **downgrade of an overclaim or a correction of an error** — the direction is uniformly toward honesty.

## 7. Honest bottom line

A fair external referee should conclude that this paper establishes a **genuine, non-trivial, machine-checked kinematic result**: that the bundle of Lorentzian metrics, given a positive-energy graviton condition and a spinor-as-matter framing, forces a Pati-Salam structure group with exactly one chiral SM generation in the **16**, a unique minimal Z₃ Wilson breaking to the SM, and — via clean K3/ADE/Nikulin lattice arithmetic — a generation count of three, together with a handful of authentic parameter-free outputs (the de Sitter CC **sign**, `M_X=sqrt(189)Λ`, `b₀(SU(4))=0`, GJ=9, the Starobinsky shape). It does **not** establish a parameter-free Standard Model: the absolute mass scale is a calibrated factor-2 estimate, the entire flavour and neutrino sector is a data-anchored ledger plus unrefereed companion notes, and the cosmological-constant magnitude, the matter-kinetic single-functional theorem, and the absolute Lorentzian trace are all openly unsolved. The paper's distinctive virtue is its **stratification discipline** — it labels each of these honestly (UNCONDITIONAL / Layer-A/B/C / branch-anchor / note-dependent / open) and, in this session, actively retracted its own prior overclaims. The correct one-line characterisation is: *a rigorous, well-instrumented derivation of the SM's discrete/group-theoretic skeleton from metric-bundle kinematics, with the quantitative SM (scales, flavour, neutrinos, CC magnitude) remaining conditional or open and clearly marked as such.*

---

Key file paths: `<repo>\sm_from_lorentzian_metrics_standalone_clean.tex` (monolith), `<repo>\scripts\` (committed scripts). Verified live against the .tex: `rem:colour-period-sources` (L5275, the three-generations-as-input equivalence chain) and `rem:cc-assessment` (L10758, the ~100–105 orders honest CC baseline + 186=186 retraction). Confirmed missing from `scripts/`: `77_tstar_neutrino_hierarchy_audit.py`, `verify_lepto_dm_concordance.py`, `verify_dm_instanton_decay.py` (the `77` numeral is reused by `77_rho_endpoint_starobinsky_bridge.py`).