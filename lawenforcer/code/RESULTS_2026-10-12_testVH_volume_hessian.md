# Test VH: how many choices does λ = −½ need? The volume Hessian against the kinetic routes -- frozen protocol (12 October 2026)

*Written at the author's request of 12 Oct 2026 ("let's do the check and then let's look at the paper. eliminating
choices and making lambda = -1/2 as fixed as it's possible to be"). It follows Test DH
(`RESULTS_2026-10-12_testDH_dirac_hkt_lambda.md`, EXIT F, committed fb647c2) and the Knopki–Kuntz reading
(`notes/test_dh_2026-10-12/knopki_kuntz_reading_2026-10-12.md`).*
- *The author's instruction is taken as the approval to freeze and run.*
- *Refereed before the freeze (12 Oct; `notes/test_vh_2026-10-12/referee_2026-10-12.txt`). Must-fix M1–M4 and should-fix
  S1–S6 were adopted in the text marked "referee". M1–M3 change the expected reading: see section 0.1.*
- *Everything above the marker line at the end is frozen. Results are appended below it. Deviations are recorded
  there as deviations, and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 The question

Every characterisation of λ = −½ so far rests on one physical premise: that the fibre metric is induced by gravity's
action. Each also makes one further choice:
- the minimal (de Donder–Feynman) gauge for the kinetic symbol (the 10 Oct paper (b); GPS2020; Vilkovisky;
  Knopki–Kuntz);
- the π^{0μ} = 0 lift (Test DH);
- gauge-blindness on null planes (paper (a)).

On 12 Oct a candidate with *no* gauge and *no* observer was proposed: **the volume route.**
1. A fibre metric is pointwise. In the derivative expansion of any generally covariant local action, the only term
   of zeroth order is c₀√|g|. Background curvature and matter gradients count as derivatives.
2. Lorentzian metrics at a point form one GL(n)-orbit (Sylvester). So a weight-one scalar density built from g alone
   is c|det g|^{1/2}.
3. Its second variation is ∝ G₋½, in every dimension.

**Pre-registration analysis (12 Oct, before any script).** √|g| has nonzero gradient. Its Hessian is therefore not
tensorial: it depends on the affine structure (field parametrisation) used on the fibre.
- Covariant unweighted variables g_μν, the ontology's Sym²T*, give −½.
- Inverse variables g^μν give +½, which is (7,3) and not Pati–Salam type.
- Densitised variables Φ_r = |det g|^r g_μν give λ_eff(r) = 2r + nr² − (1+nr)/2.
- The GL-invariant symmetric-space connection gives a rank-one form, so no metric at all.

- (Referee M1.) The **vierbein** g = eᵀηe, which the programme needs for fermions and spin-PS, gives **λ = −1** in the
  symmetric (Lorentz-free) gauge. A Lorentz part of the frame variation adds non-DeWitt pieces.
- (Referee M2.) The spectral side reads the metric from the Dirac symbol, which is g^{μν} ∈ Sym²T: the inverse
  variables, **+½**.

So the volume route is gauge-free and observer-free, but it is **parametrisation-dependent**. The programme's own
variables do not agree: covariant g gives −½, the Dirac symbol gives +½, the vierbein gives −1. The kinetic route is the
mirror image: its principal symbol transforms tensorially (parametrisation-free) but needs a gauge.

**Scope (referee M3).** The volume route is an off-shell statement at a non-critical point (Df ≠ 0). With Λ ≠ 0, η is
not a solution. On-shell (de Sitter), curvature terms of the same order Λ enter with a different trace structure and
with gauge dependence. This test does not cover that case.

**The question.** Certify exactly, for n = 3–7, the full inventory of choices:
- what each route needs;
- what each alternative choice gives;
- whether, in each route, the programme's default choice is the one that gives −½.

### 0.2 Premises (declared; not tested)

- **P-IND.** The fibre metric is not independent structure. It is induced by the gravitational action.
- **P-ONT.** The fibre is the open cone Lor(T*ₓX) ⊂ Sym²T*ₓX, with the affine structure of Sym²T* (the metric is a
  form on displacements). This is the programme's definition of the fibre (F1-G). It is used here as given, not
  derived.
  - (Referee M2.) Competing natural affine structures give other values: Sym²T from the Dirac symbol (+½), the
    vierbein (−1), log/normal coordinates (rank one). So P-ONT is a choice counted with the route, not a free premise.
  - (Referee S5.) Any GL-covariant reparametrisation g = Φ + B(Φ−q, Φ−q) shifts the Hessian by ½·tr(q⁻¹B(h,k)), which
    reaches every λ. The inventory is a list of natural structures, not an exhaustive one.
- **P-VAC.** The vacuum energy is nonzero (observed Λ > 0). Its sign scales the form as a whole and does not change λ.

### 0.3 Rules

1. **Freezing.** As in Test DH: the sha256 of the bytes up to and including the marker text; the file is LF and is
   never re-saved; results are appended in binary mode.
2. **Script.** `scripts/vh_check.py`, standard library only (Fraction). It checks the prefix at start-up and refuses
   a real run until EXPECTED_SHA is set. The guard runs before any file is opened. Interpreter: the Codex 3.12
   runtime.
3. **Records.**
   - `results/vh_check_runN_output.txt` and `.json`.
   - A dry run (VH_DRY=1) covers n = 3 only and writes to `notes/test_vh_2026-10-12/dry/`.
   - Failed runs are kept. A crash or exception counts as INVALID, and the run is kept (referee S3).
4. **Blindness.** None is claimed. The formulas in 0.1 were derived by hand before the script. The test certifies
   them exactly and fixes the inventory.
   - Pre-freeze dry runs (n = 3 only): `notes/test_vh_2026-10-12/dry/vh_check_run1`–`run3`, including the referee's
     run2. Run3 included C3(d) and gave λ = −1.

## 1. Objects

- **Dimensions:** n ∈ {3,…,7}.
- **Base points.**
  - q₁ = η.
  - q₂ = AᵀηA, with A upper triangular, unit diagonal, entries cycling 1/2, −1/3, 2/5, −3/7, 1/4, 5/6, −2/9 above the
    diagonal.
  - Both have |det q| = 1. Fractional powers |det q|^p are then 1, and every check is rational.
- **Test vectors.** Fixed rational symmetric h, k with entries generated deterministically ((i+2j+1)/(i+j+2) for h,
  (−1)^{i+j}(2i+j+1)/(3+i) for k; i ≤ j). Plus the symmetric unit basis for Gram matrices.
- **DeWitt-form extraction.** A symmetric bilinear form F on Sym² is *in the DeWitt family* if F = a·tr(XY) +
  b·trX trY on the whole unit basis, with X = q⁻¹h and Y = q⁻¹k.
  - a and b are solved from two entries (an off-diagonal unit pair, then the identity direction) and verified on
    every pair.
  - λ(F) = b/a.
- **Hessian along a line (exact).** For a function f(Φ) = |det Φ|^p and a line Φ₀ + εH:
  - det(Φ₀ + εH) is a degree-≤ n polynomial in ε. It is obtained exactly by Lagrange interpolation from n + 1 rational
    evaluations, not from trace identities.
  - The ε² coefficient of (1+u)^p, with u = det(Φ₀+εH)/det Φ₀ − 1, comes from p·u₂ + p(p−1)/2·u₁².
  - The Hessian is twice that coefficient. Bilinear values come by polarisation.

## 2. Checks

| check | content | pass condition |
|---|---|---|
| C0 | integrity: prefix, runtime, \|det q₁\| = \|det q₂\| = 1, both Lorentzian (exact LDLᵀ inertia (n−1, 1)) | all hold |
| C1 | sanity [tautological; its PASS is not evidence] (referee S4): density: \|det(AᵀqA)\| = det(A)²·\|det q\| for three rational A (so \|det g\|^{1/2} has weight one), and the transitivity witness (every sampled Lorentzian q has LDLᵀ signs (n−1, 1), so it lies in η's GL(n,ℝ)-orbit). The uniqueness of the weight-one density is then Sylvester's law [asserted, standard] | exact |
| C2 | volume route, ontology's variables: at q₁, q₂, the interpolated Hessian of \|det g\|^p in g_μν equals −p·G₋ₚ for p ∈ {1/2, 1, 1/4, −1/2}; at p = ½ it is −½·G₋½, so λ = −½, in every n | exact, every n, q, p |
| C3 | parametrisation inventory of the volume route: (a) Φ_r = \|det g\|^r g for r ∈ {−1/4, 0, 1/8, 1/4, 1/2, 1}, Hessian of √\|g\| = \|det Φ\|^{1/(2(1+nr))} in Φ-coordinates, pulled back by dΦ(h) = h + r·tr(q⁻¹h)·q; DeWitt-family membership and λ_eff compared with 2r + nr² − (1+nr)/2 (skip r = −1/n); (b) inverse variables Ψ = g⁻¹, f = \|det Ψ\|^{−1/2}, pulled back by dΨ(h) = −q⁻¹hq⁻¹: expect λ = +½; (c) the GL-invariant symmetric-space connection (geodesic acceleration hq⁻¹h): ∇²f = D²f + Df(hq⁻¹h) is p²f·trX trY, rank one; (d) (referee M1) the vierbein: g = eᵀηe at e₀ (e₀ = 1 for q₁, e₀ = A for q₂), f = \|det e\|, Hessian in e-coordinates pulled back by the symmetric-gauge map E(h) = ½η⁻¹e₀⁻ᵀh (which satisfies δg = h): expect λ = −1. With a Lorentz part E + ω(h)e₀, where ω(h) = η⁻¹(Mh − hMᵀ) and M = the unit matrix E₀₁, report whether the result leaves the DeWitt family | (a) formula holds exactly; λ_eff = −½ iff r ∈ {0, ½ − 2/n} among the sampled r, so in n = 4 only r = 0; (b) λ = +½; (c) rank 1; (d) λ = −1 in symmetric gauge (the Lorentz-part result is reported) |
| C4 | vacuum: (a) V·√\|g\| for V ∈ {1, −3/2}: the Hessian is −(V/2)·G₋½ (the sign of V scales the form only); (b) a vector term √\|g\|·g^{μν}A_μA_ν: at A = 0 its g-Hessian vanishes [trivial]; at A = (1,1/2,0,…) it is not in the DeWitt family. So at a Lorentz-invariant vacuum (no non-scalar condensate) the zeroth-order Hessian is ∝ G₋½. Other zeroth-order terms (referee S6): the g–φ cross term of √\|g\|V(φ) vanishes at V′ = 0; a fermion mass √\|g\|ψ̄ψ vanishes classically at ψ = 0 but needs the vierbein; ε-tensor/topological terms are metric-independent; gravitational Chern–Simons carries derivatives | exact |
| C5 | kinetic route: the Fierz–Pauli symbol Q(k)(h) = −½k²(h·h − (tr h)²) + \|k·h\|² − (k·h·k) tr h. (a) gauge invariance: Q(k)(h, k⊙ξ) = 0 for the whole unit basis plus h, k, for two ξ and four fixed component covectors k = (1,0,…), (0,1,0,…), (1,1,0,…), (1, ½, ⅓, …), whose causal types are stated at q₁ only (referee S1). By Fierz–Pauli uniqueness, gauge invariance fixes Q up to scale, so C5(a) certifies the symbol (S2); (b) within the linear de Donder family F = k·h − βk·tr h (an assumption; referee S2), the gauge-fixed symbol T = Q − (1/α)\|F\|² is in the DeWitt family times k², for the non-null k samples, iff (α, β) = (1, ½), over the grid α ∈ {1/2, 1, 2, 3}, β ∈ {0, 1/4, 1/2, 1}. There λ = −½ in every n. Uniqueness is analytic and standard ('t Hooft–Veltman 1974; Barvinsky–Vilkovisky 1985); the grid is a check; (c) [asserted, not computed] parametrisation-freedom: the principal symbol of a Hessian transforms tensorially (JᵀSJ) under any field redefinition, at any point | (a) all zero; (b) exactly one minimal point, (1, ½), with λ = −½ |

**C5(c), stated before freezing.** The parametrisation-freedom of the kinetic route is asserted from the standard
transformation law. A nonlinear field redefinition adds dS·∂²Φ to the Hessian, which carries no derivative of h and
so does not touch the principal symbol. C5(c) is therefore a sourced assertion, not a computation, and it is listed in
the results as [asserted].

## 3. Decision rules

- **INVALID** if C0 or C1 fails, or if C5(a) fails (the symbol is mis-coded).
- **EXIT V — VOLUME ROUTE NEEDS EXACTLY ONE CHOICE, AND THE DECLARED PREMISE P-ONT FIXES IT** if all of the
  following hold:
  - C2 passes in every n;
  - C3(a) and C3(b) show that the parametrisation changes λ, and that the ontology's variables (r = 0, covariant)
    give −½;
  - C3(c) is rank one, and C3(d) gives −1;
  - C4 passes;
  - C5(b) finds the unique minimal gauge (1, ½) with λ = −½.

  Reading: every route needs exactly one choice beyond P-IND.
  - The kinetic route needs the minimal gauge. It is parametrisation-free.
  - The volume route needs the affine structure. It gives −½ only under P-ONT, while the programme's Dirac symbol
    (+½) and vierbein (−1) structures give other values.
  - The volume route is therefore NOT less choice-laden than the kinetic route. It trades a gauge for a
    parametrisation.
- **EXIT X** if C2 does not give −½, if C5(b) has no minimal point or more than one, or if C3 or C4 fails (the hand
  formulas are wrong) (referee M4).
- (V⁺ deleted; referee M4: C3(a)'s formula is proven by hand, so parametrisation-freedom is excluded in advance.)
- **Rails.**
  - Never write "λ is derived" without naming P-IND and the route's one choice.
  - The ledger count under Gates 588/603 stays 0.
  - "Gauge-free" for the volume route must always come with "parametrisation-dependent", and holds only off-shell
    (referee M3).

## 4. Stated priors

- EXIT V about 95 %; EXIT X about 5 %.

## 5. Implementation

- **`scripts/vh_check.py`:**
  - guard and records;
  - exact algebra (inverse, determinant by Lagrange interpolation, LDLᵀ inertia);
  - the DeWitt-family extraction;
  - C0–C5 in order;
  - decision.

(Results follow below; nothing above this line was edited after the run.)



## Freeze record (appended 12 October 2026, at freezing)

- **Prefix sha256** (up to and including the marker text): `54bcb0a39a604048ab41d86d6f24a81cb03d62e65bccfaa8be314ab64b0bfe51`.
- **Approval.** Frozen on the author's instruction ("let's do the check", 12 Oct). Refereed before the freeze; the
  report and its disposition are in `notes/test_vh_2026-10-12/referee_2026-10-12.txt`.
- **Start-up check.** `scripts/vh_check.py` (EXPECTED_SHA) refuses a real run on any other prefix.
- **Interpreter:** the Codex 3.12 runtime, standard library only.


## Results: Test VH (run 1, 12 October 2026)

- **Script:** `scripts/vh_check.py` (sha256 666de4b9...). Prefix check passed (54bcb0a3... = EXPECTED_SHA); Codex 3.12.14,
  standard library only; 4 min 32 s.
- **Records:** `results/vh_check_run1.json`, `results/vh_check_run1_output.txt`.
- **Checks:** C0, C1, C2, C3, C4, C5a, C5b all PASS (n = 3–7, base points q₁, q₂); no failure line.

**VERDICT: EXIT V — VOLUME ROUTE NEEDS EXACTLY ONE CHOICE, AND THE DECLARED PREMISE P-ONT FIXES IT.**

The inventory, exact in every n:

| route | its one choice | value with the default | values with the alternatives |
|---|---|---|---|
| kinetic (Fierz–Pauli symbol), parametrisation-free | the gauge, within the linear de Donder family | −½ at (α, β) = (1, ½), the unique minimal point of the grid (C5b) | non-minimal: no fibre metric at all |
| volume (Hessian of √\|g\|), gauge- and observer-free, off-shell | the affine structure of the fibre | −½ in covariant g_μν (P-ONT) (C2) | inverse/Dirac symbol +½; vierbein −1 (symmetric gauge; Lorentz part leaves the DeWitt family); densitised λ_eff(r) = 2r + nr² − (1+nr)/2 (in n = 4, −½ only at r = 0); invariant connection rank one (C3) |
| zeroth-order matter at a Lorentz-invariant vacuum | — | V√\|g\| → −(V/2)·G₋½; vector condensates leave the family (C4) | — |

Reading, under the frozen rails:
- The volume route does not remove a choice. It trades the gauge for a parametrisation, and the programme's own
  structures disagree on it: covariant −½, the Dirac symbol +½, the vierbein −1.
- The kinetic route is parametrisation-free, and its choice, the minimal gauge, is unique in its family.
- The route with the fewest choices therefore remains the gauge characterisation of the 10 Oct paper.
  - Theorem (a) uses the gauge orbits but no gauge-fixing, no observer and no parametrisation (it is tensorial).
  - Its only premise is the principle itself: pure-gauge null deformations have zero length.
- The minimal gauge of the kinetic route, Test DH's lift and Knopki–Kuntz's fixed point are all shadows of that one
  principle.
- Ledger count 0.
