# v94 metric-bundle programme — whole-programme stocktake

**Current through:** 2026-07-30 (§0c: flavour endgame Gates 357–375; verification-debt closures Gates 376–381). Gates 353–356 in §0b; RA decision + rounds 4–7 propagation 2026-07-26 in §0a.
**Supersedes:** the 2026-07-14 contents of this file and the dated June stocktakes.
**Authority rule:** later numbered gates, the adversarial verification ledger, and the programme audits (`PROGRAMME_AUDIT_2026-07-26.md`; `PROGRAMME_AUDIT_2026-07-30.md`, which carries the current whole-programme state ledger and the ranked attack map) override older narrative summaries when they conflict.

---

## 0a. 2026-07-26 — the RA decision and what it changed

The audit (`PROGRAMME_AUDIT_2026-07-26.md`) found two verified defects. Both are now
resolved, and the resolution changed the programme's architecture rather than a
detail.

**D2 — the geometry fork, decided as RA.** The paper derived
\(\Sigma\perp E_8^{(1)}\) with colour \(A_2\) collapsed. Because \(A_2\) and \(E_6\)
span \(E_8\) rationally, their common perp in \(\mathbb R^8\) is \(\{0\}\): collapsing
both collapses all 240 roots, giving an \(E_8\) point with link \(S^3/2I\) and
\(H_1=0\) — no deck \(\mathbb Z_3\), no three characters, no \(\eta\)-ledger. The
alternative repair (primitive \(A_2\oplus E_6\)) is **dead**: the 162 mixed roots it
would remove split 81+81 and are exactly `thm:period-fixed-selection`'s minimisers —
the three generations, on that route, *are* the three cosets.

**Decision taken: RA.** \(\Sigma\perp A_2\) is withdrawn, \(G_{\rm geom}\) with it,
colour is realised in the fibre/Wilson sector, and the K3 sector triple is demoted
from origin-of-the-family-count to compatibility check.

**What replaces it.** The count comes from a cover of *physical spacetime*, where the
threefold cover exists (unlike on \(W\), where \(\delta_{\rm cov}[p]\neq0\)). Net
effect on the input ledger:

| Was | Now |
|---|---|
| \(G_{\rm geom}\) | **withdrawn** |
| \(G_{\rm ind}\) | **demoted** to a compatibility check |
| \(A_{\rm reg}\) | **derived**, twice independently |
| \(H_{\rm IM}\), \(m=1\) | **dissolved** |
| \(H_{\rm full}\) | **theorem** (\(\mathrm{Br}(X)=\mathrm{Tors}\,H^3=0\)) |
| — | one new hypothesis: *the family label is not a gauged continuous symmetry* |

**D1 — `thm:forcing`.** The \(\eta\)-integrality step was invalid (each sector carries
its own bulk term; \(B_0-B_1=2/3=(\eta_0-\eta_1)/2\) exactly, so all ten assignments
have total index 3). Repaired to the two-form criterion: reality forces \(s_M=0\);
nondegeneracy leaves the regular assignment and \(3\chi_0\); a nonzero Dirac form at a
different deck charge removes the latter. Both Y14 papers corrected, suite 412,
verified clean-room three times.

**Propagated into the monolith** (426 pp, 0 undefined): new
`sec:cover-family` (`thm:cover-family`, `thm:two-form-forcing`, `prop:Hfull`),
new `sec:aps-layer-status`, `rem:E6-not-E8-contraction`,
`rem:period-selection-rescoped`, `rem:RA-status` as the governing authority for the
~90 downstream `A_reg`/`G_ind`/`G_geom` conditionals, and an updated input ledger.

**Two residuals attach to the new hypothesis** and are stated, not hidden: the
identification of the homogeneous cover pushforward with the physical \(Y^{14}\)
matter operator; and an exclusion of the 3-dimensional irreducible of \(T^*\)
independent of the character branch (the imported gauge-viability scan is a
gauge-holonomy statement and does not cover it).

**Also settled:** the B-convention binary is \(s=+1\), so the conformal \((1,0)\)
theorem applies to the transmission realization and *not* to the named APS operator —
harmless, since only the index is now load-bearing. Majorana nondegeneracy reduces to
a point condition (the coefficients are constants on the trivial flat line).

## 0b. 2026-07-27 — flavour UNRESOLVED, not closed (Gates 353-356)

The route the stocktake itself named as "the remaining physically motivated
phenomenology route" has been built and run, with every parameter declared
before fitting, on the byte-identical Gate-343 benchmark.

**Declared:** Gate 347's two-spurion Yukawa branch; Y_nu unsuppressed at the
up-sector scale (zero new parameters); Majorana source = the thm:weld boundary
condensate; texture = the committed 2+1 at the reality-forced s_M = 0 (3 real
parameters, not 12); scale bounded to [0.43, 3.95]·M_KK. Dirac spurions
Z3-graded, which forces s_1 != s_2 by a new degeneracy no-go.

**Result (matched-effort, 40 starts each -- Gate 355).** Graded variant: 13 raw
inputs, Jacobian rank 12, standardized RMS **16.62**, 0.95 dex. Plus one graded
mediator direction (Gate 354): 18 raw, rank 17, RMS **8.16**, 0.59 dex. Ungraded
control: 25 raw, rank **20 = saturated**, RMS **4.60**, 0.51 dex. (The 9.67
originally reported for the control came from 10 starts and is superseded.)

**Reading, as corrected by Gate 355.** The seesaw does exactly what Gate 347
predicted: the proportionality catastrophe is gone (321.93 -> 16.40) and CKM
angles recover the right order of magnitude. The predictive (graded) variant
nevertheless fails decisively and does not improve on Gates 343/346.

**A diagnostic claim made here has been RETRACTED.** Gate 353 argued that the
rank-saturated control "still cannot get below RMS 9.67" and concluded the
obstruction is the two-spurion Pati-Salam span. That control was under-searched
at 10 optimiser starts; at 40 it reaches **RMS 4.5956**. Gate 354 then tested a
third, graded, species-sensitive mediator direction and reported RMS 8.16 at
rank 17 as structural content -- also withdrawn by the same control.

**What the corrected data say.** RMS tracks effective rank monotonically:
rank 12 -> 16.62, rank 17 -> 8.16, rank 20 -> 4.60. There is no evidence of a
structural obstruction distinct from parameter count. Even at saturation the fit
does not pass (RMS 4.60 vs a pass at <1; 0.51 dex vs a 0.03 dex band), and the
40-start run plateaus from start 20, which is suggestive of residual tension but
no more than that.

**Consequence, after the Gate-356 re-audit.** All five declared
parameter-counted flavour routes (343, 346, 347, 353, 354) have been run and
none produces a predictive model near the benchmark. But the strength of that
statement must be qualified, and Gate 356 forces the qualification.

**Every negative flavour result here is an optimiser UPPER BOUND on badness,
and upper bounds fall with more search.** Under-search therefore makes these
negative results look STRONGER than they are. One case has already moved by a
factor of two (Gate 353's control, 9.67 -> 4.60), and Gate 347's recorded value
moved by a factor of 2.7 (321.93 -> 121.25). Gates 343 and 346 keep their
recorded numbers only because their bespoke search ladders beat a generic
40-start multistart -- which is a point in favour of those designs, not evidence
of convergence.

**Corrected reading of the flavour sector.** No search has found a predictive
(low-rank) model near RMS 1, and several searches were demonstrably not
converged. The sector is **unresolved rather than closed**. The programme should
say "we have not found one", not "there isn't one", and should not assert any
localisation of blame.

**What survives untouched, because it does not come from an optimiser:** the
degeneracy no-go (singly-graded Hermitian 3x3 has a doubly degenerate spectrum);
the Pati-Salam proportionality identity at Y_nu -> 0 (measured angle sine
4e-9, a property of the sum rules); the rank measurements; and the declaration
discipline itself.

**What would actually settle it:** an analytic obstruction of the kind the
degeneracy no-go already supplies for a sub-case, or a genuine global bound on
inf chi^2 for a declared low-rank model. Bounded multistart cannot certify a
floor, however many starts are spent.

**Standing methodological rules adopted 2026-07-27.**
 (i) No structural conclusion from comparing optimiser outputs unless budgets
     are matched and the convergence plateau is shown.
 (ii) A run finding a LOWER value supersedes; a run finding a HIGHER value says
     nothing. You can refute a floor by beating it; you cannot confirm a floor
     by failing to beat it.
 (iii) Rank probes need per-parameter step sizing on models whose internal
     scales are widely separated (Gate 346's rank-3 was an artefact).

Detail: `SEESAW_COMPLETION_DECLARED_PARAMETERS_GATE_v94.md` (retraction banner),
`MATCHED_EFFORT_CONTROL_GATE_v94.md`, `MATCHED_EFFORT_REAUDIT_GATE_v94.md`;
certificates 353 (8/8), 354 (7/7), 355 (4/4), 356 (6/6).

## 0c. 2026-07-28/30 — the flavour endgame (Gates 357–375) and the verification-debt closures (Gates 376–381)

**Flavour (Gates 357–375), resting state.** The declared-parameter campaign
continued past §0b and ended in a scope correction plus two closed escapes:

- The two-spurion/pencil model fitted throughout Gates 353–370 **does not
  appear in the monolith** (Gate 370's own first conclusion was retracted the
  same day). Its comprehensive failures — the RMS floors, and the sharp wrong
  forward prediction sin²θ₂₃ = 0.135 — refute an exploratory branch, not a
  paper claim; no monolith change was warranted on account of Gates 353–370.
- Durable, optimiser-free structure from the arc: the **pencil theorem** (all
  four Yukawas on H₀+tF at t ∈ {1, −3, ρ, −3ρ}; one complex ρ carries both
  mixing matrices); the **seesaw inversion** (M_R is determined, never
  fitted); the degeneracy no-go; and the discovery that thm:weld had been
  inert in Gates 353–362.
- On the committed chain: the Majorana 2+1 texture and maximal
  U_ν = R₂₃(π/4) remain **derived**; θ_ℓ, |V_us|, the solar angle and the
  absolute ν scale are **anchors** — and both of the paper's named escape
  mechanisms for the reactor angle are now **closed** (Gate 374: the three
  family characters are blind to [T*,T*] = Q₈, higher-dimensional Higgs
  couple as exactly zero by Schur; Gate 375: running + thresholds supply
  0.0001% of the needed 6.8%, short by ~57,000×). Consequence: the **4.7σ
  reactor overshoot** (sin²θ₁₃ = 0.0253 vs 0.0220 ± 0.0007) is a standing
  strain with no surviving in-framework correction, and the anchors are
  permanent *on the present family identification*. Recorded fork
  (rem:cabibbo-status, 2026-07-29): prop:cabibbo-reactor additionally needs
  M_d symmetric — the family-symmetric 16·16·H structure that Resolution 2
  does not take.
- Certified-bound status: Gate 361's interval branch-and-bound was vacuous;
  the named, unattempted tools are exact trace-identity constraint
  propagation and a convex/SDP relaxation.

**Verification debt (Gates 376–381, 2026-07-30).** Script 376 triaged the 41
surviving 2026-07-16 defects. Gates 377/378/379 then closed the **entire
needs-computation series C1–C6**: every item had already been repaired in the
text, every repair is now independently confirmed, and one residual defect
was found and fixed (the coset table's mixed normalisation, Gate 378).
Gate 380 re-certified 378 in exact rational arithmetic (33/33, congruence
over Fractions, no floats) and fixed the last proof-prose residual. Gate 381
verified that the **A21/A24/B19 SUSY-scoping cluster was already repaired**
by the rescope-as-conditional route (no supercharge; MSSM-like running an
explicit named assumption; str-eta-zero rescoped to the representation-level
piece with the former argument explicitly retracted) and added the missing
conditionality flags on the two load-bearing soft-spectrum consumers.
**Remaining from the 2026-07-16 ledger:** 11 author-judgment items (A25
LR-exact the largest), the M-series text items (M9 live; M3/M4/M6/M8/M11/
M12/M13 needs-reading), and R1 (restructure).

**Current whole-programme state and the ranked attack map:**
`PROGRAMME_AUDIT_2026-07-30.md` (avenues A1–A15; A1 and A3 executed
2026-07-30; next in sequence: A5, the (I4)-independent exclusion of the
three-dimensional irreducible of T*).

## 0. Executive state

The programme has a substantial theorem-level kinematic and low-energy EFT core, but it does not yet derive the Standard Model as a parameter-free consequence of the bare metric bundle. The metric fibre canonically selects the Pati--Salam representation architecture, one chiral \(16\), the finite algebra and Standard Model equalizer, the compact-gauge/noncompact-scalar split, and a consistent anomaly-free relative Lorentzian EFT below the first omitted threshold. The discrete/ADE sector supplies a canonical order-three boundary cover, a three-character index family and a unique positive Haar boundary correspondence.

The remaining generation, vacuum, flavour and predictive-matching failures have one common form: the programme lacks a physical boundary-to-bulk/matching functor that turns available carriers, index classes and ALE kernels into normalized local four-dimensional fields and nonproportional interaction vertices. The latest calculations show that this is not repaired by Gaussian determinants, the bare affine-\(E_6\) instanton deformation complex, one common metric tensor, or a composite pole of the existing centre/traceless currents.

Gates 338--340 executed the three priorities identified after Gate 337:

- The minimal CP-capable boundary EFT exists and is falsifiable, but it costs 16 new real boundary parameters before the four existing species normalizations.
- Physical Gate 6 has an exact two-dimensional gauge-threshold quotient, exact tree mediator thresholds, and a completed one-loop vector/scalar gauge threshold on the minimal Gate-342 matched-action branch.
- The bulk-cover generation route is topologically impossible. The strongest surviving object is a conditional relative direct-sum APS operator with virtual index
  \[
  [V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
  \]

Gates 341--342 then coupled the boundary theory to an explicit running and matching action:

- the Gate-338 four-support Yukawa texture is a boundary condition, not an RG-invariant subspace; one-loop counterterms require the full \(M_3(\mathbb C)\) basis, while full-matrix evolution still carries only the original 14 real boundary inputs;
- a field-minimal positive Euclidean Pati--Salam action at \(M_3\) now supplies a globally stable rank-one \(\Delta\) vacuum, the complete nine-direction broken-vector/Goldstone/ghost Hessian, a covariant lift of all four Yukawa matrices, and the parent gauge coefficients \((-31/3,-3,-7/3)\).

Gates 343--347 executed the first constrained phenomenology and finite matching:

- the bounded fourteen-parameter full-matrix fit fails the declared twenty-observable Dirac benchmark badly (best standardized RMS \(13.3007\)); this is strong numerical evidence against the single-common-spurion surface, not a global no-go theorem;
- in background-field \(\overline{\rm MS}\), the mass-matched heavy vector block gives \((\delta D_L,\delta D_R)=(1,-3)/(12\pi)\), while the physical heavy scalars contribute only \(\log(M_{\Delta_3}/M_{H_2})(1,1)/(12\pi)\).
- heavy-vector and one-insertion \(\Delta\) Yukawa thresholds stay in \(V_4\); conditional heavy-doublet cubic words can span \(M_3(\mathbb C)\), but Gate 342 does not determine their \(K_f\), mixing prescription or finite normalization, and a fixed derived loop leaves the local input rank at fourteen.
- adding exactly one independently normalized common oriented tensor improves the bounded fit nontrivially, from \(\chi^2=3538.18\) to \(2298.18\), but still fails with standardized RMS \(10.7196\) and a \(1.10377\)-dex mass miss.  The winning tensor is \(i[X,C]\) with residue \((0,1,1,0)\); its common amplitude is set by the Dirac-neutrino scale and is therefore ineffective as a simultaneous down-quark repair.
- the renormalizable \((1,2,2)\oplus(15,2,2)\) completion has a decisive dichotomy.  Its unrestricted four-spurion Yukawa map is tree-surjective but introduces 72 raw real Yukawa entries.  Its predictive two-Hermitian-spurion branch retains fourteen physical real inputs but, with tiny Dirac neutrinos, exact Pati--Salam sum rules force the charged sectors nearly proportional to \(Y_u\); the full-RGE benchmark fails with RMS \(321.93\) and essentially zero CKM angles.  A predictive \(H_{15}\) route therefore requires an up-scale Dirac-neutrino matrix and a Majorana/seesaw mechanism.

The programme has therefore reached a sharper decision point.  A general renormalizable scalar completion can fit only by taking the flavour matrices as input, while the smallest predictive Dirac completion is structurally excluded.  The remaining physically motivated phenomenology route is a parameter-counted Majorana/seesaw completion of the two-spurion \(H_{15}\) branch; otherwise the programme must change the bulk/flavour geometry.  The current bare architecture does not contain another hidden route to parameter-free generation and flavour.

## 1. Claim-status convention

| Status | Meaning |
|---|---|
| **Derived** | Proved from the declared programme premises and checked by the cited calculation. |
| **Conditional** | A valid theorem after a named physical postulate or matching datum is added. |
| **Constructed EFT** | A local, positive and BV-compatible completion exists, but its field content or coefficients are not derived from bare \(Y^{14}\). |
| **Open** | A precise mathematical or physical interface remains unconstructed. |
| **Closed negative** | The audited route cannot supply the claimed object under the retained premises. |
| **Retracted/reopened** | An older advertised result is not current and must not be used downstream without a new derivation. |

## 2. The derived core

### 2.1 Metric-fibre and representation architecture

- The DeWitt fibre has the required indefinite signature and a unique maximal form-definite compact subalgebra \(\mathfrak{so}(6)\oplus\mathfrak{so}(4)\). This supports the Pati--Salam compact gauge sector and places the noncompact complement in the scalar sector.
- The internal Clifford/Cartan construction supplies one chiral Pati--Salam \(16\):
  \[
  V_{16}\cong(4,2,1)\oplus(\bar4,1,2).
  \]
- The finite algebra is
  \[
  M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R,
  \]
  and the Standard Model equalizer is
  \[
  \mathbb C\oplus\mathbb H\oplus M_3(\mathbb C).
  \]
- The weak action on the full carrier, the compact/noncompact field split, and the associated local representation constraints are established.

### 2.2 Relative Lorentzian EFT

- Gates 1--5 establish a reduced relative-vacuum EFT below the first omitted gap, with a classical BV complex, Hadamard states, local causal renormalization, local and global anomaly cancellation, and perturbative physical unitarity.
- The wrong-sign trace scalar is absent from physical BRST cohomology in the healthy constrained branch.
- The valid domain is \(E\ll M_3\), not merely \(E\ll\Lambda\). The interface at \(M_3\) carries unmatched Wilson coefficients.
- Gate 6 remains split:
  - **G6-C:** consistent low-energy EFT — conditionally closed;
  - **G6-P:** predictive matching from the metric bundle — open.
- Gate 341 supplies the leading one-loop SM plus three-Dirac-neutrino matrix RGEs below the mediator thresholds. The correct evolution uses full matrices; projection back to \(\operatorname{span}\{I,C,S,X\}\) is inconsistent.
- Gate 342 supplies a minimal Euclidean Pati--Salam matching action whose common-threshold branch analytically continues into this relative Lorentzian EFT.

### 2.3 Discrete/ADE and generation carriers

- The common boundary \(S^3/T^*\) has \(H_1\cong\mathbb Z_3\), hence one primitive inverse pair of nontrivial characters.
- The \(A_2/E_6\) discriminant forms admit a unique order-three gluing class up to inversion. This is a compatibility of boundary characters, not an equality between the colour centre and the deck group.
- Three index-one APS character sectors are available. This is a derived family of index problems, not yet three coexisting physical generations.
- Gate 333 derives the unique faithful positive normalized deck-invariant conditional expectation on the threefold boundary cover. Its Haar--GNS/Hilbert-module correspondence has finite index three and regular character
  \[
  \chi_0+\chi_1+\chi_2.
  \]
- Conditional on the physical-cover postulate \(P_{\rm cov}\), the projection formula supplies the positive boundary carrier
  \[
  V_{16}\otimes(\chi_0\oplus\chi_1\oplus\chi_2)
  \]
  with zero additional continuous gauge cost.
- Gate 340 constructs the external relative APS direct sum with that virtual index. The construction does not arise from an interior cover.

### 2.4 Flavour support and ALE invariants

- The regular deck operator and the pointed supports \(C_{0L},S_{12}\), together with
  \[
  X=\frac{U-U^\dagger}{i\sqrt3}=\operatorname{diag}(0,1,-1),
  \]
  generate the full Hermitian \(M_3(\mathbb C)\) algebra under Jordan/Lie closure. Matrix support is not the bottleneck.
- The affine-\(E_6\) normal target has canonical centre and traceless projectors
  \[
  P_z,\qquad P_{ss},\qquad
  \operatorname{rank}P_z=18,\quad
  \operatorname{rank}P_{ss}=300.
  \]
- Gate 334 proves that one Gaussian mediator channel has tensor-map rank at most one and that two positive massive real singlet mediators are the smallest symmetry-preserving EFT completion with two nonproportional species/ALE tensors.
- In the sparse assignment,
  \[
  T_S=c_SP_z,\qquad T_6=c_6P_{ss},\qquad
  C_S=9c_S,\qquad C_6=150c_6,
  \]
  with repair thresholds
  \[
  c_S>\frac{2\mu}{9},\qquad
  c_6>\frac{\mu\kappa^2}{75},
  \]
  and exact stability condition
  \[
  K_0-L^T(M^2)^{-1}L\succeq0.
  \]
- Gate 338 proves that one complex deck-odd coefficient \(\xi X\), seen inequivalently by at least two species, is sufficient for nonzero full mixing and physical CP.
- Gate 341 proves that \(\operatorname{span}_{\mathbb C}\{I,C,S,X\}\) is not one-loop invariant. One product layer generates all of \(M_3(\mathbb C)\). This enlarges the computational basis, not the number of fitted boundary inputs.
- Gate 342 gives the unique covariant projector interpolation
  \[
  \mathcal Y=A+BP_R+CP_\ell+DP_RP_\ell
  \]
  for the four species matrices at the Pati--Salam boundary.

## 3. What is conditional or constructed rather than derived

| Object | Best current result | Missing input |
|---|---|---|
| Three physical generations | Positive regular boundary Haar module and a relative \(3V_{16}\) index operator | \(P_{\rm cov}/G_{\rm prod}\): selection of the external direct sum as physical |
| Three actual chiral zero-mode copies | Three index-one APS blocks | Cokernel vanishing/constant kernel dimension; a spectral section alone is insufficient |
| Stable Pati--Salam-to-SM parent vacuum | Exact two-channel repair and Schur inequalities | Two mediator fields and their masses/source couplings |
| Nonproportional Yukawa vertices | Two-mediator rank-two EFT construction | Species coefficients and a microscopic matching functional |
| Full three-angle mixing and CP | One complex \(\xi X\) is sufficient | \(|\xi|\), its phase and species residue assignment are new data |
| Majorana activation | Gauge-completed composite current is allowed; Gate 347 shows a seesaw is required by the predictive \(H_{15}\) branch | A physically sourced symmetric \(M_R\), its scale and restricted flavour tensor |
| Gate-6 thresholds | Tree mediator matching and the minimal-action one-loop vector/scalar gauge thresholds are exact in declared \(\overline{\rm MS}\) | Heavy-field Yukawa/quartic 1PI matching, Wilson/KK and ALE blocks, and microscopic derivation of the Gate-342 action |

## 4. Closed-negative routes through Gate 340

### 4.1 Generation and pushforward

- APS indices, anomaly cancellation, character inversion, minimal faithfulness of the total space and ordinary gluing do not force the regular physical generation module.
- The boundary threefold cover does not extend over the index-carrying complement \(W\). The no-interior-cover theorem is a topological/equivariant-integrality no-go, not merely a missing construction.
- Consequently no single untwisted bulk cover operator can push forward to the three character-twisted APS operators.
- A spectral section controls a family of domains; it does not prove one-dimensional kernels or cokernel vanishing.
- Making \(\mathbb C^3\) or \(M_3(\mathbb C)\) a locally fluctuated observable algebra either superselects sheets or introduces an unwanted continuous family gauge sector.
- Exact deck-equivariant Yukawas lie in a commuting circulant algebra and cannot yield CKM/PMNS mixing.

### 4.2 Vacuum and mediator emergence

- The bare parent vacuum has \(a=c=0\), whereas stability requires \(a>2\mu\) and \(c>1/2\). Representation support alone does not repair the vacuum.
- The Wilson-framed embedded BPST saddle is inadmissible in the retained boundary problem.
- The committed Gaussian normal theory has a rank-two static susceptibility but no momentum pole. Adding a positive kinetic term produces only two-particle continua.
- A composite mediator pole requires a new attractive \(QQ\) kernel. The bare committed value is
  \[
  \Lambda_{\rm bare}=0_{2\times2}.
  \]
- Any single matched collective source gives an outer-product kernel of rank at most one. Two attractive channels require two nonparallel sources.
- On the regular affine-\(E_6\) instanton moduli space, the characteristic normal projectors do not descend to tangent cohomology:
  \[
  L_{\rm can}=0_{24\times2}.
  \]
  The strongest canonical metric lift gives an attractive but rank-one determinant kernel. Rank two requires new tangent tensors, covectors, polarization or boundary Morse data.

### 4.3 Flavour and CP

- One Wilson sector per species has a repeated singular value and commuting Grams.
- The real Galois-even pointed span retains a shared eigenline, so at least one mixing entry is zero and every CP-odd invariant vanishes.
- Real tangential spectral functions, eta functionals and the conjugate DtN defect cannot source the deck-odd \(X\) channel.
- The Wilson shift produces a species-sensitive orientation in the positive Kähler metric, but canonical normalization removes it from the zero-order mass vertex.
- The strict bare mixed boundary vertex remains zero. The Gate-338 phase is an explicit new boundary datum.

### 4.4 Spectral action, cosmology and matching

- The physical spinor Plancherel moments invalidate the earlier scalar-moment numerical closure. Old values of \(\kappa\), \(\lambda_{\rm PS}\), and their downstream precision claims are reopened unless independently rederived.
- The dynamical \(R^2\) coefficient vanishes at \(a_4\). The old Starobinsky mass and advertised \((n_s,r)\) predictions from that sector are retracted.
- The existing determinant numbers are not substitutes for background-field \(F^2\), Higgs-quartic or Yukawa matching coefficients.
- Gate 339 proves that the gauge interface has two independent nonuniversal combinations. Finite nonuniversal counterterms remain scheme/matching data.
- The absolute common-trace spectral route fails on the noncompact homogeneous fibre. The restricted Weyl algebra is not preserved by generic sourced local equations. A compact quotient/discrete spectrum or a genuinely new twisted/weighted calculus would be needed.

## 5. Verification and document integrity

The 2026-07-16 adversarial ledger found 52 real current survivors, collapsing to 41 distinct defects after duplicate merging. Before merging, the categories were 22 mechanical-text items, 17 author-judgment items, 12 computation findings and one restructuring issue. The strongest campaigns include the true-Wilson small-\(p\) table, live-coupling instanton exponents, unsupported supersymmetry/non-renormalization uses, stale Starobinsky consumers and several unproved or contradictory matching statements.

Consequences:

- This stocktake does not treat the old sub-percent flavour ladder, Higgs pole value, Starobinsky observables, absolute cutoff or CC cancellation claims as unconditional predictions.
- CURRENT_STATE_LEDGER.md remains useful as a historical numerical ledger but is not authoritative where it conflicts with later gate or verification files.
- A manuscript claim-status sweep remains required before publication. Mechanical contradictions should be fixed before adding more phenomenological claims.

## 6. The common bottleneck

The repeated wall is not a shortage of allowed representations or matrices. The programme has ample carrier and support data. The missing arrow is:

\[
\text{boundary/ALE/index carrier}
\longrightarrow
\text{physical positive pushforward and normalization}
\longrightarrow
\text{local 4D field}
\longrightarrow
\text{species-sensitive matched vertex}.
\]

The boundary Haar state supplies the first arrow only on the boundary and only after \(P_{\rm cov}\). The two-mediator construction supplies a consistent version of the vertex arrow as new EFT field content. Neither the cosmological constant nor the electroweak hierarchy is shown to be the upstream cause of this failure.

## 7. Results of the three priority gates

### Priority 1 — minimal completed boundary EFT: closed as an EFT construction

Gate 338 gives the texture

\[
Y_f=y_{f0}1_3+k_{fz}C_{0L}+k_{f,ss}S_{12}+q_f\xi X.
\]

An explicit unfitted point has

\[
I_{CP}=-3491.7485978,\qquad J=-0.0137106,
\]

while the real-\(\xi\) limit has \(I_{CP}=J=0\). All nine mixing magnitudes are nonzero at the witness point. The result proves sufficiency, not an observed CKM/PMNS fit.

The new propagating mediator sector plus CP spurion costs 16 high-energy real parameters. Including four pre-existing species normalizations gives 20. Below the mediator masses, factorization leaves 18 real combinations, 14 in the four Dirac matrices. Majorana activation remains separately conditional.

### Priority 2 — physical Gate-6 matching: minimal local gauge threshold closed

Gate 339 identifies

\[
D_L=\alpha_2^{-1}-\alpha_3^{-1},\qquad
D_R=\frac53(\alpha_1^{-1}-\alpha_3^{-1})
\]

as the two independent nonuniversal gauge combinations. The exact tree mediator threshold is

\[
\Delta C^{\rm tree}=-L^T(M^2)^{-1}L.
\]

The singlet mediators and nondynamical CP spurion have no direct one-loop gauge threshold. Gate 342 supplies the minimal local heavy Hessian, and Gate 344 gives

\[
\delta D_L={1-21\log(M_X/\mu)+\log(M_{\Delta_3}/M_{H_2})\over12\pi},
\]

\[
\delta D_R={-3+21\log(M_X/\mu)+42\log(M_{W_R}/\mu)+\log(M_{\Delta_3}/M_{H_2})\over12\pi}.
\]

At the fully mass-matched point this is \((1,-3)/(12\pi)\). The Wilson/KK, ALE, Yukawa and quartic thresholds remain open, and the result applies to the constructed Gate-342 branch rather than deriving it from the original spectral theory.

### Priority 3 — bulk/relative generation operator: sharp dichotomy closed

Gate 340 proves that the primitive boundary cover has a nonzero relative extension obstruction and cannot extend over \(W\). A single untwisted bulk pushed-forward operator is impossible in v94.

The external direct-sum relative APS operator is well-defined and has virtual index

\[
[V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
\]

Its interpretation as three coexisting generations remains conditional on \(P_{\rm cov}/G_{\rm prod}\). Three actual chiral kernels additionally require cokernel vanishing on \(W\), which the cap vanishing theorem does not imply.

## 8. Recommended focus from here

### First: construct the minimal Majorana source on the predictive \(H_{15}\) branch

Gate 347 shows that tiny Dirac neutrinos make the predictive two-spurion \(H_{15}\) completion structurally incompatible with the charged spectra and CKM mixing.  Keep \(Y_\nu^D\) at the up-sector scale and introduce the smallest physically sourced symmetric \(M_R\).  The source representation, scale, flavour tensor and parameter count must be declared before fitting; a free arbitrary complex symmetric matrix would merely move the 72-parameter problem into the Majorana sector.

### Second: perform sequential seesaw matching and rerun the combined fit

Diagonalize the declared \(M_R\), integrate out its eigenstates sequentially, run the Weinberg operator together with the charged Yukawas, and fit quark, charged-lepton and light-neutrino observables.  Compare the result and effective parameter rank with Gates 343, 346 and the failed Gate-347 Dirac branch.

### Third: complete the finite heavy-doublet matching only on a surviving branch

Gate 347 now fixes the light/heavy rotation and the heavy Yukawa matrices once the scalar Hessian is chosen.  Evaluate the proper vertex and all external-leg terms in a fixed subtraction and angle scheme only after the seesaw tree surface passes a bounded stress test.  Loops can curve a viable surface; they cannot rescue the closed tiny-Dirac two-spurion branch.

### Fourth: prove or disprove cokernel vanishing on \(W\)

If a theorem about actual chiral zero modes is still desired, the remaining analytic target is a Weitzenböck, Kähler/Kodaira or boundary-coercivity estimate for each \(D_{W,\chi_a}^+\). This will not remove \(P_{\rm cov}/G_{\rm prod}\), but it can upgrade the virtual relative index to actual kernels.

### In parallel: reconcile the manuscript

Clear the high-visibility verification survivors and propagate the Gate-338--340 status. Do not add new precision phenomenology until this is done.

## 9. Deprioritized work

- Further Gaussian determinant, free composite-pole or unselected instanton scans in the same sectors.
- Dimension-vector enlargement without a new physical intertwiner.
- Attempts to obtain two channels from one common invariant metric tensor.
- More cover/groupoid/spectral-section attempts to evade the no-interior-cover theorem.
- Cosmological-constant magnitude searches using the present determinant apparatus.
- Electroweak-hierarchy searches undertaken only in the hope that they will indirectly create the missing boundary functor.

## 10. Publication architecture

The defensible material is best separated into:

1. **Metric-bundle kinematic core:** fibre signature, compact subgroup, chiral \(16\), finite algebra, Standard Model equalizer and discrete/ADE character architecture.
2. **Relative Lorentzian EFT:** BV, Hadamard, causal renormalization, anomaly and unitarity results, with the \(E\ll M_3\) domain explicit.
3. **Boundary completion and phenomenology:** Haar generation correspondence, minimal mediators, oriented CP datum and Gate-6 matching, all with their additional-input ledger visible.

The honest programme headline is:

> The metric bundle canonically selects much of the Standard Model's representation and discrete architecture, severely constrains viable Lorentzian EFT completions, and isolates a small boundary sector in which the remaining generation, vacuum and flavour data must reside.

## 11. Execution ledger

| Gate | Task | Status |
|---:|---|---|
| 338 | Minimal two-mediator plus oriented-CP boundary EFT and parameter audit | **DONE 41/41** |
| 339 | Physical Gate-6 matching functional and invariant threshold combinations | **DONE 31/31** |
| 340 | Relative bulk generation operator / no-cover adjudication | **DONE 39/39** |
| 341 | Minimal boundary-EFT one-loop running and texture closure | **DONE 84/84** |
| 342 | Minimal positive \(M_3\) Pati--Salam action and heavy Hessian | **DONE 80/80** |
| 343 | Constrained fourteen-parameter full-matrix boundary-value flavour benchmark | **DONE 7/7; benchmark fails** |
| 344 | Finite vector/Goldstone/ghost and heavy-scalar gauge matching for \((D_L,D_R)\) | **DONE 52/52** |
| 345 | Heavy-field Yukawa/external-leg tensor matching test | **DONE 43/43; independent tensor not derived** |
| 346 | One-added-oriented-tensor sixteen-parameter full-matrix falsification fit | **DONE 29/29; improves but benchmark fails** |
| 347 | Renormalizable \(H_{15}\)/second-bidoublet completion and predictive Dirac test | **DONE 22/22; general branch nonpredictive, reduced Dirac branch fails** |

## Primary current references

- VERIFICATION_LEDGER_2026-07-16.md
- GATE6_FINAL_ADJUDICATION_v94.md
- REGULAR_GENERATION_FORCING_NO_GO_v94.md
- PHYSICAL_HAAR_PUSHFORWARD_CORRESPONDENCE_GATE_v94.md
- BOUNDARY_MEDIATOR_CORRESPONDENCE_GATE_v94.md
- CENTRE_TRACELESS_COMPOSITE_POLE_GATE_v94.md
- NON_GAUSSIAN_QQ_KERNEL_SEARCH_GATE_v94.md
- REFLECTION_EQUIVARIANT_INSTANTON_LIFTING_GATE_v94.md
- MINIMAL_BOUNDARY_EFT_CP_PREDICTIVITY_GATE_v94.md
- PHYSICAL_GATE6_BOUNDARY_MATCHING_GATE_v94.md
- RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md
- MINIMAL_BOUNDARY_EFT_ONE_LOOP_RUNNING_GATE_v94.md
- M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md
- CONSTRAINED_BOUNDARY_VALUE_FLAVOUR_FIT_GATE_v94.md
- M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md
- HEAVY_YUKAWA_THRESHOLD_TENSOR_GATE_v94.md
- ONE_ADDED_ORIENTED_TENSOR_FIT_GATE_v94.md
- RENORMALIZABLE_H15_SECOND_BIDOUBLET_GATE_v94.md
