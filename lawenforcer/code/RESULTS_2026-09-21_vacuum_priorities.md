# Vacuum priorities: general fermion seed, twist, and conditional alternatives

Non-canonical research. This pass follows the user's instruction to test the full-fermion and twisted-geometric priorities, then examine the other mechanisms if these fail. No canonical files or promotion gates are changed.

## Frozen protocol (before execution)

The algebra and representation are the existing real Pati--Salam algebra and its faithful product representation. The fermion seed has arbitrary family matrices Yu, Yd, Ynu, Ye in the charge-preserving Dirac slots, and a nonzero symmetric family Majorana matrix R on the original lepton/right-neutrino line. No new Majorana seed slots or fermions are assumed. Positive c2,c4 define the same leading Euclidean trace action as previously. Exact symbolic identities establish the claims; finite examples certify implementation, not universal physical fits.

### A. General charge-preserving fermion seed

- A1, algebraic PASS/FAIL: derive the full correlated block map from a normalized self-adjoint real perturbation tensor, and construct tensors realizing the proposed coordinates. Expected: the Dirac block depends on a complex 2-by-2 F and a Hermitian 4-by-4 S, while the Majorana block remains the crossed quadratic H(X) tensor R. Generic coordinates may have dimension 40; the rank is INFORMATIVE until the injectivity hypotheses are stated. PASS requires direct-map agreement, tensor normalization/self-adjointness, and a proof of necessity and sufficiency.
- A2, physical PASS/FAIL: does restoring arbitrary fermion families produce a locally stable, exactly SM-preserving high-scale vacuum within this seed/action class? Expected FAIL: an accessible pure-Majorana slice is independent of all four Dirac matrices and retains physical shape instabilities. FAIL requires an analytic negative direction valid for every nonzero R, with positive kinetic norm. A numerical search failure is insufficient. This does not decide every simultaneous electroweak/high-scale vacuum or seeds outside the class.
- A3, informative: derive the general trace potential and pullback kinetic term in terms of the actual Dirac and Majorana blocks. Check exact examples with noncommuting complex family matrices, and reproduce the old quaternionic limit. Do not import the old 80-field EFT.

### B. Twisted geometry

- B1, physical PASS/FAIL for the unchanged product representation: can a nonidentity algebra automorphism define a bounded twisted commutator with the spacetime Dirac operator? Expected FAIL by the principal symbol. PASS requires a nonidentity faithful automorphism whose first-order differential coefficient vanishes; finite-matrix boundedness alone does not count.
- B2, informative: check the minimal spin-chirality-doubled representation and flip as a control for boundedness. Identify exactly what extra algebra/representation input it introduces and whether the known published vacuum theorem applies to our full fermion operator. Do not infer a viable model or failure of all extended twists from B1. Test finite twisted first-order compatibility where a specific candidate is defined.

### C. Conditional alternatives if A2 and B1 fail

- C1, physical PASS/FAIL for a rank-one geometric restriction alone: restrict X to rank one, retain the existing potential, and test for the desired nonzero precursor with a Higgs vacuum. Expected FAIL from the previous restricted stationarity equations. Distinguish this imposed restriction from a derived observer action.
- C2, physical PASS/FAIL for a universal dilaton alone: allow positive c2(s),c4(s) and an added scalar-only U(s), but no new shape-dependent invariant. Expected FAIL because the shape variation at fixed s remains allowed and negative. No claim about every dilaton model.
- C3, informative exact-action test: derive the homogeneous flat four-dimensional spectral-action density for a nonnegative cutoff and its response to rank-one/rank-two precursor shape variations, with a fixed family Majorana matrix. Investigate whether convexity supplies a sign theorem. A negative conclusion must state its flat-background, positive-cutoff and pure-Majorana assumptions. Distinguish exact density from an arbitrary polynomial completion.
- C4, informative quantum test: derive the invariant coefficient needed to remove the known shape instability and compare it with the scope of the already computed gauge logarithm. A complete quantum vacuum is PASS only after a specified renormalized action, controlled effective potential and positive physical Hessian. Otherwise mark OPEN, not FAIL. No claim that small loops necessarily solve an order-one tree instability.

### Reproducibility

Scripts will run in the foreground from scripts/, with UTF-8 output redirected in full to results/. Save exact certificates and small JSON summaries. Retain failed logs and document any implementation repairs. Record source hashes and the frozen-prefix hash after completion. Literature is checked against original papers. No realistic parameter fit, Higgs-mass prediction, Lorentzian bosonic action or complete quantum model will be claimed without a derivation.

(Results follow below; nothing above this line was edited after the run.)

## Additional frozen test B3 (after A/B/C runs, before B3 execution)

The spin-chirality doubling tested in B2 must not be confused with twisting by the full product grading Gamma=gamma5 tensor gammaF. The latter anticommutes with the entire Dirac operator and is a separate natural candidate. Expected: bounded flip commutators PASS; the central-idempotent counterexample of B2 disappears; full twisted first order on the doubled PS algebra FAILS because its fixed diagonal PS subalgebra already violates ordinary first order on the Majorana seed. PASS/FAIL is specific to this first-order prescription. As a positive control, the known SM subalgebra should satisfy ordinary first order. Its selection by imposing that condition is not dynamical vacuum selection. The literature starting point is Filaci--Martinetti, arXiv:2010.15367, and the separate PS relaxation of first order must remain explicit. A relaxed-order-one twisted extension remains OPEN unless its fluctuations and action are derived.

(Results follow below; nothing above this line was edited after the run.)

## Additional frozen test B4 (before B4 execution)

Further primary-source checking located the correction in Filaci--Martinetti, arXiv:2301.08346v2, Sections 3.3--3.4, and the relaxed-first-order formalism in arXiv:2103.15643. The older grand-algebra restriction equates one weak complex copy with the colour-lepton copy; the partial flip leaves the colour copy fixed. Expected: a concrete unequal-copy element proves non-closure, while identifying both weak copies restores closure but removes the Majorana scalar fluctuation in that restricted construction. This checks the published correction, not a new universal no-go. Also test that twist-fixed diagonal tensors in a doubled PS representation reproduce the old correlated finite fluctuations: all twisted commutators reduce to ordinary commutators on these coefficients, including the quadratic correction. Expected PASS for exact slice inclusion. Consequently a classical trace-action extension cannot stabilize the same rank-one candidate with additional twist fields zero while preserving this slice; a different phase with additional backgrounds or a different bosonic action remains OPEN. This is an inherited-slice test, not a derivation of the complete relaxed twisted image or its quantum dynamics.

(Results follow below; nothing above this line was edited after the run.)

## Results

Full proofs, assumptions and physical interpretation: `VACUUM_PRIORITIES_2026-09-21.md`.

- **A1 PASS.** The exact correlated image is parameterized by complex F (8 real), Hermitian S (16 real) and complex X (16 real). It has generic real dimension 40 when the four specified family coefficients are complex-linearly independent and F,X are nonzero. Direct 96-by-96 fluctuation agrees with the constructive formula; the real tensor is normalized and self-adjoint. The old quaternionic 20-coordinate limit is recovered. `vacuum_general_seed.py`, run 2: weak surjection rank 8; Dirac differential rank 24; Majorana rank 16.
- **A2 physical FAIL, proved.** For any nonzero symmetric family R and arbitrary four Dirac Yukawa matrices, an exactly SM-preserving nonzero high-scale Majorana condensate has six accessible non-gauge directions with mass squared -2c2 in the unit trace-kinetic convention. The sample has a=18,b=194,c2=194/9, six masses -388/9 and six metric entries 72. This is a uniform negative-direction theorem in the stated seed/action class, not a failed fit or a no-go for every seed.
- **A3 PASS/informative.** General block trace identities and the full kinetic pullback agree exactly. Sample TrD2=46368, TrD4=63195696. The S coordinates disappear when F=0 and cannot be imported as an independent conventional adjoint potential there. The successful script has 20 named checks across A1--A3.
- **B1 physical FAIL for nonidentity twists on the unchanged representation.** Principal-symbol cancellation forces rho=id. The weak-swap witness has squared coefficient norm 64 for each spacetime gamma matrix.
- **B2 informative mixed result.** Spin-chirality doubling passes boundedness, but full twisted first order fails even for the pure Majorana seed (squared residual 8; with unit Dirac block, 136). Its fixed algebra has real dimension 40 rather than SM's 24.
- **B3 informative mixed result.** Full-product-grading twisting passes boundedness and avoids B2's central-idempotent counterexample. Full twisted first order still fails on the fixed diagonal PS algebra (squared witness residual 8), while all 576 SM ordinary first-order pairs pass. The eight named B3 checks pass. A relaxed-first-order extension is not excluded by this first-order failure.
- **B4 PASS as an obstruction/control.** The grand-algebra copy identification is not preserved by the partial flip: (1,2,1) becomes (2,1,1). The repaired common-copy algebra has no Majorana twisted fluctuation. The ordinary correlated slice survives in a relaxed doubled extension; its finite trace terms acquire only the common spin factor four. All seven B4 checks pass. A different phase/action remains open.
- **C1 physical FAIL in the old quaternionic action.** Imposing rank-one X alone requires unphysical t=-2c2/(3c4) at an interior Higgs/precursor stationary point. A derived joint observer action was not supplied and remains open.
- **C2 physical FAIL for universal positive dilaton rescaling alone.** At fixed dilaton the shape mass remains -2c2(s); an added scalar-only potential cannot repair this negative direction. Non-universal interactions and anomaly-induced terms are not excluded.
- **C3 informative sign theorem.** The exact flat homogeneous positive-cutoff density has F''=f>=0 and fixed-norm rank-one shape slope -4z sum(lambda_j integral_0^(lambda_j z^2) f(v)dv), in cutoff units. It is strictly negative for a usual cutoff positive near zero. Exponential and sharp-cutoff controls pass. No curved-background or full quantum claim is made.
- **C4 OPEN.** A gauge-invariant eta z^2 det(X^dagger X) correction gives strictly positive shape curvature when eta>8c4 b in the displayed restricted potential. This is a derived target, not a derived coupling or a complete vacuum. Full radiative action, boundary prescription and hierarchy protection remain outstanding. B1/B2/C1--C4 together have 19 named exact checks.

### Literature correction

The earlier recommendation overstated the readiness of the original grand-symmetry result. The later primary-source critical survey, arXiv:2301.08346v2 Sections 3.3--3.4, identifies the non-invariant reduced algebra and corrects the first-order claim. The relaxed nonlinear twisted framework is available in arXiv:2103.15643. The distinction is incorporated in the report; no uncorrected older theorem is used to establish a vacuum here.

### Defects and reruns

`vacuum_general_seed_run1_output.txt` and its source are retained. The direct fluctuation passed, but a full unexpanded fourth power caused symbolic expression swell and was interrupted. Run 2 expands D^2 and evaluates its squared Frobenius norm, completing all 20 checks. `vacuum_twist_and_alternatives_run1_output.txt` and source are retained: a Python Boolean used as a SymPy matrix scalar was changed to an integer; the stationary unknowns were also made real to permit explicit rejection of their negative formal solution. Run 2 completed all 19 checks. B3 and B4 passed on their first runs.

### Artifact audit

`vacuum_priorities_audit.py` verifies 54 named checks (20+19+8+7), successful complete logs and the result summaries. `results/vacuum_priorities_manifest.json` records source/log/result hashes. The normalized UTF-8 frozen-prefix hashes, through each successive marker, are:

1. `e93b9daeaddc0d23a50fa1e67e740f4f70dba24bbf44bc3f4b33e97693f03ed2`
2. `d43493a04f50b4f01802110e5cf9af58e6f0ff7bfafb479f9495b30243567c3f`
3. `29bb841e5ad93fd49db5f42ab1356353963feaf08043edcf4e7dbe1f52fb368f`

The mathematical checks PASS; the specified physical vacuum tests FAIL or remain explicitly OPEN as above. No manuscript PDF, canonical file, numbered gate or prediction ledger was changed.
