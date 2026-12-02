# Independent review of the charged and minimal electroweak vacuum completion

8 September 2026. Reviewed [the completion note](CHARGED_VACUUM_COMPLETION_2026-09-08.md), its checker, the physical v2 fermion determinant, the previous charged gauge determinant and the actual 18-component gauge assembly. No earlier output, selected action or frozen input is changed.

**Verdict: accepted within the note's declared component, subtraction and numerical scope.** This calculates the charged-fermion Wilson-relative energy and its actual angular tadpole, and the full real minimal paired electroweak contribution. It does not complete the physical off-shell bosonic vacuum or fix finite matching.

## Independent mathematical checks

The vacuum weights follow directly from a four-dimensional signed Dirac pair (-2) and the nonzero real gauge/Goldstone/ghost pair (4/2+1/2-1=3/2). Multiplying the radial measure p_E^3 dp_E/(8 pi^2) gives the note's -1/(4 pi^2) and 3/(16 pi^2). Colour weights are 1,3,3, with family multiplicities already inside the fermion determinant. The photon charge-squared weights would be wrong here. The Jordan change of variable p_J=sqrt(b)p_E supplies b^-2 while retaining fixed physical masses and boundary K.

The endpoint matrix (1) is the quadratic Dirichlet-to-Neumann form on all allowed real endpoint variables, with B added only at the junction. Its positivity for p>0 follows from the positive bulk form and nonnegative B. The eliminated Dirichlet bulk factors are independent of the far Wilson frame and cancel at fixed b. The 28-dimensional matrix therefore encodes whole interval spectra and is not a 28-state truncation.

To check neutral and charged counting independently, I formed the electric-charge generator on all 28 endpoint variables, extracted its +1 and 0 eigenspaces, and restricted the real endpoint matrix to each. The +1 space has dimension eight and the neutral space twelve; the -1 space is the conjugate charged block. At 27 samples covering b=.7,1,1.8, theta=.2,1,2.7 and p=.01,.3,3, the independently extracted charged determinant agrees with the previous complex charged engine to 2.1e-13 in log determinant. The real factorization log det H=2 log det H_charge+log det H_neutral holds to 2.0e-11, and the charge commutator norm is below 4.1e-17. These are finite transcription controls, not decimal arithmetic certificates.

The convergence proof correctly uses the *unnormalized angular ratio*. Subtracting the individually zero-momentum-normalized photon products would insert an unwanted constant at infinity. At high momentum, local growing factors cancel because their data are related by the endpoint transport; angle sensitivity traverses the long edge and returns. The positive boundary form permits a contractive density-normalized Robin reflection. Thus the two-angle logarithm is bounded by 2 times the long real dimension times r/(1-r), with r=exp(-2bp), giving the stated 22 and integrated tail polynomial. The explicit gauge tail does not certify differentiated or fermionic numerical tails, and the note correctly refrains from claiming that.

## Consequential scope checks

- Unpaired Wilson/sigma scalar modes are not supplied by the 3/2 paired determinant. Their minimal zero factors can cancel in the angle comparison while their selector/mixed Hessians remain necessary in the actual theory.
- The fermion theta derivative is a fixed-action angular tadpole because the reference angle is fixed and no primitive bosonic selector enters that fermion Hessian.
- The displayed gauge theta derivative omits the off-shell selector insertion and is not the full bosonic tadpole. A scalar-photon selector calculation alone also does not evaluate its vacuum integral.
- Varying b in both target and reference determinants gives a tadpole difference, not an absolute radion tadpole.
- Zero base image is a declared local R4 contribution; finite-torus stress requires the remaining images. Angle-independent colour/leptoquark factors cancel only from this comparison, not from the absolute energy.
- The displacement formula is a first-order isolated contribution with selected kappa; it is not a demonstrated observed or fully stable radiative vacuum.

The author incorporated the unpaired-mode and relative-radius clarifications during review. No correction to the displayed determinant coefficients was required. The physical scalar-photon draft had a separate generator-normalization correction during independent review; it does not change this determinant, whose adjoint maps are invariant under the uniform auxiliary-to-canonical frame rescaling.

Independent executable evidence: [review checker](CHARGED_VACUUM_COMPLETION_2026-09-08_REVIEW_CHECKS.py), [five controls and 27 samples](CHARGED_VACUUM_COMPLETION_2026-09-08_REVIEW_RESULT.json). The author's integration diagnostics remain separate evidence.
