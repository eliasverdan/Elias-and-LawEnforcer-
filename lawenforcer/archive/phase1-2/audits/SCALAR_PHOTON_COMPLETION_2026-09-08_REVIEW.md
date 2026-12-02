# Independent review of the primitive-selector photon insertion

8 September 2026. Reviewed [the corrected derivation](SCALAR_PHOTON_COMPLETION_2026-09-08.md), its checker/result, the physical generator package and gauge assembly, the primitive Wilson definition and the previous minimal charged determinant. No prior input or result is changed.

**Verdict: accepted after the physical-generator normalization repair described below.** The accepted result is the specified same-action, background-Feynman, zero-base-image soft coefficient

    partial_theta Z_selector = -kappa cot(theta*)/(12 pi^2),

with the actual full charged A1 domain and all graph modes. It is not a complete on-shell Higgs decay amplitude or a determination of finite matching.

## 1. Consequential repair found independently

The first draft used `so5_basis()` and `generator_inner()` as if they supplied the physical generator norm. Inspection of their definitions shows that these are the auxiliary -Tr_5/2 frame used for adjoint rotations. The frozen package instead specifies the canonical -Tr_5 form and dynamical unit generators e_A=E_A/sqrt(2). Uniform rescaling does not change an adjoint rotation, so the previous charged spectral engine remains valid. It does change a Hessian differentiated with respect to physical dynamical fields.

I requested the following repairs before promotion:

- Divide the auxiliary two-generator Wilson Hessian by two.
- Use physical norm squared two for the geometric M45 cocharacter, and h=sqrt(2) delta theta/L0.
- Propagate both conversions to the full trace, photon insertion and constant-coset cubic witness.

The author made these corrections and added explicit physical/auxiliary Gram controls. The accepted trace is -2 cos(theta)/sin^2(theta), not the draft's doubled value. The geometric-angle coefficient above is consequently half the initial draft value. This was a correction to an unpromoted successor calculation, not to a frozen spectrum or previously adopted action.

## 2. Independent exact contraction

I constructed exact SymPy matrices M_ij, the auxiliary E basis and the actual physical Gram without importing the author's Green or Hessian matrices. The +1 electric-charge eigenspace of i ad(M12) yields three long charged lines. Restricting the exact adjoint Wilson rotation gives the allowed far frame F and its unit complement n. Solving the zero-energy source equations on this frame gives the coefficient matrices in G(r,t)=A+tD+rB-(r-t)_+ I. Contracting the correctly normalized ordered Hessian with this Green function simplifies exactly to

    Tr_complex(A1^-1 H_w) = -2 cos(theta)/sin^2(theta).

Seven independent exact controls verify the canonical Gram, geometric norm, charge eigenspace/isometry, far-frame completeness, trace and final scalar coefficient. This corroborates the author's continuum expression for every generic theta, rather than only its sampled numerical values. [Independent checker](SCALAR_PHOTON_COMPLETION_2026-09-08_REVIEW_CHECKS.py); [result](SCALAR_PHOTON_COMPLETION_2026-09-08_REVIEW_RESULT.json).

## 3. Domain, kernel and counting review

For a long bulk source and zero finite sigma source, d u=(f,0) forces the allowed junction trace of u into ker C. The charged kernel is the common weak line. The joint d-adjoint row imposes the single common conormal condition; its orthogonal components determine eta. It is therefore consistent that the positive nonzero eigenvalues of the sigma stiffness disappear from this particular zero-energy bulk block. The sigma state has not been removed, nor have independent conormal/sigma boundary conditions been imposed. At nonzero energy the same cancellation need not occur. The far conditions and short linear solution reproduce the stated Green jump and boundary rows.

The primitive reduction invariant has no sigma-coordinate dependence in this presentation: the allowed long Spin(4) group centralizes its chirality/reduction involution, and X acts trivially on that contraction. This statement does not remove the sigma dependence of the fermion insertions or of the gauge kinetic action.

The Hessian is the ordered two-point kernel, not a separable endpoint mass. Its nonzero diagonal jump for generic theta produces an infinite-dimensional Volterra range. The kernel is nevertheless bounded and Hilbert-Schmidt. The row/column integral norm bound of one-half and the inverse-mass spectral tail make A1^-1 H_w trace class. This suffices for the displayed photon mass-threshold derivative. It does not make the four-dimensional vacuum tadpole integral UV finite.

The complex unit-charge scalar threshold has coefficient -1/(48 pi^2) multiplying log mass squared. Combining it with T_theta=-2 kappa sin(theta)L0^-2 H_w and the L0^2 inverse-mass factor gives the accepted sign and coefficient. No extra factor of two for the conjugate real pair is appropriate. The added quantity is an insertion into the charged scalar already counted in the earlier minimal paired determinant; adding another full scalar determinant would double count it.

The constant M15 profile is an admissible source/form-direction witness after transporting the actual far support. It is not a claimed mass eigenfunction. Its corrected h chi chi vertex has the stated additional sqrt(2) factors, and the note explicitly retains that distinction.

## 4. Accepted physical limitations

The calculation holds the selector target w* fixed when differentiating the action. Its charged Hessian vanishes at the target while its derivative is nonzero, which is why the previous minimal angular comparison missed this contribution. The sum of the minimal gauge and selector pieces is a fixed-convention soft coefficient. It can still have gauge/presentation-dependent equation-of-motion terms before all physical external-leg and momentum contributions are assembled.

The tree neutral scalar has m_h^2=kappa sin^2(theta*)/L0^2. Zero external scalar momentum is therefore off shell. A decay prediction needs a justified derivative expansion or the full momentum-dependent vertex, the renormalized mixed scalar pole/residue, the remaining sectors and finite matching. Dividing by the calibrated photon Z does not determine its scalar derivative. The note now states each of these limitations and does not identify the computed coefficient as an observed Higgs coupling.

The result is suitable for promotion with these qualifications and the repaired physical normalization. It completes a previously omitted calculable insertion, while the independently established finite-matching ambiguity remains.
