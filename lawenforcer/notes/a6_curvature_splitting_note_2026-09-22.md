# Frozen protocol: Stage H, the a_6 Clifford-curvature splitting of the composite (22 September 2026)

Script `scripts/a6_curvature_splitting.py`; log `results/a6_curvature_splitting_runN_output.txt`; record
`results/a6_curvature_splitting.json`. Non-canonical. Companion reading: the charged-graviton argument of the
2026-09-14 design report (`notes/design_report.md`), reread with the composite sector in mind (no computation).

## Premise (declared; it is the premise to be tested, not a claim)

Suppose the finite Hilbert space is the spinor bundle of the metric fibre F = GL(4)/O(1,3) with the DeWitt
metric at lambda = -1/2 (signature (6,4)), transported by the fibre's Levi-Civita spin connection, and the
inner-fluctuation scalars enter the total Dirac operator as the endomorphism Phi = D_F(H). Then the heat kernel
of D^dagger D on the total space has E = -Phi^2 + (curvature scalars) and a bundle curvature whose fibre part is
the spin curvature Omega_ab = rho(R(e_a, e_b)). Among the a_6 terms (Gilkey; Vassilevich (4.29)) the only one
that can distinguish Pati-Salam irreps of H is (1/360) x 30 tr(E Omega_ij Omega_ij) = (1/12) tr(E Omega^2); every
other E-dependent a_6 term multiplies E by a curvature scalar and is shape-blind. With E = -Phi^2 x 1_spin this
term is -(1/12) x 4 x Tr_32(Phi^2 C_R), C_R = sum_ab eps_a eps_b Omega_ab Omega_ab. The a_6 weight is f_{-2}/Lambda^2
(equal to Lambda^{-2} for f = e^{-v}). The O(1) numerical coefficient is quoted from the literature and does not
affect the scaling conclusion.

Identification of the fibre frame with the finite space: the six positive directions of V (spatial traceless
shear and the lapse-like combination) carry the Cl(6) factor (colour), the four negative directions (shifts and
the conformal combination) carry the Cl(4) factor (weak), using the programme's own Cl(10) gamma matrices
(`core_model_II.Gam`, first six on the colour factor, last four on the weak factor; the last four multiplied by i
for signature (6,4)) and its particle/antiparticle transformation T. The residual freedom is a Spin(6) x Spin(4) =
Pati-Salam rotation, under which irrep-averaged quantities are invariant.

## Mathematical checks (must PASS)

- H1: the generator-coordinate curvature R(S,T)U = -[[S,T],U] with the pulled-back metric
  4[tr(ST) + lambda tr S tr T] reproduces R_F = -9 and |Riem|^2 = 27/2 (monolith values) in an orthonormal frame of
  inertia (6,4); the Riemann tensor has the pair symmetries and the Bianchi identity.
- H2: the spin lift rho(M) = (1/4) M_ab Gamma^a Gamma^b satisfies [rho(M), Gamma(u)] = Gamma(M u) for all M in so(6,4)
  (sign fixed by this test); Omega_ab = rho(R(e_a,e_b)) agrees with (1/4) R_abcd Gamma^c Gamma^d; C_R commutes with
  the spin lift of every isotropy generator X in o(1,3) (acting on m by ad_X).
- H3: tr_32(C_R) equals the value implied by |Riem|^2 with the spinor trace identity (consistency of the
  index conventions), and C_R is Hermitian up to the Krein signs (reported).

## Quantities (decisive, declared)

Quadratic form Q(H) = Re Tr_32(Phi(H)^2 C_R) on the 72 real canonical coordinates of H (Frobenius weights as in
Stage D), projected on the decuplet P_10 and sextet P_6 of Stage F.
- H4: irrep averages c_10, c_6 (per unit ||H||^2, units l_F = 1) and the spectra of Q within each irrep
  (min, max), i.e. how much the curvature term splits states inside an irrep (the alignment structure).
- H5: the Pati-Salam non-invariance of C_R: the dimension of the subalgebra of su(4)+su(2)_L+su(2)_R commuting with
  C_R (the group the curvature coupling would leave unbroken), and the relative commutator norms.
- H6: size. With the programme's normalisation (a_2 mass -8 f_2 Lambda^2/(16 pi^2) per ||H||^2, a_4 curvature mass
  +12 f_0/(16 pi^2 l_F^2)), the a_6 decuplet-sextet splitting per ||H||^2 is
  Delta m^2 = -(f_{-2}/(48 pi^2)) (c_6 - c_10) Lambda^2 (l_F Lambda)^{-4}. Report Delta m^2/m^2_{a4} = (f_{-2}|Delta c|/36 f_0)(l_F Lambda)^{-2}
  and Delta m^2/|m^2_{a2}| = (f_{-2}|Delta c|/24 f_2)(l_F Lambda)^{-4} with unit moments, and the threshold value of
  l_F Lambda below which the splitting could reverse the tree shape preference at a condensate scale v:
  (l_F Lambda)^4 < f_{-2}|Delta c|/(1152 pi^2 g^2) (Lambda/v)^2, evaluated at g^2 = 0.28, Lambda/v = 60 (the CCvS-like
  hierarchy) and at Lambda/v = 10. Compare with l_F from the monolith's Lambda_geom = 9/(2 l_F^2) identified with the
  observed cosmological constant.

## Decisive criteria (declared before the run)

- H7 PASS: the a_6 term favours the decuplet (c_6 > c_10 with the sign that raises the sextet mass) AND the
  threshold l_F Lambda is at least 10, so that the term can act while the heat-kernel expansion in R_F/Lambda^2 is
  still controlled. Then a derivable shape-sensitive coupling exists and the charged-graviton argument becomes the
  only obstacle.
- H7 FAIL: the sign is wrong, or the threshold requires l_F Lambda of order one or smaller (the fibre curvature at
  the cutoff, where the expansion is uncontrolled and the cosmological-constant role of R_F is contradicted).
- H8 (reading, no computation): whether the charged-graviton argument leaves a loophole for a coupling that acts on
  the composite alone while the gauge connection stays independent.

(Results follow below; nothing above this line was edited after the run.)

## Results (appended after the runs; nothing above the marker was edited)

Hashes in `results/a6_curvature_splitting.json`. Run 1 (`_run1_output.txt`, `_run1_source.py.txt`) stopped on a
script defect: the script assumed the programme's gamma matrices were Euclidean Cl(10) and multiplied four of them
by i, whereas `core_model_II.Gam` already realises Cl(6,4) (six Hermitian squaring to +1, four anti-Hermitian
squaring to -1). Repaired to use them directly. Run 2: 20 mathematical checks PASS.

### H0-H3 (setup and consistency)
The programme's finite gauge algebra su(4)+su(2)_L+su(2)_R, transported to the spinor basis, lies inside
spin(6) x spin(4) of the fibre gamma matrices with residual 6e-16 and 3e-16: the frame-bundle identification is
literal in the programme's own construction. The generator-coordinate curvature with the pulled-back metric gives
R_F = -9.000000 and |Riem|^2 = 13.5000 (monolith values); the Riemann tensor has all symmetries; the isotropy
o(1,3) is eta-skew, preserves the tangent space and the metric; the spin lift intertwines with sign -1/4 in the
stated convention; the curvature two-form from the spin lift of R(e_a, e_b) equals (1/4) R_abcd Gamma^c Gamma^d;
C_R commutes with every isotropy generator; tr C_R = -54 = -4 |Riem|^2; C_R is Hermitian (anti-Hermitian fraction
1e-16).

### H4: the splitting is identically zero
C_R = -(27/16) x 1_32. On the 72 canonical coordinates of H the quadratic form Q(H) = Tr(Phi^2 C_R) is
-3.375 ||H||^2 on the decuplet and -3.375 ||H||^2 on the sextet, with zero spread inside each irrep (min = max to
1e-14) and zero decuplet-sextet coupling (1e-15). Delta c = c_6 - c_10 = -9e-16, i.e. zero. The Clifford-contracted
fibre curvature is a multiple of the identity on the fibre spinor: the fibre's holonomy is the isotropy o(1,3),
so Omega_ab takes values in the spin lift of the Lorentz algebra, and the invariant Omega_ab Omega^ab is a
Lorentz-Casimir-type element, uniform on the fibre spinor. The a_6 term (1/12) tr(E Omega^2) therefore shifts every
component of H equally and cannot distinguish Pati-Salam irreps.

### H5 (correction of a printed artefact)
The printed "dimension of the PS subalgebra commuting with C_R = 0" is an artefact of the relative singular-value
threshold when every commutator vanishes (all relative commutator norms are 4e-16): the correct value is 21, the
whole algebra, consistent with C_R proportional to the identity.

### H6: size, for the record
Because Delta c = 0 the size estimates are moot; the printed thresholds (1.8e-4, 7.3e-5) are computed from
|Delta c| ~ 1e-16 and carry no meaning. For orientation, the generic scaling of any a_6 curvature term relative to the
a_2 cutoff mass is (l_F Lambda)^{-4}, and if R_F is identified with the observed cosmological constant as in the
monolith, l_F Lambda = 2.5e57 and the suppression is 3e-230.

### H7 verdict: FAIL (stronger than the declared FAIL)
No a_6 Clifford-curvature splitting between the decuplet and the sextet exists at all, independently of l_F Lambda.
The shape-blindness found for a_4 in Stage G extends to the only candidate a_6 structure, for a structural reason:
the fibre geometry acts on the finite space only through the Lorentz holonomy, whose invariants are uniform on
spinors. Higher-order terms of the form tr(E Omega E Omega) could distinguish irreps but are suppressed by at least
(l_F Lambda)^{-6} and are not derivable within a controlled expansion.

### H8: rereading the charged-graviton argument with the composite in mind (no computation)
Fact 2 of the 2026-09-14 design report states: the metric fluctuation is a section of V = Sym^2 T*X, whose frame
algebra is so(6,4); if the Pati-Salam connection lives on the vertical frame bundle it acts on the graviton's
physical polarisations in the 10 = (6,1,1)+(1,2,2); then either Einstein-Hilbert is not gauge invariant or the
graviton is charged, which soft theorems exclude; hence the Pati-Salam bundle must be a separate object and the
frame-group identification is a selection rule, not a mechanism. The join note of 2026-09-18 records the same
structure from the other side: the only canonical coupling between the two halves is the Lorentz holonomy of the
space of metrics.

Is there a loophole for the composite alone? No. A fibre-curvature coupling to H acts through the spinor bundle
S(V) of the fibre. Any gauge action on S(V) compatible with the Clifford module structure that the finite Dirac
operator uses (Stage H0 shows the programme's Pati-Salam algebra is exactly inside spin(6) x spin(4)) is induced
from spin(6,4) and therefore acts on V itself, which is Fact 2's premise. So one cannot couple the composite to the
fibre geometry while keeping the gauge connection off V. And Stage H shows that, even granting the identification,
the coupling that results is Lorentz-only and shape-blind. The two obstacles are the same fact seen twice: the
fibre geometry communicates with the finite space through the Lorentz holonomy and nothing else.

### Consequence
There is nothing derivable here. A shape-sensitive coupling between the inner-fluctuation scalars and the fibre
sigma model does not exist at a_4 or a_6, and the identification it would require is the one the charged-graviton
argument excludes. The remaining options are the ones already stated: the high-scale vacuum as an input, or a
holonomy-type (Wilson-line) sector, which is a different identification of the Higgs and a rebuild.
