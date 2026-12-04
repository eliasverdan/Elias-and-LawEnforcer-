# Mathematical core and shear dynamics — 2026-09-18 follow-up

Non-canonical research. No gate or promotion. Existing results and historical frozen blocks remain unchanged. The shear identification is a hypothesis. This follow-up addresses the user's two authorized next priorities; completing these bounded tests is not completing every open theorem of the programme.

## FROZEN BLOCK — exact core

K1 PASS/FAIL, expected PASS: replace the old finite-difference rigidity rank by the exact differential of F(p,v)=R²−tr(R²)I/10 at (I,I), with G_lambda at lambda=−1/2, R=G_eta^{-1}G_p S_{p,v}. Rational (unnormalized symmetric-matrix) coordinates are equivalent to the old orthonormal coordinates. PASS iff exact rank is 15, nullity 5, and its kernel equals the two scalings plus three observer boosts. Save the full Jacobian and a nonzero 15×15 minor. The local theorem must use an implicit-function argument and the exact observer family, not claim global uniqueness.
K2 PASS/FAIL, expected PASS: prove that the Levi-Civita connection for the undensitized metric G_g(h,k)=tr(g^{-1}h g^{-1}k)+lambda tr(g^{-1}h)tr(g^{-1}k) is D_h k−(h g^{-1}k+k g^{-1}h)/2 for lambda≠−1/4. Verify torsion, metric compatibility and R(h,k)l=−g[[g^{-1}h,g^{-1}k],g^{-1}l]/4 exactly. Compare the sign with the existing rho_V convention and save all components. No spacetime gauge-connection claim.
K3 INFORMATIVE: reconstruct the framed spinor/vector charge dictionary in one convention. Determine the coefficient of the full B−L generator from the leptonic spinor weight −1 and the weak generator from nu_R weight +1/2; do not guess signs from vector eigenvalue sets. Save exact generators and spinor weights. A corrected formula is a convention-dependent representation statement, not a new charge prediction.
K4 PASS/FAIL, expected PASS: prove the four-form (spacetime chirality) coefficient of tr_F[Z(gamma^mu d_mu Z+gamma_5[D_F,Z])^4]/24 is unchanged for arbitrary finite D_F commuting with spacetime Clifford matrices. A Clifford-degree argument, checked by exact word enumeration, must cover all family/mixed blocks. Also prove tr(Z[D,Z]^{2k})=0 for Z²=1. These do not prove the other Clifford coefficients vanish.
K5 INFORMATIVE: investigate the stronger frozen-weak total-matter identity beyond the old colour-universal one-family ansatz, using admissible colour/lepton-dependent and family-dependent Yukawa blocks. Record a counterexample if found; no finite sample licenses a universal theorem. Explicitly distinguish physical block constraints from arbitrary matrices. Inspect the existing model definitions without executing legacy scripts that overwrite old results.

## FROZEN BLOCK — shear dynamics

D1 PASS/FAIL, expected PASS: fix an explicit local frame prescription (the rotation-free Lorentz boost of an external inertial triad for flat metric). With g=diag(1,−1,−1,−1), n=(sqrt(1+|v|²),v), construct a two-jet of v at the origin with nonzero shear r B5 and normalized-shear Jacobian 1. Independently calculate shear and its first derivatives including projection and frame terms; verify the coefficient of v1,11 in J is nonzero. If analytic implicit-function/Cauchy–Kovalevskaya hypotheses apply, conclude a local analytic congruence solving the constraint exactly. With lambda=tau=0 this would solve all original metric, observer and multiplier equations on Minkowski space. A compatible two-jet alone is not an exact solution; the existence theorem is essential. If the coefficient vanishes, report failure and do not claim a solved branch.
D2 INFORMATIVE: assess the linearized observer/multiplier system on a nonzero-shear, full-rank-map solution. Derive its principal symbol and constraint count before asserting a ghost or stability. Test whether freely specifiable observer data remain on the zero-multiplier branch. Analytic local existence in a spatial direction does not establish a well-posed physical time evolution. If deterministic evolution is not supplied by this action, stop the viable-cosmology route and state precisely the missing extra dynamics or gauge justification.
D3 PASS/FAIL, expected FAIL for a regular zero-shear extension: calculate the exact derivative of s/|s| and its dependence on r; exhibit distinct normalized directions approaching the same zero shear. PASS for regularity would require a unique continuous extension and bounded derivative. Record FAIL if either is impossible. The failure applies to the specified normalized-shear theory, not every possible modified theory.
D4 INFORMATIVE: distinguish fixed observer (external input) and dynamical observer (subject to its Euler equation); specify what the flat branch does and does not say about cosmology, extra modes and physical stability. No cosmological, dark-matter or singularity claim without a derived solution.

Scripts: core_exact_followup.py, core_matter_followup.py, shear_dynamics_followup.py; additional validation runs require their own appended frozen block. Run foreground, UTF-8 unbuffered, full output redirected to new results files. Save exact arrays, derivations and numerical records. Mathematical proofs and source conditions belong below the frozen line after inspection.

(Results follow below; nothing above this line was edited after the run.)

## Run record: first exact-core attempt

core_exact_followup.py established K1 rank 15/nullity 5 with exact minor 486 and K2 zero residual on all 1000 basis triples. K3 stopped at its support assertion before the final report. Inspection found a normalization defect in the new script: rweight is already the weight of Jminus/2, so setting T3R=Jminus/(2*rweight) doubles the desired neutrino weight. Corrected to Jminus/(4*rweight). This is a script correction, not a changed prediction; the failed output is retained. The unchanged checks are rerun into a new file.

## FROZEN BLOCK — follow-up validation and manuscript integration

V3 INFORMATIVE: the first K5 sample had y5=0, a potentially special weak-sphere locus. Extend it to y=(1,2,1,1,3)/4 and the chirality pole; keep the same full-rank colour tangent data. Include a J-real, odd, Krein-self-adjoint Majorana line and a complex symmetric two-family Majorana matrix. Save all polynomial coefficients; no universal conclusion from vanishing samples. Original first-sample output is retained.
V4 PASS/FAIL, expected PASS: supplement the local analytic shear solution with an exact formal continuation one order beyond its two-jet. Holding v2,v3 equal to their polynomial data, use d_mu J=0 to determine the third derivatives of v1 with at least two x1 indices. The coefficient of the solved third derivative must equal the already-established noncharacteristic coefficient. This verifies the first prolongation only; analytic convergence comes from the cited theorem, not a finite series.
P7 PASS/FAIL, expected PASS: after inserting the completed core arguments only, the research draft must compile twice with zero TeX errors, zero undefined references/citations and zero overfull boxes. Every rendered page must be visually inspected. No shear dynamics paragraph is inserted into the paper; those results remain in the separate note. Keep the pre-follow-up manuscript sources/PDF in a named results folder. Do not alter the previous promotion memo; issue a dated follow-up memo.

(Results follow below; nothing above this line was edited after the run.)

## FROZEN BLOCK — exact counterexample

V5 PASS/FAIL, expected PASS for a counterexample: the generic V3 point gives a first-order correction of size 0.05555555555555556 with quark/lepton-split one-family Yukawas, while the three admissibility residuals are 0. Reconstruct the rational Clifford model exactly and compute the coefficient with one K=[D_F,Z] using exact matrix arithmetic. PASS iff D_F is J-real, odd and Krein-self-adjoint exactly, the weak derivatives are zero, and some entry of the first-order correction is a nonzero rational/imaginary rational. Expected max absolute entry 1/18; report any discrepancy. This would disprove universal frozen-weak exactness for that enlarged class, without contradicting the old colour-universal certificate. Save the full matrices and spacetime Clifford decomposition.

(Results follow below; nothing above this line was edited after the run.)

V5 first run stopped during exact reconstruction, before any counterexample coefficient was computed. The new script used structural SymPy matrix equality before expanding complex rational expressions. The rerun canonicalizes those expressions and retains the same exact residual tests; if a nonzero difference remains it will still fail. The original failed output is preserved.
The second V5 attempt still stopped at the reconstruction/involution assertion: expanding Z alone does not expand its subsequent matrix product Z*Z. The third run tests each simplified difference against the exact zero matrix and prints which residual is being checked. This preserves the mathematical tests while removing structural-expression comparison as a source of false failures.
The third V5 run printed exact zero reconstruction/involution residuals and reached product stage 3, but unevaluated complex-expression growth made stage 4 impractical. It was stopped, with its partial output retained. The fourth run expands each exact intermediate matrix product and sum; no mathematical formula or test changed.

## Exact mathematical core: results and proofs

### K1 — local rigidity, now an exact theorem

PASS. core_exact_followup.py, successful run2: rank 15, nullity 5, exact nonzero 15-by-15 minor 486; all five proposed kernel vectors have exact residual 0. The full 100-by-20 rational Jacobian, kernel and minor indices are saved as core_exact_jacobian.txt, core_exact_kernel.txt and core_exact_followup.json. Coordinates use symmetric matrices with off-diagonal entries 1, rather than 1/sqrt(2); this invertible coordinate change does not change rank.

Here is a proof sufficient to turn that certificate into a local theorem. Fix eta=diag(1,-1,-1,-1), lambda=-1/2 and a positive metric p and G_p-negative vector v. Write

w=G_p v, d=v^T G_p v,
Q(p,v)=G_p-2ww^T/d,
R=G_eta^{-1}Q,
F=R²-tr(R²)I/10.

At p=I,v=vec(I), the differential in the directions H=delta p and V=delta v is obtained from

dG(H)(A,B)=-tr(HAB+AHB)+(tr(HA)tr B+tr A tr(HB))/2,
dw=dG v+G V, dd=2V^T Gv+v^T dG v,
dQ=dG-2(dw w^T+w dw^T)/d+2ww^T dd/d²,
dF=(dR)R+R(dR)-tr((dR)R+R(dR))I/10.

All these are exact rational formulas. The five kernel vectors are (I,0), (0,I), and (H_i,H_i) where (H_i)_(0i)=(H_i)_(i0)=-2. Their independence gives rank at most 15; the recorded minor 486 gives rank at least 15. Thus the kernel is exactly their span.

The known exact solution family is p=c delta_n, v=d0 delta_n, with delta_n=2 n_flat n_flat^T-eta, n future unit timelike, c>0 and d0 nonzero near 1. It has five parameters and the displayed tangent space. Under p scaling R scales by c^-2, so F remains zero; scaling v leaves its reflection unchanged. Lorentz covariance proves the observer members are exact solutions, not just tangent solutions.

Select the 15 components of F occurring in the nonzero minor. Their common zero set is a smooth five-dimensional manifold by the implicit-function theorem. The exact observer family embeds into it with an invertible tangent map, hence fills a neighbourhood in that manifold. Every zero of the full F lies in that selected zero set, while every observer-family member is a full zero. Therefore there are no additional nearby solutions. Quotienting the two redundant/normalization scalings leaves the three observer boosts. If R²=I is required without rescaling, c is fixed. This proves LOCAL uniqueness, not absence of disconnected non-observer solutions.

### K2 — curvature, now an analytic theorem

PASS. core_exact_followup.py run2 prints zero metric-compatibility and curvature residuals for all 1000 triples of a basis of symmetric 4-by-4 matrices, and Lorentz commutator span rank 6. This supplements the following general proof.

For the UNDENSITIZED metric
G_g(h,k)=tr(g^-1 h g^-1 k)+lambda tr(g^-1 h)tr(g^-1 k),
the trace and traceless splitting is nondegenerate exactly when lambda differs from -1/4. The connection
nabla_h k=D_h k-(h g^-1 k+k g^-1 h)/2
is torsion-free. Differentiating g^-1 in direction h gives -g^-1 h g^-1; substitution into the metric-compatibility identity proves it for both trace terms separately. Hence this is the Levi-Civita connection for every such lambda.

Direct differentiation of the connection gives, for A=g^-1 h, B=g^-1 k and C=g^-1 l,
R(h,k)l=-g[[A,B],C]/4.
At eta put w=[eta h,eta k]. Then w is eta-skew, and the existing convention rho_V(w)l=-(w^T l+l w) equals eta[w,eta l]. Thus R=-rho_V(w)/4, with no fit or finite differences. A conformal h makes A scalar and the curvature vanishes. Commutators of diagonal and off-diagonal eta-self-adjoint matrices span so(1,3); conversely the connection preserves the corresponding metric-frame reduction. The restricted holonomy ALGEBRA is rho_V(so(1,3)); no unexamined global group/cover claim is needed. This connection lives on the space of metrics, not on the particle gauge bundle.

Multiplying G by a determinant-dependent density is a different metric; this proof must not be transferred to that metric without recalculation.

### K3 — charge conventions repaired

INFORMATIVE, with exact certificate and a weight proof. core_exact_followup.py run2 enumerates the four zero-plane sign choices. Their (chi_plus,chi_minus) sectors are respectively (-1,+1),(-1,-1),(+1,+1),(+1,-1). The last choice, signs (-1,-1), selects the stated neutrino sector. This fixes the convention, not a dynamical vacuum.

All generators below are REAL rotations on V. Their spin lifts are anti-Hermitian, and physical charges mean eigenvalues after dividing those lifts by i. Extend J_plus and J_minus by zero on the other block. The annihilator convention is Gamma(L_+i) ell=0. In each of the three positive complex planes the selected spinor has spin weight +1/2, so rho(J_plus)ell=(3i/2)ell. The three other weights in its positive-chirality colour spinor are -i/2. Setting the singlet's full B-L charge to -1 therefore fixes

B = -(2/3) J_plus,
T_R = J_minus/2,
T_L = L_weak-T_R,
Y = T_R+B/2,
Q = T_L+T_R+B/2.

Here B denotes the FULL B-L generator. Its spin lift is twice the earlier half-charge generator T_BL. The selected right-handed spinor has T_R weight +1/2, so its Q and Y vanish. The left weak factor acts on the opposite weak chirality and has weights +/-1/2. Exact spinor weights for EACH of L and R (script core_exact_followup.py):

| State type | B-L | T3 | Q | multiplicity |
|---|---:|---:|---:|---:|
| charged lepton | -1 | -1/2 | -1 | 1 |
| neutrino | -1 | +1/2 | 0 | 1 |
| down quark | 1/3 | -1/2 | -1/3 | 3 |
| up quark | 1/3 | +1/2 | 2/3 | 3 |

On the positive vector block L_colour=J_plus+C with complex-traceless C of weights (1,0,-1). Consequently the corrected full rotation identity in THESE conventions is

L_u = Q - 2 B + C.

The exact matrix difference is zero, and rho(C)ell=rho(Q)ell=0. It is not the old Q+(B-L)/2+C formula. On V_minus, Q has transverse-shift charges +/-1 and neutral longitudinal/conformal directions. On V_plus, Q=B/2 has charges +/-1/3, whereas the FULL B-L generator has charges +/-2/3. The original test conflated these, as well as selecting the wrong colour sign for the declared leptonic weight. The repair gives a consistent identification conditional on the stated physical labelling; it does not derive the empirical charge normalization without that calibration.

The framing proposition also has short analytic arguments: a compatible weak J maps a chosen unit conformal vector to a unit spatial vector u; on the orthogonal two-plane it is the oriented quarter turn, fixed by its orientation class. Its rotation stabiliser is SO(2) about u. The positive block splits into three distinct real two-planes of frequencies 2,1,0; every commuting orthogonal complex structure must be one of the two quarter turns on each plane. Thus there are exactly eight, with four per orientation. The pure spinor line of an orthogonal complex structure is one-dimensional; the two remaining plane signs select its two block chiralities. Its line stabiliser is u(3)+u(2), dimension 13; fixing the vector removes one phase, giving dimension 12. These are representation and stabiliser statements, not a symmetry-breaking mechanism.

### K4 — arbitrary-matter protection of the volume coefficient

PASS. This is stronger than the old one-family numerical statement, but weaker than the full operator identity. core_exact_followup.py enumerates all 625 spacetime Clifford words of length four. With 0,1,2,3,4 matter insertions the possible grades are respectively {0,2,4}, {1,3}, {0,2}, {3}, {0}. Only zero insertions can contribute grade four; there are 24 such pseudoscalar words.

Proof: write A=gamma^mu tensor d_mu Z and B=gamma_5 tensor K, K=[D_F,Z]. Move all gamma_5 factors in a word to one side. With one B the remaining three vector gammas have grades 1 or 3; duality interchanges these. With two B there are only two vector gammas, giving grades 0 or 2. With three B the one remaining vector becomes grade 3. Four B give a scalar. No word containing K has grade four. Finite matrices need not commute with each other; the argument preserves their order and uses only their commutation with spacetime gamma matrices. It covers arbitrary finite Yukawa/Majorana matrices and family size within the product-Dirac form, at a point in the stated finite model. It does not derive a Lorentzian spectral action.

Also, if Z²=I then {Z,K}=0. Cyclicity gives tr_F(Z K^(2j))=-tr_F(Z K^(2j)), so these pure-matter traces vanish for every positive integer j. The other mixed Clifford components require separate analysis. In particular, volume-coefficient protection must not be described as protection of the whole operator identity.

## Shear dynamics: an actual local branch and its limitations

### Frame prescription and off-shell meaning

Keep the action and conventions from RESULTS_2026-09-18_quanta_on_the_metric.md. Work on a Minkowski coordinate neighbourhood with an external oriented inertial tetrad. Parameterize the dynamical unit observer by
n=(sqrt(1+v.v),v1,v2,v3).
Its spatial orthonormal tetrad is the rotation-free boost of the external one:
e_a^0=v_a, e_a^i=delta_ai+v_a v_i/(n^0+1).
This is an analytic, algebraic prescription near v=0, with eta(e_a,e_b)=-delta_ab and eta(n,e_a)=0. For nearby varied metrics, first analytically orthonormalize the external tetrad and then use the same construction. Such an extension supplies the first-jet metric/observer functional used by the action. Its details do not affect the zero-multiplier branch, since the entire composite-map variation then vanishes. The reference frame remains additional input.

The shear components are s_A=tr(B_A sigma), with the five B_A from the original shear basis. The oriented sphere density is
J=det[s,partial_0 s,partial_1 s,partial_2 s,partial_3 s]/|s|^5.
This identity follows by differentiating y=s/|s|: every derivative's radial term drops out of the determinant. For flat g the constraint is J=1. It is a second-order analytic scalar PDE for v wherever |s|>0.

### D1 and V4 — local solutions of ALL field equations

D1 PASS. The exact two-jet in shear_dynamics_followup.py gives at the origin
sigma=r B5,
(partial_t sigma,partial_x sigma,partial_y sigma,partial_z sigma)=r(B1,B4,B2,B3), r>0.
Both the shear and all its first derivatives were independently reconstructed from the normalized n and boosted triad, including their derivative terms; every residual is exactly 0. Thus det[y,dy]=1 and
partial J/partial(v1,xx)=-1/(sqrt(2)r),
which is nonzero. The full velocity polynomial is saved in shear_dynamics_followup.json and printed in the output.

This two-jet by itself would NOT solve the PDE in a neighbourhood. The next argument is essential. Fix v2,v3 to those analytic polynomials. On x=0 prescribe v1 and partial_x v1 from its polynomial. The analytic implicit-function theorem solves J-1=0 for v1,xx near the displayed jet. The Cauchy–Kovalevskaya theorem then produces a local analytic v1. To apply the quasilinear version precisely, differentiate F=J-1 in x. The third-order PDE partial_x F=0 is quasilinear, with coefficient F_(v1,xx) nonzero for v1,xxx. Prescribe the additional boundary value v1,xx by the analytic solution of F=0 on x=0. The theorem gives partial_x F=0 and hence F=0 throughout the neighbourhood. Nonzero shear and the noncharacteristic condition persist after shrinking that neighbourhood.

Reference checked: Clément Mouhot, The Cauchy–Kovalevskaya Theorem, Theorem 4.1 and the noncharacteristic reduction in sections 3–4, https://cmouhot.wordpress.com/wp-content/uploads/1900/10/chapter-22.pdf. Its hypotheses are analyticity of the equation/data and a noncharacteristic initial surface. We use x=0, a TIMELIKE surface in the physical Minkowski metric. The theorem here proves local analytic existence, not physical-time Cauchy stability.

Now set g=eta and lambda=tau=0. In the full equations, W=-C d lambda=0, so E_g=E_n=0 identically. The observer equation is satisfied, and the metric equation is G_mu_nu=0, satisfied by Minkowski space. The multiplier equation is J=1, supplied by the existence theorem; n.n=1 holds by construction. Thus this is a genuine LOCAL analytic solution family of all equations, not a prescribed-metric test with a nonzero ignored Einstein residual. No matter source, global continuation, expanding cosmology or singularity resolution is claimed.

V4 PASS provides an independent first prolongation. With v2,v3 fixed, adding third derivatives of v1 gives
(v1,xxt,v1,xxx,v1,xxy,v1,xxz)=(0,r²/sqrt(3),0,r²/sqrt(3)).
shear_prolongation_followup.py prints all four derivatives of J as exactly 0 after this correction, and each solved coefficient equals -1/(sqrt(2)r). This is a consistency check on the construction, not a replacement for the convergence/existence theorem.

The constructed congruence is not asserted to be globally geodesic or irrotational. Its acceleration and vorticity vanish at the chosen origin, but there is no such condition elsewhere in this dynamical-observer action. Imposing those additional restrictions would define a different problem.

### D2 — evolution is underdetermined on this branch

INFORMATIVE. At lambda=0 the quadratic observer/multiplier part is delta lambda times the linearized scalar constraint. There is no pure observer quadratic kinetic term from this constraint action. In the observer rest frame the highest-derivative shear variation is
 delta sigma_ij = -partial_(i delta v_j) + delta_ij partial_k delta v_k/3,
so the principal symbol of the scalar constraint is a row L_j(xi). At the explicit jet, shear_dynamics_followup.py prints

L = 1/(sqrt(2)r) [ -k1²-k2 k3-k2 omega,
                  k1 k2-k1 omega-k3²,
                  -k2(k1+k3) ].

The symmetric observer/multiplier block has off-diagonal row L and column L^T, with all observer–observer entries zero. Its generic rank is 2, leaving two null directions. The sample (omega,k1,k2,k3)=(1,1,2,3) gives rank 2 exactly. For pure physical-time covectors k=0 this principal row vanishes. Coupling to metric perturbations cannot remove the exact fact that, on the lambda=0 branch, fixing the metric still leaves one scalar equation for three observer components: v2 and v3 may be independently prescribed as analytic functions, with v1 locally adjusted as above.

This is NOT a demonstrated propagating ghost or an exponential instability. Nor is an auxiliary/gauge degeneracy automatically a physical pathology. It does show that the action has not supplied deterministic evolution for an independently physical observer field. No off-shell gauge symmetry removing these functions has been established. If n is external, they are background input instead. If n is to be a physical field, extra dynamics or a demonstrated gauge interpretation is needed before a stability claim. Ordinary Einstein dynamics of the flat metric branch is a separate question from predictivity of the added observer sector.

The bounded viable-cosmology investigation stops at this issue plus D3 below. A large cosmological simulation would not remedy these missing definitions.

### D3 — regular isotropic limit fails

FAIL, as predicted for the unmodified theory. The exact derivative at s=r e5 is diag(1/r,1/r,1/r,1/r,0). The two paths s=r e1 and s=r e5 both tend to zero shear but have different normalized limits, a distance sqrt(2) apart. There is no continuous extension of s/|s| to zero, and its derivative is unbounded. shear_dynamics_followup.py prints these results exactly.

Consequently there is no ordinary perturbation theory of this action about an exactly shear-free FRW observer. This is a statement about the functional's domain, not proof that all nonzero-shear solutions are unstable or that every possible regularized model fails. A regulator would change the sphere map/volume constraint and must be proposed as a new hypothesis with new tests, not silently inserted here.

### D4 — interpretation

The zero-multiplier solutions show that this ansatz can constrain a choice of observers even when spacetime is exactly flat. It therefore does not force metric curvature, discrete local cells or an additional dark-matter stress. With a fixed observer it is a restriction on external data; with a dynamical observer it leaves functional freedom on this branch. A constant nonzero multiplier would require an Einstein metric with corresponding curvature; no such solution or necessity theorem is claimed in this follow-up.

## K5 / V3 / V5 — a substantive boundary of the matter claim

K5 and V3 are INFORMATIVE; V5 PASS establishes an exact counterexample. The initial equatorial weak point gave near-zero corrections even for split Yukawas. That was a special-locus result, not evidence of universality. Moving to the rational point y=(1,2,1,1,3)/4 reveals the missing term.

Take the same finite Clifford representation and orientation SGN=-1 as qg_q3c_ccm_current.py. The colour point is y'=(1,2,0,2,0)/3. Its four derivatives are P'e1,P'e3,P'e4,P'e5, with P'=I-y'y'^T; the weak derivatives all vanish. In the particle block, let D_p map each right weak component to the matching left component with coefficient m_Ia and the reverse with -m_Ia. Take masses (1,2) for each quark colour and (3,4) for the lepton, and set D_F=D_p+J D_p J^-1. These real diagonal Yukawa matrices are compatible with the stated symmetric-family restriction. The quark colour degeneracy is preserved. The finite D_F is odd, J-real and chi_minus-Krein-self-adjoint; each residual is EXACTLY zero in the rational verification. It is not an arbitrary unconstrained matrix.

core_matter_followup.py prints a first-order matrix correction 0.05555555555555556 for the one-family split block, compared with numerical zero for its colour-universal control. Noncommuting two-family split matrices give 0.013888888888888892 at the same sphere point, with or without the tested Majorana matrix. These latter values are numerical certificates, not universal formulas. The chirality-pole cases remain numerically zero. All D,Z,dZ,K, family matrices and polynomial coefficients are saved in the named NPZ files.

The definitive certificate is core_matter_exact_counterexample.py, successful run4. It reconstructs Z and its derivatives directly from the rational sphere points and original Clifford declarations, verifies Z²=I and all finite-operator conditions exactly, and multiplies the four factors keeping the internal matrix order. The nonzero first-order spacetime Clifford coefficients are bitmask 2: +1/18 and bitmask 8: -1/18. With gamma indices 0,1,2,3 this is

T^(1)=(gamma^1-gamma^3)/18.

Thus the entire operator identity is NOT generally restored by making only the weak map constant. The volume coefficient remains unchanged, as K4 proves for all finite blocks. The old colour-universal one-family certificate is not refuted; its extension to realistic distinct quark/lepton Yukawa data is refuted in this finite model. No claim that every choice of weak constant fails is made: the tested pole is a counterexample to that stronger negative claim.

Consequences for the shear programme: the action studied above is still a mathematically consistent POSTULATED volume-coefficient constraint. It cannot presently be presented as the full matter-coupled two-sided identity merely by saying that the weak map is constant. That motivation additionally needs a classification of the surviving currents or a proved special-map condition. No such correction is silently added here.

## Outcome and research decision

The most concrete outstanding core gaps named in the previous handoff have been addressed: exact local rigidity, analytic undensitized curvature, a convention-consistent framed charge dictionary, and a universal volume-coefficient trace statement. The stronger full matter identity has an exact negative result. A short analytic half-spin branching proof and the framing proof are incorporated into the draft. Global uniqueness, the complete equalizer/fluctuation classification and the product fermionic-action proof remain separate unfinished problems; this follow-up does not declare the whole programme proved.

For shear, an exact local analytic vacuum branch now exists, with an explicit frame prescription and verified noncharacteristic data. Predictive cosmology does not follow: there is freely prescribable observer data on that branch, no regular zero-shear extension, and the generic full matter-identity motivation fails. The present bounded dynamics investigation therefore stops before a cosmological simulation or phenomenology claim. Its result is a diagnosis of what a revised theory would need, not an invitation to conceal those issues with a numerical solution.

Recommended next order: (1) finish the purely algebraic equalizer/fluctuation and fermionic-action proofs in the core; (2) classify when the full matter correction vanishes; (3) only then choose whether an observer is external, demonstrably gauge, or a field with extra dynamics, and specify any replacement for normalization at zero shear. Each change in (2)–(3) needs a new frozen hypothesis. No canonical promotion has been made.

P7 first audit attempt stopped because its inventory-macro parser assumed the closing brace was on a separate line. The actual unchanged macro closes after the word spacetime. The parser is corrected to that observed delimiter; the original failed output is preserved. This is an audit-parser defect, not a manuscript or mathematical failure.

## Final manuscript verification

P7 PASS. core_followup_final_audit.py, successful final run3, reports 12 source files, 26 formal statements, no unresolved references/citations, no duplicate labels, no TeX errors, no undefined lines and no overfull boxes. The input inventory is unchanged. The delivery PDF and main.pdf have identical hashes. core_followup_pdf_qa.py reports 27 rendered pages, five contact sheets and zero empty text pages. Every page was visually reviewed; the appendix pages were checked again after the runtime-description correction. No clipping, overlap or missing glyphs was found.

The paper now contains the completed CORE arguments and the exact matter counterexample. The shear construction and dynamics assessment remain in this separate note. Previous sources and PDF are preserved in results/core_followup_original_sources/. Historical results, the previous promotion memo, canonical directories and the predictions ledger were not edited.

Runtime recorded in results/core_followup_runtime.txt: Python 3.12.14, NumPy 2.5.3, SymPy 1.14.0. The legacy module gamma declarations and volume functions were reused through selected AST definitions without importing their side-effecting computation bodies; no old certificate outputs were overwritten.
