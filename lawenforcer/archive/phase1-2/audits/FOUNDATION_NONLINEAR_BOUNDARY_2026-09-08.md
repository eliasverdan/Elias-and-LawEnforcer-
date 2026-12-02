# Transported gauge–sigma comparison and an augmented Coulomb slice

Date: 2026-09-08. New successor; previous notes and the selected action are unchanged. Every classical statement concerns the selected leading two-derivative action S2, including its declared topological and Wilson terms. It does not treat independent higher-curvature EFT counterterms as exact additional evolution terms.

**Result and limit.** There is an exact finite transported difference which removes the moving-current term (25) of [FOUNDATION_COUPLED_BOUNDARY_2026-09-08.md](FOUNDATION_COUPLED_BOUNDARY_2026-09-08.md). Near the stationary reference, the actual augmented Coulomb slice has an elliptic Robin gauge operator and supplies the potential regularity needed to estimate that difference. This gives a conditional same-order comparison estimate for smooth constrained solutions in that slice. It is not a completed construction of the full smooth nonlinear evolution: the common-domain approximation and its source-dependent high-regularity convergence are kept distinct in section 8. Local unitary gauge alone does not supply that missing theorem.

The gauge group, independent eighteen-dimensional sigma, geometric endpoint reductions, dimensional normalizations and relative PQ field remain those of [FOUNDATION_ACTION_GRAPH_2026-09-07.md](FOUNDATION_ACTION_GRAPH_2026-09-07.md). The reference differential and its adjoint are those of [INTERACTING_DOMAIN_RESIDUE_2026-09-07.md](INTERACTING_DOMAIN_RESIDUE_2026-09-07.md), equations (8)–(10). No extra Higgs, endpoint field or new gauge arrow is introduced.

## 1. The finite transported difference is an actual good unknown

Use the established convention

\[
 A^g=g^{-1}Ag+g^{-1}dg,\qquad U^g=g^{-1}U,
 \qquad \delta_\epsilon A=D_A\epsilon,
 \quad\delta_\epsilon U=-\epsilon U.
 \tag{1}
\]

Let two smooth configurations have local sigma representatives U1,U2 in the same fixed-rank target chart. At J choose `g_J=U2 U1^−1`, and extend this allowed K_s times K_l value into disjoint edge collars. In a sufficiently small chart an explicit extension is `g(r)=exp[rho(r) log g_J]`, equal to g_J near J and identity away from its collar. More invariant patchwise extensions have the same role. Transform **all** connections and source maps of configuration 2. Its transformed sigma representative equals U1. This is a permitted local full-K transformation, not a replacement of the physical gauge group by the diagonal stabilizer.

Define

\[
 a=A_2^g-A_1,\qquad f=F_2^g-F_1
                 =D_{A_1}a+a\wedge a,
 \qquad \nu_\mu=\eta_{2,\mu}-\eta_{1,\mu}
                 =P_{\mathfrak m}\operatorname{Ad}_{U_1^{-1}}a_\mu|_J.
 \tag{2}
\]

Here `eta=P_m[U^−1(d+A)U]`; its homogeneous-frame expression is unchanged by the left gauge transformation (1). For prescribed identical g and b, subtraction of the physical conormal equations gives exactly

\[
 P_{\mathfrak k}\big(\epsilon(g_5^2\ell)^{-1}f_{r\mu}\big)
             =-\operatorname{Ad}_{U_1}\mathcal B\nu_\mu.
 \tag{3}
\]

There is no `delta C times eta_old` term. The charge equation is the mu=0 component. Geometric forbidden tangential values remain zero because the collar endpoint transformations are in their allowed K groups. This statement requires transforming the normal connection, the tangential connection and both source maps, rather than rotating the current matrix alone.

The infinitesimal formula fixes the signs and shows what has happened to the sigma variation. If `xi=delta U U^−1`, extended through a collar, then

\[
 a=\delta A+D_A\xi,\qquad
 f=\delta F+[F,\xi]=D_Aa,
 \qquad
 \delta\omega=\operatorname{Ad}_{U^{-1}}a.
 \tag{4}
\]

It is the sum of the actual variation and the gauge variation which cancels delta U. The identity `D_A² xi=[F,xi]` removes the apparent second derivative of xi from f. Sigma's velocity and gradient variations are still present as the m traces of a. They have not been deleted from the positive boundary energy.

For a one-parameter family of solutions the construction is just its covariant linearization. Formula (2) is stronger: it applies directly to two configurations without assuming an interpolating family of solutions exists.

## 2. Linearized and finite-difference flux cancellation

Use the background-1 adapted connection from the preceding boundary note,

\[
 \widehat D_1=D_{A_1}-\operatorname{ad}\zeta_1,
 \qquad \zeta_{1,\mu}|_J=\operatorname{Ad}_{U_1}\eta_{1,\mu},
 \quad
 \widehat D_1(\operatorname{Ad}_{U_1}\mathcal Bv)
          =\operatorname{Ad}_{U_1}\mathcal B\nabla^{h_1}v.
 \tag{5}
\]

Commuting (3) with the same ordered base time/tangential jets gives a fixed-map relation for every differentiated difference. The leading difference sigma equation contains `P_m f_0i^U1`; all other differences of its canonical connections are Lie products with `a_h=P_h a^U1`. Consequently the leading energy flux is

\[
 \sum_v\epsilon_v\langle (g_5^2\ell)^{-1}
                   (\widehat D_{1,I}f)_{ri},
                         (\widehat D_{1,I}f)_{0i}\rangle
 +\langle\mathcal B\nabla_I^{h_1}\nu_i,
               P_{\mathfrak m}(\widehat D_{1,I}f)_{0i}^{U_1}\rangle=0.
 \tag{6}
\]

With variable prescribed ell, commute its weighted conormal variable as in the preceding note rather than commuting an unweighted f_ri and dropping coefficient derivatives. The tensor/volume modifications for the prescribed base geometry are the same on both configurations.

The finite bulk difference equations have the structure

\[
 D_{A_1}f+[a,F_2^g]=0\quad\hbox{(Bianchi)},\qquad
 D_{A_1}^{\mu}f_{\mu\nu}+[a^\mu,F_{2,\mu\nu}^g]
                         =\delta\mathcal J_\nu,
 \tag{7}
\]

with the proper metric density and actual mixed/PQ currents. The source-current difference is a product of differences with bounded background first-order fields. The sigma connection difference is a_h and its nonlinear metric/torsion terms are finite products of nu and the two backgrounds. Thus the newly required coefficients are a and its boundary trace, rather than a top electric trace multiplied by delta C.

This is not yet a norm estimate: a contains one derivative of the relative sigma frame. The necessary potential/trace bounds must be supplied by a compatible gauge. Treating curvature Hm alone as a bound on every derivative of a would simply hide the old gap in a new variable.

## 3. Why unitary gauge alone does not provide the gauge theorem

Setting U=1 at J uses the eighteen broken endpoint gauge values. The residual endpoint values are h, not all k. The physical unitary boundary action is the fixed mass form `−one half <B A_mu,A^mu>`, with condition

\[
 P_{\mathfrak k}(g_5^{-2}F_{n\mu})+\mathcal B A_\mu=0.
 \tag{8}
\]

A local Lorenz reduction cannot then impose `A_n=0` on every allowed k component while also using the gauge-wave equation to attain Lorenz gauge. Broken residual parameters already have value zero at J; prescribing their normal derivative would add an independent boundary condition. In an Abelian broken polarization the gauge-wave problem with both prescribed boundary value and prescribed normal derivative is generically overdetermined. This is a concrete gauge-fixing error, not a change in the physical number of gauge symmetries.

The appropriate mixed local count instead uses `A_n^h=0`, and the natural gauge-fixing condition `chi_m=0` on the free broken normal components, together with (8). Geometric forbidden directions keep their original Dirichlet tangential and complementary Lorenz conditions. It is not legitimate to combine the residual ghost domain from this unitary representation with the earlier full-sigma R_xi operator.

Even this correct count does not prove the standard bulk elliptic estimate. In a flat Euclidean boundary-symbol test of a broken Abelian polarization, let r be inward, kappa=|xi|, and use a decaying mode. With beta>0 the normalized boundary mass, the relevant equations are

\[
 (\kappa+\beta)a_i+i\xi_i a_r=0,
 \qquad i\xi\cdot a_t-\kappa a_r=0.
 \tag{9}
\]

At principal order beta is absent and the longitudinal equations cancel. With beta retained, the last residual is `−kappa beta/(kappa+beta) a_r`, of order zero at high frequency instead of the expected first order. Equivalently, on a half-cylinder take a gradient `a=d[exp(−kappa r) exp(i kappa x1)]`, with a distant cutoff. Its curl and divergence are exponentially small away from the cutoff, while

\[
 \|a\|_{L^2}^2\asymp\kappa,
 \quad \|\nabla a\|_{L^2}^2\asymp\kappa^3,
 \quad \beta\|a_t|_{r=0}\|_{L^2}^2\asymp\beta\kappa^2.
 \tag{10}
\]

Thus the curl/div plus boundary-mass quadratic form on that unrestricted normal form domain is not uniformly coercive in ordinary bulk H1. This tests the attempted elliptic/form argument; the gradient is not claimed to obey the full physical Robin operator boundary condition at beta>0. Likewise the Euclidean symbol is not an instability theorem for constrained Lorentzian solutions. Ward-compatible sources or a different augmented norm may repair the longitudinal sector. What fails is the proposed automatic identification with a standard componentwise Lorenz/Robin wave problem.

## 4. The actual augmented Coulomb slice

There is a local alternative which retains sigma and uses the already constructed graph complex. Let chi be the orthonormal sigma chart used in the reference quadratic action, with gauge variation `delta chi=C0 epsilon_J`. It is chosen so that the reference gradient is `partial_i chi−C0 A_i`. Let q denote the spatial connection perturbation and chi together. In physical weighted coordinates the background gauge differential is

\[
 R_0\varepsilon=(D_{*,i}\varepsilon,
                       D_{*,r}\varepsilon,C_0\gamma_J\varepsilon).
 \tag{11}
\]

The product Hilbert metrics are the selected positive kinetic metrics at the reference. Its weak adjoint has the **joint** domain condition

\[
 P_{allow}(n\rho a_r+C_0^\dagger\chi)|_J=0,
 \qquad P_{allow}n\rho a_r|_{far}=0,
 \tag{12}
\]

with the density/orientation conversion to proper coordinates understood as in the original d† formula. It is not `a_r=0` independently of chi. In the bulk `R0†q` is the background covariant spatial divergence. The augmented Coulomb slice is

\[
 R_0^\dagger q=0\quad\hbox{in the bulk, with domain (12).}
 \tag{13}
\]

At the reference the gauge derivative of these conditions is

\[
 L_0=R_0^\dagger R_0=\Delta_{\Sigma}+d^\dagger d.
 \tag{14}
\]

Its boundary part is precisely the Robin form `n rho D_r epsilon+C0†C0 epsilon=0` on allowed values, with the geometric Dirichlet restrictions elsewhere. The symbol has ordinary Robin principal part, unlike (9). At generic Wilson angle the kernel consists of the nine base-constant unbroken generators. The relative PQ gauge block has the established Dirichlet positive operator and no such kernel.

Here is the local configuration-slice statement, with its function spaces. Work on the compact stationary product reference, with closed connected base slice and its specified flat reference gauge background; the quoted kernel dimension assumes this reference and the generic Wilson angle. Take integer s>3, spatial bulk potentials in Hs, chi in boundary Hs, and gauge parameters in H^{s+1}, with their fixed geometric value restrictions. The slice map has bulk values in H^{s−1} and boundary values in H^{s−1/2}. Its derivative (14) is an elliptic isomorphism from the complement of the nine-dimensional kernel onto its weak-compatible range. Local elliptic regularity gives the stated H^{s+1} gain; the boundary source includes C0†chi and is not treated as a bulk delta density.

Apply the Banach implicit-function theorem to the gauge-transformed nonlinear configuration inserted into the **background** linear slice map (13). The gauge action and sigma chart maps are smooth in these spaces; the trace of an H^{s+1} parameter is H^{s+1/2}, sufficient for its action on boundary Hs chi. Every slice-map value annihilates ker R0 because its defining weak pairing is with R0 epsilon. Consequently the inverse on the complement applies, and sufficiently small configurations have a locally unique representative modulo the reference stabilizer group. This proves a local configuration slice, not a global gauge slice or a dynamical evolution theorem. The nine directions are retained as residual finite-dimensional symmetry; no inverse is assigned to their zero eigenvalues.

## 5. The product Hodge estimate gives the missing potential gain

Let K0 q be the reference spatial curvature/gradient differential. Its components are the spatial curl of the base connection, `partial_i a_r−D_*r a_i`, and `partial_i chi−C0 a_i`. The product graph identity gives

\[
 \|K_0q\|^2+\|R_0^\dagger q\|^2
 =\sum_i\|\partial_iq\|^2
          +\sum_i\|d a_i\|^2+\|d^\dagger(a_r,\chi)\|^2,
 \tag{15}
\]

up to the fixed base curvature/connection lower terms when working beyond the flat reference. The finite endpoint term in d and the condition (12) are needed in its integrations by parts. Equation (15) controls bulk H1 and endpoint chi H1, with the actual selected normal trace tied to chi. The interval graph estimate and an L2 term control the fixed finite kernels.

Tangential differentiation, followed by the first-order normal equations, gives the higher-order version. On the slice, for a perturbation close to the reference,

\[
 \|a\|_{H^{m+1}_{bulk}}+\|\chi\|_{H^{m+1}_{boundary}}
 \leq C_m\left(\|F_A-F_*\|_{H^m_{bulk}}
           +\|D_A\Sigma\|_{H^m_{boundary}}+\|q\|_{L^2}
           +\hbox{lower products}\right).
 \tag{16}
\]

This is a local small-chart estimate, not a uniform global assertion. To verify it, express the nonlinear boundary gradient as
`J(chi) partial chi−C(chi) gamma A`, with J(0)=I in the reference normalized coordinates. Its highest perturbation from (15) is a small bounded matrix times partial chi and is absorbed on a sufficiently small chart. The remaining terms are bulk Lie products and boundary potential traces of lower differential order. The trace of bulk H^{m+1} is H^{m+1/2}, which is stronger than the Hm used on the right. Standard interpolation absorbs a finite lower-order potential term. The same argument applies to the linearized/difference estimate on a bounded sufficiently small neighborhood, with constants depending on its high background norms.

In particular, after the relative transport in section 1, the original two slice representatives obey

\[
 \|\delta A\|_{H^{m+1}}+\|\delta\chi\|_{H^{m+1}_{\partial}}
 \leq C_m\big(\|f\|_{H^m}+\|\nu_i\|_{H^m_{\partial}}
                                      +\|\delta q\|_{L^2}\big).
 \tag{17}
\]

Terms from conjugating a background curvature by the relative frame have no derivative on the frame and are lower-order interpolation terms. The collar transport gives `a=delta A+one derivative of the relative frame+lower terms`. Hence (17) controls a in bulk Hm **and its explicitly known boundary trace in Hm**. The latter bound uses the endpoint formula and delta chi in H^{m+1}; it is not inferred from the weaker ordinary trace of bulk Hm. These are exactly the coefficients left after the cancellation (6).

Gauge-invariant curvature alone does not control arbitrary pure-gauge potentials. The slice and its zero-mode convention are indispensable to (16)–(17).

## 6. Velocity reconstruction and the comparison estimate: exact hypotheses

A time-dependent slice representative also needs its temporal gauge potential. Let R_Q be the full current configuration's infinitesimal gauge differential, M_Q its positive kinetic metric, and set

\[
 L_Q=R_Q^\dagger M_QR_Q.
 \tag{18}
\]

In the bosonic body the mechanical velocity is `dot Q−R_Q A0`. Gauss determines its longitudinal part, with the actual topological and matter source terms. On the fixed reference-kernel complement, the projected operator in (18) remains elliptic and has a uniform inverse in a sufficiently small reference neighborhood. This follows from its weak positive form, the reference spectral gap and elliptic perturbation. The corresponding boundary operator includes the sigma moment map; it is not an independently selected normal Neumann condition.

One may fix the remaining finite-dimensional temporal gauge in the reference stabilizer, and solve the complement equation for A0. The nine residual Gauss projections are still constraints. Neither this projection nor the small-neighborhood inverse sets them to zero automatically. The statement concerns data/solutions satisfying those finite constraints and the genuine boundary conditions. Their propagation requires the action's Ward identities, including the mixed colour/PQ corrections. At an arbitrary reducible configuration the full unprojected inverse of L_Q need not be uniform; no such inverse is claimed.

For clarity, Gauss and reconstruction from an already known physical velocity are different equations. Write the latter in the fixed chart as `w=dot Q−R_Q A0`; its norm is uniformly equivalent to the electric and sigma-velocity kinetic norm. Differentiating the fixed spatial slice gives the weak equation

\[
 P_\perp R_0^\dagger R_QP_\perp A_0
       =-P_\perp R_0^\dagger w,
 \qquad P_0A_0=0.
 \tag{18a}
\]

Here P0 is the reference stabilizer projection, and the weak adjoint includes its boundary pairing. The cross operator in (18a), rather than the positive Gauss operator (18), reconstructs A0 from w. It is an elliptic small perturbation of L0 on the complement. The Hm augmented velocity gives an H^{m+1} potential estimate: its bulk divergence is in H^{m−1}, its normal trace in H^{m−1/2}, and its independent sigma velocity in boundary Hm. Consequently it also bounds dot Q in the augmented Hm scale. Subtraction gives the same estimate with lower products of delta Q and the smooth background. This proves the needed spatial velocity gain, without identifying the two different elliptic equations.

For constrained solutions both (18) and (18a) hold, including the finite Gauss projections. Smooth differentiation repeats these estimates with compatible source jets and bounded background derivatives. The resulting bound for the transported a0 also uses the explicit boundary identity for the relative frame's time derivative; it does not follow from an ordinary bulk trace estimate. These compatibility and temporal-gauge conditions accompany the comparison below. A spatial configuration slice alone does not construct the constrained time-dependent evolution.

For two already smooth constrained solutions in this neighborhood, with this same gauge convention, take integer m>=5. A concrete sufficient coefficient hypothesis is a common bound M on all background coordinate derivatives through 2m+4, including boundary derivatives, together with the positive lower bounds on the prescribed metric, lengths and kinetic metrics. This deliberately strong smooth-background hypothesis does not claim a sharp minimal Sobolev index. Use the energy of all jets of f and nu through m and add a sufficiently large lower position norm of delta q. When the relative PQ gauge and source messenger evolve, include their full first-order difference energies and lower position norms from section 7 of the preceding boundary note as well: a changing PQ current cannot be bounded by the gauge–sigma difference alone. Their fixed source data and allowed endpoint-identity gauge transformations give the same homogeneous positive-order difference flux. Alternatively those fields may be identical prescribed backgrounds. All other compared coefficients are prescribed identically here; this is not an estimate for a freely changing Einstein/scalar background or commuting fermion source. The bulk equations (7), the sigma/PQ equations, (6), (17) and the Gauss/Bianchi normal recoveries of the preceding note then give

\[
 \frac d{dt}\mathfrak E_m(\delta Q)^2
       \leq C_m(M)\,\mathfrak E_m(\delta Q)^2
                         +C_m(M)\,\mathfrak F_m^2.
 \tag{19}
\]

M also bounds the slice neighborhood. For homogeneous comparison F_m is zero. The forced version here permits added bulk and sigma first-order evolution sources whose commuted jets have the augmented L2 norm F_m, while retaining the homogeneous transported conormal (3). A nonzero affine conormal source requires an explicitly supplied compatible lift and its corresponding jet norms; existence of that lift is not inferred from (19). Normal derivatives of f use the **difference** Gauss and Bianchi equations, including their `[a,F2]` terms, rather than division by a zero normal characteristic speed.

The derivative count is concrete. Bulk commutators have at most m derivatives of a and f; (17) controls a. Sigma connection differences have at most m boundary derivatives of a_h; its endpoint formula in (17) controls them. Background adapted-connection curvature uses at most m−1 electric traces, supplied by normal recovery. There is no top f_0i trace outside (6), where it cancels. Thus the former term (25) is removed, not bounded by an unavailable trace estimate. For contraction one uses (19) one order below a uniform high-order background bound.

This is a conditional comparison/uniqueness estimate for smooth solutions with a proved local spatial slice and a stated compatible Gauss reconstruction. It is useful for a future approximation theorem; it does not create the two solutions to which it applies.

## 7. Relative energy provides an independent check of the trace bookkeeping

There is also a direct way to see why potential gain is the right requirement. In an untransported calculation denote the unwanted coefficient by `b_i=(delta C)^* eta_i^old`, suppress lower Lie terms, and use

\[
 \delta E_i=\partial_t\delta A_i-D_i\delta A_0+\hbox{lower terms}.
 \tag{20}
\]

Its bad work term can be rewritten exactly as

\[
 -\langle b_i,\gamma\delta E_i\rangle
 =-\partial_t\langle b_i,\gamma\delta A_i\rangle
   +\langle\partial_t b_i,\gamma\delta A_i\rangle
   +\langle b_i,D_i\gamma\delta A_0\rangle
   +\hbox{lower terms}.
 \tag{21}
\]

After boundary integration by parts the last term transfers D_i to b_i. The first term is a relative-energy correction. In the augmented Coulomb scale (17), the potential traces have the extra regularity needed for the two remaining pairings. One can bound the correction by an arbitrarily small fraction of the derivative energy plus a sufficiently large lower position norm. The derivative of b uses the sigma velocity difference and lower electric traces of the old smooth solution, not the new top electric trace. Without the potential estimate this rewrite would merely move the loss into the potential trace.

Equation (21) checks the mechanism of (2)–(6) from another direction. It is not substituted for a proof that arbitrary inhomogeneous boundary sources possess the primitive/compatibility regularity used in that correction.

## 8. What remains before a full smooth nonlinear theorem

The following statements have different status and must not be conflated.

1. **Proved local configuration statement:** the augmented background Coulomb slice (12)–(14), its kernel convention, and the local Hodge potential gain (15)–(17).
2. **Proved algebraic/energy statement:** the exact finite transported conormal (3), the top flux cancellation (6), and comparison estimate (19) for smooth constrained solutions with the stated compatible temporal reconstruction and coefficient bounds.
3. **Not proved here:** a uniform high-order construction of approximate solutions in this same slice, convergence with the required source-dependent regularity, and recovery of every physical boundary/corner constraint in the limit. This is the step needed to turn the preceding statements into general smooth nonlinear existence.

There is a useful variational starting point for the last step, but it is not itself its completion. Restrict the action to the fixed slice, solve the complementary Gauss equation for A0, and retain the finite residual constraints. On a smooth background, the reduced kinetic metric is positive on the slice; the potential Hessian is a bounded-below symmetric form on the fixed augmented H1 form domain (12). Its leading form is (15), with small positive-chart perturbations and bounded smooth lower terms. Energy-level linearized Galerkin equations therefore have the expected positive kinetic and coercive form estimates. The topological velocity term has zero velocity Hessian and contributes the previously retained skew magnetic coupling; it cannot be used as a new positive square or discarded from the constraints.

What still needs verification is the uniform **high-order** approximation machinery for this reduced nonlocal system, including its natural conormal equations. An arbitrary finite projection does not commute with covariant jets, the nonlinear elliptic Gauss solver or the boundary current map. The estimates for exact smooth solutions do not automatically bound those projection errors. A compatible form approximation with a controlled commutator theorem, or another explicit regularization preserving the weak gauge identities, has to be supplied. The associated forced tangent solver must handle affine sigma/conormal sources and the differentiated corner hierarchy, not only homogeneous data.

The comparison energy is now available for such a construction. Its earlier obstruction (25) is resolved within the local slice and transported comparison; it is no longer appropriate to list that particular term as an unexplained top-trace loss. The remaining existence claim is narrower and more precise: compatible high-order approximation/source dependence for the full reduced action, with finite Gauss constraints and the actual boundary domains.

The need to distinguish gauge-invariant boundary conditions from strong ellipticity is consistent with [Moss, *BRST-invariant boundary conditions and strong ellipticity*](https://arxiv.org/abs/1301.0717). The local gauge and Hodge identities used here are derived from the actual graph complex. The [Kreiss–Reula–Sarbach–Winicour quasilinear boundary theorem](https://arxiv.org/abs/0807.3207) cannot replace the final verification without checking its precise reduction and boundary hypotheses for this augmented system.

No general smooth bosonic-body theorem, no arbitrary-fermion backreaction theorem and no quantum closure is asserted. The finite-Grassmann stationary construction and the independently proved special nonlinear real-body sectors retain their existing scopes.
