# Physical status of gauge-density restrictions

9 September 2026. Independent analytic audit for the next protected-parent vacuum test. This note reads the existing H-weld action and the homogeneous-vacuum obstruction, evaluates candidate restrictions before interpreting a new numerical outcome, and changes no old action or result. It performs no vacuum scan and derives no observed input.

**Conclusion.** The most economical well-defined family that retains edge contrast is a common representation-trace gauge action on each edge:

    rho_s4=rho_s5=c_s>0,       rho_l4=rho_l5=c_l>0.

This reduces four bulk gauge coefficients to two, and the relative Gaussian angular potential depends on only the ratio r=c_s/c_l at fixed lengths. The existing fermion carrier supplies a concrete trace and fixes the relative simple-factor normalization. Selecting that trace as the entire gauge metric is nevertheless an additional action principle, not a consequence of H gauge symmetry. Neither the carrier, the hard weld nor unequal edge lengths predicts r. A numerical broken minimum in this family would establish a conditional mechanism; it would not make its angle or a spectral relation unavoidable.

There is also an exact limitation stronger than that parameter-count observation: any nonempty restriction acting only on the positive minimal gauge densities still admits a strict symmetric-endpoint vacuum if the present fermion coefficients remain free. The matched-far-product counterexample is given in section 8 below. A gauge-only restriction can admit a broken vacuum, but cannot force it throughout this remaining action class.

Equal integrated edge metrics would further fix r=L_l/L_s=4 at the registered lengths. This is a sharper, reviewable geometric ansatz, but no existing graph symmetry or smooth proper-length construction derives it. An actual simple gauge parent can enforce the common internal normalization in its unbroken region, at the price of new fields and a new matching problem. The stronger gauge theorem now excludes a uniform local Spin(5) density across an artificial smooth seam even with arbitrary SU(4) densities; adding the common trace also recovers the earlier fully homogeneous obstruction.

## 1. What the current symmetry permits

The actual protected bulk and welded junction group is

    H=[SU(4) x Spin(5)]/diag Z2,
    h=su(4) direct-sum spin(5),       R=(4,4).

Use exactly the invariant forms in the registered module:

    b4(X,Y)=2 tr_SU4,fund(XY),
    b5(U,V)=2 tr_Spin5,spinor4(UV)
           =-tr_SO5,vector(U_anti V_anti).

There is one independent positive invariant form on each simple ideal. Their dimensions are 15 and 10; the ideals are nonisomorphic, so no automorphism of H can exchange them. The central quotient changes global bundles and admissible representations, but does not turn these two local invariant forms into one. Independent edge constants therefore give four positive coefficients rho_ea. Overall multiplication of all four by the same positive constant cancels from the fixed-input relative Gaussian determinant. That leaves three gauge shape parameters for this angular calculation; the overall scale still matters for canonical normalization and interactions.

The hard weld identifies the actual gauge connection and imposes the sum of weighted conormals. It permits an impedance step and does not require equal densities. Rescaling the connection independently on the two edges is not an innocuous removal of that step: a connection has an inhomogeneous transformation law and a fixed common weld identification. A change of gauge-field normalization must transform those structures and the vertices as well.

An edge-exchange symmetry is also absent in the selected graph. The lengths differ, and the short and long far reductions have dimensions 21 and 12. A reflection that exchanged these complete endpoints would not be a symmetry of the present action/domain. Even an actual edge exchange would identify the two edge coefficients separately for each simple factor; it would not exchange SU(4) with Spin(5).

## 2. Exact common-trace restriction from the existing carrier

On R, the infinitesimal gauge curvature is

    F_R=F4 tensor I4 + I4 tensor F5.

Tracelessness removes the mixed term. Thus

    Tr_R(F_R^2)=4 tr4(F4^2)+4 tr_spinor4(F5^2)
              =2 b4(F4,F4)+2 b5(F5,F5).             (1)

The three common-family copies multiply this by three and change no ratio. Neither antiparticle bookkeeping nor the far source polarizations change this bulk representation identity.

A declared gauge action using one unweighted Hilbert-Schmidt trace on R per edge, with a positive scalar coefficient c_e after absorbing the common factor in (1), therefore gives precisely

    rho_e4=rho_e5=c_e.                              (2)

There are two independent constraints on the original four coefficients. For fixed geometry, the angular determinant retains one contrast r=c_s/c_l; a simultaneous positive rescaling of c_s,c_l cancels. This is a genuine reduction of the action family and it preserves the full H connection, the hard weld, the existing matter carrier and the field count.

Its concrete tree-level coupling content is visible at the aligned reduction when localized gauge terms are absent. Write Z=c_s L_s+c_l L_l. The inherited colour and weak norms give g_C^(-2)=g_W^(-2)=Z, whereas the hypercharge norm gives g_Y^(-2)=(5/3)Z. Thus the usual matching relation sin^2(theta_W)=3/8 is independent of edge contrast. This is a consequence of the imposed trace at the matching scale before any vacuum selection. It is not a new relation obtained from a stable vacuum, an observed-scale coupling prediction, or a replacement for threshold and running calculations.

What is additional is the rule that no second H-invariant gauge metric is admitted. The Hilbert metric on irreducible R is unique up to scale, but the Yang-Mills metric is a quadratic form on h. Inserting the two ideal projectors constructs two separately invariant gauge terms. Schur's lemma on R does not forbid them. Equation (2) follows from the specified trace action, not from gauge covariance alone.

There is a relevant established precedent for such an extra action principle. Chamseddine and Connes define a bosonic spectral action using a trace of a function of the Dirac operator and obtain gauge-coupling relations at a specified high scale. Their construction explicitly adds a principle for the action beyond gauge invariance. It motivates testing a trace prescription; it does not construct the present graph's spectral triple, augmented boundary heat kernel, cutoff functional or renormalization closure. [The Spectral Action Principle](https://arxiv.org/abs/hep-th/9606001).

In particular, a single global trace with the same local principal operator, carrier, cutoff and scalar background on both flat proper-length edges supplies the same leading local bulk coefficient on each edge. Different integration lengths change the total contribution, not the local coefficient. That stronger homogeneous realization would give c_s=c_l and return to the proved obstruction. To retain c_s!=c_l one must identify an actual different local weight, threshold, background or reduced transverse volume, rather than attributing the difference to the length integral itself.

## 3. What an induced gauge term would establish

For a complete R multiplet with H-scalar propagation, the local two-gauge-vertex fermion loop has group tensor Tr_R(T_a T_b). Its leading local parity-even gauge term therefore has the ratio (1), multiplied by a common scalar loop integral on that edge. A common heavy-matter threshold or a chosen universal heat-kernel weight can consequently motivate c_e b_R. This is a conditional statement about that contribution, not the full renormalized action.

Heavy-fermion induction of gauge dynamics has been studied explicitly with both dimensional and lattice regulators; obtaining a continuum theory and controlling higher terms requires additional conditions. This is evidence for the mechanism in a specified microscopic model, not a calculation of c_s/c_l in this graph. [Hasenfratz, Fermion induced SU(N) Yang-Mills Theory](https://arxiv.org/abs/hep-lat/9211016).

Three distinctions matter here:

* Adding a universal induced correction to four arbitrary bare coefficients does not reduce their freedom. A restriction follows only if independent bare pieces are forbidden by a specified matching principle or computed microscopic completion.
* Identical inducing content, masses and local regulator on both flat edges gives identical leading local coefficients. Different masses or geometric weights may yield different scalar thresholds, but that ratio must be calculated from the additional data. Remote far kinetic coefficients can change finite effective response functions; they do not automatically become different local ultraviolet bulk densities.
* If the existing light fermions are used to induce the gauge action, their determinant cannot then be counted a second time as an independent contribution at the same order. A Wilsonian separation of high and low modes, or genuinely additional heavy inducing fields, must define the calculation. The former needs a matching prescription; the latter changes field content and threshold data.

A universal induced *junction* gauge kinetic term is a different operator from a bulk density. A complete H representation could similarly supply one common-trace contribution there, but H permits two independent junction gauge metrics. Keeping a nonzero common junction term gives a new restricted boundary-operator family and a changed Gaussian domain; it cannot be inserted into the present bulk-density factors without deriving its boundary rows.

## 4. Simple-parent constructions: exact normalization, different theories

There is a concrete natural simple-group embedding,

    Spin(11) contains [Spin(6) x Spin(5)]/diag Z2 = H.

It is obtained by splitting the eleven-dimensional vector space as R6+R5. The kernel of the product of the two spin embeddings is precisely the simultaneous central minus sign. On the Lie algebra, the vector trace restricts as

    -Tr11 = -Tr6 -Tr5 = b4+b5.                     (3)

The equality -Tr6=b4 follows from the SU(4) antisymmetric-six representation. For example the fundamental generator diag(1,-1,0,0)/2 has b4 norm one and antisymmetric-six trace norm one. Thus an actual unbroken Spin(11) gauge kinetic term forces the same relative density as (2), independently on each edge. The overall relation can hold at a matching scale even if Spin(11) is subsequently broken.

This is not the existing module with a new name. The adjoint branches as

    55=(15,1)+(1,10)+(6,5),

so a full Spin(11) edge adds thirty gauge generators. An ordinary complex Dirac spinor branches as

    32=(4,4)+(bar4,4)=R+R*.

It contains sixteen additional complex internal fermion components relative to the present carrier. Removing that addition by a reality condition, projections or a heavy threshold is a further fermion-domain and family-symmetry problem; it cannot be assumed while retaining the stated common-U(3) Dirac model. Actual SO(11)/Spin(11) gauge-Higgs unification models use a spinor32 and additional boundary structure, illustrating why a simple parent changes the vacuum problem. [Hosotani and Yamatsu, Gauge-Higgs Grand Unification](https://arxiv.org/abs/1504.03817).

There is also a direct faithful embedding H into SU(16) through R itself: det(U tensor V)=1 and the tensor-product kernel is the same diagonal Z2. A genuine SU(16) gauge symmetry would protect its fundamental trace while retaining a sixteen-dimensional ordinary complex matter representation, but its adjoint has 255 generators, adding 230 per edge. These examples show possible constructions, not a uniqueness or minimality theorem for the parent.

If parent breaking is placed remotely, the parent Ward identity constrains local counterterms only in its unbroken region. If it is broken throughout the H bulk, independent H-symmetric threshold terms are allowed in the low-energy action. Integrating out the added parent fields requires their masses, breaking sector and matching calculation. The existing 25-generator gauge determinant and 24 physical Dirac pair factors cannot be reused as the complete determinant of either enlarged parent.

## 5. Smooth seams and equal integrated edge metrics

A genuinely artificial coordinate seam in a smooth gauge medium has no independent localized defect action and has continuous local material coefficients. Within the present constant-density truncation this gives

    rho_s4=rho_l4,       rho_s5=rho_l5.              (4)

It removes edge contrast and leaves two simple-factor coefficients. It does not alone equate those coefficients. The [new stronger gauge theorem](GAUGE_RESTRICTION_VACUUM_2026-09-09_GAUGE.md), section 5, now resolves the remaining case: equality of the two Spin(5) edge densities suffices to exclude an interior global minimum, even for arbitrary unequal positive SU(4) densities. Thus (4) is obstructed without adding common trace. Combining (4) with (2) also gives the all-four-equal special case of the preceding theorem.

The selected junction is also physically marked by independent fermion traces and their kinetic/bridge action. Calling only its gauge matching transparent does not remove those defect operators. A fully defect-free successor would need smooth fermion matching and compatible local backgrounds as well; that changes the source domain and cannot be inferred from the hard gauge weld.

Equality of the *integrated metrics* is a distinct proposal:

    L_s rho_s4=L_l rho_l4=Z4,
    L_s rho_s5=L_l rho_l5=Z5.                       (5)

At fixed positive lengths this reduces four coefficients to two. Combining it with (2) gives Z4=Z5=Z, leaves one overall gauge coefficient, and fixes

    c_s=Z/L_s, c_l=Z/L_l, r=L_l/L_s.

At L_s=L0/4,L_l=L0, r=4. The overall Z cancels from the relative Gaussian angular potential. If the lengths themselves remain free, their ratio remains an input; this is not then a parameter-free prediction.

Equation (5) says that each edge contributes the same amount to the four-dimensional zero-mode gauge norm, separately for each ideal. Neither a graph gauge transformation nor the weld flux law relates those two integrals. There is no endpoint-exchange isometry to enforce their equality. Equality only of a scalar trace of the integrated metric would be weaker than (5): one equation, leaving three bulk coefficients rather than two.

Ordinary proper-length geometry also does not imply (5). Starting from one local higher-dimensional coupling on flat proper-length edges gives the same density, and the integrated norms are proportional to their lengths. Replacing dy by dy/L_e is a normalized-edge-measure axiom, not a coordinate change of that action. In a coordinate u=y/L_e, a conventional action has coefficients rho L_e on tangential curvature squared and rho/L_e on normal derivatives; covariance keeps both factors and does not turn the physical density into rho/L_e.

A possible microscopic realization of (2) with contrast is dimensional reduction with a common internal gauge trace and unequal transverse volumes v_e, giving c_e proportional to v_e. To obtain (5) additionally requires v_s L_s=v_l L_l: equal total volumes of the two cells. Such a construction would give the equality a physical meaning, but the transverse geometry, equal-volume condition and decoupling of its extra modes have not been supplied by the existing one-dimensional graph. Likewise a scalar background multiplying the common trace could produce contrast, but it introduces a profile, its dynamics and the need to forbid the independently allowed factor-specific functions. These are possible next constructions, not derived present facts.

## 6. Counterterms and the exact scope of protection

The H-invariant operator basis admits separate bulk b4(F4,F4) and b5(F5,F5) counterterms on each edge. Common trace is therefore not enforced by an H Ward identity. The relevant group tensors already differ: in the registered normalization, the adjoint traces are 4 b4 for SU(4) and 3 b5 for Spin(5), whereas a complete R matter trace is 2 b_a on either ideal. A universal matter contribution does not make the full gauge/ghost/matter counterterm vector automatically tangent to (2). This observation identifies independent invariant directions; it does not assign a nonzero divergent coefficient or a beta function to this particular graph without its regulator and diagrams.

At the weld H permits two localized even gauge kinetic coefficients. At short far, G_s permits three, and at long far, G permits three, in addition to their separate topological and higher-order data. Choosing them all zero is part of the current minimal matching prescription. Locality prevents remote symmetry breaking from becoming an arbitrary local H-breaking junction tensor, but it does not eliminate H-invariant localized terms or finite communication with the far reductions.

The importance of this distinction is explicit in five-dimensional orbifold matching calculations: known massive spectra still leave boundary gauge-coupling contributions, whose control requires extra assumptions. That result concerns a different domain and field content, but directly supports the need to keep boundary matching data visible here. [Contino, Pilo, Rattazzi and Trincherini, Running and Matching from 5 to 4 Dimensions](https://arxiv.org/abs/hep-ph/0108102).

For an asserted quantum restriction rho=rho(alpha), closure requires the computed counterterm vector to be tangent to that family, together with the required boundary operators and a consistent scheme. A relation imposed at a matching scale can be useful before such a proof, provided it is reported as a matching-scale input rather than an all-order consequence.

## 7. Comparison and recommended interpretation of the new test

Counts below refer only to positive constant bulk gauge coefficients at fixed lengths, before adding boundary operators or completing the rest of the action.

| Restriction | Bulk coefficients left | Edge contrast | What supplies it |
|---|---:|---|---|
| Actual H and hard weld only | 4 | Arbitrary | Existing symmetry/domain |
| Common trace on R separately on each edge | 2 | One free ratio | Explicit gauge-action principle |
| Same local coefficient across an artificial seam, factor by factor | 2 | None | Actual smooth-medium construction; the stronger gauge theorem excludes an interior ground state |
| Common trace plus smooth constant seam | 1 | None | Both premises; homogeneous obstruction applies |
| Equal integrated metrics separately for each ideal | 2 | Fixed edge ratio L_l/L_s | Additional geometric/matching condition |
| Common trace plus equal integrated metrics | 1 | Fixed edge ratio L_l/L_s | Trace principle plus that condition |
| One simple-parent coupling per edge | 2 | One free ratio | Actual enlarged gauge symmetry; new fields/matching |

The common-trace family is a defensible first restricted test because its tensor and parameter reduction are exact and use the existing carrier. The r=4 equal-integrated-metric slice is a sharper declared hypothesis, suitable for a negative or positive test without representing it as established geometry. Neither should be retroactively justified by whether its vacuum happens to be useful.

A large contrast, if needed to suppress the gauge restoring force, would remain a free physical input unless a specified geometry or microscopic threshold calculation fixes it. Likewise adjusting remaining fermion data until the endpoint energies balance is a diagnostic intervention, not a consequence of the gauge restriction or an observed fit. A positive result would show that the previous obstruction can be escaped within the declared smaller gauge family. The next claim—an unavoidable angle or observable relation—would still require explaining the contrast and the remaining independent fermion/matching data without choosing them for the desired vacuum.

## 8. Independent check of the analytic existence mechanism and its limitation

The accompanying [fermion analysis](GAUGE_RESTRICTION_VACUUM_2026-09-09_FERMIONS.md) proves existence at some finite positive inputs, without a numerical fit. Its estimates were independently checked for this restriction audit. At eta=a=1/10 and lambda=1, the fermion endpoint difference has opposite signs at b=a and b=1000: the large-b logarithmic integral is below -29/8000, and its finite-b correction is bounded by 7 zeta(3)/(4b)<1841/(864b), giving I(1000)<-1291/864000. Continuity therefore supplies a finite b* with equal endpoint energies. Strict convexity in x then gives a unique interior fermion minimum with positive radial curvature and unstable endpoints.

For the common-trace family, F_W decreases pointwise to zero as r goes to zero or infinity, and F_Z=(8/5)F_W. Integrable majorants give uniform decay of the gauge energy and first x derivative, and uniform decay of the second derivative on compact interior intervals. These estimates preserve the unique nondegenerate interior global minimum at sufficiently extreme but finite contrast. Continuity gives an open successful neighborhood. None of this determines b*, the minimum angle or the required contrast physically. A general equal contrast across the two ideals, with rho_e4=gamma rho_e5, instead gives F_Z/F_W=(nu gamma+2)/(nu gamma+1); the value 8/5 requires gamma=1. The bound F_W<F_Z<2F_W is enough for the general suppression argument.

The limitation is exact and does not need extreme or singular fermion data. For any finite positive gauge-density tuple admitted by a proposed gauge-only restriction, choose all positive far kinetic lengths equal, retain any positive junction weights and a finite nonzero common bridge. More generally, require matched products k_s+ k_s-=k_lD k_lS for each pair. The physical fermion determinant slope is then nonnegative at every momentum and strictly positive except at isolated points. Its negative-sign energy obeys F(x)>F(1) for x<1. The minimal gauge contribution obeys G(x)>=0 with G(1)=0 for every such density tuple. Therefore F(x)+G(x)>F(1)+G(1) for every x<1: pi is the strict global minimum.

The counterexample survives arbitrary real constant H-scalar masses because the relevant response-difference numerator is (ad-t^2)(p^2 k_a k_b-1), with ad-t^2=1. It neither sets the bridge to zero nor uses a singular boundary norm. Thus a nonempty restriction solely on these gauge densities cannot make the desired broken angular vacuum unavoidable while leaving the admitted fermion data free. Restricting that remaining freedom or changing the operator assumptions is mathematically necessary for that stronger claim.
