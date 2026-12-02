# Branched absolute vacuum: what a common parent can determine

9 September 2026. Independent analytic parent/domain audit. No numerical vacuum scan. This note supplements the [branched domain audit](BRANCHED_FAR_CAP_2026-09-09_DOMAIN.md) and the [absolute-vacuum registration](BRANCHED_ABSOLUTE_VACUUM_2026-09-09_REGISTRATION.md); it changes no preserved result.

**Conclusion.** A precise isometric-incidence axiom for a Hermitian, polarized source fibre fixes unit selected-source Kirchhoff transmission without introducing a continuous contact coefficient. It is a legitimate restricted graph-field model, but neither gauge symmetry nor abstract Hodge-Dirac factorization derives that axiom. A smooth physical spinor parent with the actual H-to-G reduction has not been supplied. More decisively, the complete minimal massless continuum graph has a negative branch-length Casimir coefficient for every N>=2. Finite flat-graph bulk vacuum densities and fixed tensions cannot produce a finite global geometry minimum when arbitrarily short branches remain admissible. This conclusion permits metastable extrema and does not extend the continuum model through an unspecified ultraviolet cutoff.

## 1. A concrete restriction that fixes the transmission rule

Keep the previously specified H core, G branches, canonical positive edge norms, and physical root projectors P_plus and P_minus. At the G root define one Hermitian vertex fibre

\[
V=P_+R_L\oplus P_-R_R,
\qquad \dim_{\mathbb C}V=16
\]

per family. The two summands refer to the existing physical Lorentz source polarizations; this is not a new propagating vertex multiplet. Require the selected trace on every incident edge to be the image of the same element of V under an **isometry of the inherited internal metric**. Exclude a vertex Hilbert-space degree of freedom and any additional vertex operator. Use the adjoint of this incidence domain for the complementary trace.

In common fibre frames the incidence maps are identities. The variational boundary pairing then gives

\[
P_+:\quad L_j=L_0,\quad R_0=\sum_jR_j;
\qquad
P_-:\quad R_j=R_0,\quad L_0=\sum_jL_j.
\tag{1}
\]

Thus the unit magnitudes are fixed within this declared category; they are not numerical values assigned to otherwise independent vertex couplings. Unitary frame phases on this tree can be absorbed into branch frames, with no new cycle holonomy. The rule is G and common-family U(3) covariant. It reproduces the positive norm and self-adjoint operator already checked in the domain audit, and consequently the exact tower K(p)=N tanh(p delta)/p.

The remaining physical assumption is identifiable: **why is the microscopic field continuous as this polarized source section, with isometric incidence and no contact operator?** The axiom answers how to define a minimal graph theory; it does not establish that every local resolution of the junction produces that theory. Ordinary continuity of a full physical spinor is different: imposing continuity of both L and R at a vertex of degree greater than two would not give (1), and generically overconstrains a self-adjoint Dirac domain. The selected-source fibre and its adjoint conormal incidence are essential.

Equal gauge connection values can likewise be imposed by minimal incidence, and the gauge quadratic form then yields its weighted flux sum. Gauge fields use the adjoint bundle and spinors use R, so a shared incidence prescription does not mean an identical operator matrix, Hilbert space, or quantum counterterm coefficient.

## 2. Why Hodge factorization alone does not fix the rule

Let there be m=N+1 incident edges and put E=diag(1,-1,...,-1), according to the core/branch orientations at the root. For arbitrary complex transmissions alpha_j define

\[
v_\alpha=(1,\alpha_1,\ldots,\alpha_N)^t.
\]

The plus domain can take L in span(v_alpha) and E R orthogonal to v_alpha. The minus domain interchanges L and R. Equivalently, the allowed L trace subspace is

\[
\mathcal L_\alpha=
(P_+R\otimes\operatorname{span}v_\alpha)
\oplus(P_-R\otimes E v_\alpha^\perp).
\tag{2}
\]

Define an edge differential with this closed H1 trace domain. Its adjoint has the complementary conormal trace domain. The block operator built from this differential and its adjoint is self-adjoint, and its square is nonnegative. This construction works for arbitrary alpha, including the weighted Kirchhoff relations L_j=alpha_j L_0 and R_0=sum_j alpha_j^* R_j on the plus sector. Branch permutation symmetry only equates the alpha_j; it does not set their common modulus.

The ordinary representation-valued graph exterior derivative instead makes degree-zero functions continuous on all internal components; its adjoint sums the degree-one fluxes. Identifying these degrees with L/R would give the plus rule everywhere. To obtain the physical minus rule one must prescribe the P_minus dual incidence as in (2). This is a coherent polarized complex, but not a conclusion from the ordinary gauge differential. P_plus/P_minus commute with G, not all of H. A bulk identification that swaps form degree with Lorentz chirality in the minus internal sector therefore cannot silently be promoted to an H-covariant bulk principle. The construction belongs at the specified G reduction.

Self-adjointness, positivity, family universality and the notation D=d+d^dagger consequently leave a continuous contact family. Isometric incidence plus absence of contact operators removes that family as an additional physical restriction. The known existence of Dirac-Kirchhoff graph operators supplies a mathematical realization, not uniqueness of its physical matching. See [Borrelli, Carlone and Tentarelli, A note on the Dirac operator with Kirchoff-type vertex conditions](https://arxiv.org/abs/1902.00012).

## 3. What a smooth junction could establish, and what remains missing

A relevant positive result exists: [Exner and Post, First order operators on shrinking graph-like spaces](https://arxiv.org/abs/2502.19904), prove convergence for a first-order system formed from the exterior derivative on functions and its adjoint on closed one-forms, under geometric hypotheses including convex transverse sections and simply connected vertex neighborhoods. Its graph limit has the Kirchhoff structure. This is a genuine first-order smooth-parent result. It is not a theorem for the physical spin Dirac operator in R, with the present mixed Lorentz projectors and an H core meeting G-only branches.

Even scalar thin limits depend on the junction scaling. [Exner and Post, Convergence of spectra of graph-like thin manifolds](https://arxiv.org/abs/math-ph/0312028), obtain Kirchhoff, decoupled, or different limiting couplings in different shrinking regimes. [Grieser, Spectra of graph neighborhoods and scattering](https://arxiv.org/abs/0710.3405), relates limiting graph data to the threshold scattering of resolved junctions. Thus specifying a thin tube topology alone leaves precisely the contact scattering information at issue.

A useful conditional calculation illustrates what actual geometry could fix. If every channel has a common constant transverse zero mode and cross-section volume A_e, a canonically normalized longitudinal amplitude equals sqrt(A_e) times the common microscopic amplitude. Then

\[
|\alpha_j|^2=A_j/A_c,
\qquad \rho_e=A_e/g_D^2
\tag{3}
\]

for a common higher-dimensional gauge coupling and trivial mode overlaps. Equal cross sections would imply alpha_j=1 in common frames, and more generally (3) would tie the transmission weights to gauge densities. This is a conditional geometric relation, not an identity for arbitrary spinor junctions. Physical spinors need a suitable transverse zero band; boundary conditions, spin connection, gauge backgrounds and junction scattering can change its profile or gap it. An illustrative physical spin-Dirac thin-waveguide calculation retains boundary/curvature information in its effective operator: [Borrelli, Kerraoui and Ourmieres-Bonafos, Spectral asymptotics for two-dimensional Dirac operators in thin waveguides](https://arxiv.org/abs/2207.08700). That work concerns smooth planar tubes, not this branched H/G construction.

A completed smooth parent must therefore specify the spinor boundary and transverse problem, prove the retained modes and gaps, derive their junction scattering and normalization, and realize the branch H-to-G reduction. These are concrete missing ingredients. A full H theory broken to G on the branches adds the thirteen coset gauge directions and a breaking sector before they are integrated out; it cannot keep the present G-only Gaussian inventory at arbitrary momenta.

## 4. Matching the absolute vacuum is a separate operator problem

For the current flat fixed-background graph the local action permits

\[
V_{\rm loc}=\epsilon_{5,H}T+N\epsilon_{5,G}\delta
+\tau_{\rm short}+\tau_{\rm root}(N)+N\tau_{\rm leaf}.
\tag{4}
\]

The bulk coefficients have mass dimension five and the vertex tensions dimension four. The heat-kernel vacuum expansion per four-dimensional volume has bulk terms proportional to length times cutoff^5 and localized terms proportional to cutoff^4; masses, curvature or additional backgrounds permit further local operators. An angular difference cancels these terms. Varying a length does not cancel the bulk term, and also requires restoring every length-dependent determinant cap, including the antisymmetric branch towers.

At fixed T,N, epsilon_5,G shifts the branch-length derivative by N epsilon_5,G. A chosen finite subtraction or zeta prescription does not measure that coefficient. A condition on the total vacuum energy is also insufficient to fix the length force when independent tensions exist. The common trace used in the gauge kinetic operator fixes an F squared tensor normalization, not the coefficient of the identity operator in the effective action.

A genuinely universal microscopic vacuum density could reduce the independent matching data to

\[
\epsilon_{5,H}=\epsilon_{\rm parent}+\Delta_H,
\qquad
\epsilon_{5,G}=\epsilon_{\rm parent}+\Delta_G,
\tag{5}
\]

provided the complete parent field inventory, breaking backgrounds and threshold prescription determine both Delta terms. The two low-energy regions contain different gauge inventories, of dimensions 25 and 12. No retained symmetry sets their renormalized vacuum densities equal. In a resolved H parent, integrating out the coset/breaking sector generates vacuum thresholds as well as kinetic thresholds; five-dimensional massive contributions have the dimension of a mass to the fifth power. The new spectrum becomes relevant when the branch probes its inverse mass scale. A common bare density alone neither determines these thresholds nor eliminates the remaining parent vacuum parameter.

Even exact universality of (4)'s bulk density would not make it irrelevant when the total length changes. It would drop from a shape variation only under an additional fixed-total-volume/length constraint, with threshold differences and vertex geometry treated consistently. No such constraint or gravitational action has been derived here.

## 5. Independent analytic check: continuum collapse survives finite local matching

This section verifies the short-branch coefficient registered for the actual full minimal graph. It retains the complete fermion and gauge caps. Put v=p delta, r=(N-1)/(N+1), and keep T>0 fixed. In the short-branch high-momentum scaling pT tends to infinity. After subtraction of the bulk Weyl exponential and local normalization, the terminal contribution of a complete fermion pair is

\[
2\log(1-r e^{-2v})+2(N-1)\log(1+e^{-2v}).
\tag{6}
\]

The term with N-1 is the actual antisymmetric branch spectrum. Each of the twelve allowed G gauge directions has half of (6). The physical integral weights are -6/pi squared for the twenty-four fermion pairs, and 3/(16 pi squared) for each real gauge direction. Using

\[
\int_0^\infty v^3\log(1-r e^{-2v})\,dv
=-\frac38\operatorname{Li}_5(r),\qquad
\int_0^\infty v^3\log(1+e^{-2v})\,dv
=\frac{45}{128}\zeta(5),
\]

the fermion and gauge coefficients multiplying the same bracket are respectively 9/(2 pi squared) and -27/(32 pi squared). Their sum is

\[
V_{\rm nonlocal}(T,\delta,\theta)
=\frac{117}{32\pi^2\delta^4}
\left[\operatorname{Li}_5(r)-\frac{15}{16}(N-1)\zeta(5)\right]
+O(T^{-4}).
\tag{7}
\]

The leading term is uniform in theta. One way to control this statement is the massless endpoint-ratio bound R in [tanh squared(pT), coth squared(pT)] for every nonnegative terminal response z, together with F_W<=1/[2 sinh squared(pT)]. Their angular logarithms have an integrable p cubed bound depending only on T. The remaining reflected core terms are likewise controlled by exp(-2pT). Consequently their energies stay of order T^-4 as delta tends to zero; a pointwise high-momentum limit alone is not being used as the integral proof.

For every finite N>=2,

\[
\operatorname{Li}_5(r)\le r\zeta(5),\qquad
r-\frac{15}{16}(N-1)
=(N-1)\left[\frac1{N+1}-\frac{15}{16}\right]<0.
\tag{8}
\]

Hence V tends to minus infinity as delta tends to zero at fixed T, for every angle. The coefficient vanishes for N=1; (7) does not establish collapse in that separate case.

Any finite coefficients in (4), including a universally matched bulk coefficient, give only a linear function of delta plus constants on this fixed flat family. They cannot cancel the negative delta^-4 asymptote. Thus the stated minimal continuum module has **no finite global minimum over a domain admitting arbitrarily short equal branches for N>=2**, regardless of how those finite local coefficients are chosen. Enlarging the domain to unequal lengths cannot remove this descending equal-length path.

This is a fixed-background continuum conclusion. It does not exclude metastable extrema, prove a kinetic norm for length fluctuations, or describe a resolved ultraviolet junction. A lower length cutoff, a restriction on admissible geometry, additional inverse-length terms from resolved geometry, or new fields becoming light can change the conclusion. Each is a changed parent/dynamical input whose determinant and matching must then be included. Stopping the calculation at a cutoff does not itself predict a physical stabilized length.

## 6. What would constitute the next substantive parent test

The isometric polarized-incidence model is a concrete way to eliminate alpha as a continuous input, and the smooth-mode relation (3) is a concrete candidate mechanism for deriving it. Neither selects N or supplies metric dynamics. Moreover, the continuum collapse means that merely matching epsilon_5,G or declaring one universal vacuum density cannot finish stabilization for N>=2.

A useful successor must specify a resolved junction or branch completion with its physical length domain, positive geometric kinetic action, and complete matching spectrum. It must then determine whether its new short-distance energy reverses (7), rather than fitting a freely chosen boundary kinetic or stabilizing coefficient. The field inventory and counterterms must be matched in the same parent as the unit transmission rule.

There is also an independent absolute-scale issue. The benchmark T=1.25 is a coordinate/unit choice, not an observed length. A purely massless finite Casimir term scales as s^-4 under (T,delta)->s(T,delta), and cannot alone select an isolated finite overall scale. The zero-mode relation g_W^-2=rho(T+N delta) fixes a product; it does not determine T when rho is free. An actual dimensionful parent parameter, dynamical stabilization, or an explicitly identified measured pole used for calibration is required. Such a calibration must be distinguished from a newly predicted observable relation.

The progress is therefore a precise separation: minimal isometric incidence can remove the contact freedom, but the retained massless continuum graph cannot then supply its own global branch-length vacuum. The next physical input must resolve that specific collapse, with its cost in fields and matching data stated explicitly.
