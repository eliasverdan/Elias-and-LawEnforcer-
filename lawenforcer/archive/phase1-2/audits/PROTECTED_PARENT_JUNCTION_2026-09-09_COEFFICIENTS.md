# Coefficients, chirality and anomalies of an actually protected junction

9 September 2026. Independent analytic classification for the successor under construction. This note performs no numerical scan and changes no historical action or result. The primary construction considered here is the **hard diagonal H weld** selected during the current work. A dynamical H link is analysed separately because it admits more operators and has a different anomaly question.

**Result.** On the specified fixed background and first-covariant-derivative fermion truncation, the hard weld has exactly two positive junction kinetic weights and one complex Dirac bridge. Together with two short-far and six long-far kinetic weights, this gives twelve real boundary-fermion inputs. It is not the parameter count of the complete action. The unbroken H symmetry protects the internal identity tensor locally, but leaves its coefficients, gauge metrics, higher operators and matching data independent. The hard weld also makes cancellation of the opposite junction chiral anomaly traces meaningful under one actual gauge group; cancellation only after restricting an independent two-site link to its diagonal would be insufficient.

The underlying representation and earlier boundary obstruction are in [the parent representation audit](PARENT_OPERATOR_RESTRICTION_2026-09-09_REPRESENTATIONS.md). The primary module here has full H gauge fields on both edges, H=(SU(4) x Spin(5))/diag Z2, and the physical internal irrep R=(4,4), with three common-family U(3) copies. It is a new module, not an automatic extension of the old complete S2 action or its existence theorem. In particular, an old interaction that singles out only colour or an old G projector cannot simply remain at the newly H-protected junction. The earlier PQ/mixed-character sector is not imported into this module without an H-compatible construction.

## 1. Precise primary interface and far data

At the junction fix a bundle isomorphism identifying the two H fibres. In corresponding frames impose one common tangential connection and one common gauge value:

    A_s,mu|J=A_l,mu|J=A_J,mu,
    g_s|J=g_l|J=g_J in H.                                   (1)

The opposite outward fluxes enter the natural common variation, giving their sum equal to the junction matter current, with the actual bulk invariant densities retained. There is no dynamical junction sigma in this primary construction and no independently transforming relative H connection.

The fermion traces remain independent interface variables in the variational problem: the entire short R is left-sourced and the entire long R is right-sourced at J. Gauge-field welding does not by itself identify or transparently transmit all fermion data.

At short far retain G_s and the original Lorentz source choice L on the internal Spin(4) plus summand and R on its minus summand. At long far the selected successor uses **G**, further reducing the old long-far K. Its source choice is also L on the plus summand and R on the minus summand. Moving this G reduction to the far endpoint is an explicit change. It is needed to obtain the intended SM gauge stabilizer while keeping all G-breaking data away from J.

## 2. The complete junction fermion bilinear in the stated truncation

Assume a fixed smooth metric, constant scalar coefficient values, no additional local boundary matter or spurions, no normal-derivative jets in the independent boundary action, and at most one **covariant derivative** in a fermion bilinear. In this counting F_mu nu=[D_mu,D_nu] is of order two; Pauli operators are not included merely because a component expression for F contains one ordinary derivative of A. This convention and truncation are necessary for the finite count.

Let chi_s be the left-sourced short trace and chi_l the right-sourced long trace. The local bilinear is, with the symmetrized derivative understood,

    L_J,F = (i k_s/2) bar chi_s gamma^mu <->D_mu chi_s
           +(i k_l/2) bar chi_l gamma^mu <->D_mu chi_l
           -[lambda bar chi_s T0 chi_l + h.c.],              (2)

where T0 is the fixed H-compatible identification, k_s,k_l>0 and lambda is complex. The required first-order polarization boundary term and conormal convention are part of the variational realization, not additional freely tunable invariant kinetic/mass tensors.

Completeness within this truncation follows as follows.

- R is a complex irreducible H module and the family triplet is irreducible under the common physical U(3). A same-chirality kinetic coefficient is therefore a scalar internal-and-family identity. There is one weight on each side.
- A Lorentz scalar pairs the opposite physical chiralities and has one complex H intertwiner, lambda T0.
- An ordinary cross kinetic term between the opposite physical chiralities vanishes: the vector bilinear preserves the required same-chirality pairing, whereas the two sources have opposite chirality on every internal component.
- Same-side Majorana bilinears have no invariant in R tensor R under SU(4), and are also forbidden by the common physical family group. They cannot be added as a hidden neutral exception at an H-preserving junction.
- A term built from A_J alone cannot supply an extra current coefficient: its inhomogeneous gauge transformation requires the connection to occur in D_mu with the corresponding kinetic weight. There is no second covariant connection difference or link derivative at the hard weld.

Thus the junction count is four real parameters before passive rephasing quotients. The common phase of lambda may be moved in the classical purely Dirac quadratic action, but its quantum/topological consequences should not be removed from the ledger by an unproved anomaly argument. Neither k_s=k_l nor a relation between k_s,k_l and lambda follows from H invariance.

In all-left notation the two sources are R and R*. Their invariant symmetric mass is a cross Dirac pairing. The old block-dependent source conjugations must be recalculated for this uniform J polarization; it is not permissible to reuse the old mixed-source all-left matrix by changing only its numeric entries.

## 3. Far terms and the twelve-real boundary-fermion count

At short far, the internal representation branches into (4,2,1)+(4,1,2) under G_s. These inequivalent source supports permit two positive family-singlet kinetic weights. Their opposite Lorentz chiralities do not permit a G_s-invariant cross Dirac mass, because their internal representations are inequivalent. No same-side invariant Majorana term exists.

At long far, R|G consists of q,ell,u,d,e,N. The plus supports q,ell are left-sourced, while u,d,e,N are right-sourced. Six independent positive family-singlet kinetic weights are therefore allowed. No left/right cross mass joins equivalent G representations on this single far endpoint: the two doublets differ from all four singlets. The sterile right-handed Majorana bilinear would be permitted by G alone but is forbidden by the retained common physical U(3). Its kinetic mixing with another sterile source is absent because there is only one such source copy at this endpoint. The first-covariant-derivative boundary count is consequently

| Location | Positive kinetic weights | Complex Dirac bridges | Real dimension |
|---|---:|---:|---:|
| H weld J | 2 | 1 | 4 |
| Short far G_s | 2 | 0 | 2 |
| Long far G | 6 | 0 | 6 |
| Total | 10 | 1 | 12 |

This is the chosen background-data family, with all three physical families treated identically. It gives no realistic family splitting or CKM mixing. It is not a claim that the old 312-scalar chart can be retained unchanged at J: local H-breaking target tensors from that chart must be removed, replaced by H-covariant singlet data or supported elsewhere.

## 4. Gauge metrics and other coefficients are outside that count

The Lie algebra of H has two simple ideals, su(4) and spin(5). An invariant positive quadratic form has two independent weights, not one. In a two-edge module there are therefore four independent bulk Yang-Mills densities, one per simple factor on each edge. The full H Dirac bulk action also permits a scalar bulk mass on each edge under common U(3), independently of the interface coefficients.

At the welded junction a localized parity-even gauge kinetic action permits two further coefficients, one multiplying each simple-factor F_mu nu squared. Two corresponding parity-odd F wedge F coefficients are also allowed as topological matching data, with their actual quotient-dependent periodicities treated separately. There is no cross bilinear between the two inequivalent simple ideals. The short-far G_s and long-far G groups each admit their own factorwise gauge kinetic and topological terms. Selecting any of these coefficients to be zero is a matching/truncation condition, not a consequence of the twelve-real fermion count.

Gauge kinetic terms have a different derivative/power counting from the first-order fermion bilinear and must be listed in their own truncation. At higher order, H-invariant Pauli terms, higher derivatives, four-fermion operators and curvature couplings remain possible. Allowing unfrozen gauge-singlet scalar fields also replaces k_s,k_l,lambda and other constants by independent invariant functions and admits gradient-current couplings. There is then no finite complete-action parameter count from the symmetry alone.

## 5. Soft H-link comparison: extra invariant currents

For comparison only, let U take values in (H_s x H_l)/H_diag, with U -> g_s U g_l^(-1), while the two boundary gauge values remain independent. Define

    omega_l=U^(-1)(d+A_s)U-A_l,
    omega_s=U omega_l U^(-1).                               (3)

These transform homogeneously at their respective sites. A leading bi-invariant link kinetic term has two positive metric coefficients, one for each simple ideal of H. The transitive left/right action permits no nonconstant zero-derivative potential for U alone.

The two source kinetic weights and complex link bridge remain, but at the same first-covariant-derivative fermion-bilinear order four additional real current coefficients are allowed:

    sum_(a=su4,spin5) [
       c_s,a bar chi_s gamma^mu rho_*(omega_s,mu^a) chi_s
      +c_l,a bar chi_l gamma^mu rho_*(omega_l,mu^a) chi_l ].   (4)

Conventions insert the appropriate factor i if the Lie-algebra matrices are anti-Hermitian. There is one current map for each simple ideal on each source. Indeed

    End(R)=(1+15) tensor (1+5+10),

so (15,1) and (1,10), the two adjoint ideals, occur once. Ordinary opposite-chirality cross vector terms vanish as in the hard-weld case. Equation (4) is equivalently visible by transporting one trace through U: there are two different connections with the same inhomogeneous transformation, and their covariant difference can enter independently. Choosing one of them as the minimal connection does not forbid the difference coupling.

These four interactions vanish in the simultaneous flat-connection, constant-link, zero-fermion Gaussian body, but they belong to the action and matter for interactions, loop matching and a claimed closure theorem. The soft-link fermion-bilinear count at this derivative order is therefore eight real inputs, not four. Its two link metric weights are additional bosonic inputs.

At gauge-kinetic order the soft link also permits, for each simple factor, the three even bilinears F_s^2, F_l^2 and F_s U F_l U^(-1), as well as the analogous parity-odd contractions. These are further independent terms when that order is included. A finite-stiffness dynamical link is consequently not equivalent to the hard weld with all of these coefficients silently omitted.

## 6. Gauge stabilizer and Wilson tangent count

The hard weld removes an artificial independent junction gauge value; flat transport is governed by the double-coset geometry between the far reductions. With short far G_s and long far G, the identity transport has stabilizer G_s intersect G=G, dimension twelve. The gauge deformation complex has index

    dim H + dim H - dim H
          - dim(H/G_s) - dim(H/G)
       = 50-25-4-13 = 8.                                  (5)

Thus h0=12 gives h1=4 at identity transport. These four Wilson tangent directions come from the Spin(5)/Spin(4) part and form the usual real four-dimensional Higgs doublet representation of G. At a generic point of the standard Wilson ray the stabilizer is colour plus electromagnetism, dimension nine, giving h1=1. This is a kinematic count; it does not select a vacuum or compute its scalar metric/mass.

Had the old long-far K reduction been retained instead, identity transport would have stabilizer K, dimension fifteen, and the corresponding index would be eleven. It would still have four tangent Wilson directions, but the unbroken group would contain the extra SU(2)_R and X structure. A generic Spin(5) Wilson displacement would leave a twelve-dimensional custodial-type stabilizer rather than the desired nine-dimensional colour/electromagnetic group. Retaining long-far K therefore does not by itself recover the intended SM gauge problem. The chosen further reduction to G corrects this while keeping the breaking away from J.

## 7. Chiral zero modes are retained at identity transport

At zero bridge and identity Wilson transport, use the standard zero-mode rule for an interval with a positive boundary norm: the same selected Lorentz source chirality at both ends permits the corresponding chiral zero solution, while opposite end chiralities have no zero solution in that block. A scalar bulk Dirac mass changes the profile, not this chirality count.

With uniform L short source and uniform R long source at J and the far choices above,

- short plus blocks have L at both ends and supply q_L and ell_L;
- short minus blocks have opposite end source chiralities;
- long plus blocks have opposite end source chiralities;
- long minus blocks have R at both ends and supply u_R,d_R,e_R,N_R.

Per family this is eight left and eight right internal components, or one SM-plus-right-neutrino chiral package under G. At the identity background the mixed-source Dirac graph operator is graded. A finite invariant junction bridge is a continuous chirality-compatible finite boundary perturbation and does not alter the Fredholm index in any unbroken G representation. It can redistribute the zero-mode profiles across the two edges.

More directly, at m_4D=0 the coefficient k in the natural kinetic row multiplies zero. In a plus block the far conditions set the right-chiral profiles to zero, and the remaining junction row relates the long left profile to the short left profile by lambda. One free left profile remains. In a minus block the same argument exchanges left and right: the far conditions kill the left profiles, and the short/long right amplitudes are related by the bridge. One free right profile remains. For finite bridge and regular scalar bulk transport there is no need to discard a chiral package when lambda becomes nonzero.

This retains the chiral representation content at the electroweak-symmetric point, not measured masses, residues or a realistic vacuum. The common family U(3) still gives exact triplicity. The spectral implementation must use the new uniform junction polarizations, not the old mixed-source determinant merely with new coefficients.

## 8. Perturbative anomaly audit and the independent-link issue

The relevant local chiral traces can be assessed without treating the augmented boundary trace coordinates as extra independent Weyl particles. For a conventional interval/orbifold regulator, a five-dimensional Dirac field's consistent anomaly localizes at the endpoints with the familiar half-boundary weighting and chirality sign; the precise distribution can also be shifted by allowed Chern-Simons counterterms. This is a regulator/index issue, not a reason to count a second boundary fermion. The standard localisation result and its limitations are discussed in [Arkani-Hamed, Cohen and Georgi, Anomalies on Orbifolds](https://arxiv.org/abs/hep-th/0103135). Its orbifold calculation is a precedent for the local trace assignment; it does not by itself construct the present welded regulator with positive dynamical boundary norms.

For one ordinary four-dimensional left Weyl R=(4,4), the SU(4)^3 anomaly trace is four times that of the SU(4) fundamental. The opposite chirality contributes its negative. Spin(5) has no cubic perturbative anomaly; mixed traces between the two simple factors vanish. At the **hard weld**, both junction contributions are tested against the same actual H gauge value, so their opposite signs cancel identically. With conventional equal half-boundary assignment their coefficients are +2 and -2 per family in fundamental SU(4) units, rather than +4 and -4 additional boundary particles. The cancellation does not require k_s=k_l or a special lambda, and remains the same local polynomial cancellation under the family identity.

At short far, the source content is the Pati-Salam chiral package (4,2,1)+(bar4,1,2). Its local SU(4)^3 trace is 2-2=0; the other perturbative gauge anomaly traces vanish. At long far, the corresponding G restriction is the usual SM plus sterile right-handed neutrino, whose local gauge and mixed gauge-gravitational anomaly polynomials cancel. These statements give the required local trace cancellations for the proposed boundary choices. They do not determine a global fermion determinant phase.

For the **soft link**, uniform L and R contributions instead belong initially to independent H_s and H_l gauge transformations. Their local anomaly polynomials are opposite but associated with different gauge fields. They cancel only after diagonal restriction, which is insufficient for invariance under the full independently gauged product. A nonlinearly transforming sigma does not remove this fact automatically. A suitably defined gauged Wess-Zumino functional, consistent bulk inflow, or an alternative field content may be required. The existence, coefficient quantization and global definition of such a functional for the faithful quotient must be demonstrated, not inferred merely from equality of the diagonal traces.

Bulk Chern-Simons terms alone must also be audited at the far boundaries: moving a junction anomaly to a far endpoint can introduce an anomaly where the chiral polynomial previously vanished. It is not enough to choose a junction-cancelling sign and omit that other boundary variation. This is why the hard diagonal weld is a useful primary construction for the present analytic test.

The ordinary mod-two SU(2) doublet count is even for the displayed far chiral families. The Spin(5) fundamental also appears with an even colour multiplicity in R. Those observations are useful necessary checks, not a classification of all global anomalies for H or the far faithful quotients on nonliftable bundles. Bulk odd-dimensional parity anomalies, allowed Chern-Simons levels, global quotient/spin data and a compatible regulator at the weld remain separate tasks. No completed quantum anomaly theorem is claimed here.

The gauge-anomaly statements also do not prove an exact quantum Ward identity for the separately postulated global family U(3), in particular its common phase. The coefficient classification uses that symmetry at the classical unbroken body. Its common SU(3) subgroup already suffices for the quadratic Schur restrictions and absence of a two-fundamental Majorana invariant; the treatment of the complete interacting family symmetry should still be stated separately.

## 9. Hard weld, transparent gluing and a defect-free axiom

The hard weld imposes the gauge identification (1) and the corresponding flux law. It still permits the fermion interface action (2), boundary gauge kinetic terms and every higher H-invariant defect operator. Unequal bulk densities can also reflect fluctuations even when the connection is continuous. Therefore a hard gauge weld is not synonymous with a completely transparent interface.

Transparent fermion gluing requires the appropriate oriented spin-frame identification of the full bulk fields and their fluxes. It is a specified domain condition, to be derived variationally, rather than something forced by H irreducibility. It may be expressible in a special boundary-row limit, but that identification must be checked rather than assumed for arbitrary positive k_s,k_l and lambda.

A stronger defect-free construction would regard J as an artificial coordinate seam inside one smooth H region, rather than as a physically marked defect. No independently supported delta-function interaction would then be assigned to that seam, and the bulk fields would obey their smooth matching law. Equality of the local bulk coefficients and compatible geometric/spin data would also be part of making it genuinely smooth. This can remove the junction defect parameters for a clear physical reason, but it changes the selected module and still leaves the remote boundary coefficients, bulk parameters and higher-order matching questions. A ban on defect terms at a physically marked junction is an extra axiom until an actual smooth construction justifies it.

Thus the protected weld succeeds at the internal-universality test while leaving twelve real boundary-fermion inputs in its declared truncation. A defect-free smooth successor would be a separate, stronger test of whether some of those remaining inputs can be replaced by necessary geometric matching. Neither step alone establishes the desired new observable relation.
