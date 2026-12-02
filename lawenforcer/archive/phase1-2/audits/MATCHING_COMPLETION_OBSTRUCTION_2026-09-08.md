# Independent finite-matching obstruction with unchanged graph rows

8 September 2026. Independent derivation for the matching-completion review. No selected action, canon, manuscript, frozen input or existing result is modified. This note compares admissible matching choices; it does not adopt any of them as a new physical input.

## 1. A full-gauge invariant deformation

Keep the fields, physical length marking b, source maps, endpoint reductions and independent junction gauge values of S2. Its existing tangential gauge action is

    S_tan = -1/4 sum_(edge e, factor f) integral_X integral_0^1 dr
            sqrt(-g) ell_e g_(5,ef)^(-2) <F_mu nu,F^mu nu>_ef.

For a smooth real function h on b>0, define a comparison term

    Delta S_h = -1/4 sum_(e,f) integral_X integral_0^1 dr
                  sqrt(-g) ell_e g_(5,ef)^(-2) h(b)
                  <F_mu nu,F^mu nu>_ef.                         (1)

This uses every actual short and long gauge factor and its supplied invariant form. It is not a bare photon-only operator written before symmetry breaking. Each curvature transforms by conjugation under its full edge gauge group, including independent allowed junction values; h is a gauge singlet. The term is base covariant, graph local, real and has two tangential derivatives. The construction already distinguishes the graph direction from the base, so imposing an additional five-dimensional isotropy requirement would be a new restriction.

**Exact graph-row check.** Only F_mu nu occurs in (1). Its gauge variation contains base derivatives of delta A_mu and no graph derivative, so integration by parts generates no graph-endpoint term. F_mu nu does not depend on A_r. The coefficients of F_mu r, the sigma action, fermion/source action and all essential identifications remain fixed. Consequently every nonlinear graph natural row is exactly unchanged. Multiplying the entire five-dimensional Yang--Mills action by 1+h would fail this test and is not the construction used here. Spacetime canonical gauge momenta do change away from the reference; they are transported with the changed action, rather than claimed identical.

The earlier [selection note](RESEARCH_SELECTION_2026-09-08.md) defined its named C2-row subclass by allowing *only potential* changes. Equation (1) is therefore not a member of that narrowly defined subclass. It is an explicit additional family in C2-ess which also preserves the nonlinear graph natural rows. There is no redefinition of the earlier subclass or relaxation of the current graph-row restriction.

## 2. Same vacuum, full quadratic data and calibration

Let b=1 be the retained stationary reference and F_mu nu=0 its gauge background; nontrivial internal Wilson transport is allowed. Require h(1)=0. Field degree counting gives

    Delta S_h = O(beta A_tan^2),       beta=b-1.

Thus the value, all tadpoles and the complete quadratic action vanish identically for this deformation. The background and its stress, scalar Hessian and kinetic form, all charged and neutral graph poles, and their residues are unchanged. This includes all interval towers, not just the radion/messenger truncation. Linearized constraints and natural rows agree. Local linear stability is identical; no equality of nonlinear stability basins or all-order quantum stability is inferred.

At vanishing gauge background this comparison term vanishes for every constant b and all torus periods. It does not supply a vacuum energy, scalar force or torus pressure at the classical/finite-effective-action-jet level. Requiring those quantities, and even their scalar derivatives, does not identify h'(1).

The independently derived [actual photon embedding](PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08.md) has short norm 8/3, long norm 3 and is invariant under the retained Wilson transport. Projecting (1) onto that zero mode gives

    Delta Z_gamma(b) = (17/3) b h(b),
    Delta Z_gamma(1)=0,       Delta Z_gamma'(1)=(17/3)h'(1).     (2)

The photon normalization fixed by absolute electromagnetic calibration is therefore identical, while its radius derivative is free. This also preserves the colour normalization at the reference; the deformation is not exploiting a photon-only violation of the original gauge embeddings.

## 3. Physical nonredundancy and infinite family

Let the fixed calibrated photon coefficient at the reference be Z_star>0. Normalize the external photon by F_can=sqrt(Z_star) f_charge. For any canonically normalized scalar eigenmode with delta b=v_i phi_i, (2) changes the interaction -g_i phi_i F_can^2/4 by

    Delta g_i = (17/3) h'(1) v_i/Z_star.                       (3)

For the retained radion/messenger modes v_i=1/sqrt(N_i)=sqrt(Z_i/A), where A=3M^2/2. For a subsequently completed scalar operator, v_i must instead be its actual mixed, normalized radius component. A mode with no radius component is not a witness. The current light coupled mode has v_i nonzero.

Equation (3) changes the transverse scalar--two-photon vertex. Where the usual local flat-space perturbative amplitude prescription is applicable, its difference is proportional to

    Delta g_i [(k1.k2)(epsilon1.epsilon2)
                  -(k1.epsilon2)(k2.epsilon1)].

It is nonzero for physical polarizations and a massive scalar on shell. The propagators and lower-degree vertices used to define those external modes are the same. A field redefinition can move this interaction only by retaining induced interactions and transformed sources; it cannot remove this amplitude or the response of Z_gamma to the geometrically marked physical length. This is a normalized local vertex and marked-response conclusion in the actual compact construction, not an assertion that its gravitational T3 background has asymptotic scattering states.

An everywhere positive, arbitrarily large finite-dimensional comparison family is

    y(b)=tanh(log b),
    h_a(b)=sum_(n=1)^N a_n y(b)^n,     sum_n |a_n|<1.           (4)

Since |y|<1, the tangential gauge coefficients remain positive for every b>0. The remaining positive principal coefficients are unchanged. Distinct finite polynomials have distinct responses on every b-interval around one, so marked field-coordinate equivalence does not identify them. For every N there is an open N-parameter family, while h_a(1)=0 and h_a'(1)=a_1. The first coefficient changes (3); higher ones change higher scalar--photon vertices while preserving any stipulated finite lower jet when their index is large enough. No convergence assumption on an infinite series is needed to prove infinite-dimensional ambiguity.

## 4. Quantum scope: what is and is not proved

There are three different statements which must not be conflated.

1. **Exact local-action comparison.** Equations (1)--(4) exactly preserve the stationary classical background, graph natural rows and full classical quadratic operator. Their nonlinear vertices differ. Running full quantum loops with these genuinely different classical interactions can change the vacuum and poles; this note does not claim otherwise.
2. **Finite matching at the current one-loop order.** Write the renormalized expansion as Gamma=S2+hbar Gamma_1+O(hbar^2). Adding hbar Delta S_h is an allowed finite local matching change at this order. Its zero value and zero quadratic jet at the reference preserve all one-loop vacuum, stress, calibration, pole and linear-stability conditions, while (3) changes the one-loop scalar--photon vertex. Inserting this new order-hbar vertex inside a loop first contributes at order hbar^2. Thus the obstruction applies directly to the current proposed one-loop completion; no recalculation of its existing one-loop determinants identifies a_1.
3. **All-order or microscopic theory.** At a fixed effective-action level, an F^2 term with zero value at the reference remains invisible to the listed lower jets. Realizing a chosen effective functional as an all-order quantum theory, restoring all identities and matching compensating coefficients at successive orders are separate tasks. We neither prove that every h has such a completion nor a theorem that a specified microscopic theory can never determine h. A sufficiently restrictive microscopic matching rule may determine it; none has yet been supplied by the current action/domain construction.

Consequently absolute photon calibration, vacuum energy/stationarity/stress and scalar pole stability do not close the scalar--photon finite coefficient at the stated order. One independent mixed scalar--photon datum or a new matching prescription/microscopic calculation is necessary even after the named lower observables are fitted. If the full coefficient function is left unrestricted, finitely many additional measurements still leave higher scalar--photon vertices free.

## 5. Review evidence

The construction is a direct variational and field-degree proof. [Independent symbolic controls](MATCHING_COMPLETION_INDEPENDENT_2026-09-08_CHECKS.py) verify the finite-jet and normalization algebra, including the full-embedding coefficient 17/3 imported from the established normalization result. Their [output](MATCHING_COMPLETION_INDEPENDENT_2026-09-08_RESULT.json) is a transcription check; it does not replace the variational proof or construct the quantum theory.
