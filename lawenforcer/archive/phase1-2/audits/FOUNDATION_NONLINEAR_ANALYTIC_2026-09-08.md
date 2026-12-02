# A local analytic theorem for the complete selected classical equations

Date: 2026-09-08. This is a separate regularity result, not a replacement of the outstanding smooth boundary theorem. Throughout, the action is the selected leading two-derivative classical action S2. Previously listed higher-curvature coefficients are perturbative EFT matching inputs; their literal fourth-order equations are not included in this theorem. An order-reduced or auxiliary-field completion would require its own stated equations and proof.

## 1. Precise claim and category

Fix one analytically presented admissible graph/bundle object on a compact base slice, with positive radius, positive endpoint kinetic matrices, spacelike time slice, and the complete charged/Real carriers. Work in finitely many compatible analytic bundle charts, or on the explicit trivial carrier chart on T3. All potentials and coefficient maps used below must be real analytic on the chosen field patch. The displayed polynomial, matrix exponential, logarithmic-radius and Wilson functions of the selected action have this property away from their specified singular strata. An arbitrary merely smooth additional counterterm is outside this theorem.

Let the initial fields extend holomorphically to a complex neighbourhood of the closed base and each **closed** marked interval. This includes a small collar beyond each graph end. Fix a finite real Grassmann algebra with its stated adjoint, or take its degree-zero bosonic subalgebra. Require the full physical initial constraints, defining constraints and the complete equation-generated boundary compatibility tower.

**Theorem, analytic category.** Such data have a unique local analytic solution of the selected complete classical equations in harmonic metric coordinates and temporal internal gauge, subject to the fixed initial gauge representative. It satisfies the actual graph natural/essential boundary equations, fermion trace relations and physical constraints. Uniqueness here is in the analytic class in this fixed local gauge. There is no claim of a common finite-Sobolev lifespan, arbitrary smooth-data wellposedness, or an open characterization of the infinite analytic compatibility set.

The existence is a convergent analytic construction, not a merely formal solution. Nonemptiness includes the known stationary and Grassmann examples and the ordinary nonstationary colour-flux/gravity family in the [constraint companion](FOUNDATION_NONLINEAR_CONSTRAINTS_2026-09-08.md). That finite-dimensional invariant family does not establish openness of the unrestricted analytic boundary data.

## 2. The evolution system before imposing boundary identities

Use harmonic coordinates for the four-dimensional metric and set internal A0=B0=0 by temporal gauge. The latter is attained by a time ODE in each allowed compact group: at a geometrically reduced endpoint the ODE stays in its allowed subgroup, and at a relative PQ end its initial identity remains identity because B0=0 there. This is not simultaneous unitary sigma gauge. The independent sigma remains a field.

Use the usual first-order harmonic-wave variables for the metric and its base derivatives; analogous position/velocity/gradient variables for b and all coefficient scalars; spatial gauge potentials, electric and magnetic curvatures; Q and its first covariant derivatives on the full interval; sigma coordinates, velocities and base derivatives; and the augmented bulk and endpoint fermion coordinates. Their defining constraints are imposed initially.

The hyperbolic evolution equations in these variables have the schematic form

\[
 \partial_t U
    =\sum_a A_a(U,\mathcal T U,\mathcal I U)\,\partial_a U
       +\mathcal F(U,\mathcal T U,\mathcal T\partial U,\mathcal I U).
 \tag{1}
\]

Here a runs over base spatial directions and, for edge variables, r. The maps T evaluate the actual endpoint jets, and I denotes fixed interval integrals and Wilson transport. The notation in (1) is schematic about distribution among bulk and boundary components; every term has **at most one differentiated first-order-state factor**, with analytic coefficients and bounded integral/trace maps. No boundary delta density is introduced into a bulk equation.

The derivative count can be checked by sector:

- Harmonic Einstein and scalar waves become first order in their derivative variables. Bosonic stresses are algebraic in gauge curvature, Q derivatives and sigma derivatives. Their internal integrals and source endpoint values are retained.
- Yang–Mills evolution and Bianchi differentiate curvature once. Temporal evolution of the spatial potential is algebraic in the electric field. The mixed PQ-colour currents are algebraic products of curvatures.
- The messenger first-order system differentiates its first-derivative state once. Its actual boundary source will be enforced in section 4.
- The sigma wave equation differentiates its first-derivative variables once and uses gauge potential/curvature traces. Its finite-dimensional target connection is analytic.
- Wilson transport is an analytic integral operator. It introduces no extra spatial derivative.
- Bulk and endpoint Dirac equations solve for their respective time derivatives because their time kinetic matrices have invertible ordinary bodies. Fermionic stress and scalar currents contain at most one fermion derivative; substituting these Dirac time derivatives leaves at most one spatial derivative, possibly an endpoint trace. There is no need to adjoin commuting-spinor jets in this analytic construction.

Field-dependent fermion kinetic connections may mix time derivatives with even variables. In finite Grassmann components their additional time-kinetic operator is nilpotent above the invertible bosonic/body Dirac blocks. On the ambient bulk-plus-endpoint analytic space this is a bounded derivative-free operator, which may include trace and interval-integral maps as well as pointwise matrices. Its inverse is a **finite algebraic series**. It therefore preserves the same analytic width and first-order derivative count. This observation does not construct an inverse in an infinite completed Grassmann algebra.

Before imposing boundary identities, treat the endpoint fermion coordinate as an independent coordinate of the ambient augmented equation space. Its natural endpoint evolution equation is imposed in (1). The equality to the true source trace will follow from the compatibility tower; it is not assumed to hold for arbitrary iterates in the ambient construction.

## 3. The analytic scale and the convergence estimate

For 0<s<s0 choose nested complex base tubes of width s and interval tubes of width s containing [0,1]. Let E_s be the product of supremum-norm spaces of bounded holomorphic component fields on these tubes, including the base-only and endpoint components. Complexify independent real component coordinates. An adjoint in a real action is extended algebraically in these coordinates; it is not pointwise complex conjugation of a holomorphic argument. Fixed analytic transition maps can be handled by a finite chart norm; restricting to the explicit global torus carrier avoids that bookkeeping. Use a sum norm on the finitely many Grassmann coefficients. Algebra multiplication then has a finite norm bound depending on the number of generators.

The elementary bounds are

\[
 \|UV\|_s\le C_N\|U\|_s\|V\|_s,\qquad
 \|\partial_aU\|_{s'}\le\frac{C}{s-s'}\|U\|_s,
 \qquad
 \|\mathcal T U\|_s\le C\|U\|_s .
 \tag{2}
\]

The endpoint lies **inside** every interval tube, so evaluation is bounded at the same analytic width. Interval integration over the fixed real segment is bounded. For complexified connection values, Wilson transport satisfies the ordinary integral-equation bound exp(C||A_r||_s); unitarity at complex arguments is not assumed. Its differential is the ordered integral with one insertion and has a locally bounded norm. These estimates extend to the finitely many variations needed here.

Restrict to a ball around the given analytic datum on which the required determinant, kinetic and coordinate denominators have no complex zeros. Such a ball exists after shrinking the initial tube and radius because the real compact datum has uniform positive/invertible bodies. Analytic scalar/matrix functions, inverse metrics, kinetic inverses and target connections are bounded and Lipschitz on that smaller ball. With (2), the full right side obeys

\[
 \|\mathscr F(U)-\mathscr F(V)\|_{s'}
      \le \frac{C_R}{s-s'}\|U-V\|_s .
 \tag{3}
\]

The base point term satisfies the corresponding analytic-width bound. To handle nonzero initial data subtract their fixed holomorphic extension in a slightly wider tube. All constants refer to the actual finite graph and analytic patch.

Apply the complex-time abstract Cauchy–Kowalevski theorem in this scale. A precise external input is Nishida, *Nonlinear hyperbolic equations and related topics in fluid dynamics*, Chapter III, theorem 2.1 and its complex-time remark 2.2, [original Orsay text](https://bibliotheque.imo.universite-paris-saclay.fr/media/filer_public/bb/b2/bbb2303a-1e17-4807-a319-290a5b030b2f/n_nishida-102.pdf), printed pp. 64–70. Its single-width-loss hypothesis is (3), and its holomorphy hypothesis follows from the analytic maps above. It yields a convergent solution on |t|<a(s0-s) for each smaller width s.

The theorem is applied to the ambient equation system on extended intervals. It does not assume a boundary-value semigroup or the missing smooth gauge/sigma tangent solver. Reality and the physical conjugate/Real relations follow by applying their involution to the equations and using analytic uniqueness.

## 4. Why the actual boundaries hold

Let B(U)=0 collect all essential geometric tangential restrictions, the conormal/current relations, sourced Q conditions, and the fermion source-trace equalities. The natural sigma and endpoint fermion **evolution** equations are already in (1). For any boundary identity containing a time derivative, use (1) to express it in state/spatial jets.

Define its formal time derivatives recursively from (1). The required initial hierarchy is

\[
 \left.\frac{d^j}{dt^j}B(U(t))\right|_{t=0}=0
          \qquad(j=0,1,2,\ldots).
 \tag{4}
\]

These are conditions on the initial analytic data and the supplied action. They are not added freely after computing the solution.

For the analytic solution obtained above, endpoint evaluation and spatial differentiation are continuous on slightly smaller analytic tubes. Thus B(U(t)) is analytic in t with values in a smaller boundary analytic space. Its Taylor coefficients are exactly the recursively computed expressions in (4). They all vanish. The identity theorem gives B(U(t))=0 on a sufficiently small common time interval.

The initial defining constraints propagate under their first-order evolution identities. Gauge Gauss and boundary charges propagate by the **full** action Ward identity, including sigma torques, relative sources and the mixed momentum improvement. Harmonic metric constraints propagate by the full diffeomorphism identity once all field and boundary equations hold. On a nonstationary body, fermion stress is not separately conserved: the simultaneous scalar/gauge/sigma forces must be included. The local Lorentz identity supplies the corresponding tetrad redundancy if that presentation is used. Equivalently, the analytic subsidiary systems have zero initial jets and therefore vanish by uniqueness.

This completes the analytic theorem. Extending the fields a little beyond an endpoint is an analytic proof device; the physical domain and its boundary equations remain the original graph.

## 5. Limitations that cannot be suppressed

The infinite corner hierarchy is a strong admissibility requirement. A finite number of compatible analytic jets does not imply (4). A formal infinite jet list with no common analyticity radius does not satisfy the initial-data hypothesis. Nor does a theorem on an invariant solution family characterize the full compatibility set.

For merely smooth functions all time derivatives can vanish at t=0 without the function vanishing for t>0. The example exp(-1/t²), extended by zero at t<=0, shows why section 4 cannot be reused in the smooth category. Likewise ordinary analytic norms cannot justify a uniform lifespan for a sequence approximating arbitrary smooth data whose analyticity radii tend to zero.

This proof establishes genuine local evolution and uniqueness in the analytic class for admitted data, including a finite Grassmann algebra. It does not prove smooth Hadamard wellposedness, the required uniform forced tangent estimate in Sobolev spaces, a causal response algebra for compactly supported smooth observables, or the quantum theory. The outstanding smooth proof still needs the gauge/sigma comparison and source-dependent boundary construction.
