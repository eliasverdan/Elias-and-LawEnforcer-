# Foundation step 4: spatial propagation, coupled evolution and constraint repairs

7 September 2026. Continuation of [the selected action](FOUNDATION_ACTION_2026-09-07.md), under [the registered scope](FOUNDATION_EVOLUTION_2026-09-07_REGISTRATION.md). The leading action, physical field content, dimensional convention and supplied matching data are retained. This pass does not open a numbered gate or derive an observed parameter.

**Result.** The prescribed-background fermion theorem is extended to smooth spatial dependence using an actual augmented graph estimate and resolvent construction. A separate, nontrivial invariant sector has a coupled nonlinear local evolution theorem: the metric, radius, all 312 coefficient fields and the entire real sourced PQ messenger evolve together. The full gauge/fermion nonlinear theorem remains open. We also derive the finite trace-constrained fermionic kinetic inverse, repair the mixed topological canonical momenta and isolate two genuine obstacles to simpler closure arguments.

Supporting derivations:

- [Fermion domains and prescribed spatial evolution](FOUNDATION_EVOLUTION_FERMION_2026-09-07.md).
- [Coupled gravity and the sourced continuum sector](FOUNDATION_EVOLUTION_GRAVITY_2026-09-07.md).
- [Gauge/sigma/PQ energy, constraints and stationary forced operators](FOUNDATION_EVOLUTION_BOSON_2026-09-07.md).
- [Trace-constrained symplectic reduction](FOUNDATION_EVOLUTION_SYMPLECTIC_2026-09-07.md).

## 1. Which evolution problem is now specified?

The independent gravitational variables are the base metric g and positive radius b. The two marked intervals remain r in [0,1], with ell_s=sL0b/4 and ell_l=L0b; s,L0 and physical bulk parameters are fixed. Boundary kinetic lengths are the actual positive K=L0 exp H(c). The complete charged and conjugate/Real carriers, geometric endpoint reductions, junction sigma, relative PQ connection and messenger are retained. Wilson transport remains a functional of the connection, not an additional elementary field.

All claims take place on a finite time slab where the metric has a spacelike foliation, lapse and b stay positive, K has a positive lower bound, ranks stay fixed and the needed coefficient derivatives are bounded. The fermion Hamiltonian graph-estimate proof uses an ultrastatic base or the stated ADM extension with |shift|_h<=(1-epsilon)N for fixed epsilon>0. Spacelike slices alone do not ensure this coordinate-time ellipticity; a lightlike shift gives an explicit counterexample to that estimate. This is a sufficient condition for the proof, not a necessary condition for physical hyperbolicity. A collapsing interval, singular kinetic rank, uncontrolled topology change or unbounded field patch is outside these theorems. Higher-curvature terms remain perturbative EFT corrections.

“Prescribed” means that the fields appearing in an operator are given backgrounds. “Coupled” means that the fields named in the theorem satisfy their own equations with their mutual forces. Neither term means that the action was uniquely selected by metric geometry.

## 2. The spatially varying fermion domain is an analytic result

The endpoint equation remains the action-derived equation

\[
 y+B_Fx=iKs^\mu D_\mu x+\frac i2D_\mu(Ks^\mu)x.                 \tag{1}
\]

In fixed source coordinates the first-order domain has mixed bulk H1 regularity, endpoint H1 regularity in base space and v=X gamma psi. The complement y is a trace of the same bulk field. Neither it nor the differentiated trace conditions may be omitted.

The new proof freezes the coefficients at a base point in compatible full-carrier frames. There the normal graph operator and the tangential Clifford symbol have the exact squared-norm estimate used in the product theorem. A partition with bounded overlap and a localized resolvent construction absorb small principal-coefficient variations; a sufficiently large imaginary spectral parameter controls cutoff and connection terms. This gives the actual mixed graph estimate and surjectivity for both signs of the imaginary resolvent, establishing maximal self-adjointness rather than only symmetry.

Moving source projectors require simultaneous transport of bulk fields, both traces, grading, kinetic matrices and the complete neutral carrier. Local frames and controlled collar extensions provide that transport on the stated fixed-rank stratum. A topologically inadmissible global frame is not assumed.

The symmetrized action supplies the time and space metric-connection terms. The resulting stable family has a propagator isometric between its changing physical Hilbert spaces. Base cutoffs preserve the domain and have the common Clifford speed, giving causal support in the base metric. Smoothness requires the full equation-generated corner compatibility hierarchy. It is not obtained by declaring every power domain invariant under a generic bounded perturbation.

This closes the previous prescribed spatial-domain obligation in the stated smooth class. It does **not** yet solve the bosonic backreaction equations with arbitrary fermion data.

## 3. A coupled nonlinear continuum sector can be proved

The gravity companion establishes an exact invariant sector of the same action. Retain arbitrary spatially varying g,b,c and Q=v/sqrt2 real, with the actual nonzero aligned sources. Set odd fields to zero, PQ connection B=0, graph connections flat with w=w_*, and sigma at its compatible covariantly constant reference. The omitted equations vanish: the real messenger has zero PQ current, the mixed colour current vanishes on flat colour curvature, and the Wilson force is zero at its selected minimum.

In Einstein variables g_E=b g_J, the messenger action has the exact base kinetic coefficient L0 and potential

\[
 \mathcal V_Q=\frac{\|v_r\|_2^2}{2L_0b^3}
       +\frac{m^2L_0}{2b}\|v\|_2^2
       -\frac{\sqrt2}{b^2}(J_0v_0+J_Lv_1).
                                                               \tag{2}
\]

The equation and natural condition are

\[
 \Box_{g_E}v+c_r v_{rr}-m^2v/b=0,\quad
 c_r=(L_0^2b^3)^{-1},\quad
 \epsilon v_r=\sqrt2L_0bJ_v.
                                                               \tag{3}
\]

The force on b is the partial derivative of (2) at fixed v. Substituting the static profile energy would change this coupled problem.

Choose a fixed polynomial A with A'(0)=-sqrt2 L0 J0 and A'(1)=sqrt2 L0 JL, and define z_r=v_r-bA'. Its endpoint value is zero. For u=n dot dv the normal first-order pair has principal matrix

\[
 \begin{pmatrix}0&c_r\\1&0\end{pmatrix},
 \qquad
 \text{symmetrizer }L_0\begin{pmatrix}1&0\\0&c_r\end{pmatrix}.
                                                               \tag{4}
\]

Thus the normal energy flux is proportional to u z_r and vanishes at both ends. The replacement v_r=z_r+bA' adds only zeroth-order terms in the full first-order state. Source traces are bounded by the interval identity
|v0|+|v1|<=2||v||+2||z_r||+2|b| ||A'||. The same identity holds after base differentiation. Integrals of messenger derivative products are bounded pairings in L2_r, with no dependence on a mode cutoff.

Harmonic-gauge Einstein equations, the positive 313-scalar target equations and this messenger system have a combined high-order energy estimate. Time and base derivatives preserve the homogeneous boundary condition; the two normal equations explicitly recover normal derivatives. Constraint-compatible Picard iterates share the needed initial corner jets. These estimates give unique local smooth evolution and continuous dependence for compatible constraint-satisfying data. The companion states a sufficient, nonoptimal high-Sobolev formulation with first-order index k>=6.

The source contribution to stress must be retained. Its endpoint flux cancels in the Noether identity, so the harmonic constraint satisfies the homogeneous subsidiary wave equation. Initial Einstein constraints and harmonic data therefore propagate. There is no independent gravitational boundary condition at the internal graph ends.

This is a genuinely coupled nonlinear sector with an untruncated messenger. It leaves general gauge, sigma and odd-fermion excitation outside its theorem.

## 4. Canonical corrections: two different mechanisms

**Mixed PQ–colour momentum.** With F=dt wedge e+f and B=B0dt+beta,

\[
 L_{\rm mixed}=\int_{\Sigma\times I}
 \left[B_0 C_3(f)-\frac{\beta\wedge
  (\operatorname{Tr}e\wedge\operatorname{Tr}f
                -3\operatorname{Tr}(e\wedge f))}{4\pi^2}\right].
                                                               \tag{5}
\]

The action-pass electric expression is mechanical momentum. The full colour canonical momentum includes the derivative of the second term in (5) with respect to dot A. In this presentation the PQ momentum has no such shift, but its Gauss constraint includes C3(f); its gauge generator needs that improvement as well. The boson companion gives the variational signs and canonical generator. Keeping mechanical variables instead requires their induced noncanonical brackets.

The velocity Hessian of (5) vanishes. Its bulk Euler currents have only first derivatives of the potentials, because Bianchi identities cancel second derivatives. The correction therefore changes the canonical constraints without adding a highest-order kinetic ghost or changing the leading wave cone.

**Moving trace constraints.** For finite smooth bulk amplitudes u with bulk kinetic matrix M_bulk and actual trace map T, pulling back v=Tu gives

\[
 W=M_{\rm bulk}+T^\dagger KT,\qquad
 \{u,u^\dagger\}_D=-iW^{-1},\quad
 \{v,v^\dagger\}_D=-iTW^{-1}T^\dagger .
                                                               \tag{6}
\]

For example M_bulk=diag(2,3), K=5,T=(1,2) gives the endpoint inverse 11/61, not 1/5. A moving T produces the anti-Hermitian one-form (T†K dT-dT†KT)/2. Normalizing W adds its further matrix connection and the corresponding even-momentum curvature brackets. These terms are derived from the same constrained action.

In the continuum, trace evaluation is unbounded on bare bulk L2. The augmented Hilbert completion has separate coordinates while its strong operator domain imposes trace equality. The symplectic form on the stronger Sobolev space is weak: an H-valued Hamiltonian vector at u in D(H) need not be tangent to D(H); the stationary tangent condition requires u in D(H^2). Formula (6) cannot be extended by manipulating undefined endpoint delta functions.

These are explicit errata/clarifications to the previous canonical formulas, not newly added physical species or gauge fields.

## 5. Some apparent derivative loss can be removed; some cannot

For the coefficient force set E=y+Bx and K_A=partial_A K. Using (1) and its adjoint gives the on-shell-equivalent identity

\[
 \mathcal J_A=\operatorname{Re}[x^\dagger K_AK^{-1}E]
       -x^\dagger B_Ax
       +\frac i4x^\dagger s^\mu
       [(D_\mu K)K^{-1}K_A-K_AK^{-1}(D_\mu K)]x .
                                                               \tag{7}
\]

The gravity note defines the ordered Hermitian half-sum for odd fields. Supported flavour matrices commute with the source Weyl structure. The same identity applies to a sigma matrix variation, with all moving-projector terms retained. Tangential derivatives of the fermion have been removed from this force. The surviving noncommuting term must not be discarded.

The gravitational stress still contains uncontracted fermion derivatives, and the radius stress contains normal ones. Separate causal wave and Dirac operators do not prove a well-posed coupled principal system: two equal-speed equations with an off-diagonal derivative can have a Fourier Jordan block growing like t|xi|. This is a counterexample to that shortcut, not a diagnosis that the actual Einstein–Dirac system is defective.

There is another explicit failed shortcut. In four bulk spatial dimensions, a compactly supported Cartan connection A_epsilon=epsilon^-1 a(x/epsilon) has bounded curvature L2 norm but ||C3(F_epsilon)||_L2 grows as epsilon^-2 when da wedge da is nonzero. It respects endpoint restrictions by interior support. Thus physical energy alone does not give the locally Lipschitz nonlinear PQ source needed by an elementary energy-space iteration. Higher regularity is necessary for that argument; a joint gauge/sigma boundary estimate is still required because treating electric traces as independent forcing loses regularity.

## 6. The stationary linear problem and Grassmann interpretation

The boson companion supplies a forced stationary-body construction with the actual gauge/Goldstone/ghost paired operators, sourced PQ Robin block and coupled radius/amplitude form. If beta=delta b, q=delta v and v_b' is the derivative of the static sourced profile, the latter form is
a(q-beta v_b',q-beta v_b')+U_on''(1) beta^2, with a the positive massive interval form and U_on''(1)=3M^2m_r^2/2. This is a closed positive form on R plus H1(I) in the retained kinetic metric. Smooth inhomogeneous endpoint data have explicit collar lifts; no incompatible homogeneous condition is imposed on q independently of beta. Physical forcing must satisfy the full weak Ward identity.

For a fixed finite Grassmann algebra the complete equations expand triangularly about a bosonic body. Each new degree solves the same body-linearized even or odd operator with known lower-degree forcing. This is a valid conditional construction when those forced boundary problems and their compatibility conditions are established. It is not a theorem for arbitrary odd initial data.

In particular compact slices impose integrated Gauss charges, and stationary gravitational backgrounds can have a constraint cokernel. Lower-degree matter forcing must satisfy the corresponding range conditions. Ward identities preserve satisfied constraints; they do not arrange their initial solvability. Nilpotent classical stress is also not an ordinary quantum expectation-value source.

## 7. Exact remaining central task

The remaining unrestricted classical obligation is now narrower: construct a common prolonged or tame hyperbolic system for the dynamical metric, gauge/sigma and complete fermions, with their action-derived differentiated boundary equations and actual canonical constraints. It must control the gravitational derivative stress and the gauge/sigma trace exchange at the same regularity, and solve or explicitly restrict the initial constraint data. A complete strong continuum graded symplectic reduction belongs to that construction.

The new prescribed-background theorem, the coupled sourced bosonic theorem and the stationary forced blocks are ingredients in that proof, not substitutes for it. No general full-system theorem, global existence, total PQ quality, quantum phase, regulator, physical pole or ultraviolet completion is claimed. The metric-selection and unrestricted higher-dimensional-truncation obstructions of the action pass remain.

The [exact checker](FOUNDATION_EVOLUTION_2026-09-07_CHECKS.py) and [result](FOUNDATION_EVOLUTION_2026-09-07_RESULT.json) contain 26 rational/exterior-algebra checks. They verify finite identities, not the PDE existence argument. Independent mathematical reviews and the manuscript build are recorded in the validation manifest. The monolith now incorporates the scope of all four foundation passes, including these remaining obligations.
