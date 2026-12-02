# Occupation-continuum construction and a graph-limit obstruction

8 September 2026. Successor to [the finite-state Lorentzian construction](UV_DEFINITION_NEXT_2026-09-08.md). The selected S2 fields, action, sourced graph domain and all earlier artifacts remain fixed. The tested quantum ordering, initial positive subspace and volume clock are the previously declared candidate choices, not new physical fields.

**Results.** At every fixed finite graph-form cutoff, the occupation cutoff can be removed: the real second-order constraint has a unique finite-energy evolution and an exactly conserved positive Klein--Gordon form on the transported initially positive subspace. This is an infinite-occupation construction of the specified quadratic constrained sector. In contrast, continuing its fixed-coordinate instantaneous oscillator representation through the full graph tower fails a necessary common-Fock test. Already the actual odd messenger modes have a non-Hilbert-Schmidt volume squeeze. Even arbitrary scalar vacuum-energy subtraction leaves a divergent two-particle component of the candidate constraint on its reference vacuum. These are precise obstructions to the stated common representation and vacuum-core continuation, not a no-go for another renormalized representation, all transported constraint evolutions or a UV completion of S2.

## 1. Exactly which cutoffs and sector are used

The existing graph form approximation keeps q=z+beta w with the *full* sourced w, while z lies in a finite Neumann cosine span. Its positive mass and stiffness matrices produce d finite canonical real fields f_i with positive physical frequencies omega_i. The source row is therefore retained before quantization; a homogeneous-Neumann cutoff on q itself is not substituted. Keep the previously derived homogeneous Einstein-volume constraint with tau=log(V/V*) and c=2M^2/3:

    Psi''(tau)+Theta_d(tau)Psi(tau)=0,
    Theta_d(tau)=c[-Delta_f+V(tau)^2 sum_(i=1)^d omega_i^2 f_i^2],
    V(tau)=V* exp(tau).                                         (1)

This is the quadratic matter Hessian over the family of constant-volume metrics. It is not an invariant nonlinear truncation, a solution of every metric constraint, or a claim that tau is a regular clock at the flat stationary reference. The previously established zero clock bracket remains.

The old additional occupation cutoff replaced L2(R^d,df) by finitely many reference oscillator wavefunctions. This section removes that cutoff while d remains finite. Sections 3--5 then test removal of d in a specific already present infinite subset of the full graph spectrum. The two limits are not interchanged without proof.

## 2. Infinite-occupation positive constraint evolution at fixed graph cutoff

Put H_d=L2(R^d,df) and define the common form domain

    V_d={psi in H1(R^d): (sum_i omega_i^2 f_i^2)^(1/2) psi in L2}.

The symmetric closed form is

    a_tau[psi]=c[||grad psi||^2+V(tau)^2 sum_i omega_i^2||f_i psi||^2]. (2)

On a compact tau interval I, V has finite positive lower and upper bounds. Thus (2) is uniformly bounded/coercive relative to one fixed oscillator form norm, and is smooth in tau. The oscillator gap controls the L2 norm. In particular

    0<=a'_tau[psi]=2c V(tau)^2 sum_i omega_i^2||f_i psi||^2
                         <=2 a_tau[psi].                       (3)

These hypotheses place (1) in the symmetric Lipschitz common-form wave problem. [Dier and Ouhabaz, theorem 5.1](https://arxiv.org/pdf/1311.1902), gives existence and uniqueness for initial data psi_0 in V_d and psi_1 in H_d, in L2(I,V_d) intersect H1(I,H_d) intersect H2(I,V_d'). Its theorem is applied here to the actual form (2); it is not an interacting-gravity existence theorem.

The stronger energy estimate needed for this particular smooth oscillator family follows directly. For smooth solutions or finite Hermite projections, define

    E(tau)=||Psi'(tau)||^2+a_tau[Psi(tau)].

Differentiate using (1); mixed terms cancel and E'=a'_tau[Psi]. Therefore

    exp(-2|tau-sigma|) E(sigma)<=E(tau)
                              <=exp(2|tau-sigma|) E(sigma).     (4)

Finite Hermite spans are dense in V_d; compression is performed on p_i^2 and f_i^2, rather than squaring compressed p_i or f_i. The bounds (4), compactness of the oscillator form embedding, and the weak equation give convergent subsequences in the energy/weak formulation. Uniqueness identifies their limit with (1), independent of subsequence. For strong energy convergence, this particular family has the common operator domain D(-Delta_f+|f|^2). Spectral Hermite projections commute with the reference oscillator. Commuting its integer powers through the quadratic coefficients reduces to sums containing the basic quadratic commutator, controlled at the same oscillator-power order. The energy argument therefore gives uniform higher oscillator-energy bounds for Schwartz initial data. Compact embeddings between these higher oscillator spaces yield strong energy convergence for such data. Density and (4) then extend it to continuous energy evolution on V_d times H_d. Thus an occupation matrix is no longer part of the *definition* of (1); numerical occupation projections are approximants to this continuum equation. No quantified occupation-tail rate is inferred from this qualitative argument.

For two such solutions the Klein--Gordon form

    Q(Psi,Phi)=i[<Psi,Phi'>-<Psi',Phi>]                         (5)

is independent of tau. It follows by differentiating and using the symmetry of Theta; the identity extends from smooth data by the energy bound. Let B_0=sqrt(Theta_d(tau_0)) and select initial data

    Psi(tau_0)=psi,       Psi'(tau_0)=-i B_0 psi, psi in V_d.

Then

    Q(Psi,Psi)=2<psi,B_0 psi>=2||Theta_d(tau_0)^(1/4)psi||^2>0. (6)

This constructs an infinite-dimensional positive solution subspace solving the unprojected real constraint. For its Hilbert completion, define the fixed scale H_s=D(Theta_0^(s/2)) for s>=0, with norm ||Theta_0^(s/2)psi||, and define H_(-s) as the completion of H_d in ||Theta_0^(-s/2)psi||. The negative spaces are extrapolation spaces, not the literal domains of bounded negative powers (which would just be H_d). Thus H_1=V_d, H_0=H_d, and the energy phase space is E_+=H_1 times H_0.

Write S_+ for the invertible energy propagator. The conserved symplectic pairing identifies E_-=H_0 times H_(-1) with E_+^* through J(q,p)=(-p,q). It defines the compatible bounded extension S_-=J^-1 (S_+^-1)^* J on E_-. On the dense common energy data this agrees with the original evolution by conservation of (5). Interpolating the two compatible maps gives bounded invertible evolution on the charge space E_c=H_(1/2) times H_(-1/2). Formula (5) is continuous there as a dual pairing. The initial graph {(psi,-i sqrt(Theta_0)psi):psi in H_(1/2)} is closed in E_c, and (6) is a positive norm equivalent to its induced E_c norm. Bounded invertible evolution carries it to a closed positive subspace, giving the desired Hilbert completion of solutions. This supplies a positive norm on solutions; it does not prove that projection to Psi(tau) has a bounded inverse in fixed L2 or that a bounded local-in-time metric G(tau) exists there. Such a bounded inverse did follow in finite matrices and must not be carried over by determinant intuition.

The resulting states retain the chosen initial slice/positive subspace. They are not the instantaneous square-root states previously ruled out, and they do not identify an observed or flat constrained vacuum. The numerical checker evolves the actual light frequency with increasing occupation dimension and verifies convergence and (5), separately from this continuum proof.

## 3. An exact infinite subset of the actual sourced spectrum

Use the already registered equal-source reference J0=J1>0. Its w(r) is even about the midpoint. Hence every odd Neumann cosine is orthogonal to w, and the exact mixed scalar forms split off infinitely many real messenger modes

    beta=0,       q(r)=sqrt(2/L) cos(n pi r), n=1,3,5,...,
    omega_n^2=m^2+(n pi/L)^2.                                  (7)

Here r in [0,1] and L=L0; the canonical amplitude multiplies the displayed profile. These modes obey both sourced linearized natural rows because beta=0 gives q_r=0 at the ends. Their norm is L integral|q|^2=1 and their radion overlap is exactly zero. They are genuine modes, not absent states. Keeping them is mandatory in the full scalar quantum theory even though a beta-only pole probe does not see them.

For the first N odd modes,

    sum omega_n >= (pi/L) N^2,
    sum omega_n^2 = N m^2+(pi^2/L^2) N(4N^2-1)/3.              (8)

The second identity is exact. Thus already this subsector suffices to test a proposed reference-Fock limit; no unresolved full asymptotic mass formula is needed. It also remains a counterexample within the existing equal-source selected benchmark, without asserting that every unequal-source choice has exact odd dark modes.

## 4. Common-Fock obstruction and vacuum overlap

Let V0 be an initial volume and use the fixed canonical f_n,p_n coordinates of (1). The reference annihilator and that diagonalizing the instantaneous quadratic form at volume V=r V0 are

    a_n(V)=[sqrt(V omega_n) f_n+i p_n/sqrt(V omega_n)]/sqrt(2),
    a_n(V)=cosh(Delta tau/2) a_n(V0)
                       +sinh(Delta tau/2) a_n(V0)^dagger,
    r=exp(Delta tau).                                          (9)

The squeeze is independent of n, including at arbitrarily high graph mass. The bosonic implementability criterion is that the antilinear Bogoliubov block be Hilbert--Schmidt; see [Derezinski, theorem 24 and the preceding characterization](https://arxiv.org/pdf/math-ph/0511030). Here it has diagonal entries sinh(Delta tau/2), so

    ||beta_N||_HS^2=N sinh^2(Delta tau/2) -> infinity            (10)

for every nonzero finite volume change. Thus there is no unitary operator on the fixed reference Fock space implementing this particular instantaneous canonical identification of the full tower.

There is a direct state check. The normalized one-mode Gaussian vacuum overlap is cosh(Delta tau/2)^(-1/2). Embedding N-mode vacua in reference Fock by appending the reference vacuum in the remaining modes gives

    |<Omega_0,Omega_V,N>|=cosh(Delta tau/2)^(-N/2).              (11)

Moreover the overlap of the N- and 2N-mode squeezed vectors is the same expression. It tends to zero, so their norm difference tends to sqrt(2): the sequence is not Cauchy. Orthogonality to the reference alone would not have proved this; the nested-state comparison does.

Equations (9)--(11) compare *instantaneous* oscillator representations. They are not a computation of the Bogoliubov transformation of the exact second-order WDW solution operator. WDW evolution acts on wavefunctions of matter configurations and is not the usual linear proper-time oscillator evolution; identifying those two dynamics would be an error. The exact transported positive construction of section 2 is therefore not globally rejected by (10). Its graph limit still needs a representation and convergence theorem.

## 5. A stronger operator-core test: scalar vacuum subtraction is insufficient

In the same reference Fock coordinates, one mode contributes exactly

    p_n^2+V^2 omega_n^2 f_n^2
      =(V0 omega_n/2)[(r^2-1)(a_n^2+a_n^dagger2)
                                  +(r^2+1)(2N_n+1)].          (12)

At V=V0, the raw constraint's vacuum eigenvalue is c V0 sum omega_n, which diverges at least as c V0 pi N^2/L. This invalidates retaining a raw finite zero-point value in the graph limit. A chosen scalar subtraction can remove that diagonal divergence at a slice.

More decisively, let E_N(tau) be *any* scalar subtraction and Pi_2 the projection onto the two-particle sector of the reference Fock space. Then

    ||Pi_2 [Theta_N(tau)-E_N(tau)I] Omega_0||^2
      =c^2 V0^2 (r^2-1)^2/2 * sum_(first N odd) omega_n^2
      =c^2 V0^2 (r^2-1)^2/2
          *[N m^2+(pi^2/L^2)N(4N^2-1)/3].                    (13)

This grows as N^3 for r not equal to one. Two-particle states excited in different modes are orthogonal, and a scalar subtraction has no such component. Hence the operators cannot converge strongly on a common core containing the reference vacuum under this fixed-coordinate embedding, even after arbitrary vacuum-energy subtraction. This is a stricter necessary failure than a divergent diagonal expectation. The reference vacuum is also in the finite-energy data used in the finite-occupation construction, so simply repeating that construction at larger graph cutoff does not supply the missing uniform operator/domain limit.

Failure on this core does not exclude every possible strong-resolvent limit on another domain, a weaker solution limit, inequivalent representations, or compensating *quadratic operator* changes in a complete quantum theory. It proves exactly that raw or scalar-only subtraction does not establish the proposed common-vacuum-core limit. Other S2 sectors cannot cancel the orthogonal messenger two-particle component by an added c-number vacuum density. A cancellation from new operator-valued matching interactions would need its own action and constraint calculation.

The finite-dimensional coordinate change q_n=sqrt(V/V0) f_n, p_q,n=sqrt(V0/V) p_n removes the instantaneous width dependence. Its implementation is exactly the nonimplementable squeeze (9) in the limit. Moreover it is time dependent: the canonical one-form changes the volume momentum by a sum of dilation generators. The resulting connection and transformed constraint may not be omitted. At finite N this is a legitimate rewritten prescription; its infinite sum and state representation are additional continuum tasks, not a field redefinition that already repairs (13).

## 6. Completed construction, excluded continuation and next criterion

| Requirement | Result in this note |
|---|---|
| Fixed graph cutoff, occupation cutoff removed | Constructed real-constraint wave evolution and positive transported KG solution norm, with common-form hypotheses and energy estimates |
| Preservation of actual graph source row | Inherited unchanged from the prior full-w form approximation; exact odd tower (7) obeys its linearized row |
| Instantaneous volume vacua in one reference Fock space | Excluded for nonzero volume change by (10)--(11) |
| Raw or scalar-subtracted constraint on a common reference-vacuum core | Excluded away from the initial volume by the exact N^3 two-particle norm (13) |
| General transported WDW graph limit | Still requires a declared representation/domain and uniform evolution/reconstruction estimates |
| Full interacting UV theory, nonlinear constraints and phases | Not supplied by this restricted construction |

The next candidate must specify its Hilbert/algebraic state representation, canonical variables and their connection, and a renormalized operator/domain for which the constraint and physical two-point functions converge. In any proposed *common-Fock* description, its true antilinear transport must satisfy a Hilbert--Schmidt test; if it is diagonal and behaves as n^-p in this one-dimensional graph subsector, p>1/2 is sufficient and p<=1/2 with a nonzero comparable coefficient fails. The instantaneous choice has p=0. With all base spatial modes restored the spectral counting changes, so this graph-only threshold cannot be reused as a full spacetime criterion.

The declared real constraint must still be solved, its initial positive state prescription retained explicitly, and its physical proper-time/source observables reconstructed. Neither a positive solution norm nor removal of one cutoff provides the complete regulator, coupled observed quantum vacuum or UV completion. This pass closes the occupation-continuum step and gives an exact exclusion criterion for the next graph-continuum proposal.

Artifacts: [checker](UV_CONTINUUM_CONSTRUCTION_2026-09-08_CHECKS.py), [result](UV_CONTINUUM_CONSTRUCTION_2026-09-08_RESULT.json). New numerical values are ordinary diagnostics; proofs of (3)--(13) are analytic. Prior artifacts are unchanged.
