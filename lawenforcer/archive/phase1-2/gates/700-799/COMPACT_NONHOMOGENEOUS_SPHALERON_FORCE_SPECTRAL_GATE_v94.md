# Gate 707: compact nonhomogeneous sphaleron force spectrum and continuum-limit boundary (v94)

## 0. Registered question and expected verdict

Gate 706 proved the exact Lorentzian mechanics of the finite homogeneous
quotient and showed that its five stable shape modes give a finite pure-point
response, not an irreversible bath.  The next question is whether the full
nonhomogeneous fluctuation tower on

\[
 \Sigma=S^3_R/T^*
\]

changes that conclusion.

This gate treats the **Gauss-reduced, stable, nonhomogeneous active
\(SU(2)_L\) Yang--Mills tower at one-loop/Gaussian order**.  It does not call
the fermion, scalar, metric, ghost or antifield sectors a physical bath.  It
must:

1. reconstruct the exact transverse quotient spectrum and remove the Gate-706
   system modes without double counting;
2. construct the reaction-force quadratic form from a smooth Gauss projector
   and the exact background-dependent vector operator near the sphaleron;
3. derive its exact mode slopes, KMS kernel, fixed-radius support and spectral
   type, with the ultraviolet observable stated as a tempered/local or
   explicitly smeared object;
4. decide whether the static determinant spectrum fixes the force weights;
5. separate the fixed-\(R\) theorem from every decompactification,
   weak-coupling, kinetic, Markov or rate limit.

The preregistered expected verdict is

> **EXIT N -- FIXED-\(R\) PURE-POINT / CONTINUUM-LIMIT NO-GO CLASSIFICATION.**

This is a positive compact spectral theorem and a negative bath/rate result.
The quadratic force weights and one formal fixed-\(\beta,g_L\) vague
decompactification diagnostic are derived, but no physically admissible
continuum, kinetic or rate limit is selected.

## 1. Frozen dependencies and collision rule

The certificate pins the note and script bytes, and the unique canonical
payload where present, for Gates 604, 690, 693, 694, 696, 699, 701, 705 and
706.  The load-bearing dependencies are:

- Gate 604 for the faithful quotient and \(T^*\) geometry;
- Gate 690 for nonzero longitudinal/ghost cancellation and the physical
  coexact interpretation;
- Gates 693--694 for the on-shell sphaleron, exact quotient spectra and
  projected multiplicities;
- Gate 696 and Gate 699 for the gauge-parameter and BV/QME firewalls;
- Gate 701 for the homogeneous/nonhomogeneous split and action-weighted
  metric;
- Gate 705 for the unclosed continuum residual normalization;
- Gate 706 for \(h=2(c-1/2)\), the one-plus-five system block and the
  irreversible-rate boundary.

Exactly one Gate-707 note and one `707_*.py` executable may exist.  The
executable must not import or execute an upstream script.

## 2. Exact \(T^*\) projector

Let \(m_0(k)\) be the multiplicity of the trivial binary-tetrahedral
character in \(\operatorname{Sym}^k(\mathbb C^2)\), with \(m_0(k)=0\) for
\(k<0\).  The character projector is

\[
 m_0(k)={1\over24}\sum_{g\in T^*}\chi_k(g).
\]

The exact trace census of \(T^*\) gives

\[
 m_0(k)=0\quad(k\text{ odd}),
\]

and, for \(k=12a+r\) with
\(r\in\{0,2,4,6,8,10\}\),

\[
 \boxed{m_0(k)=a+(1,0,0,1,1,0)_r.}
\]

Equivalently, for \(k=2\ell\),

\[
 m_0(2\ell)={4\ell+2+6(-1)^\ell+16u_\ell\over24},
 \qquad u_\ell=(1,0,-1)_{\ell\bmod3}.
\]

The certificate constructs the 24 exact unit quaternions, derives their trace
census and proves the recurrence \(m_0(k+12)=m_0(k)+1\), rather than trusting
a finite table.

## 3. Exact physical transverse tower

For \(n\ge1\), \(\sigma=-2,-1,0,1,2\), put

\[
 \nu(n,\sigma)=
 \begin{cases}
 \delta_{\sigma0},&n=1,\\
 2\delta_{\sigma0}+\delta_{|\sigma|1},&n=2,\\
 3-|\sigma|,&n\ge3.
 \end{cases}
\]

Gate 694 gives

\[
 \Lambda_{n\sigma}:=R^2\omega_{n\sigma}^2
 =n^2+\sigma^2-3,
\]

\[
 d^v_{n\sigma}=\nu(n,\sigma)(n+\sigma)m_0(n-\sigma-1).
\]

The scalar/Gauss block exists for \(n\ge2\), \(|\sigma|\le1\), with

\[
 d^s_{n\sigma}=(n+\sigma)m_0(n-\sigma-1).
\]

Thus the physical transverse multiplicity is

\[
 \boxed{d^T_{n\sigma}=d^v_{n\sigma}-d^s_{n\sigma}}
\]

on shared labels and \(d^T=d^v\) for \(|\sigma|=2\).  Terms with invalid
labels or zero multiplicity are absent.

Three low blocks are mandatory regressions:

\[
 (1,0):\ (-2,1),\qquad
 (2,1):\ d^v=d^s=3,\qquad
 (3,2):\ (10,5).
\]

The first is Gate 706's reaction coordinate, the second is a longitudinal
block and the third is Gate 706's five-dimensional shape block.  The
**nonhomogeneous reservoir excludes both \((1,0)\) and \((3,2)\)**.  Its first
nonzero block is

\[
 (n,\sigma)=(5,-2),\qquad \Lambda=26,\qquad d^T=3.
\]

All retained eigenvalues are positive and

\[
 \omega_{n\sigma}=R^{-1}\sqrt{\Lambda_{n\sigma}}.
\]

The exact even/odd leading multiplicities are \(n^2/6\) and \(n^2/3\),
respectively.  Hence

\[
 N_T(\Omega)={R^3\Omega^3\over12}+O(R^2\Omega^2),
\]

which agrees with six local physical components on
\(\operatorname{Vol}(\Sigma)=\pi^2R^3/12\).

## 4. Smooth Gauss projector and exact reaction force

Along the homogeneous background family \(A(h)\), \(h=2(c-1/2)\), let
\(d_h=d_{A(h)}\) and

\[
 L_h=d_h^*d_h.
\]

At \(h=0\), the nonhomogeneous scalar block has the exact positive gap
\(2/R^2\).  Therefore, on a sufficiently small fixed neighbourhood of the
sphaleron, the inverse on the scalar complement exists and

\[
 P_h=1-d_hL_h^{-1}d_h^*
\]

is a smooth family of physical projectors.  A Kato parallel transport
identifies \(\operatorname{Ran}P_h\) with \(\operatorname{Ran}P_0\).

The background variation \(d'_0\) is order zero, \(L'_0\) is order one,
\((L^{-1})'_0=-L_0^{-1}L'_0L_0^{-1}\) is order minus three, and hence
\(P'_0\) is order minus one.  The variation of the Yang--Mills Hessian is
order at most one.  Consequently the transported physical variation is a
quadratic pseudodifferential block of order at most one and has polynomial
matrix-element growth.

On the cover, put \(\alpha=1+h\) and let \(L,S,T\) be the orbital, spatial
spin-one and adjoint-isospin generators in the Gate-694 convention.  The
background-dependent vector operator is

\[
 P_v(\alpha)=(2L+S+\alpha T)^2+2
 +2\alpha(2-\alpha)S\mathbin\cdot T.
\]

Its exact derivative is

\[
 K_v=\partial_hP_v(1)=4L\mathbin\cdot T
 +2S\mathbin\cdot T+4.
\]

After Gauss reduction,

\[
 K_T=P_0K_vP_0
\]

commutes with \(L^2\) and the coupled \(J^2\).  Therefore it preserves each
physical frequency block.  Write the transported quadratic Hamiltonian as
\(H_\perp(h)\).  The force is defined, not guessed from determinant
exponents, by

\[
 \boxed{F=-\partial_hH_\perp(h)|_{h=0}.}
\]

There is no dropped projector or kinetic term.  Differentiating \(P_h^2=P_h\)
gives \(P_0P'_0P_0=0\).  Kato transport is unitary for the fixed \(L^2\)
kinetic form, so its anti-Hermitian connection is only a canonical basis
term.  At \(h=0\), the on-shell Ward identity implies the block invariance
\([H_0,P_0]=0\).  If \(\mathcal A_K\) is the off-diagonal Kato generator,
then \(P_0[H_0,\mathcal A_K]P_0=0\).  Consequently the symmetric first
variation on the physical space is exactly

\[
 \partial_hK_\perp(0)=P_0K_vP_0.
\]

No derivative of an on-shell Ward identity along the generally off-shell
family is asserted.  Any off-shell equation-of-motion contribution belongs
to the full \(H'_0\) (here \(K_v\)) and remains inside the displayed
compression; it is not discarded as a vertical term.

The characteristic polynomials obtained from
\(D=(2L+T)\mathbin\cdot a\) and
\(P_0=1-D^\dagger(DD^\dagger)^{-1}D\) are

\[
 \boxed{
 \begin{aligned}
 \chi_{\sigma=\pm2}(x)&=x-\sigma n,\\
 \chi_{\sigma=\pm1}(x)&=(n^2-2)x-2\sigma n,\\
 \chi_{\sigma=0}(x)&=(n^2-3)x^2
 -4(n^2-1)(n^2-4).
 \end{aligned}}
\]

The \(\sigma=\pm2,\pm1\) root has multiplicity
\((n+\sigma)m_0(n-\sigma-1)\); each \(\sigma=0\) root has multiplicity
\(nm_0(n-1)\).  The dimensionless slopes
\(\kappa=R^2\partial_h\omega^2|_0\) on the transverse branches are

\[
 \boxed{
 \begin{aligned}
 \kappa_{n,\pm2}&=\pm2n,\\
 \kappa_{n,\pm1}&={\pm2n\over n^2-2},\\
 \kappa_{n,0,\pm}&=\pm2
 \sqrt{{(n^2-1)(n^2-4)\over n^2-3}}.
 \end{aligned}}
\]

For \(\sigma=0\), the multiplicity \(d^T\) splits equally between the two
slopes.  The exceptional system blocks give \(\kappa_{1,0}=0\) for the
reaction coordinate and \(\kappa_{3,2}=6\) for each of the five shapes.  The
first new bath block has

\[
 (n,\sigma)=(5,-2),\qquad
 \Lambda=26,\qquad d=3,\qquad\kappa=-10.
\]

For a canonically normalized real oscillator in a branch,

\[
 H={1\over2}\left[p^2+{\Lambda+\kappa h\over R^2}q^2\right],
 \qquad F_h=-{\kappa\over2R^2}q^2.
\]

Thus the force is diagonal inside every equal-frequency physical block.  Put

\[
 \mathcal A_{n\sigma b}
 ={\kappa_{n\sigma b}^2\over4R^2\Lambda_{n\sigma}}.
\]

The shape regression gives \(d\mathcal A=9/(2R^2)\), exactly Gate 706.  The
first new nonhomogeneous block gives
\(d\mathcal A=75/(26R^2)\).

For each branch \(i\), let \(N_i=N_\beta(\omega_i)\) and

\[
 c_i=-{\kappa_i\over4R\sqrt{\Lambda_i}}.
\]

The exact centered force is

\[
 \boxed{\delta F=\sum_i c_i\left[
 a_i^2+a_i^{\dagger2}+2(a_i^\dagger a_i-N_i)\right].}
\]

The response amplitude is
\(\mathcal A_i=4c_i^2=\kappa_i^2/(4R^2\Lambda_i)\).
The displayed \(\kappa\) values determine the entries blockwise.  The static
eigenvalues and determinant multiplicities
alone would not determine them: the extra input is the differentiated
Yang--Mills operator and smooth Gauss reduction.

## 5. KMS force spectral measure

Let

\[
 H_0=d\Gamma(\Omega)=\sum_a\omega_a a_a^\dagger a_a.
\]

This is the normal-ordered stable nonhomogeneous Hamiltonian; the infinite
vacuum constant is not inserted into the Gibbs trace.  The positive gap,
Weyl law and
\(\beta>0\) imply

\[
 \sum_a e^{-\beta\omega_a}<\infty,
 \qquad
 Z_\beta=\operatorname{Tr}e^{-\beta H_0}<\infty.
\]

For an individual branch, put

\[
 N_\beta(\omega)=(e^{\beta\omega}-1)^{-1}.
\]

Its exact connected kernels, including multiplicity \(d\), are

\[
 \langle[F(t),F(0)]\rangle_\beta
 =-i\,d\mathcal A(2N_\beta+1)\sin(2\omega t),
\]

\[
 {1\over2}\langle\{\delta F(t),\delta F(0)\}\rangle_\beta
 ={d\mathcal A\over2}\left(
 [(N_\beta+1)^2+N_\beta^2]\cos(2\omega t)
 +2N_\beta(N_\beta+1)\right).
\]

With \(\rho_F(\nu)=\int_{\mathbb R}e^{i\nu t}
\langle[F(t),F(0)]\rangle dt\),

\[
 \rho_F=\pi d\mathcal A\coth(\beta\omega/2)
 [\delta(\nu-2\omega)-\delta(\nu+2\omega)].
\]

The full unsmeared force has ultraviolet-divergent total variance.  A genuine
Hilbert-space observable must satisfy the explicit hypothesis

\[
 \tag{\mathrm{FV}_\beta}
 \operatorname{Tr}(\rho_\beta\,\delta F^2)<\infty,
 \qquad \rho_\beta=Z_\beta^{-1}e^{-\beta H_0},
\]

or be replaced by a declared Hadamard/Schwartz-smeared renormalized force for
which this inequality holds.  Hadamard/Wick subtraction alone does not imply
\((\mathrm{FV})_\beta\) without an explicit smearing or bound.  The exact
unsmeared kernel is retained only as a locally finite tempered spectral
distribution.

Under \((\mathrm{FV})_\beta\), the exact Lehmann measures are

\[
 \rho_F(d\nu)=2\pi Z_\beta^{-1}\sum_{m,n}
 (e^{-\beta E_m}-e^{-\beta E_n})|F_{mn}|^2
 \delta_{\nu-(E_n-E_m)}(d\nu),
\]

and

\[
 S_F^{\rm sym}(d\nu)=\pi Z_\beta^{-1}\sum_{m,n}
 (e^{-\beta E_m}+e^{-\beta E_n})|\delta F_{mn}|^2
 \delta_{\nu-(E_n-E_m)}(d\nu).
\]

Because \(K_T\) preserves each equal-frequency block, the exact selection rule
is stronger than the generic quadratic rule:

\[
 \operatorname{supp}\rho_F\subseteq\{\pm2\omega_{n\sigma}\},
 \qquad
 \operatorname{supp}S_F^{\rm sym}
 \subseteq\{0,\pm2\omega_{n\sigma}\}.
\]

The retarded commutator has no dissipative zero atom.  Diagonal occupation
fluctuations can give a zero atom in the symmetrized measure at finite
temperature.  KMS detailed balance and the fluctuation--dissipation identity
hold; neither supplies an irreversible Markov limit.

## 6. Ultraviolet and convergence scope

The exact slopes give \(d\mathcal A=O(n^2/R^2)\) after summing degeneracies at fixed
\(n\).  Hence the sideband measure is locally finite and tempered: a compact
frequency interval contains finitely many sidebands, and every Schwartz test
gives an absolutely convergent sum.  The thermal zero-line weight

\[
 2\pi\sum d\mathcal A\,N_\beta(\omega)[N_\beta(\omega)+1]
\]

converges exponentially.

No claim is made that the unsmeared measure has finite total mass.  Local
composite counterterms may change contact terms, but cannot turn a countable
fixed-radius support into an absolutely continuous component.

## 7. Fixed-radius pure-point and no-Ohmic theorem

At every finite \(R\), the one-particle spectrum is countable and the Fock
Hamiltonian has compact resolvent and pure-point spectrum.  Hence every finite
or locally finite force spectral measure above is supported on a countable
set.  Its Lebesgue decomposition has

\[
 (\rho_F)_{\rm ac}=0,
 \qquad (S_F^{\rm sym})_{\rm ac}=0.
\]

In particular, the absolutely-continuous Ohmic coefficient vanishes.  A
symmetrized zero atom is noise, not Ohmic dissipation.  Countable atoms may be
dense or accumulate near zero; density of the support is not absolute
continuity.

For any nonzero finite compact-window or Schwartz-smeared pure-point measure,
Wiener's identity gives

\[
 \lim_{T\to\infty}{1\over T}\int_0^T|\widehat\mu(t)|^2dt
 =\sum_\nu|\mu(\{\nu\})|^2>0.
\]

This nondecay statement is restricted to the Gaussian tower and the declared
finite measure.  It is not a theorem about the interacting nonlinear field
theory.

## 8. Continuum and kinetic-limit firewall

A sequence of pure-point measures can converge weakly to an absolutely
continuous measure.  The exact negative control is

\[
 \mu_N={1\over N}\sum_{k=1}^N{k\over N}\,\delta_{k/N}
 \ \Longrightarrow\ x\,1_{[0,1]}(x)\,dx.
\]

Thus the finite-\(R\) theorem cannot be extrapolated through \(R\to\infty\).

The exact Gate-707 weights nevertheless permit one useful **formal** weak
limit.  At large odd \(n\), the \(\sigma=\pm2\) branches and the two
\(\sigma=0\) branches each have

\[
 d\sim {n^2\over12},\qquad {\kappa^2\over\Lambda}\longrightarrow4.
\]

Their aggregate positive atom is

\[
 W_{n,R}\sim {\pi n^2\over3R^2}
 \coth\left({\beta n\over2R}\right),
 \qquad \Delta\nu={4\over R}.
\]

With \(M_h=\pi^2R/(4g_L^2)\), fixed \(\beta,g_L\), and fixed physical
frequency before \(\nu\downarrow0\), the Riemann sum gives

\[
 \boxed{
 {1\over M_h}\rho^+_{F,R}(d\nu)
 \Longrightarrow
 {g_L^2\nu^2\over12\pi}
 \coth\left({\beta\nu\over4}\right)d\nu.}
\]

The convergence is vague against every
\(\varphi\in C_c((0,\infty))\).  The formal coefficient uses the ordered limit
\(\lim_{\nu\downarrow0}\lim_{R\to\infty}\); reversing the order leaves a
fixed-\(R\) atomic measure and no AC coefficient.

If \(J=\rho/2\), its formal low-frequency coefficient is

\[
 \gamma_{\rm formal}={g_L^2\over6\pi\beta}.
\]

The same limit retains the conserved thermal number-fluctuation line in the
**symmetrized** measure:

\[
 {C_{\rm DC}\over M_h}\longrightarrow
 {2g_L^2\over9\beta^3},
\]

whose Fourier weight is \(2\pi C_{\rm DC}\delta(\nu)\).  Thus even this formal
AC limit is accompanied by a nonmixing elastic atom.

This formal limit is **not an admissible sphaleron-rate limit**.  Indeed

\[
 \beta B={\pi^2\over8}{\beta/R\over g_L^2}.
\]

Fixed \(\beta,g_L\) and \(R\to\infty\) destroys the high-barrier regime.
Taking \(\beta=bR\) preserves a barrier parameter but gives the zero-
temperature, super-Ohmic fixed-frequency limit, while the reaction-scale
variable \(R\nu\) remains discrete.  Taking \(g_L^2=o(1/R)\) restores the
fixed-\(\beta\) barrier but forces \(\gamma_{\rm formal}\to0\).  Equivalently,
with \(x=\beta/R\),

\[
 \gamma R={g_L^2\over6\pi x},\qquad
 {\gamma\over\Omega_b}={g_L^2\over6\pi\sqrt2\,x},
 \qquad \Delta\nu\sim{4\over R}.
\]

The finite-size line-resolution condition \(\gamma\gg4/R\) needed before a
Markov approximation conflicts with the Gate-694 metastability condition
\(x/g_L^2\gg1\).

A physical limit must still separately fix:

1. the scaling of \(\beta/R\) or physical temperature;
2. volume and reaction-coordinate normalization, including
   \(M_h\sim R/g_L^2\);
3. the renormalized force weights and smearing/subtraction scheme;
4. the order of \(R\to\infty\), weak-coupling and long-time limits;
5. any interacting linewidth or collision operator;
6. the metastable state, recrossing observable and dissipative determinant.

No such witness is committed.  The path
`canon/sphaleron_tower_continuum_witness.json` must be absent.  Its later
appearance invalidates the frozen Gate-707 terminal record and requires a new
adjudication; JSON assertions cannot auto-upgrade this gate.

## 9. Determinant-weight no-go

For one oscillator, the two smooth families

\[
 K_a(h)=\omega^2+ah,
 \qquad K_b(h)=\omega^2+bh,
 \qquad a\ne b,
\]

have the same static determinant spectrum at \(h=0\) but force weights in the
ratio \(a^2:b^2\).  Therefore Gate 694's exact determinant and multiplicity
table fixes the possible frequencies and degeneracies, not the reaction-force
matrix elements, friction or rate.  Gate 707 obtains the weights only by
differentiating the full Yang--Mills operator.

## 10. Registered exits

- **EXIT A -- derived continuum response:** exact compact force blocks plus a
  programme-selected normalized continuum/kinetic limit, nonzero continuous
  response, FDT state, metastable preparation, recrossing plateau and
  recomputed dissipative determinant.
- **EXIT C -- declared continuum family:** the same objects after an explicit
  external scaling/state declaration; it is a family, not a prediction.
- **EXIT N -- fixed-\(R\) pure-point / continuum-limit no-go:** the exact
  transverse tower, reaction-force slopes and locally finite tempered KMS
  kernel hold, its fixed-radius AC/Ohmic component is zero, and every physical
  continuum/rate input remains open.  This is the expected exit.
- **EXIT O -- force-construction obstruction:** the Gauss-reduced quadratic
  force or a finite renormalized spectral measure cannot be constructed on the
  stated domain.
- **EXIT X -- integrity/scope failure:** any arithmetic, source, hash, payload
  or hard-firewall failure.

## 11. Hard kills

- **K1:** use a determinant exponent as a force weight.
- **K2:** count ghosts or longitudinal modes as a positive physical bath.
- **K3:** retain the \((1,0)\) reaction or \((3,2)\) shape system block in the
  nonhomogeneous reservoir.
- **K4:** infer \(\partial_hH\) from the static eigenvalues alone rather than
  the differentiated Yang--Mills operator.
- **K5:** omit the derivative of the Gauss projector or kinetic form.
- **K6:** replace the exact \(\kappa\) branches by generic sum/difference
  support or turn a finite cutoff census into an all-mode theorem.
- **K7:** apply Wiener to an unrenormalized infinite-variance composite.
- **K8:** call the symmetrized zero atom friction.
- **K9:** call a dense countable support absolutely continuous.
- **K10:** carry the finite-\(R\) spectral type through a limit without proof.
- **K11:** take \(R\to\infty\) without temperature, volume, force, time and
  coupling scalings.
- **K12:** call KMS/FDT alone an irreversible bath.
- **K13:** multiply Gate 694's undamped determinant by a damping exponent.
- **K14:** promote the Gaussian theorem to the nonlinear interacting tower.
- **K15:** call this active-gauge result a matter, gravity, vacuum-selection or
  physical-rate theorem.
- **K16:** auto-upgrade from a witness JSON or hard-code a desired exit/hash.

## 12. Executable certificate obligations

The certificate must contain non-tautological controls for:

1. prefix/collision and dependency pins;
2. the exact quaternionic \(T^*\) projector and closed \(m_0\) formula;
3. the vector, scalar and transverse multiplicities;
4. the \((1,0)\), \((2,1)\), \((3,2)\) and \((5,-2)\) regressions;
5. positivity of the retained tower and the exact Weyl coefficient;
6. the scalar gap and smooth-projector resolvent identity;
7. pseudodifferential order arithmetic for \(P'_0\) and the force;
8. exact characteristic-polynomial derivation of every \(\kappa\) branch;
9. the Gate-706 shape and first nonhomogeneous force-weight regressions;
10. a same-spectrum/different-force negative control;
11. Fock partition-function convergence from an analytic majorant;
12. exact finite-cutoff Lehmann support, detailed balance and FDT;
13. the finite-variance hypothesis and a failing unsmeared negative control;
14. compact-window local finiteness and cutoff-tail bounds;
15. countable support and zero absolutely-continuous component;
16. zero-noise versus zero-dissipation separation;
17. an exact finite Fourier/Wiener identity;
18. the pure-point-to-Ohmic Riemann-sum negative control;
19. continuum-scaling nonuniqueness and witness absence;
20. the A/C/N/O/X truth tree and live EXIT N;
21. evidence-derived payload mutations;
22. exact proof, script, payload, tail and EOF integrity.

Assigned force weights, assigned zero spectral density and finite samples
presented as all-mode proofs are forbidden.

## 13. Source scope

Use Gate 694 and Volkov, arXiv:hep-th/9604054, Eqs. (5.16)--(5.20), only for
the compact sphaleron spectrum.  Use Kato,
doi:10.1143/JPSJ.5.435, for smooth spectral projectors; Hoermander,
doi:10.1007/BF02391913, for elliptic pseudodifferential/Weyl-law scope; and
the spectral/KMS theorem for the Lehmann representation.  Wiener,
doi:10.1007/BF02546511, supports only finite pure-point measures.
Ford--Kac--Mazur, doi:10.1063/1.1704304, and Davies,
doi:10.1007/BF01608389, are cited only to show that Markov behavior requires
an additional infinite/weak-coupling limit; they are examples/sufficient
constructions, not necessity theorems for this model.  The finite-radius KMS
state is derived directly.  Boedeker/Arnold--Son--Yaffe hot-plasma kinetics is
not established or included in Gate 707's compact Gaussian KMS state; it
requires a separately matched hot-plasma/kinetic limit.
Feynman--Vernon/Kubo/Mori do not supply the missing continuum scaling, state
factorization or normalization.  The compact force weights come only from the
displayed differentiated Yang--Mills operator.

## 14. Canonical payload and canon contract

The canonical payload must record at least:

```text
gate, exit, scope, reaction_coordinate, active_sector,
transverse_multiplicity, excluded_system_modes, first_bath_block,
scalar_gap, force_definition, force_order, force_slopes,
force_weights_derived,
finite_variance_hypothesis, kms_partition_function, spectral_support,
spectral_type, locally_finite_scope, retarded_zero_atom,
symmetrized_zero_atom, absolutely_continuous_component, ohmic_component,
wiener_scope, formal_decompactification_derived,
formal_continuum_diagnostic, formal_ohmic_coefficient,
formal_dc_atom, continuum_limit_selected, kinetic_limit_derived,
external_bath, physical_rate_derived, Gate705_normalization_closed,
Gate706_preserved, S18_RESLINE_closed, S3_LOR_closed, S5_BVOPEN_closed,
selected_vacuum, new_row
```

On EXIT N add `S25-SPHTOWER [NO-GO/CLASS]` with the statement:

> On fixed compact \(S^3_R/T^*\), the full Gauss-reduced nonhomogeneous
> active-gauge one-loop tower has an exact locally finite tempered pure-point
> KMS force kernel and no absolutely-continuous Ohmic component.  The weights
> require the differentiated Yang--Mills operator and are not determinant
> exponents.  A formal vague decompactification is classified, but a physically
> admissible continuum, kinetic or interacting limit is a new input and no bath
> or rate follows.

Do not propagate canon in this gate's implementation turn.

## 15. Registration lock

The prefix through this section is frozen before evaluation.  Evaluation
prose, canonical JSON and the complete certificate tail are marker-bounded and
independently hashed.

## 16. Evaluation record

### 16.1 Frozen input and dependency adjudication

The registered prefix has SHA-256
`0cb3a02a233d4709b056bb4606655e15708b5920235117a757c452e25f25989f`.
The executable reads, hashes and semantically checks every declared upstream
artifact; it does not import or execute an upstream script.

Gate 604 supplies the faithful quotient and the \(T^*\) character projector.
Gate 690 supplies the nonzero longitudinal, scalar and ghost cancellation; a
cancelled ghost determinant is not a physical bath and no positive ghost bath
is introduced.  Gate 693 fixes the inherited local \(a_4\) convention, but a
Euclidean \(a_4\) coefficient is not a CTP force renormalization.  Gate 696
and Gate 699 preserve the BV/QME and Nielsen firewalls and do not manufacture
positive bath degrees of freedom.  Gate 701 supplies the
homogeneous/nonhomogeneous split, but does not compute the nonhomogeneous
force kernel.  Gate 705 leaves the comparison line \(T_{\rm match}\) and its
physical continuum normalization open: in plain payload notation this is
`T_match`, and normalization remains open.  Gate 706
fixes \(h\), the \((1,0)\) reaction block and the \((3,2)\) five shape modes; it
does not already contain the reservoir tower evaluated here.

Gate 694 and Volkov, arXiv:hep-th/9604054,
Eqs. (5.16)--(5.20), DOI 10.1103/PhysRevD.54.5014, are used only for the
cover \(S^3\) compact sphaleron operator and spectrum.  The \(T^*\) projection
and quotient census are the separate exact Gate-604/internal calculation.

### 16.2 Exact quotient census and Weyl coefficient

The script constructs the 24 binary-tetrahedral unit quaternions over
\(\mathbb Q\), verifies closure, and derives the exact trace census.  Applying
the \(SU(2)\) character recurrence to that census reproduces

\[
 m_0(12a+r)=a+(1,0,0,1,1,0)_r
\]

on the six even residue classes and zero on odd labels.  The transverse
count is then computed as vector minus scalar/Gauss multiplicity on shared
labels.  This gives, without assigning the answer,

\[
 (1,0):(-2,1),\quad (2,1):(3-3)=0,\quad
 (3,2):(10,5),\quad (5,-2):(26,3).
\]

For every residue \(n\bmod12\), the closed \(m_0\) formula makes the shell
count an exact quadratic quasi-polynomial.  Three exact values reconstruct
its coefficients and the remaining residue values verify the polynomial.
Its \(n^2\) coefficient is \(1/6\) on even \(n\), \(1/3\) on odd \(n\), and
the averaged integrated coefficient is \(1/12\).  This agrees independently
with six local transverse components on
\(\operatorname{Vol}(S^3_R/T^*)=\pi^2R^3/12\).

### 16.3 Smooth Gauss compression and independent Clebsch calculation

The scalar complement has the fixed spectral gap \(2/R^2\).  Kato,
DOI 10.1143/JPSJ.5.435, licenses local smooth projector transport across this
fixed spectral gap.  Differentiating the inverse and projector gives order
minus three and order minus one, respectively.  The identities
\(P_0P'_0P_0=0\) and the on-shell block invariance
\([H_0,P_0]=0\) imply that the Kato-transported physical derivative is
\(P_0H'_0P_0\).  The executable verifies this in an exact physical/vertical
block and rejects the same construction when the on-shell block commutator is
removed.  No derivative Ward identity is used: every off-shell EOM term in
\(H'_0\) remains inside the compression.

The vector family is expanded first as a polynomial in \(\alpha\); only then
is it differentiated.  This independently gives
\(K_v=4L\cdot T+2S\cdot T+4\).  For the load-bearing Clebsch check, the
executable does not substitute the registered slopes.  It realizes each
spin module as homogeneous polynomials, so \(J_\pm,J_z\), the invariant Gram
matrix, \(D=(2L+T)\cdot a\), and \(K_v\) all have exact rational matrices.
It selects highest-weight vectors, takes \(\ker D\), and compresses \(K_v\)
with that Gram matrix.  The resulting one- and two-dimensional blocks give
exactly

\[
 x-\sigma n,\qquad (n^2-2)x-2\sigma n,\qquad
 (n^2-3)x^2-4(n^2-1)(n^2-4),
\]

and a changed coefficient is rejected.  This also proves frequency-block
preservation, the equal split of the \(\sigma=0\) multiplicity, the Gate-706
shape regression \(d\mathcal A R^2=9/2\), and the first new value
\(d\mathcal A R^2=75/26\).  A same-spectrum/different-slope control proves
that determinant exponents do not determine these force weights.

Hoermander, DOI 10.1007/BF02391913, is used only for the elliptic
pseudodifferential and Weyl law scope.  In particular, \(P'_0\) is order minus
one and the differentiated compressed force has order at most one; this does
not by itself make its unsmeared square integrable.

### 16.4 Gaussian KMS kernel and ultraviolet scope

The exact shell bound \(D_n\le15(n+2)^2\), together with
\(\omega_n\ge(n-1)/R\), gives a general \(q=e^{-\beta/R}\in(0,1)\) M-test.
Thus the normal ordered Gaussian Hamiltonian has a trace-class KMS partition
function for every \(\beta>0\).  Exact geometric-series moments and the CCR
give the Lehmann sidebands, KMS detailed balance, and the
fluctuation--dissipation identity.  The response has only
\(\pm2\omega_{n\sigma}\); the symmetrized connected measure also has the
finite-temperature number-fluctuation zero line.  That elastic line vanishes
at zero temperature and is not dissipation.  The force is normal ordered
before the finite KMS calculation.

The compact-frequency measures are finite and locally finite.  A
spacetime-Schwartz-smeared force is tempered and has finite variance.  In
contrast, an exact \(\sigma=-2\) subsequence is bounded below by \(3a^2\) for
every \(a\ge1\), so the unsmeared total variance diverges.  No Wick/Hadamard
phrase is used to evade that divergence; an explicit smearing or finite-
variance prescription is required.  The fermionic force kernel is outside
this gate.

The finite Gibbs identities are derived directly.  The labels Lehmann, KMS,
and fluctuation--dissipation therefore refer only to this normal ordered,
trace-class Gaussian state, not to an interacting bath theorem.

### 16.5 Fixed-radius spectral theorem

At every finite \(R\), the support is an explicitly encoded countable pure
point set: the discrete \(n\), five \(\sigma\) values, at most two physical
branches and two signs inject into \(\mathbb N\).  Compact windows contain
only finitely many atoms.  Hence its absolutely continuous part is zero even
if the countable set becomes dense in a later limit.  The retarded measure
has no zero atom and no Ohmic component.  The symmetrized zero atom is an
elastic conserved-number fluctuation, not friction.

Wiener, DOI 10.1007/BF02546511, is applied only to a nonzero finite compact-window
or explicitly smeared pure-point measure.  Exact finite
character orthogonality reconstructs the mean-square atom sum.  No claim
about an unsmeared ultraviolet composite or a nonlinear interacting
Liouvillian is inferred from Wiener's theorem.

### 16.6 Formal decompactification diagnostic

The script derives rather than assigns the four leading odd-\(n\) branches:
the two \(\sigma=\pm2\) branches and the two \(\sigma=0\) polarizations each
have multiplicity coefficient \(1/12\) and
\(\kappa^2/\Lambda\to4\).  On every compact positive-frequency interval,
these rational branch asymptotics have a uniform \(O(R^{-1})\) remainder and
the odd-\(n\) sideband mesh has spacing \(4/R\).  The resulting Riemann-sum
theorem proves vague convergence against every
\(\varphi\in C_c((0,\infty))\); the executable exact moments and compact-step
controls are regressions of that analytic argument:

\[
 {1\over M_h}\rho^+_{F,R}(d\nu)
 \Longrightarrow {g_L^2\nu^2\over12\pi}
 \coth{\beta\nu\over4}\,d\nu .
\]

The ordered diagnostic is

\[
 \gamma_{\rm formal}
 =\lim_{\nu\downarrow0}\lim_{R\to\infty}
 {J_R(\nu)\over M_h\nu}
 ={g_L^2\over6\pi\beta}.
\]

Reversing the limits at fixed \(R\) gives no absolutely continuous
coefficient.  A Bernoulli recurrence derives \(B_2=1/6\), hence
\(2\zeta(2)=\pi^2/3\), and the symmetrized DC contribution separately gives

\[
 {C_{\rm DC}\over M_h}\longrightarrow {2g_L^2\over9\beta^3}.
\]

This is a formal decompactification theorem, not a selected physical
continuum.  At fixed \(\beta\) and fixed \(g_L\), the large-\(R\) limit destroys
the sphaleron barrier hierarchy.  With \(x=\beta/R\), metastability requires
\(x/g_L^2\gg1\), whereas the derived \(\gamma\) obeys
\(\gamma R=g_L^2/(6\pi x)\).  Resolving the leading line spacing
\(\Delta\nu R\simeq4\) would require \(x/g_L^2\ll1/(24\pi)\), the opposite
hierarchy.  Taking \(\beta\propto R\) instead gives a zero-temperature,
reaction-scale discrete/super-Ohmic limit, while \(g_L^2=o(R^{-1})\) sends
the formal \(\gamma\) to zero.

### 16.7 External-limit source firewall

Ford--Kac--Mazur, DOI 10.1063/1.1704304, and Davies,
DOI 10.1007/BF01608389, are cited as sufficient constructions of Markov
behavior after an infinite-chain or weak-coupling limit.  They are
sufficient constructions, not necessity theorems, and the claimed Markov
result is not at fixed R.
Boedeker/Arnold--Son--Yaffe hot-plasma kinetics is not established or included
in Gate 707's compact Gaussian KMS state; it requires a separately matched
hot-plasma/kinetic limit.  No determinant, FDT identity, or dense set of
lines supplies the absent continuum state, kinetic scaling, recrossing
plateau, dissipative determinant, or continuum normalization.

### 16.8 Scope denials and exit

No continuum witness is committed; no external bath; no kinetic limit; no physical rate;
and no selected vacuum are present.  The fermionic force kernel is outside this gate.
Gate 705's continuum
normalization remains open.  The active calculation contains no scalar,
fermionic or metric force kernel, and the fermionic force kernel is outside
this gate.  The unsmeared total variance diverges, so only the explicitly
declared compact-frequency/Schwartz scope is asserted.

All exact spectrum, projector, force-weight, KMS and local-measure checks
pass.  The fixed-radius response is pure point with zero absolutely
continuous/Ohmic component.  The formal vague continuum diagnostic is
derived, but its physical sphaleron use fails the registered hierarchy and
no programme-selected limit exists.  The truthful result is therefore

> **EXIT N -- FIXED-R PURE-POINT / CONTINUUM-LIMIT NO-GO CLASSIFICATION.**

The proposed canon consequence is the new row
`S25-SPHTOWER [NO-GO/CLASS]`; this evaluation does not propagate it.

### 16.9 Canonical payload

```json
{"Gate705_normalization_closed":false,"Gate706_preserved":true,"S18_RESLINE_closed":false,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"absolutely_continuous_component":false,"active_sector":"Gauss-reduced nonhomogeneous active SU(2)_L one-loop gauge tower","continuum_limit_selected":false,"excluded_system_modes":[{"multiplicity":1,"n":1,"role":"reaction","sigma":0},{"multiplicity":5,"n":3,"role":"five Gate706 shapes","sigma":2}],"exit":"N","external_bath":false,"finite_variance_hypothesis":"unsmeared total variance diverges; compact-frequency/Schwartz-smeared force is finite","first_bath_block":{"Lambda":26,"dA_times_R2":"75/26","kappa":"-10","multiplicity":3,"n":5,"sigma":-2},"force_definition":"F=-partial_h H_perp(h)|_0 from differentiated YM operator and smooth Gauss projector","force_order":"quadratic pseudodifferential block of order <=1","force_slopes":{"sigma_0":"kappa=+/-2*sqrt((n^2-1)(n^2-4)/(n^2-3))","sigma_pm1":"kappa=2*sigma*n/(n^2-2)","sigma_pm2":"kappa=sigma*n"},"force_weights_derived":true,"formal_continuum_diagnostic":"rho_R^+/M_h => g_L^2*nu^2*coth(beta*nu/4)/(12*pi) dnu; not an admissible sphaleron-rate limit","formal_dc_atom":"C_DC/M_h => 2*g_L^2/(9*beta^3); Fourier weight 2*pi*C_DC*delta_0","formal_decompactification_derived":true,"formal_ohmic_coefficient":"gamma_formal=g_L^2/(6*pi*beta), incompatible with metastable Markov scaling","gate":707,"kinetic_limit_derived":false,"kms_partition_function":"trace class for beta>0 after normal ordering dGamma(Omega)","locally_finite_scope":"exact tempered sidebands; finite compact-frequency or Schwartz-smeared measures","new_row":"S25-SPHTOWER [NO-GO/CLASS]","ohmic_component":false,"physical_rate_derived":false,"reaction_coordinate":"h=2(c-1/2)","retarded_zero_atom":false,"scalar_gap":"2/R^2; new transverse bath gap sqrt(26)/R","scope":"fixed-R Gaussian nonhomogeneous active-gauge force spectrum and formal continuum-limit boundary","selected_vacuum":false,"spectral_support":"retarded +/-2*omega_nsigma; symmetrized also elastic zero","spectral_type":"locally finite tempered countable pure point at every finite R","symmetrized_zero_atom":"finite-temperature conserved-number line; not dissipation","transverse_multiplicity":"dT=dv-ds on shared labels, dv otherwise","wiener_scope":"nonzero finite compact-window or Schwartz-smeared Gaussian measure only"}
```

### 16.10 Certificate record

- registration-prefix SHA-256: `0cb3a02a233d4709b056bb4606655e15708b5920235117a757c452e25f25989f`;
- evaluation-proof SHA-256: `7a7850f81a26cb72da6b9350835cc1cdde1916638876b7e197691022fa19d84c`;
- script SHA-256: `675b71268fcc1b09cc3a35fff7641d063e58fc382592e1692a65d4fc59302de4`;
- payload SHA-256: `d79c8c7218619191ebb527f81468e511f916b232f4dfb3a3c3340821efe6ca35`;
- common semantic ID: `sc707-d79c8c7218619191ebb5`;
- certificate totals: **32/32 computed/static + 13/13 sourced/written assertions**;
- final registered verdict:
  **EXIT N -- FIXED-R PURE-POINT / CONTINUUM-LIMIT NO-GO CLASSIFICATION**.
