# Gate 752 track 1 — physical UV defect and self-adjoint-domain audit

Status: **draft audit, not a canonical gate or ledger edit**

Scope: derive, if possible, a physical local UV defect or a genuinely
factorized UV/IR operator domain from existing v94 metric-bundle data, with no
fitted boundary coefficient.

## Executive result

The present v94 data do **not** derive a physical fixed UV defect, a second
factorized low-energy cycle, or a unique physical particle-domain completion.
Four independent obstructions are available:

1. the trace coordinate is fibre-internal, not an existing fifth base
   coordinate;
2. its derived Morse action has no reflection isometry and therefore cannot
   dynamically supply an orbifold fixed point;
3. the DeWitt-cone degeneracy locus is at infinite metric distance and its
   conic operator is essentially self-adjoint, leaving no boundary extension
   datum;
4. the existing exact factorization is a tensor product whose heat traces
   multiply, not a sequestering direct sum.

There is a useful positive result. **Conditional on declaring a genuine
unitary \(\mathbb Z_2\) quotient of a physical bulk bundle**, the local
Dirichlet/Neumann parity domain is canonical and self-adjoint and contains no
continuous Robin coefficient. Self-adjointness therefore does not force a
fit. What remains underived is the physical quotient/topology, its
particle-bundle lift, and, for the low Higgs sector, the missing custodial
\(\mathrm{Spin}(5)\) carrier and scale.

Recommended track-1 exit:

> **EXIT N / 752-DOMAIN-NODERIVE**, retaining the conditional parameter-free
> quotient-domain lemma as a reusable construction.

## Canonical source anchors

- `canon/FOUNDATION_CONTRACT_v94.md:92-93` defines the metric bundle over a
  four-dimensional base and says explicitly that it supplies no
  gauge/matter data.
- `canon/FOUNDATION_CONTRACT_v94.md:99-105` says the compact-algebra result
  fixes an algebra type only; the physical reduction, global group, bundle,
  connection and matter realization are `E1-PHYS [AX]`.
- `canon/FOUNDATION_CONTRACT_v94.md:106` records that metric,
  Levi-Civita and finite-jet data do not generate the required Pati–Salam
  connection.
- `canon/FOUNDATION_CONTRACT_v94.md:110-111` records the absence of a
  canonical physical Hilbert majorant and treats operator/domain/boundary
  prescription as `S1-SA [AX]`.
- `paper/sm_from_lorentzian_metrics_standalone_clean.tex:1052-1095` constructs
  \(Y\to X\) with four-dimensional \(X\); trace and traceless directions are
  internal directions of the symmetric-tensor fibre.
- `paper/sm_from_lorentzian_metrics_standalone_clean.tex:1194-1256` separates
  orbifold and Morse readings and warns that \(5+9\) bookkeeping is not a
  physical five-dimensional base construction.
- `paper/sm_from_lorentzian_metrics_standalone_clean.tex:1308-1320` keeps the
  base four-dimensional and treats trace \(S^1/\mathbb Z_2\) as
  fibre-internal.
- `paper/sm_from_lorentzian_metrics_standalone_clean.tex:20450-20453` labels
  trace parity \(S^1/\mathbb Z_2\) a **structural conjecture**.

These statements already prevent a derived *physical* fifth-dimensional
domain. The next results close the apparent shortcuts.

## Theorem 1 — Morse trace dynamics cannot generate a fixed defect

The trace potential at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:13983-14155` is

\[
V(u)=A e^{pu}-qu,\qquad A,p,q>0,\quad p=9,\ q=15.
\]

Every isometry of the one-dimensional flat kinetic metric with a fixed point
is a reflection \(r_c(u)=2c-u\). Reflection invariance of the action would
require \(V(c+s)=V(c-s)+\text{constant}\), hence every odd derivative at \(c\)
would vanish. Instead

\[
V'''(u)=A p^3e^{pu}>0
\]

at every finite \(u\). At the unique minimum \(Ape^{pu_0}=q\),

\[
V'''(u_0)=p^2q=9^2\,15=1215\ne0.
\]

Nor is the Witten potential reflection symmetric:

\[
U(u)=(V')^2-V''
=A^2p^2e^{2pu}-Ap(2q+p)e^{pu}+q^2.
\]

For every finite \(c\), \(U(c+s)\to\infty\) but
\(U(c-s)\to q^2\) as \(s\to\infty\).

**Conclusion.** Morse localization gives a noncompact confining problem with
a preferred minimum, not a \(\mathbb Z_2\) quotient or fixed locus. This agrees
with `paper/sm_from_lorentzian_metrics_standalone_clean.tex:14157-14247` and
Gate 537 (`gates/500-599/C2_EQUIVALENCE_GATE_v94.md`).

The exact trace-reversal involution
\[
T(h)=h-\tfrac12 g\,\mathrm{tr}_g h,\qquad T^2=1
\]
at `paper/sm_from_lorentzian_metrics_standalone_clean.tex:1436-1462` is only
an algebraic involution of each tangent fibre: \(+1\) on the traceless
nine-plane and \(-1\) on the trace line. It neither makes the asymmetric Morse
action invariant nor supplies endpoints.

## Theorem 2 — the DeWitt cone supplies no boundary datum

The metric-degeneracy set \(\Sigma_p\) is codimension one in the ambient
linear fibre (`paper/sm_from_lorentzian_metrics_standalone_clean.tex:19290-19331`),
but it is at infinite DeWitt geodesic distance; fibre-direction APS data do not
apply (`paper/sm_from_lorentzian_metrics_standalone_clean.tex:15458-15465`).

The conic-domain check `scripts/320_cone_esa.py` gives at the GR point
\((s,\lambda)=(1/2,-1/2)\)

\[
b=1/\sqrt2>c/2=1/4,\qquad
\frac{b^2}{(c/2)^2}=8.
\]

The spectral-Witt gap therefore makes the conic operator essentially
self-adjoint. Its minimal operator has a unique closure, so there is no family
of boundary extensions on which to encode Majorana data. This criterion is
consistent with Hartmann–Lesch–Vertman,
[arXiv:1709.01636](https://arxiv.org/abs/1709.01636).

## Theorem 3 — the collapsed wall is auxiliary, not a particle wall

`gates/unnumbered/CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md` constructs a
canonical conic self-adjoint Dirac domain on a collapsed partial-\(E_6\) wall.
That result lives in the auxiliary compact \(\mathrm{spin}^c\) index
completion.

It cannot be silently recycled as a particle defect:

- `gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md:278-345`
  finds no canonical extension of the physical particle bundle/connection to
  the wall, keeps the auxiliary \(\mathbf{16}\) a spectator, and rejects a
  hidden physical twist/intertwiner.
- Gate 684 (`gates/600-699/STRATUM_CENSUS_GATE_v94.md`) finds localized
  deck-charged content on FI/A1 strata, but those are not selected vacuum loci
  and generic framing smooths them.
- `gates/400-499/CAP_FLUX_DECK_BREAKING_GATE_v94.md` supplies only candidate
  cap-localized Majorana structures; Gate 542
  (`gates/500-599/CAP_NORMALIZATION_GATE_v94.md`) leaves the physical wall
  wavefunctions and antilinear pairing underived.

Thus the wall is a valid index-calculation boundary, not a derived physical UV
defect. Promotion adds exactly the missing physical lift/intertwiner.

## Theorem 4 — existing factorization is not sequestering

At the vacuum the monolith has

\[
D_Y^2=D_X^2\otimes1+1\otimes D_F^2,\qquad
\operatorname{Tr}e^{-tD_Y^2}
=\operatorname{Tr}e^{-tD_X^2}\operatorname{Tr}e^{-tD_F^2}.
\]

See `paper/sm_from_lorentzian_metrics_standalone_clean.tex:12278-12318` and
`:9923-9951`. This tensor-product factorization has multiplying heat traces
and convolving coefficients; it is not the additive trace of a disjoint
union/direct-sum operator \(D_{\rm UV}\oplus D_{\rm IR}\).

A strict direct sum would eliminate cross-local counterterms, but it also
eliminates communication. Any off-diagonal operator needed to transmit the UV
Majorana sector to the IR neutrino/Yukawa sector breaks the decomposition and
returns portal terms to the operator/RG ledger.

Gate 750 at
`gates/700-799/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE_v94.md:297-355`
accordingly treats a UV defect, factorized geometry, or boundary Majorana
realization as architecture changes, not consequences of the shared bulk.

Nor is a low custodial carrier hidden in the current geometry:

- `gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md:418-471`
  gives
  \[
  \mathfrak{so}(10,\mathbb C)
  =(\mathbf{15},\mathbf1)\oplus(\mathbf1,\mathbf6)
   \oplus(\mathbf6,\mathbf4),
  \]
  hence zero colorless \((\mathbf1,\mathbf4)\) multiplicity; the centralizer
  of \(\mathfrak{so}(6)\) is \(\mathfrak{so}(4)\), not
  \(\mathfrak{so}(5)\).
- The same gate has \(H^1(S^3/T^*,\mathbb R)=0\), so the existing quotient
  supplies no continuous harmonic Wilson modulus.

The minimal \(\mathfrak{so}(6,5)\) route is a clean enlargement, not a
derivation from the rank-ten carrier.

## Conditional lemma — quotient parity gives a no-fit self-adjoint domain

Let \(E\to X\times S^1\) be a Hermitian physical bulk bundle and let
\(P_0,P_L\) be **specified** unitary involutions lifting the two reflections,
with consistency translation \(U=P_LP_0\). Restrict a self-adjoint
cover-circle operator to its closed equivariant subspace. Its interval image
on \(I=[0,L]\) is the quotient operator.

For a Laplace-type field set

\[
\Pi_f^\pm=\frac{1\pm P_f}{2},\qquad f\in\{0,L\}.
\]

Then

\[
\operatorname{Dom}L_P=
\{\phi\in H^2(I,E):
\Pi_f^-\phi(f)=0,\ 
\Pi_f^+\nabla_n\phi(f)=0,\ f=0,L\}.
\]

The Green form
\[
\langle\phi,\nabla_n\psi\rangle-
\langle\nabla_n\phi,\psi\rangle
\]
vanishes because values lie in the \(+\) eigenspace while normal derivatives
lie in the orthogonal \(-\) eigenspace. The conditions provide the full number
of boundary data and are maximal, hence self-adjoint. There is no Robin angle
or coefficient.

Gauge covariance gives
\[
\begin{array}{ll}
\Pi^-A_\mu=0,&\Pi^+\nabla_nA_\mu=0,\\
\Pi^+A_5=0,&\Pi^-\nabla_nA_5=0,
\end{array}
\]
with ghosts and gauge parameters carrying the \(A_\mu\) parity. The remnant
odd-gauge shift forbidding a boundary \(A_5\) mass is audited at
`gates/700-799/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE_v94.md:169-224`.

For fermions, the clean construction is the same descent: restrict the
self-adjoint twisted circle Dirac operator to its closed equivariant
subspace. Equivalently, a local involution \(B=B^*=B^{-1}\) satisfying
\(\{B,c(n)\}=0\) selects a maximal isotropic subspace of the Dirac boundary
form. The variational derivation, and the existence of more general boundary
families, is reviewed in Csáki et al.,
[hep-ph/0310355](https://arxiv.org/abs/hep-ph/0310355).
The quotient lift—not self-adjointness alone—selects pure parity.

A boundary \(\Delta\) can then be a genuinely four-dimensional field on the
UV fixed locus, with no fifth-dimensional \(\Delta\) tower. Its existence,
representation, normalization and couplings remain completion data.

This lemma buys a no-fit domain, exact local projectors and a well-defined
remnant shift. It does **not** derive the quotient, physical lifts, low
\(\mathrm{Spin}(5)\) factor, second radius, nonzero \(\Delta\) activation, or
a communication channel compatible with exact sequestering.

The existing conditional trace relation
\[
R_{\rm UV}=\frac{1}{2\sqrt{189}\,\Lambda}
\]
can avoid a new continuous UV-radius fit, but only after assuming the
trace-parity structural conjecture. It is a high-scale trace radius and cannot
also solve Gate 750's low-Higgs one-radius obstruction.

## Machine-checkable Gate 752 certificate design

The certificate should fail closed unless all applicable items pass.

### Source/status assertions

1. Base dimension is four and trace is fibre-internal.
2. Trace orbifolding is tagged structural conjecture.
3. Physical bundle/domain data remain AX rather than DER.
4. Auxiliary index walls are not identified with particle walls.

Use source-file hashes plus exact marker strings at the anchors above.

### Exact algebraic checks

1. Morse asymmetry: `p=9`, `q=15` and `p*p*q=1215!=0`.
2. Witten asymmetry: right asymptote diverges; left asymptote is `q*q=225`.
3. Cone domain: `b^2=1/2`, `(c/2)^2=1/16`, squared ratio `8>1`.
4. Carrier obstruction: colorless-spinor multiplicity `0` and
   `dim so(4)=6 != dim so(5)=10`.
5. Existing quotient: real first Betti number `b1=0`.

### Conditional-domain checks

Given explicit \(P_0,P_L\), require:

1. \(P_f^*=P_f\) and \(P_f^2=I\);
2. \(\Pi_f^+\Pi_f^-=0\), \(\Pi_f^++\Pi_f^-=I\);
3. exact Green-form cancellation on the parity boundary spaces;
4. gauge, ghost and fermion covariance relations;
5. absence of a Robin matrix, boundary angle or free extension parameter;
6. invariance of the cover-circle equivariant subspace under the operator.

### Required status separation

The output must distinguish:

- `domain_self_adjoint=true` (conditional mathematical result);
- `physical_quotient_derived=false`;
- `low_spin5_carrier_derived=false`;
- `uv_ir_direct_sum_derived=false`;
- `majorana_activation_derived=false`.

If an off-diagonal communication operator is introduced between
\(\mathcal H_{\rm UV}\) and \(\mathcal H_{\rm IR}\), the certificate must set
`strict_factorization=false` and rerun the mixed-operator/RG ledger.

## Decision

The no-fit test succeeds only in this limited sense: a **supplied** orbifold
topology has a canonical pure-parity self-adjoint domain with no fitted
boundary coefficient. The topology, physical parity lifts, low-energy
custodial carrier and Majorana activation do not follow from present
metric-bundle axioms. Treating the Morse minimum, DeWitt cone, cap, or
auxiliary index wall as the physical UV wall would conflate layers that the
v94 canon explicitly separates.
