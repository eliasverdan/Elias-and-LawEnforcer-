# Gate 737: causal-cylinder smoothened BV/BFV pilot on the marked \(T^*\) link (v94)

**Status:** EVALUATED AS A SCOPED PILOT  
**Date:** 2026-08-27  
**Certificate:** scripts/737_causal_cylinder_bv_bfv_pilot.py  
**Umbrella:** workplans/TWO_TRACK_DYNAMICS_PIVOT_WORKPLAN.md, Track A,
Gate 737  
**Depends on:** Gates 697--699, the corrected inflow verdict of Gate 560,
Gate 640's boundary-condition provenance split, and Gate 730's exact
\(T^*/Q_8\simeq\mathbb Z_3\) grading.

**Current verdict: EXIT C -- THE FINITE ALGEBRAIC PILOT CLOSES, BUT THE
CURVED CONTINUUM AND RENORMALIZED QUANTUM BRIDGES REMAIN CONDITIONAL.**

This is a deliberately small positive object with a deliberately negative
promotion verdict.  It constructs the full Abelian bulk and boundary field
ledger, a nonzero BFV charge, an exact finite-cochain nilpotence certificate,
the smoothened-current master-equation target, the \(\mathbb Z_3\) sector
bookkeeping and the exact zero-boundary regression.  It does not claim that
the explicit Minkowski calculation in the source has already been proved on
\(\mathbb R\times S^3/T^*\), nor that an Abelian calculation proves a
non-Abelian or chiral boundary theorem.

## 0. Frozen exits inherited from the umbrella

- **EXIT B -- boundary pilot closes.**  The actual marked-cylinder model
  satisfies nilpotence, the modified master equation, deck-charge
  conservation and zero-boundary regression at the renormalized quantum
  level.  This licenses a separately scoped non-Abelian/chiral extension
  programme; it does not prove that extension.
- **EXIT T -- trivial boundary.**  The only admissible deck-resolved
  boundary class is cohomologically trivial.  Retain that negative theorem
  and stop using this interface as a source of new dynamics.
- **EXIT C -- conditional.**  The finite and classical BV/BFV data close,
  but a source hypothesis needed for the curved, renormalized mQME or its
  sharp-boundary BFV identification is not proved on this cylinder.
- **EXIT O -- obstructed.**  The boundary phase space, BFV charge,
  smoothening limit or master-equation defect is inconsistent.
- **EXIT X -- integrity failure.**  A frozen dependency, scope, payload or
  certificate check fails.

The disclosed scout selected EXIT C before the certificate was run.  The
certificate derives the exit from booleans and may select any frozen branch.

## 1. Dependency and collision record

The certificate pins these bytes:

| dependency | SHA-256 |
|---|---|
| workplans/TWO_TRACK_DYNAMICS_PIVOT_WORKPLAN.md | 5385dc7893c185a3131393d057b3be980b0d346fe5873d3dbaadc457b2917100 |
| Gate 697 | 1b9bb5c91abdf49241aed5f4faa8cfd48d1f165b9274c9e7ad3c046999093f6c |
| Gate 698 | 42196b5096f35a14996ff1b7b1993eed393554678d8282543c1652c5457382fd |
| Gate 699 | 6a58f2e6c6517b518e6dd276aa893f7f1410b631e5c6bdc2e1f2c08714b7f795 |
| Gate 560 corrected inflow audit | 0a230006e31d56011ccb9283715f1fa8a28b3f0542749b9ce7d6a6855c21a14b |
| Gate 640 | 4a8d05143f3b0b54476378f5847daf715492594e4d574b69efb1a20d065abc31 |
| Gate 730 | 1ed72c737ecc4ab7917e6ae80a27eb9432008354db3728548b178b82a680d11e |

At registration there was no Gate-737 file and no scripts/737_*.py file.
This gate does not edit STATUS.md, the foundation contract or any prediction
ledger.  Integration belongs to the root workplan.

## 2. Exact source boundary

The sole new primary source is Kasia Rejzner and Michele Schiavina,
“Perturbative algebraic quantum field theory with smoothened boundary,”
arXiv:2607.13765v1:

https://arxiv.org/abs/2607.13765

The source proves a general pAQFT formulation of smoothened BV/BFV data on
globally hyperbolic Lorentzian manifolds, and Theorem 4.16 gives nilpotent
retarded/advanced quantum BV operators **assuming** that the generalized
Lagrangian satisfies the mQME with a generalized current.  The causal-cylinder
reduction requires disjoint fattened past and future Cauchy collars and bulk
observables supported between them.

The explicit field calculation in Section 5.3 is narrower: Abelian
Yang--Mills/electromagnetism, a trivial \(U(1)\) bundle, Minkowski spacetime,
Lorenz gauge, the nonminimal \(b,\bar c\) sector, and no matter.  Theorem 5.8
identifies the sharp-limit quantum BFV correction with the geometrically
quantized BFV action at leading order in \(\hbar\).  It does not state the
full four-dimensional non-Abelian/chiral theorem required by the metric-bundle
programme.  The authors also defer causal-cylinder gluing and say that the
Riemannian adaptation needed for more general situations is future work.

Therefore:

1. the general mQME formulas are used here as a target and conditional
   theorem schema;
2. the Section-5.3 formulas are copied only for the pure Abelian pilot;
3. their explicit Minkowski propagator calculation is not silently promoted
   to the curved \(S^3/T^*\) cylinder; and
4. nothing here is an ALE-cap, APS, anomaly-inflow, non-Abelian or chiral
   theorem.

## 3. The smallest marked-cylinder geometry

Let

\[
 \Sigma=S^3_R/T^*,\qquad
 M=\mathbb R_t\times\Sigma,\qquad
 g=-dt^2+R^2g_{\Sigma,\mathrm{unit}},
\]

with fixed external ultrastatic metric.  Put

\[
 C=[-T,T]\times\Sigma,\qquad
 \partial C=\Sigma_+\sqcup(-\Sigma_-).
\]

Choose disjoint open collars \(N_-\) and \(N_+\) of the two Cauchy surfaces,
a compactly supported cutoff \(f\) equal to one on an inner compact cylinder,
and an interior open region

\[
 \mathcal O\Subset C\setminus(\overline N_-\cup\overline N_+).
\]

Only functionals \(F\) with support in \(\mathcal O\) enter the
causal-cylinder simplification.  The smoothing one-form splits as

\[
 d\eta=d\eta^-+d\eta^+,\qquad
 \operatorname{supp}d\eta^\pm\subset N_\pm.
\]

This is tied to the cap programme in exactly one geometric sense:
\(\Sigma=S^3/T^*\) is the spherical space-form link
\(\partial P_{-E_6}\).  The Lorentzian cylinder does not contain the
Riemannian ALE cap.  No cap metric, APS projector, cap flux or 13-dimensional
inflow coefficient is imported.

## 4. Deck grading: a sector label, not a charged photon

The exact group calculation gives

\[
 [T^*,T^*]=Q_8,\qquad T^*/Q_8\simeq\mathbb Z_3.
\]

Consequently

\[
 H_1(\Sigma;\mathbb Z)\simeq\mathbb Z_3,\qquad
 H^2(\Sigma;\mathbb Z)_{\mathrm{tors}}\simeq\mathbb Z_3.
\]

There are three flat \(U(1)\) topological sectors, labelled
\(a=0,1,2\), with holonomies \(\chi_a\).  For each fixed sector choose a flat
background connection \(A_a\).  Because the adjoint representation of
\(U(1)\) is trivial, the fluctuation \(A-A_a\), ghost, antighost, multiplier,
antifields, boundary symplectic form and BFV differential all have deck degree
zero.  Thus

\[
 Q_{\partial}:\mathcal E^\partial_a\longrightarrow\mathcal E^\partial_a
\]

is block diagonal in \(a\).  The cylinder transports a sector; it does not
change one.  The source-matched quantum pilot is only \(a=0\), since the
explicit source example assumes a trivial bundle.  Extending the
renormalized construction to \(a=1,2\) is a named obligation, even though
the local Abelian adjoint differential is the same.

This is the honest deck statement.  It does not identify the three flat
sectors with three physical fermion generations, and it does not manufacture
a deck-charged \(U(1)\) gauge potential.

## 5. Bulk nonminimal Abelian BV data

Use the source conventions and write \(A\) for the fluctuation.  The fields
are

| field | form degree on \(M\) | ghost number | deck degree |
|---|---:|---:|---:|
| \(A\) | 1 | 0 | 0 |
| \(A^\ddagger\) | 1 | -1 | 0 |
| \(c\) | 0 | +1 | 0 |
| \(c^\ddagger\) | 4 | -2 | 0 |
| \(b\) | 0 | 0 | 0 |
| \(b^\ddagger\) | 4 | -1 | 0 |
| \(\bar c\) | 0 | -1 | 0 |
| \(\bar c^\ddagger\) | 4 | -2 | 0 |

The odd BV symplectic density and gauge-fixed Lagrangian density are

\[
 \boldsymbol\omega_{\rm YM}
 =\delta A\,\star\delta A^\ddagger
 +\delta c\,\delta c^\ddagger
 +\delta b\,\delta b^\ddagger
 +\delta\bar c\,\delta\bar c^\ddagger ,
\]

\[
 \boldsymbol L_{\rm YM}
 ={1\over2}dA\wedge\star dA
 +\star A^\ddagger\wedge dc
 -db\wedge\star A
 +dc\wedge\star d\bar c
 +{1\over2}b\star b+b\bar c^\ddagger .
\]

The cohomological vector field includes

\[
 Q A=dc,\qquad Qc=0,\qquad Q\bar c=b,\qquad Qb=0,
\]

\[
 QA^\ddagger=\star d\star dA+db,\qquad
 Q\bar c^\ddagger=d\star dc,
\]

with the remaining antifield equations fixed by the displayed Lagrangian.
This is a free Abelian system with a contractible \((\bar c,b)\) pair.  It is
not a Cartan truncation asserted to be stable inside interacting
Pati--Salam theory.

## 6. Smoothened current and classical modified master equation

The source current is

\[
 J_{\rm YM}[d\eta]
 =\int_M\bigl(c\,d\star dA+b\,\star dc\bigr)\,d\eta .
\]

The exact classical target is the smoothened BV/BFV identity

\[
 {1\over2}\{L[f],L[f]\}^{\rm std}
 +J^{\rm std}[f\,df]=0.
\]

Equivalently, in local-density form the failure of the ordinary CME is a
total derivative supported in the collars.  In the sharp sequence
\(f_n\to{\bf1}_C\), the required convergence statements are

\[
 J^{\rm std}[f_n\,df_n]\longrightarrow\pi^*L^\partial,\qquad
 \delta\theta[df_n]\longrightarrow\pi^*\Omega^\partial .
\]

The exterior-calculus derivation is metric-local and supplies the classical
candidate on the fixed curved cylinder.  The convergence and renormalized
quantum claims are kept separate below.

## 7. Boundary phase space, symplectic form and BFV charge

On either oriented Cauchy component define

\[
 E=(\star dA)|_\Sigma,\quad
 A_0=(\star A)|_\Sigma,\quad
 A^\dagger=-(\star A^\ddagger)|_\Sigma
             +(\star d\bar c)|_\Sigma,\quad
 J_c=(\star dc)|_\Sigma .
\]

The boundary coordinates are

| coordinate | form degree on \(\Sigma\) | ghost number |
|---|---:|---:|
| \(A\) | 1 | 0 |
| \(E\) | 2 | 0 |
| \(A^\dagger\) | 3 | -1 |
| \(c\) | 0 | +1 |
| \(b\) | 0 | 0 |
| \(A_0\) | 3 | 0 |
| \(J_c\) | 3 | +1 |
| \(\bar c\) | 0 | -1 |

The degree-zero BFV symplectic form, degree-one BFV action and Hamiltonian
vector field are

\[
 \Omega^\partial
 =\int_\Sigma
   \delta A\,\delta E+\delta A^\dagger\,\delta c
   +\delta b\,\delta A_0+\delta J_c\,\delta\bar c ,
\]

\[
 L^\partial=\int_\Sigma(c\,dE+bJ_c),
\]

\[
 X_{L^\partial}
 =\int_\Sigma\left(
 dc\,{\delta\over\delta A}
 +dE\,{\delta\over\delta A^\dagger}
 +J_c\,{\delta\over\delta A_0}
 +b\,{\delta\over\delta\bar c}\right).
\]

Hence

\[
 Q_\partial A=dc,\quad Q_\partial A^\dagger=dE,\quad
 Q_\partial A_0=J_c,\quad Q_\partial\bar c=b,
\]

and \(E,c,b,J_c\) are \(Q_\partial\)-closed.  Therefore
\(Q_\partial^2=0\) and
\(\{L^\partial,L^\partial\}_\partial=0\).

For the two-ended cylinder,

\[
 \Omega^{\partial C}=\Omega_+-\Omega_-,
 \qquad L^{\partial C}=L_+-L_- .
\]

The signs cancel under identification of an outgoing component with an
incoming component at the purely classical ledger level.  This is not a
claim of quantum functorial gluing; the source explicitly defers that step.

The source polarization may be used only after its hypotheses are met:

\[
 \widehat L^\partial
 =-i\hbar\int_\Sigma\left(
 c\,d{\delta\over\delta A}
 +J_c{\delta\over\delta A_0}
 +b{\delta\over\delta\bar c}\right).
\]

No APS projector is selected by this construction.

## 8. Renormalized modified-QME target

Let \(L=L_0+V\) be a free--interacting split, with compact switching and all
regularity, Hadamard, time-ordering and Møller-map hypotheses stated below.
The target is

\[
 \boxed{\mathsf{QME}(V[f])+J[d\eta(f)]=0.}
\]

Equivalently in the time-ordered presentation,

\[
 \left(Q_{0,\mathcal T}[f]
       +{i\over\hbar}J_V^{\rm std}[f\,df]\right)
 e^{iV/\hbar}=0 .
\]

If this mQME is established, the retarded operator on local functionals is

\[
 Q_V^R
 =Q_0+\{V,\cdot\}-i\hbar\Delta_V^{\rm ren}
   +{i\over\hbar}\overrightarrow\Omega_J,
\]

\[
 \overrightarrow\Omega_J(F)
 =J[d\eta]\star_VF-J[d\eta]\cdot F .
\]

For \(\operatorname{supp}F\subset\mathcal O\), causality reduces the
correction to

\[
 \overrightarrow\Omega_J(F)=[J[d\eta]^-,F]_{\star_V}.
\]

Theorem 4.16 then gives \((Q_V^R)^2=0\).  The source's explicit Abelian
calculation further gives, on its Minkowski/trivial-bundle hypotheses, the
leading-\(\hbar\) sharp-limit identification of this correction with
\(\widehat L^\partial\).  On the present curved cylinder both statements are
acceptance targets, not entries already promoted by citation.

## 9. Exact boundary-free regression

Remove the marked boundary by taking \(d\eta=0\).  Then

\[
 J[d\eta]=0,\qquad
 \overrightarrow\Omega_J=0,\qquad
 \mathsf{QME}(V)=0,
\]

and

\[
 Q_V^R=Q_0+\{V,\cdot\}-i\hbar\Delta_V^{\rm ren}.
\]

This is exactly the algebraic form of the boundary-free local QME used by
Gates 697 and 699.  The regression checks conventions and the interface
between the constructions.  It does not re-prove their Pati--Salam anomaly
theorem, endpoint descent or physical cohomology.

## 10. Assumptions ledger

### A. Geometry and support

1. The metric is fixed, ultrastatic and globally hyperbolic.
2. \(\Sigma=S^3/T^*\) is a compact spacelike Cauchy surface without corners.
3. The past and future smoothing collars have disjoint closures.
4. Switching functions are compactly supported and bulk observables lie in
   \(\mathcal O\) between the collars.

### B. Gauge theory

5. The pilot is pure Abelian \(U(1)\), Lorenz gauge, with the displayed
   nonminimal fields and no matter.
6. The source-matched quantum sector is the trivial bundle \(a=0\).
7. The metric, cap, family module and Pati--Salam connection are not
   dynamical fields of the pilot.

### C. pAQFT and boundary analysis

8. The gauge-fixed free operator is Green hyperbolic.
9. A Hadamard two-point function, compatible time-ordering map and cutoff
   Møller maps exist on the chosen cylinder.
10. The interaction/current pair is in the domain on which the renormalized
    AMWI and mQME are defined.
11. The smoothened current and symplectic current converge to the sharp BFV
    data in the claimed topology.
12. Any extension from regular to multilocal functionals supplies the full
    curved \(L_\infty\)/AMWI control required by the source.

### D. Deck sectors

13. \(a\in\mathbb Z_3\) labels a flat topological sector and every pure
    Abelian adjoint BV/BFV map has degree zero.
14. A sum over \(a\), a transition between sectors, or identification with
    physical generations requires separate data.

## 11. Hard kills

Any one of the following forbids EXIT B:

1. treating the source's explicit Minkowski/trivial-\(U(1)\) calculation as
   a proved curved-\(S^3/T^*\) theorem;
2. claiming the abstract Theorem-4.16 implication constructs an mQME solution
   when its mQME hypothesis has not been verified;
3. overlapping \(N_-\) and \(N_+\), or allowing the tested bulk observable
   to meet a collar while using the causal-cylinder commutator formula;
4. failure of Green hyperbolicity, Hadamard/time-ordering/Møller support, the
   renormalized current identity or sharp-limit convergence;
5. failure of ghost degree, boundary symplectic degree, BFV nilpotence,
   two-boundary orientation, deck-sector diagonality or \(d\eta=0\)
   regression;
6. treating a nonzero finite-stencil Hamiltonian rank as a proof that the
   continuum boundary class is cohomologically nontrivial;
7. using the \(a=0\) source example to assert the \(a=1,2\) global quantum
   sectors without a flat-bundle extension proof;
8. interpreting deck conservation as deck-changing dynamics or as a
   derivation of three physical generations;
9. calling the classical orientation cancellation a quantum gluing theorem;
10. importing an APS boundary projector, ALE-cap path integral, cap flux or
   13-dimensional inflow coefficient;
11. promoting the pilot to interacting non-Abelian Yang--Mills, chiral
    matter, dynamical gravity or the full metric-bundle EFT;
12. claiming a boundary state, absolute trace, global S-matrix, residual
    measure, bath, thimble or irreversible rate; or
13. closing S3-LOR or the full S5-BVOPEN.

Gate 560's corrected statement remains untouched: every committed inflow
reading has zero mod-three coefficient, and a nonzero inflow requires a new
content/SPT declaration plus an inflow postulate.  The BFV Gauss-law charge
above is not that inflow datum.

## 12. Execution ladder and kill-aware stopping rule

### Stage 737.0 -- exact algebraic certificate (completed here)

- Re-derive \([T^*,T^*]=Q_8\) and the three sector labels.
- Check every boundary canonical pair has total ghost number and form degree
  zero/top as required.
- On an exact finite de Rham stencil, construct the Poisson matrix \(P\) from
  the four declared symplectic pairings and the quadratic coefficient matrix
  \(H\) from \(L^\partial\); verify \(PH=Q_\partial\) entry by entry,
  \(Q_\partial^2=0\), and that \(H^TQ_\partial\) is skew, which is the exact
  polynomial identity \(Q_\partial L^\partial=0\) in the fixed
  left-Hamiltonian sign convention.
- Verify incoming/outgoing collar signs, block-diagonal deck transport and
  the exact \(d\eta=0\) regression.

This stage is an algebraic certificate, not a continuum renormalization
proof.

### Stage 737.1 -- curved classical continuum proof

Construct the cutoff family explicitly on
\(\mathbb R\times S^3/T^*\), prove the current and symplectic-current
convergence, compute the continuum boundary cohomology, and check the
quotient/global-zero-mode domains.  The nonzero finite-stencil rank does not
decide whether the continuum BFV class is exact.  Failure gives EXIT O; a
proved cohomologically trivial unique class gives EXIT T.

### Stage 737.2 -- \(a=0\) curved renormalized mQME

Construct the Hadamard/time-ordered/Møller data, prove the adjusted-current
mQME order by order, and reproduce the sharp BFV operator at the stated
order.  A merely assumed mQME retains EXIT C.

### Stage 737.3 -- flat-sector extension

Repeat the domain and zero-mode analysis for \(a=1,2\); prove that the
renormalized operators are diagonal in \(a\).  Do not sum sectors without a
measure/state declaration.

### Stage 737.4 -- successor, forbidden inside Gate 737

Only after EXIT B may a new gate add the first non-Abelian bracket terms,
then matter, then the chiral anomaly/boundary consistency condition.  Each
extension must regress to Gate 697/699 when \(d\eta=0\).  No direct jump from
this Abelian pilot to full Pati--Salam is admissible.

## 13. Evaluation

The exact finite certificate closes Stage 737.0: the BFV charge is nonzero;
the Poisson matrix and action Hessian obey \(PH=Q_\partial\) exactly;
\(H^TQ_\partial\) is skew, so \(Q_\partial L^\partial=0\) as a polynomial
identity; the Hamiltonian vector field raises ghost number by one and squares
to zero; the two boundary orientations cancel under formal classical gluing;
the three deck sectors are preserved; and removing the smoothing current
gives the ordinary local-QME form exactly.

The finite BFV vector field has nonzero rank, so it is not the zero
Hamiltonian stencil.  That fact does **not** decide EXIT T's stronger
continuum cohomological-triviality question; Stage 737.1 must decide it.
EXIT O does not fire at the finite level.  EXIT B is not earned because
Stages 737.1--737.3 have not proved the curved sharp-limit, boundary
cohomology and renormalized mQME hypotheses that the source's explicit
Minkowski calculation does not supply.

Therefore the gate exits:

**EXIT C -- THE FINITE ALGEBRAIC PILOT CLOSES, BUT THE CURVED CONTINUUM AND
RENORMALIZED QUANTUM BRIDGES REMAIN CONDITIONAL.**

No canon or status propagation is made by this gate.

## 14. Canonical payload

~~~json
{"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"boundary_bfv_cohomology":"open; nonzero finite Hamiltonian rank does not decide continuum exactness","boundary_free_regression":true,"boundary_phase_space":"(A,E),(A_dagger,c),(b,A0),(Jc,bar_c)","cap_inflow_proved":false,"classical_bv_bfv_pilot":true,"curved_classical_sharp_limit_proved":false,"curved_tstar_renormalized_mqme_proved":false,"deck_grading":"a in H^2(S3/T*;Z)_tors = Z3 is a flat-sector label; every pure-U(1) adjoint BV/BFV map has degree 0","exit":"C","full_nonabelian_chiral_boundary_qme":false,"gate":737,"geometry":"C=[-T,T] x S3_R/T*, fixed ultrastatic metric, disjoint smoothened Cauchy collars","local_observables":"compact support in O between collars","mqme_target":"QME(V[f]) + J[deta(f)] = 0","new_row":null,"quantum_bfv_target":"Q_V^R = Q0 + {V,.} - i*hbar*Delta_V^ren + (i/hbar)*Omega_J^R","source_explicit_example":"trivial U(1) over Minkowski spacetime; Lorenz gauge; no matter","status":"finite algebraic pilot certified; curved continuum and renormalized quantum bridges open","tstar_flat_sectors":3,"u1_bundle_for_source_matched_pilot":"trivial sector a=0","zero_boundary_current":"deta=0 implies J=Omega=0 and the ordinary local QME"}
~~~

## 15. Certificate record

Script scripts/737_causal_cylinder_bv_bfv_pilot.py is the independent
standard-library certificate.  It reports computed/static checks separately
from sourced/written assertions, emits the canonical payload hash and common
semantic identifier, and derives EXIT C rather than hard-coding it.

The final clean run returned **13/13 computed/static checks and 6/6
sourced/written assertions**, with:

- result: EXIT C;
- common semantic ID: sc737-d2b7e4ce7b487bb36601;
- payload SHA-256:
  d2b7e4ce7b487bb36601cec7974ef6afa86bf2a99f79946dde386c3ddf78e097;
- script SHA-256:
  00678b2a3a0c9bfe73ae6de9314af540aa85759b55bc4c8d2f4aeec1e271f662.
