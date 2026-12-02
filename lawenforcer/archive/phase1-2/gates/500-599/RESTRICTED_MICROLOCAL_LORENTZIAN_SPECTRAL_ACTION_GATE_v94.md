# Restricted microlocal Lorentzian spectral-action gate

## Registration

**Gate 597 -- 2026-08-14**  
**Status at registration:** preregistered before execution of
scripts/597_restricted_microlocal_lorentzian_spectral_action.py.  
**Scope:** a deliberately restricted, four-dimensional Lorentzian **base-EFT**
question on \(X\).  This gate does not evaluate the pseudo-Riemannian metric
fibre, the full configuration space \(Y\), or an absolute trace over either.

The question is whether the programme's surviving two-derivative, gauge-fixed
base EFT lies in a presently proved microlocal complex-power theorem strongly
enough to define a Lorentzian spectral-action density and recover its local
Einstein and Yang--Mills terms.

The certificate registered below will be written and run only after this
registration is fixed.  Operator-theoretic and microlocal theorems will be
reported as sourced assertions, not simulated by finite arithmetic.

## 1. Fixed programme target

Let \(\mathfrak B_{\mathrm{adm}}\) denote the admissible background class fixed
by Gate 255: \(X\) is smooth, oriented, time-oriented, spin and globally
hyperbolic without timelike boundary; background perturbations are
space-compact relative to the selected vacuum; de Donder/Lorenz-type gauges
are used; and only the two-derivative free Hessian is placed in the propagator.

On a background \(b\in\mathfrak B_{\mathrm{adm}}\), distinguish:

1. the scalar test operator
   \[
      P_{\mathrm{sc}}=\Box_g+m^2
   \]
   on the canonical scalar \(L^2(X,d\mathrm{vol}_g)\);
2. the finite matrix of gauge-fixed boson and ghost Hessian blocks
   \(P_{\mathrm{BV},b}\), whose principal symbol is
   \(g^{\mu\nu}\xi_\mu\xi_\nu\mathbf 1\);
3. the matter operator \(P_{D,A}=-\not D_A^{\,2}\) on a finite-rank Clifford
   module over \(X\); and
4. the formal graded trace/supertrace that would be required if one tried to
   build the action from the complete gauge-fixed BV complex.

Normal hyperbolicity, Green hyperbolicity and existence of retarded/advanced or
Hadamard propagators are not, by definition, essential self-adjointness on
spacetime \(L^2\), a uniform Feynman resolvent estimate, or a complex-power
functional calculus.

The fibre operator of Gates 587 and 591 is outside this list.  In particular,
an auxiliary polarized fibre realization must not be inserted into any base
trace in this gate.

## 2. Registered literature boundary

The evaluation must distinguish the following three theorem levels.

### L1 -- published scalar theorem

Dang--Wrochna's published theorem concerns the scalar wave/Klein--Gordon
operator on an even-dimensional globally hyperbolic, non-trapping Lorentzian
scattering space, with an ultrastatic complete case also covered.  It uses the
closed self-adjoint scalar operator and the \(i\varepsilon\) resolvent
prescription.  The object produced is the on-diagonal kernel, hence a local
trace density.  Its meromorphic residues and the corresponding restricted
Schwartz functional-calculus expansion are to be recorded with all background,
mass, regulator and cutoff hypotheses.

### L2 -- possible systems/Dirac extensions

A finite-rank normally hyperbolic system with scalar principal symbol is not to
be declared covered merely because the scalar Hadamard recursion looks the
same.  A separate theorem must supply a Hilbert structure, a closed operator,
resolvent estimates uniform in the spectral parameter, and a diagonal
complex-power construction.

The 2024 Dang--Vasy--Wrochna preprint for
\(P=-\not D^{\,2}\) on small non-trapping scattering perturbations of Minkowski
space is to be assessed separately and labelled as a preprint.  Its precise
smallness/decay, auxiliary positive fibre product, possible non-self-adjointness,
resonance-contour and residue statements may not be enlarged to generic
\(\mathfrak B_{\mathrm{adm}}\), to all BV blocks, or to the full Standard Model.

### L3 -- local Hadamard-parametrix residue

The local dynamical-residue/Hadamard-parametrix construction is to be separated
from complex powers of a global closed operator.  It can support local invariant
densities without a global Feynman condition, but it is not by itself a spectrum,
an absolute trace, or a determinant.

## 3. Preregistered hypothesis matrix

The final matrix must give one of **PROVED**, **CONDITIONAL**, **PLAUSIBLE
EXTENSION**, **OPEN**, or **INAPPLICABLE** for every row and must state which
operator each entry concerns.

| ID | Hypothesis or bridge | Required evidence |
|---|---|---|
| H1 | Four-dimensional even Lorentzian base | Programme definition of \(X\) |
| H2 | Normal/prenormal hyperbolicity | Principal-symbol audit of the two-derivative Hessians |
| H3 | Closed domain and essential self-adjointness | A theorem for the actual operator and named background class; not causal well-posedness alone |
| H4 | Allowed asymptotics/non-trapping | Lorentzian-scattering, ultrastatic, or compact-perturbation hypotheses mapped to \(\mathfrak B_{\mathrm{adm}}\) |
| H5 | Feynman prescription | Uniform wavefront/resolvent control for \(P-z\), including the order of the \(\varepsilon\downarrow0\) limit |
| H6 | Finite-rank system/Dirac square | Direct theorem, or else an explicitly unproved extension |
| H7 | BRST/gauge reduction | A common graded calculus, doublet cancellation and gauge-fixing independence |
| H8 | Trace density | Existence and meromorphic continuation of the diagonal kernel |
| H9 | Global trace or determinant | Trace-class/integrability theorem, not the fibrewise diagonal trace notation |
| H10 | Yang--Mills coefficient | The four-dimensional \(a_4/u_2\) twisting-curvature-square term with phase, trace and normalization matched |
| H11 | Full multi-time \(Y\) | Forbidden in this gate; Gates 587/591 and contract S0/S1/S3 remain controlling |

## 4. Preregistered tests

### T0 -- scope and source audit

Check the contract rows S0-KREIN, S1-SA and S3-LOR; Gates 587 and 591; the
base causal/Hadamard and local-renormalization gates; the relative-vacuum
selection; and the current fixed-domain local \(a_4\) calculation.  Record
primary sources with stable DOI or arXiv links.

**Kill K0:** treating a local base result as a repair of the physical fibre
Krein--Dirac problem.

### T1 -- scalar theorem mapping

Map the hypotheses of the published Dang--Wrochna theorem to
\(P_{\mathrm{sc}}\).  Introduce a restricted class
\(\mathfrak B_{\mathrm{DW}}\subseteq\mathfrak B_{\mathrm{adm}}\) only if every
extra asymptotic, completeness, non-trapping, domain and prescription
hypothesis is stated.  Determine whether the programme has proved that all,
some, or no admissible backgrounds lie in that class.

**Kill K1:** inferring essential self-adjointness from global hyperbolicity,
geodesic completeness or normal hyperbolicity alone.

### T2 -- matrix and Dirac bridges

Separate:

- the theorem directly proved for a scalar wave operator;
- a plausible finite-rank scalar-principal-symbol extension;
- the direct but narrower twisted-Dirac-square preprint; and
- the unproved graded BV super-operator.

**Kill K2:** silently replacing \(\Box_g\) by the complete gauge-fixed matrix
Hessian.  
**Kill K3:** silently replacing a theorem about \(-\not D^2\) by one about the
first-order Lorentzian Dirac operator.

### T3 -- causal and Feynman prescriptions

Compare the programme's retarded/advanced Green maps and Hadamard two-point
functions with the \(i\varepsilon\) boundary value of a closed spacetime
operator.  Equality is accepted only on a class for which the uniform Feynman
resolvent theorem is available.

**Kill K4:** identifying Hadamard with global resolvent complex power
without a comparison theorem.

### T4 -- BRST and gauge reduction

Check whether the literature theorem acts on the repaired BV complex, whether
a supertrace is defined, and whether BRST doublets cancel without a gauge
anomaly.  Gauge covariance of a single twisted Dirac density is not a proof of
gauge-fixing independence of a full Hessian supertrace.

**Kill K5:** using classical BV closure as an analytic supertrace theorem.

### T5 -- density, trace and relative action

Keep separate:

\[
  x\longmapsto \operatorname{tr}_{E}K_\alpha(x,x),\qquad
  \int_X\operatorname{tr}_{E}K_\alpha(x,x)d\mathrm{vol}_g,\qquad
  \operatorname{Tr}((P-i\varepsilon)^{-\alpha}).
\]

The first is local.  The second and third require independent convergence or
relative trace-class control on noncompact \(X\).

**Kill K6:** calling an on-diagonal trace density an absolute global trace.

### T6 -- local residues and the Yang--Mills coefficient

In four dimensions, track the orders
\(\Lambda^4,\Lambda^2,\Lambda^0\).  Determine which published theorem computes
the scalar \(u_0,u_1,u_2\), which Dirac result computes only the
\(a_2/u_1\)-level twisting contraction, and whether any cited Lorentzian theorem
actually proves the \(F_{\mu\nu}F^{\mu\nu}\) coefficient for the programme's
Pati--Salam module.  Recompute the already established Euclidean/Wick local
coefficient exactly, but do not transfer it across signatures without a theorem.

**Kill K7:** reading a term linear in the Clifford contraction of twisting
curvature as the quadratic Yang--Mills term.  
**Kill K8:** declaring the \(a_4\) coefficient proved from a remainder
\(O(\Lambda^0)\).

### T7 -- contract and ledger effect

State whether S1-SA, S2-LOCAL or S3-LOR changes, and whether any input is
removed rather than merely exchanged for a narrower background assumption.
The gate note itself will not edit any contract, ledger, monolith or overview.

## 5. Preregistered exits

### EXIT B -- restricted full base-EFT theorem

The complete two-derivative base BV/Dirac system has a common restricted
Lorentzian functional calculus, BRST-compatible local supertrace density and a
proved \(a_4\) Yang--Mills coefficient.

### EXIT R -- restricted scalar or single-operator density only

At least one named base operator has a valid theorem on a strict restricted
background class, but the matrix/BV, BRST, global-trace or Yang--Mills bridge
remains open.

### EXIT N -- no applicable base theorem

Even the scalar test sector cannot be placed under a present theorem without
an unproved hypothesis.

### EXIT F -- certificate/source failure

A registered static, arithmetic or source-boundary check fails.

## 6. Hard stop

No outcome of this gate licenses a spectral action on the full multi-time
\(Y\), a spectrum of the physical fibre Dirac expression, or an absolute trace
over the continuous metric fibre.  If the theorem reaches only an on-diagonal
density on \(X\), the evaluation stops at that density.

## 7. Evaluation and result

**Execution:** 2026-08-14, using the workspace Python environment.  
**35/35 computed checks passed; eight analytic/microlocal statements were
reported separately as sourced assertions.**

**VERDICT: EXIT R -- RESTRICTED SCALAR/SINGLE-DIRAC-SQUARE LOCAL DENSITY
ONLY; FULL BV SUPERTRACE, GLOBAL TRACE, AND LORENTZIAN YANG--MILLS
\(a_4\) REMAIN OPEN.**

The positive result is genuine but narrow.  There is now a rigorous route to a
Lorentzian on-diagonal spectral density for a scalar base operator on a strict
background subclass, and a 2024 preprint proves a related result for one
Dirac-square operator on an even narrower scattering class.  Neither result is
a theorem for the programme's complete gauge-fixed Hessian, a BRST supertrace,
an absolute trace on noncompact \(X\), or the multi-time geometry \(Y\).

### 7.1 Sharp published scalar theorem

Let \(\mathfrak B_{\mathrm{DW}}\) be the part of
\(\mathfrak B_{\mathrm{adm}}\) for which \(X\) is, in addition, either:

1. a globally hyperbolic, non-trapping Lorentzian scattering space in the
   sense used by Dang--Wrochna; or
2. a complete ultrastatic spacetime \(X=\mathbb R\times\Sigma\) with
   \(g=dt^2-h\).

The inclusion
\(\mathfrak B_{\mathrm{DW}}\subset\mathfrak B_{\mathrm{adm}}\) is an imposed
restriction, not a result of Gate 255.  In particular, space-compact
perturbations in Gate 255 need not have the scattering asymptotics or
non-trapping property required here.

For the scalar wave operator \(P_{\mathrm{sc}}=\Box_g\), the published
Dang--Wrochna theorem gives:

- essential self-adjointness on the canonical scalar spacetime \(L^2\) in
  the named classes;
- for every \(\varepsilon>0\), a functional-calculus definition of
  \((P_{\mathrm{sc}}-i\varepsilon)^{-\alpha}\);
- a well-defined diagonal kernel for \(\operatorname{Re}\alpha>2\) in four
  dimensions;
- meromorphic continuation of that diagonal density with positive poles at
  \(\alpha=2,1\); and
- at \(\alpha=1\), the local scalar-curvature residue, with the stated
  Lorentzian phase and the limit taken after the residue.

For \(P_{\mathrm{sc}}=\Box_g+m^2\), \(m>0\), their spectral-action theorem
gives the first three local terms of
\[
 f((P_{\mathrm{sc}}+i\varepsilon)/\Lambda^2)(x,x)
\]
at orders \(\Lambda^4,\Lambda^2,\Lambda^0\), expressed through scalar
Hadamard coefficients \(u_0,u_1,u_2\).  This requires the paper's restricted
Schwartz class: the Fourier transform of \(f\) is supported in the positive
half-line.  It is not the unrestricted positive cutoff normally used in a
compact Riemannian spectral action.  The regulator, mass and order of the
\(\varepsilon\downarrow0\) limit are part of the theorem.

Wrochna--Zeitoun give a useful sufficient model for the two analytic legs.
They take
\[
 X=\mathbb R\times\Sigma,\qquad
 g_0=\beta(y)^2dt^2-h,
\]
with \((\Sigma,h)\) complete, \(\beta\) uniformly bounded above and away from
zero, \(g-g_0\) compactly supported in spacetime, and both \(g_0\) and \(g\)
globally hyperbolic.  On that class the scalar wave operator is essentially
self-adjoint and its resolvent has the required uniform Feynman wavefront
control.  Their own stated spectral-density corollary has a dimension
restriction, so in four dimensions this model is used here for the
ESA/Feynman hypotheses, not silently as an independent four-dimensional
spectral-action theorem.

This restriction is necessary.  Normal hyperbolicity and global hyperbolicity
give the causal Cauchy theory but not spacetime-\(L^2\) essential
self-adjointness.  Kamiński supplies an explicit globally hyperbolic and
geodesically complete counterexample for the minimally coupled
Klein--Gordon operator.

### 7.2 Causal Hadamard data are not yet the same construction

Gate 255 proves retarded/advanced Green maps and Hadamard two-point functions
for the retained finite-rank EFT complex on every admissible background.  The
published complex-power theorem needs more: a closed spacetime operator and
resolvent estimates uniform in the spectral parameter along the contour used
to define complex powers.  Thus:

\[
\text{Green/Hadamard well-posedness}
\;\not\Rightarrow\;
\text{global \(L^2\) complex powers}.
\]

On \(\mathfrak B_{\mathrm{DW}}\), the scalar theorem supplies the missing
Feynman-resolvent leg for \(P_{\mathrm{sc}}\).  No comparison theorem in the
programme supplies it for every block of \(P_{\mathrm{BV},b}\) on generic
\(\mathfrak B_{\mathrm{adm}}\).

There is, however, a useful local route.  Dang--Wrochna show that the global
complex powers in their dynamical-residue formula can be replaced by a local
complex Hadamard parametrix.  That weaker local analogue does not require the
global Feynman condition and holds generally.  It fits the logic of Gates
255--256 well: it can define and compare local invariant counterterm
densities.  What it does not provide is a spectrum, a closed-operator
functional calculus, a determinant, or an absolute trace.

### 7.3 Scalar theorem, plausible systems extension, and direct Dirac preprint

These three levels must remain separate.

1. **Direct published result.**  The 2025 JEMS theorem is for the scalar
   wave/Klein--Gordon operator.  The paper explicitly says that it does not
   treat functions of Dirac operators or the generalizations needed for the
   whole Standard Model in Lorentzian signature.
2. **Plausible but unproved bridge.**  The programme's gauge-fixed boson and
   ghost blocks are finite-rank normally hyperbolic systems with scalar
   principal symbol.  Their local Hadamard recursions strongly suggest a
   vector-bundle extension, but that observation does not prove a common
   closed domain, essential self-adjointness, uniform resolvent estimates or
   complex powers for the matrix operator.
3. **Direct but narrower preprint.**  Dang--Vasy--Wrochna study
   \(P=-\not D^2\) on a Clifford module over a small/non-trapping Lorentzian
   scattering perturbation of Minkowski space.  Their auxiliary positive
   bundle product need not make \(P\) self-adjoint; instead they prove a
   meromorphic resolvent with only finite-multiplicity resonances in the
   relevant strip and define complex powers by a contour avoiding those
   resonances.  The contour ambiguity is finite-rank smoothing and does not
   affect the local residues.  This is arXiv:2412.12714v1, a preprint, and its
   smallness, decay and non-trapping hypotheses are essential.

The third item is real progress toward the programme's matter operator
\(-\not D_A^2\), but it is not a result about the first-order Dirac operator,
the full BV Hessian, a generic admissible background, or the fibre Dirac
expression of Gate 591.

### 7.4 Final hypothesis matrix

| ID | Operator/scope | Status | Reason |
|---|---|---|---|
| H1 | Four-dimensional Lorentzian \(X\) | **PROVED** | Fixed by the programme |
| H2 | Two-derivative \(P_{\mathrm{BV},b}\), \(D_A\) | **PROVED** | Normal/prenormal hyperbolicity on the common test domain |
| H3a | \(P_{\mathrm{sc}}\) on \(\mathfrak B_{\mathrm{DW}}\) | **CONDITIONAL** | ESA is a theorem once the extra background class is imposed |
| H3b | Generic matrix \(P_{\mathrm{BV},b}\) on \(\mathfrak B_{\mathrm{adm}}\) | **OPEN** | Causal well-posedness is not spacetime-\(L^2\) ESA |
| H4 | Scattering/ultrastatic/non-trapping background | **CONDITIONAL** | Strict extra input; not derived from Gate 255 |
| H5 | Uniform Feynman resolvent | **CONDITIONAL** | Proved for the named restricted scalar classes, not the generic BV matrix |
| H6a | Finite matrix scalar-principal-symbol extension | **PLAUSIBLE EXTENSION** | Hadamard recursion is available; global systems calculus is not |
| H6b | \(P=-\not D_A^2\) | **CONDITIONAL** | Direct 2024 preprint on the small non-trapping scattering class |
| H7 | BRST-reduced graded supertrace | **OPEN** | No common calculus, doublet-cancellation or gauge-fixing-independence theorem |
| H8 | On-diagonal trace density | **CONDITIONAL** | Scalar published theorem and narrower Dirac preprint |
| H9 | Global trace/determinant on \(X\) | **OPEN** | No trace-class or spacetime-integrability result |
| H10 | Lorentzian Pati--Salam \(F^2\) coefficient | **OPEN** | The needed four-dimensional twisted \(a_4/u_2\) calculation is not stated |
| H11 | Full multi-time \(Y\) | **INAPPLICABLE** | Outside this gate; S0/S1/S3 and Gate 591 control |

### 7.5 Why the Yang--Mills coefficient is not yet obtained

In four dimensions, the spectral-action orders are exactly
\[
 \Lambda^4,\qquad\Lambda^2,\qquad\Lambda^0.
\]
The Yang--Mills density is quadratic in twisting curvature and lives at the
\(a_4/u_2\), or \(\Lambda^0\), level.

The Dang--Vasy--Wrochna theorem explicitly evaluates the residue one level
earlier:
\[
 \operatorname*{res}_{\alpha=1}
 \operatorname{tr}_{E}(P-i\varepsilon)^{-\alpha}(x,x),
\]
which contains scalar curvature and the Clifford contraction of twisting
curvature.  For an ordinary gauge twist, the full spin trace of the term
linear in \(F_{\mu\nu}\) vanishes because
\(\operatorname{tr}_{S}(\gamma^\mu\gamma^\nu)\) is symmetric while
\(F_{\mu\nu}\) is antisymmetric.  In any case, a term linear in \(F\) is not
the quadratic Yang--Mills invariant.

Remark 5.8 of that preprint gives a small-parameter expansion only up to a
remainder \(O(h^{-n+4})\).  In \(n=4\), that is precisely \(O(h^0)\), the
order at which \(F^2\) occurs.  A remainder at that order is not a computation
of its coefficient.

The existing Gate 270 arithmetic remains exact:
\[
 (4\pi)^{-2}\frac{180(-2)+30(4)}{360}
 =-\frac1{24\pi^2},
\]
the Pati--Salam Dynkin indices are
\[
 I_{SU(4)}=I_{SU(2)_L}=I_{SU(2)_R}=2,
\]
and hence the local Euclidean/Wick density gives
\[
 \frac{\mathcal M_\chi}{12\pi^2}\sum_i F_i^2,
 \qquad
 g_i^{-2}=\frac{\mathcal M_\chi}{3\pi^2}.
\]
Gate 597 recomputed all three identities exactly.  What remains open is the
analytic theorem transporting the \(a_4\) coefficient, its Lorentzian phase
and its regulator prescription into the restricted Lorentzian
Dirac-square density.

### 7.6 BRST and gauge reduction

The repaired classical BV action satisfies the classical master equation, and
Gate 255 supplies BRST-compatible causal/Hadamard data.  Gate 256 deliberately
keeps the quantum BRST Ward identity conditional on anomaly cancellation.
None of the cited complex-power papers defines the graded complex powers of
the programme's full gauge-fixed BV operator or proves:

- a common domain and contour for all field, ghost and nonminimal blocks;
- cancellation of BRST doublets in the diagonal supertrace;
- independence of gauge-fixing parameters; or
- compatibility of the spectral density with the quantum Ward identity.

A fibrewise trace of a single twisted Dirac density is gauge invariant after
the usual finite internal trace, but that is not a BRST-reduced supertrace of
the full Hessian.

### 7.7 Density is not a global trace

The theorem constructs
\[
 x\longmapsto
 \operatorname{tr}_{E}K_\alpha(x,x).
\]
On noncompact \(X\), neither
\[
 \int_X\operatorname{tr}_{E}K_\alpha(x,x)\,d\mathrm{vol}_g
\]
nor the operator trace
\[
 \operatorname{Tr}(P-i\varepsilon)^{-\alpha}
\]
follows without an integrability or trace-class theorem.  Compact support of a
local coefficient can make a **relative local coefficient integral** finite;
it does not by itself make the global resolvent difference trace class.

Thus S3-LOR is untouched.  This gate strengthens the local, density-valued
relative-vacuum formulation; it does not reinstate an absolute spectral
action.

### 7.8 Contract and ledger effect

- **S0-KREIN:** unchanged.  No fibre operator enters this gate.
- **S1-SA:** unchanged globally.  For the isolated scalar operator on
  \(\mathfrak B_{\mathrm{DW}}\), essential self-adjointness and the Feynman
  prescription become theorem consequences of the stricter background
  hypothesis.  This is a conditional discharge, not removal of the programme
  input.
- **S2-LOCAL:** the Euclidean/Wick \(a_{2n}\) and Yang--Mills statement is
  unchanged.  A future propagation may add a separate conditional statement
  for the directly Lorentzian scalar density; it must not claim a Lorentzian
  Yang--Mills coefficient.
- **S3-LOR:** unchanged.  Local analytic continuation does not construct a
  general absolute trace.

No ledger input is reduced unconditionally.  In the restricted scalar
subsector, AX-SA is replaced by the new input
\(b\in\mathfrak B_{\mathrm{DW}}\); the programme has not derived that
background condition.

### 7.9 Best next theorem

The most economical next analytic target is a **four-dimensional twisted
Dirac \(a_4\) completion** of arXiv:2412.12714:

> Under Definition 5.3's small/non-trapping Lorentzian scattering hypotheses,
> extend the diagonal expansion of
> \(f(h(-\not D_A^2+i\varepsilon))\) through the full \(h^0\) term for a
> finite-rank unitary twist; prove contour independence of that coefficient,
> control the \(\varepsilon\downarrow0\) limit, and show that the
> \(F_{\mu\nu}F^{\mu\nu}\) term, with the stated Lorentzian phase and cutoff
> moment, matches the local coefficient used in Gate 270.

That theorem is narrow enough to be realistic, directly targets H10, and does
not require solving the whole BV problem at once.  The next layer would then
be a finite-rank normally-hyperbolic **BV supertrace theorem** on one common
restricted background class, with BRST-doublet cancellation and
gauge-fixing independence proved under a vanishing anomaly class.

An alternative, more local route is to formulate the \(u_2\) calculation
entirely with the complex Hadamard parametrix inside the causal
renormalization framework.  That may reach the same local Yang--Mills density
without first constructing a global trace, but it must be advertised as a
local renormalized Lagrangian theorem rather than a global spectral action.

### 7.10 Execution note

The first execution returned 32/35 and the second 34/35 because three static
source needles did not ignore LaTeX delimiters and line breaks.  Those needles
were narrowed to unchanged structural phrases.  No theorem hypothesis,
arithmetic identity, applicability status, kill rule, hard stop or exit was
changed.

## 8. Primary sources

- Nguyen Viet Dang and Michał Wrochna, *Complex powers of the wave operator
  and the spectral action on Lorentzian scattering spaces*, Journal of the
  European Mathematical Society 27 (2025), 971--1054,
  [doi:10.4171/JEMS/1389](https://doi.org/10.4171/JEMS/1389).
- Nguyen Viet Dang and Michał Wrochna, *Dynamical residues of Lorentzian
  spectral zeta functions*, Journal de l'École polytechnique -- Mathématiques
  9 (2022), 1245--1292,
  [doi:10.5802/jep.205](https://doi.org/10.5802/jep.205).
- Michał Wrochna and Ruben Zeitoun, *The wave resolvent for compactly
  supported perturbations of static spacetimes*,
  [arXiv:2204.08767](https://arxiv.org/abs/2204.08767),
  [doi:10.1007/978-3-031-24311-0_1](https://doi.org/10.1007/978-3-031-24311-0_1).
- Wojciech Kamiński, *Non-self-adjointness of the Klein--Gordon operator on a
  globally hyperbolic and geodesically complete manifold: an example*,
  Annales Henri Poincaré 23 (2022), 4409--4427,
  [doi:10.1007/s00023-022-01201-0](https://doi.org/10.1007/s00023-022-01201-0).
- Nguyen Viet Dang, András Vasy and Michał Wrochna, *Dirac operators and local
  invariants on perturbations of Minkowski space*,
  [arXiv:2412.12714v1](https://arxiv.org/abs/2412.12714).  This item is a
  preprint and is labelled as such throughout this gate.

## Reproducibility

Run:

    python scripts/597_restricted_microlocal_lorentzian_spectral_action.py

The certificate recomputes the four-dimensional order and Yang--Mills
normalization arithmetic exactly, audits the programme scope statically, and
prints the final applicability matrix.  It does not numerically imitate any
functional-analytic or microlocal theorem.
