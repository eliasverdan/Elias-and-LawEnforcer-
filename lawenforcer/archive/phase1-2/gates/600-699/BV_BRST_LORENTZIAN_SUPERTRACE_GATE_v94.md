# BV/BRST Lorentzian supertrace gate

## Registration

**Gate 600 -- 2026-08-14**

**Status at registration:** preregistered before any Gate 600 certificate was
created or executed.

**Dependency status:** waiting for the final Gate 599 exit.  The path
`scripts/600_bv_brst_lorentzian_supertrace.py` must not be created or run until
that result is frozen.

**Scope:** the two-derivative, finite-rank, gauge-fixed base-spacetime BV
complex.  This gate does not test an absolute trace on noncompact spacetime,
the curved metric fibre, the multi-time space \(Y\), or a new microscopic
origin for the local EFT.

Gate 597 left the full finite-matrix Lorentzian BV supertrace open.  Gate 599
tests the prerequisite one-operator statement for the twisted fermion square.
Gate 600 asks a strictly stronger question: can the gauge, ghost, nonminimal
auxiliary and fermion-square blocks all be placed in **one named restricted
background/domain/resolvent class**, with the correct Gaussian weights, and can
BRST cancellation and gauge-fixing independence then be proved rather than
assumed?

The disclosed prior is that a useful local \(\xi=1\) cancellation lemma may
survive, but the standard order-zero Nakanishi--Lautrup field, nonminimal
\(\xi\ne1\) gauge operator and chiral determinant phase make a literal common
calculus unlikely.  That prior is not the verdict.  The frozen tests and
primary sources below decide the gate.

## 1. Gate 599 dependency branches

The Gate 600 evaluation is branch-aware and uses Gate 599's exact exits.

| Gate 599 exit | Gate 600 action |
|---|---|
| **EXIT A** | The twisted Dirac-square \(h^0=a_4/u_2\) bridge is available on its exact small, decaying, non-trapping Lorentzian scattering class.  Run the full common-calculus audit on the intersection class defined below. |
| **EXIT C** | Carry the extra contour/renormalization datum into every block.  Gate 600 cannot claim an unconditional common theorem unless the datum is common, BRST compatible and gauge-fixing compatible. |
| **EXIT L** | The fermion input is only formal/local at \(u_2\).  Gate 600 may audit a formal/local BRST cancellation statement, but **EXIT A** below is unavailable. |
| **EXIT N** | The frozen fermion target already fails.  Record dependency obstruction; do not infer a full BV theorem from boson/ghost data. |
| **EXIT X** | Stop for source/certificate failure.  No Gate 600 analytic exit is licensed. |

No Gate 600 script may be written merely because the Gate 599 preregistration
exists.  Its **final** exit is the trigger.

## 2. Frozen field inventory and decisive stencil

Let \(E_{\mathrm{BV},2}\to X\) be the repaired two-derivative field, ghost and
nonminimal bundle of Gates 254--255 after the below-cutoff trace mode is
removed.  It contains the gauge-fixed tetrad/metric, local Lorentz and compact
\(K\) gauge sectors, their Faddeev--Popov ghosts and one nonminimal pair
\((\bar C,B)\) per local gauge sector.  The retained fermion bundle contains
three complex Weyl \(\mathbf{16}\) multiplets and one vectorlike complex Dirac
\(\mathbf{45}\).

The compact-\(K\) Yang--Mills sector is the **necessary decisive stencil**:

\[
 E_{600}^{K}=E_A^{\bar0}\oplus E_c^{\bar1}\oplus
 E_{\bar c}^{\bar1}\oplus E_B^{\bar0}\oplus E_\chi^{\bar1}
 \oplus E_\psi^{\bar1}.
\]

Failure already on this stencil kills a theorem for the full repaired BV
bundle.  Success on the stencil alone is only a partial lemma: **EXIT A**
requires the same hypotheses for the finite direct sum of all three local
gauge sectors.  Gauge-covariant physical scalar blocks may be appended only
after the common calculus is proved; they cannot repair a failure of the
gauge/ghost/nonminimal stencil.

Antifields are sources in the gauge-fixed BV formalism and are not silently
counted as independent Gaussian integration variables.  Adding their Hessian
determinants would double the complex and is forbidden.

## 3. Frozen common background, domain and resolvent target

For a positive common theorem define

\[
 \mathfrak B_{600}
 =\mathfrak B_{599}\cap\mathfrak B_{\mathrm{adm}}
  \cap\mathfrak B_{\mathrm{BV,res}},
\]

where:

1. \(\mathfrak B_{599}\) is **exactly** Gate 599's small, decaying,
   non-trapping, globally hyperbolic Lorentzian scattering class for the
   unitary twisted Dirac square; it is not enlarged by analogy;
2. \(\mathfrak B_{\mathrm{adm}}\) is the Gate 255 oriented, time-oriented,
   spin, globally hyperbolic, no-timelike-boundary EFT class, restricted to
   smooth backgrounds solving the repaired classical equations to the EFT
   order used;
3. all gauge and matter backgrounds obey the same scattering decay and
   smallness requirements needed by the actual resolvent theorems;
4. the faithful Pati--Salam sector and determinant-line trivialization of
   Gates 257--258 are fixed; different ADE/Wilson sectors are not summed;
5. the scattering boundary is an asymptotic compactification, not an
   unregistered physical timelike boundary, and the falloff kills the BRST
   flux and every integration-by-parts boundary term used in the proof.

The common invariant test core is

\[
 \mathcal D_0=\Gamma_c^\infty(X,E_{600})
 =\bigoplus_j\Gamma_c^\infty(X,E_j).
\]

Merely writing this algebraic direct sum is not a common analytic theorem.
All of C1--C8 are required:

| ID | Common-calculus requirement |
|---|---|
| C1 | Every differential block has a named closed realization on one declared scattering \(L^2\)/Sobolev scale, with \(\mathcal D_0\) as a common core or with explicitly compatible block cores. |
| C2 | The gauge, ghost and fermion-square realizations obey resolvent estimates in one common open spectral region. |
| C3 | One contour \(\Gamma\), one \(i\varepsilon\) convention, one order of limits and one cutoff class are admissible for the finite direct sum. |
| C4 | The union of block resonances is avoided, and any contour deformation is tracked block by block rather than discarded as ``smoothing''. |
| C5 | The BRST differential \(Q\) is closable on these domains and preserves the common core, graph domains and asymptotic conditions. |
| C6 | The required resolvents/complex powers intertwine with \(Q\) on paired blocks. |
| C7 | The on-diagonal kernels have a common local asymptotic order convention through \(h^0\). |
| C8 | The order-zero auxiliary sector is either treated by a proved mixed-order calculus or eliminated by an exact Schur complement with its determinant, measure and normalization recorded separately. |

Normal or Green hyperbolicity and existence of Hadamard parametrices do not by
themselves imply C1--C8.

## 4. Frozen block and differential-order audit

On the compact gauge stencil, the background-covariant \(R_\xi\) Hessian has
the schematic principal part

\[
 (P_A^{(\xi)})_\mu{}^\nu
 =-\delta_\mu{}^\nu\nabla_A^2
   +(1-\xi^{-1})\nabla_{A\mu}\nabla_A^\nu
   +\text{lower-order curvature and background terms},
\]

while

\[
 P_{\mathrm{gh}}=-\nabla_A^2+\text{lower-order terms}.
\]

At \(\xi=1\), \(P_A^{(1)}\) is a minimal scalar-principal second-order
system.  At \(\xi\ne1\), its principal symbol is nonminimal.  A theorem for
scalar-principal normally hyperbolic systems at \(\xi=1\) cannot prove
gauge-parameter independence by itself.

For gauge-fixing fermion

\[
 \Psi_\xi=\int_X\bar c\bigl(G(A)+\tfrac\xi2 B\bigr),
\]

the retained \((A,B)\) Hessian has the mixed-order form

\[
 H_{AB}^{(\xi)}=
 \begin{pmatrix}
 P_A^{(0)} & G^*\\
 G & \xi\mathbf1
 \end{pmatrix}.
\]

Thus the Nakanishi--Lautrup block \(P_B=\xi\mathbf1\) is order zero, and the
off-diagonal entries are first order.  It is not another normally hyperbolic
second-order block.  The following two branches are mutually exclusive:

- **B-retained:** prove a mixed/Douglis--Nirenberg-type Lorentzian closed-domain
  and common-contour theorem for \(H_{AB}^{(\xi)}\);
- **B-eliminated:** take the exact Schur complement, obtain
  \(P_A^{(\xi)}\), and keep the ultralocal \((\det\xi)^{-1/2}\) normalization
  separate.  This is a valid reduced formulation if justified, but it is not a
  literal common second-order calculus including \(B\).

For the fermions set

\[
 P_{\chi_i,+}=D_{\chi_i,+}^{\dagger}D_{\chi_i,+},
 \qquad
 P_\psi=-D_\psi^2,
\]

with the actual Gate 599 Lorentzian realization replacing this Euclidean
notation where required.  Squaring controls only the even/modulus part of the
fermion determinant.  The chiral determinant-line/eta phase remains separate.

## 5. Exact one-loop weights -- not just \((-1)^{\mathrm{gh}}\)

Two trace constructions are frozen as logically distinct.

1. Gate 270 and Gate 599 compare a **fermionic spectral-triple trace** of a
   matter Dirac square.  Its heat coefficient is used as a classical bosonic
   spectral-action density.  The matter representation supplies the finite
   internal trace, but this construction is not a Gaussian integral over that
   fermion and it contains no gauge-fixing, ghost or \(B\)-field determinant.
2. Gate 600 tests the **gauge-fixed BV Hessian superdeterminant**, i.e. a
   one-loop induced effective action.  Its coefficients are fixed by the
   statistics, real/complex nature and squaring convention of every integrated
   fluctuation block.

The same universal local \(F^2\) polynomial can occur in both calculations
without making their normalization, cutoff moment or physical interpretation
the same.  In particular, a Gate 270 classical spectral-action coefficient is
not automatically a Gate 600 one-loop beta-function coefficient.  Any equality
between them requires a separate induced-action/matching theorem.

The frozen weighted trace is defined from the Gaussian integral, with
\(\Gamma^{(1)}=-\log Z^{(1)}\).  For a common test function \(f\),

| Gaussian variable | \(Z^{(1)}\) determinant power | weight in \(\Gamma^{(1)}\) on the stated second-order trace |
|---|---:|---:|
| one real bosonic gauge block | \((\det P_A)^{-1/2}\) | \(+\tfrac12\) |
| one complex FP pair \((\bar c,c)\) | \(\det P_{\rm gh}\) | \(-1\) |
| one real bosonic \(B\) block, if block-diagonalized legitimately | \((\det P_B)^{-1/2}\) | \(+\tfrac12\) |
| one complex Dirac fermion | \(\det D\) | \(-\tfrac12\) on the full Dirac square, plus a separate phase |
| one complex Weyl fermion | determinant-line section \(\det D_+\) | \(-\tfrac12\) on \(D_+^\dagger D_+\), plus a separate phase |
| the same Weyl fermion represented on a doubled full Dirac bundle | same section | \(-\tfrac14\) on the doubled square, plus a separate phase |

Accordingly, in the chiral-square convention the programme's schematic even
one-loop density is

\[
 \begin{split}
 \operatorname{STr}_{1\ell} f(P)
 ={}&\frac12\sum_{s\in\{\mathrm{Diff,Lor},K\}}
       \operatorname{tr} f(P_{A_s})
 -\sum_s\operatorname{tr} f(P_{{\rm gh},s})\\
 &+\frac12\sum_s\operatorname{tr} f(P_{B_s})
 -\frac12\sum_{i=1}^{3}\operatorname{tr}_{S^+\otimes\mathbf{16}}
       f(P_{\chi_i,+})
 -\frac12\operatorname{tr}_{S\otimes\mathbf{45}}f(P_\psi),
 \end{split}
\]

subject to the coupled \((A,B)\) determinant warning above.  The physical
scalar terms, when included, carry \(+\tfrac12\) per real component.

The cohomological BRST supertrace

\[
 \operatorname{STr}_{Q}T=\sum_j(-1)^{|E_j|}\operatorname{tr}(T|_{E_j})
\]

is a different object.  Its alternating-sign cancellation may prove an index
or Euler-characteristic identity, but it cannot replace the displayed
Gaussian weights in a one-loop determinant.  Every certificate identity must
name which trace it uses.

## 6. Frozen BRST-doublet and contour-cancellation target

Let \(E_u\xrightarrow{Q}E_v\) be a proposed contractible pair.  Algebraic
doublet triviality is not enough.  The analytic cancellation lemma requires:

\[
 Q\mathcal D(P_u)\subset\mathcal D(P_v),
 \qquad QP_u=P_vQ,
 \qquad Q(P_u-z)^{-1}=(P_v-z)^{-1}Q,
\]

on the common resolvent region, together with a homotopy \(H\) satisfying

\[
 QH+HQ=1-\Pi_{H_Q}
\]

on the paired nonzero sector.  The paired blocks must also have the precise
relative multiplicities and Gaussian weights needed for the claimed
one-loop cancellation.  Zero modes, BRST cohomology and determinant lines are
reported separately.

For two admissible resonance contours, let the finite-rank smoothing change
be a sum of resonance projectors.  Cancellation of the regular \(h^0\)
coefficient requires the resonance subcomplex itself to be acyclic and paired:

\[
 Q\Pi_{\lambda,u}=\Pi_{\lambda,v}Q,
 \qquad
 \operatorname{STr}_{1\ell}\Pi_\lambda=0
\]

with the correct weights at every crossed resonance.  Equality or cancellation
of meromorphic **residues** is insufficient: a smoothing diagonal kernel can
change a regular \(h^0\) term.

The strongest plausible survivor is therefore deliberately narrow:

> **Conditional local \(\xi=1\) doublet lemma.**  On
> \(\mathfrak B_{600}\), for a finite collection of minimal second-order
> blocks whose closed realizations, common contour, BRST map, homotopy and all
> resonance projectors obey the identities above, the local diagonal
> supertrace of each acyclic paired nonzero sector cancels through \(h^0\),
> modulo its explicitly retained cohomology and phase.

This lemma is not yet asserted to apply to the standard \((\bar C,B)\) pair,
because \(B\) is order zero.  Even if proved, it is weaker than a common full-BV
calculus and weaker than gauge-parameter independence.

## 7. Frozen gauge-fixing and parameter-independence target

Classically, changing the gauge-fixing fermion is a BV canonical
transformation.  Quantum mechanically, the raw off-shell effective action or
its local density need not be independent of \(\xi\).  The accepted physical
target is the cohomological Nielsen/Ward statement

\[
 \partial_\xi a_{4,1\ell}^{\rm BV}
 =s\,b_\xi+d\,c_\xi+\text{equations-of-motion terms},
\]

with a regulator satisfying the quantum master/Slavnov--Taylor identity.  It
implies independence only on BRST cohomology, on shell, and after any total
derivative has no boundary/asymptotic contribution.  Literal equality of raw
off-shell local densities is a stronger optional result, not the default
definition of success.

A calculation only at \(\xi=1\) cannot establish this derivative identity.
Comparison with \(\xi\ne1\) requires either a Lorentzian theorem for the
nonminimal gauge operator or a local causal/BV Ward-identity proof whose
renormalization anomaly and boundary terms are controlled.  A Euclidean
nonminimal heat-kernel expansion does not supply the missing Lorentzian
closed domains, common contour or \(i\varepsilon\) limit.

## 8. Anomaly, phase and boundary hypotheses

A positive exit requires all of the following; none is inferred merely from
classical BV closure.

1. The local ghost-number-one BRST anomaly coefficient vanishes for the exact
   retained representation, as in Gate 257.
2. The global Dai--Freed character/determinant line is trivialized on the
   fixed sector, as in Gate 258.
3. The chosen cutoff, contour and finite renormalization preserve the quantum
   master/Slavnov--Taylor identity.  Representation-theoretic anomaly
   cancellation alone does not prove this regulator statement.
4. The eta/determinant-line phase removed by replacing a chiral Dirac operator
   with its square is restored from the fixed trivialization.  The square
   controls its modulus/local even density only.
5. There is no physical timelike boundary.  At scattering infinity all BRST
   flux and total-derivative terms vanish under the named decay assumptions.
   If a genuine boundary is introduced, compatible BV--BFV data and
   BRST-invariant boundary conditions are required; the no-boundary proof
   cannot simply be reused.

## 9. Local, integrated and operator-level statements

The final result must identify exactly one or more of these levels:

| Level | Statement |
|---|---|
| L0 | formal Hadamard/Schwinger--DeWitt coefficient identity |
| L1 | proved on-diagonal Lorentzian density for each named block |
| L2 | proved common weighted local BV density with analytic BRST cancellation |
| L3 | finite spacetime integral or relative action after decay/vacuum subtraction |
| L4 | trace-class operator trace or global determinant |

L0 does not imply L1; separate L1 theorems do not imply the common contour and
intertwining required for L2; L2 does not imply L3 on noncompact \(X\); and L3
does not imply L4.  Gate 600 can succeed locally at L2 without claiming L3 or
L4.

## 10. Preregistered primary-source boundary

Only the actual theorem statements in primary papers or official publisher
pages may establish an analytic or BRST claim.  The planned source set and its
registered role is:

1. Dang--Vasy--Wrochna, *Dirac operators and local invariants on
   perturbations of Minkowski space*,
   [arXiv:2412.12714](https://arxiv.org/abs/2412.12714), plus Gate 599's final
   source audit -- the single twisted Dirac-square dependency only.
2. Dang--Wrochna, *Complex powers of the wave operator and the spectral action
   on Lorentzian scattering spaces*,
   [doi:10.4171/JEMS/1389](https://doi.org/10.4171/JEMS/1389) -- scalar
   Lorentzian method, not an automatic finite-system/BV theorem.
3. Wrochna--Zahn, *Classical phase space and Hadamard states in the BRST
   formalism for gauge field theories on curved spacetime*,
   [arXiv:1407.8079](https://arxiv.org/abs/1407.8079) -- linear BRST phase
   space and Hadamard states, not complex powers or determinants.
4. Gerard--Wrochna, *Hadamard states for the linearized Yang--Mills equation
   on curved spacetime*,
   [arXiv:1403.7153](https://arxiv.org/abs/1403.7153) -- the linearized
   Yang--Mills Hadamard input only.
5. Fredenhagen--Rejzner, *Batalin--Vilkovisky formalism in perturbative
   algebraic quantum field theory*,
   [arXiv:1110.5232](https://arxiv.org/abs/1110.5232), and Hollands,
   *Renormalized Quantum Yang--Mills Fields in Curved Spacetime*,
   [arXiv:0705.3340](https://arxiv.org/abs/0705.3340) -- local perturbative BV
   algebra and renormalized Ward identities, not a global spectral trace.
6. Quadri, *Algebraic Properties of BRST Coupled Doublets*,
   [arXiv:hep-th/0201122](https://arxiv.org/abs/hep-th/0201122) -- algebraic
   local cohomology of doublets.  Its theorem is in local integrated formal
   power series and is not an analytic resolvent-pairing theorem.
7. Nielsen, *On the Gauge Dependence of Spontaneous Symmetry Breaking in Gauge
   Theories*,
   [doi:10.1016/0550-3213(75)90301-6](https://doi.org/10.1016/0550-3213(75)90301-6)
   -- gauge-parameter dependence of off-shell quantities and physical
   independence under the Nielsen identity.
8. Cattaneo--Mnev--Reshetikhin, *Classical BV theories on manifolds with
   boundary*, [arXiv:1201.0290](https://arxiv.org/abs/1201.0290) -- the need
   for BV--BFV boundary data when a genuine boundary is present.
9. Dai--Freed, *Eta-Invariants and Determinant Lines*,
   [arXiv:hep-th/9405012](https://arxiv.org/abs/hep-th/9405012) -- the phase and
   global determinant-line distinction.
10. Barvinsky--Kalugin--Wachowski, *Schwinger--DeWitt expansion for the heat
    kernel of nonminimal operators in causal theories*,
    [arXiv:2508.06439](https://arxiv.org/abs/2508.06439) -- a local
    nonminimal heat-kernel scheme whose displayed setup uses Euclidean
    signature.  It may inform formal nonminimal coefficients but cannot, by
    itself, establish C1--C6 in Lorentzian signature.
11. Batalin--Vilkovisky, *Gauge algebra and quantization*,
    [doi:10.1016/0370-2693(81)90205-7](https://doi.org/10.1016/0370-2693(81)90205-7)
    -- the master-equation/gauge-fixing framework, not the missing analytic
    theorem.

Secondary summaries and programme prose may locate a source but cannot turn a
formal identity into a theorem.

## 11. Preregistered tests and hard kills

### T0 -- dependency and source census

Record the final Gate 599 exit, source version, exact background class and
contour convention before any other Gate 600 evaluation.

**Kill K0:** create or execute the Gate 600 certificate before Gate 599 is
final, or silently upgrade a Gate 599 EXIT C/L/N/X to its EXIT A.

### T1 -- exact inventory, orders and branches

Write the gauge, ghost, \((A,B)\), fermion-square and phase blocks for every
retained gauge sector.  Choose exactly one of B-retained or B-eliminated.

**Kill K1:** call \(B\) normally hyperbolic or second order.

**Kill K2:** count both the retained-\(B\) Hessian and its integrated-out Schur
complement.

**Kill K3:** infer a full-BV theorem from the compact-\(K\) stencil alone.

### T2 -- exact Gaussian-weight audit

Derive every \(+\tfrac12,-1,-\tfrac12\) or \(-\tfrac14\) coefficient from
the corresponding real/complex Gaussian determinant and declare the trace
space used.

**Kill K4:** replace Gaussian weights by \((-1)^{\mathrm{gh}}\), double count
antifields, or use the chiral-square and doubled-square Weyl weights at once.

**Kill K4S:** identify Gate 270's classical fermionic spectral-triple trace
with the BV Hessian superdeterminant or a one-loop beta coefficient without a
separate matching theorem.

### T3 -- common domain, contour and local-density audit

Test C1--C8 against the exact primary theorems.  Finite direct sums count only
after each block has the required closed realization and common spectral
region.

**Kill K5:** use common \(C_c^\infty\) notation, normal hyperbolicity or a
Hadamard parametrix as proof of essential self-adjointness, resolvent estimates
or complex powers.

**Kill K6:** apply a scalar theorem to vector/ghost/BV systems without a stated
extension theorem.

**Kill K7:** use a Euclidean nonminimal heat kernel as a Lorentzian
domain/resolvent theorem.

### T4 -- doublet, zero-mode and resonance-projector audit

Check the domain, \(Q\)-intertwining, homotopy, weights, zero modes and every
crossed resonance projector.

**Kill K8:** promote algebraic doublet cohomology to analytic determinant
cancellation.

**Kill K9:** infer cancellation of a regular \(h^0\) smoothing term from
residue cancellation alone.

**Kill K10:** discard unpaired zero modes, BRST cohomology or determinant-line
data.

### T5 -- gauge-fixing and \(\xi\)-dependence audit

Separate: a calculation at \(\xi=1\); a nonminimal \(\xi\ne1\) calculus; the
Nielsen/Slavnov--Taylor identity; and physical on-shell independence.

**Kill K11:** infer \(\partial_\xi=0\) from one gauge choice.

**Kill K12:** demand or assert raw off-shell density independence where the
proved statement is only BRST-exact plus a total derivative/EOM term.

**Kill K13:** use classical canonical gauge fixing as a quantum regulator Ward
identity.

### T6 -- anomaly and chiral-phase audit

Verify the exact representation, local anomaly class, global determinant-line
trivialization and regulator compatibility.  Keep the eta phase outside the
Dirac-square density.

**Kill K14:** claim that squaring a chiral operator preserves its phase.

**Kill K15:** use perturbative anomaly cancellation as proof of global
triviality or of regulator compatibility.

### T7 -- boundary and global/local audit

Check the no-timelike-boundary hypothesis, asymptotic BRST flux, and the level
L0--L4 actually reached.

**Kill K16:** discard a boundary/asymptotic term without a named decay or
BV--BFV condition.

**Kill K17:** call an on-diagonal density an integrated action, operator trace
or determinant.

### T8 -- certificate integrity

After Gate 599 is final, the standard-library certificate must verify the
weight arithmetic, order table, branch logic, source-scope strings, kills and
declared exit.  Literature theorems remain sourced assertions, not numerical
outputs.

**Kill K18:** any exact/static check fails, the note and script disagree, or a
certificate is advertised as proving a literature theorem.

## 12. Preregistered exits

### EXIT A -- common restricted local BV theorem proved

Gate 599 supplies its positive dependency; C1--C8 hold for the full named
finite bundle **with the B-retained mixed-order block treated analytically**;
the exact Gaussian-weighted on-diagonal density exists through \(h^0\); all
acyclic resonance sectors cancel analytically under \(Q\); the
Nielsen/Slavnov--Taylor identity gives physical gauge-fixing independence; and
anomaly, phase and boundary hypotheses are satisfied.  Eliminating \(B\)
cannot earn this exit.  This is an L2 local theorem, not a global trace.

### EXIT R -- reduced \(\xi=1\) theorem only

A common local calculus and exact doublet cancellation are proved only after
integrating out \(B\) and fixing \(\xi=1\), with the ultralocal auxiliary
normalization recorded separately.  Gauge-parameter independence and a
literal all-block common calculus remain open.

### EXIT C -- common result conditional on extra contour or gauge datum

The analytic blocks reach \(h^0\), but a common contour, resonance pairing,
phase or gauge-fixing comparison requires an additional registered datum.
The result is conditional on that datum and is not derived from the present
programme.

### EXIT L -- formal/local BRST statement only

Local Hadamard/heat coefficients, algebraic doublet cohomology or causal Ward
identities support an L0 statement and possibly separate L1 statements, but no
single C1--C8 calculus proves the weighted BV density/cancellation.  The
conditional \(\xi=1\) lemma may be reported if its hypotheses are actually
met.

### EXIT O -- common calculus obstructed

The standard auxiliary mixed order, nonminimal gauge principal symbol,
unpaired resonance smoothing, incompatible domains/contours or missing chiral
phase prevents one common theorem on the frozen formulation.  Any repair
would require a different gauge-fixing system, a mixed-order Lorentzian
calculus, or additional phase/contour data.

### EXIT D -- dependency obstruction

Gate 599 exits N/X, or exits L in a way that excludes even the required
fermion local density.  Gate 600 stops at the failed prerequisite.

### EXIT X -- source or certificate failure

A required primary statement cannot be audited, or an exact/static Gate 600
check fails.

## 13. Hard stop

No exit may be promoted to an absolute spacetime trace, global determinant,
full interacting S-matrix theorem, curved-fibre spectral action, or multi-time
\(Y\) result.  A conditional local \(\xi=1\) doublet cancellation does not
prove a common standard \((A,c,\bar c,B,D^2)\) calculus and does not prove
Nielsen/Ward gauge-parameter independence.  If the exact auxiliary, contour,
phase or domain mismatch remains, the gate stops at EXIT L/O and names it.

---

## 14. Evaluation and result

Everything above this line was frozen before any Gate 600 certificate existed
or ran.

### 14.1 Final dependency

Gate 599 is final at **EXIT L**, with 59/59 computed checks passing and 12
literature assertions kept separate.  Its exact consequence here is decisive:
the formal Euclidean/local full-Dirac coefficient

\[
 -\frac{1}{24\pi^2}\operatorname{tr}F^2
\]

(one half in the Weyl convention) is correct, but the Lorentzian
\(u_2/a_4=h^0\) analytic bridge is not proved.  The desired term lies inside an
\(O(h^0)\) remainder, admissible resonance-contour projectors can themselves
contribute at \(h^0\), and the \(\varepsilon\)-limit, phase and cutoff moment
are unresolved.  Thus C3, C4 and C7 already fail for the fermion block before
the gauge/ghost/nonminimal direct sum is formed.

### 14.2 What the primary sources do prove

There is a genuine but lower-level Lorentzian BV result.

1. Wrochna--Zahn formulate the linear BRST system on a finite-rank graded
   bundle.  Their Lemma 2.24 constructs advanced/retarded propagators for the
   mixed \((A,B,c,\bar c)\) operator, even though the \(B\) entry is algebraic,
   and Proposition 3.4 constructs BRST-compatible Hadamard two-point functions
   in the Feynman-type gauge from the gauge and ghost Hadamard data.
2. Gerard--Wrochna supply the needed linearized Yang--Mills Hadamard states on
   their named globally hyperbolic background class.
3. Hollands proves local covariant perturbative Yang--Mills and renormalized
   BRST Ward identities in the Lorentz gauge.  This is a local formal-power-
   series theorem, not a determinant theorem.  Section 5.2 explicitly says
   that equivalence with other gauge-fixing conditions was not investigated.
4. Fredenhagen--Rejzner give the renormalized local BV algebra, and Quadri's
   doublet theorem gives algebraic local cohomology in integrated formal power
   series.

These results establish a common **causal/Hadamard** BRST framework at L0/L1
for the linear compact-gauge stencil.  None supplies a spacetime-\(L^2\)
complex-power calculus, a weighted Hessian superdeterminant, cancellation of
regular \(h^0\) contour-smoothing terms, or a comparison across \(\xi\).

### 14.3 Common-calculus matrix

| ID | Verdict | Exact reason |
|---|---|---|
| C1 | **FAIL for the spectral target / PASS causally in the linear compact-gauge stencil** | A common test bundle and Green-hyperbolic mixed operator exist, but no primary theorem gives the full repaired BV bundle one common closed scattering realization for complex powers. |
| C2 | **FAIL** | No common resolvent region or uniform estimates are proved for gauge, ghost, mixed auxiliary and fermion-square blocks. |
| C3 | **FAIL** | Gate 599 has no canonical \(h^0\) fermion contour, and no source supplies one common contour/\(i\varepsilon\) prescription for the direct sum. |
| C4 | **FAIL** | No source proves that every crossed resonance projector is a BRST-acyclic paired block with zero Gaussian-weighted supertrace. |
| C5 | **PARTIAL PASS** | The linear causal BRST differential preserves the compact test complex and intertwines the equations/causal propagators; this is not established on the required full scattering graph domains. |
| C6 | **FAIL for resolvents / PARTIAL PASS causally** | BRST-compatible advanced/retarded propagators exist in the linear theory, but resolvent and complex-power intertwining is not proved. |
| C7 | **FAIL** | Gate 599 does not isolate the fermion \(h^0\) term, so a common weighted \(h^0\) convention cannot be proved. |
| C8 | **FAIL for a common spectral calculus / PASS for causal Green hyperbolicity** | The retained \(B\) block is order zero in a mixed operator.  Wrochna--Zahn control its causal propagator, not its inclusion in one second-order complex-power calculus.  Eliminating \(B\) gives only the reduced branch. |

The literal common theorem therefore fails even though the causal initial-value
problem is well controlled.

### 14.4 Exact weight and trace verdict

The one-loop Gaussian weights are

\[
 w_A=+\frac12,\qquad w_{\bar c c}=-1,\qquad
 w_B=+\frac12,
\]

and \(-\tfrac12\) on a complex Dirac square or a chiral square, equivalently
\(-\tfrac14\) for one Weyl fermion on a doubled full-Dirac square, with the
eta/determinant-line phase separate.  These are not the bare BRST-parity
weights.  In four flat components, the reduced Feynman-gauge stencil gives
\(4(1/2)-1=1\), the determinant weight of two physical real polarizations.
Adding \(+1/2\) for \(B\) to that already reduced expression would double
count the Schur complement.

The exact finite Schur identity is

\[
 \det\begin{pmatrix}a&g\\g&\xi\end{pmatrix}
 =\xi\left(a-\frac{g^2}{\xi}\right).
\]

It records both the reduced gauge block and the ultralocal auxiliary factor;
it does not turn the latter into a wave operator.

Gate 270's fermionic spectral-triple trace remains a proposed **classical
bosonic spectral-action** density.  Gate 600's expression is a **quantum
one-loop BV Hessian superdeterminant**.  No source in the audit identifies the
two normalizations or converts the Gate 270 coefficient into a one-loop beta
coefficient.

### 14.5 Doublet and contour verdict

The conditional local \(\xi=1\) lemma is valid as a mathematical implication:
if two blocks have the same closed domain and contour, exact
\(QP_u=P_vQ\) and resolvent intertwining, an acyclic homotopy, paired resonance
projectors and the required relative Gaussian weights, their paired local
contribution cancels.  A finite certificate verifies this implication and the
following obstruction:

\[
 \left(\frac1s+a\right)-\left(\frac1s+b\right)=a-b.
\]

The pole residues cancel, while the regular term need not.  This is the exact
finite analogue of Gate 599's \(h^0\) contour ambiguity.  No audited source
proves the required resonance-projector pairing for the programme's BV
blocks.  Quadri's algebraic doublet theorem does not add those analytic
hypotheses, and the standard \((\bar c,B)\) pair does not have equal-order
kinetic blocks.

### 14.6 Gauge, anomaly, phase and boundary verdict

- At \(\xi=1\), the gauge block is minimal and scalar-principal.  At
  \(\xi\ne1\), the longitudinal principal eigenvalue differs from the
  transverse ones, so the operator leaves that class.  A one-gauge calculation
  cannot prove a Nielsen derivative identity.
- The 2025 Barvinsky--Kalugin--Wachowski construction is a useful formal local
  nonminimal heat-kernel scheme, but its displayed setup is Euclidean.  It does
  not supply the missing Lorentzian domains, contour or \(i\varepsilon\) limit.
- Gates 257--258 remove the representation-theoretic local and global anomaly
  obstructions on the fixed sector.  They do not prove that this spectral
  regulator obeys the quantum master identity.  Squaring the chiral operators
  still discards the eta/phase, which must be restored from the chosen
  determinant-line trivialization.
- Gate 255's no-timelike-boundary assumption avoids a physical BV--BFV
  boundary.  It does not make a noncompact spacetime integral or operator trace
  finite; scattering-flux and relative-trace hypotheses would still be needed.

### 14.7 Precise verdict

**Gate 600: EXIT O -- THE LITERAL COMMON LORENTZIAN BV SPECTRAL CALCULUS IS
OBSTRUCTED ON THE FROZEN STANDARD FORMULATION; ONLY LOCAL CAUSAL/HADAMARD BRST
STRUCTURE SURVIVES.**

More precisely, no common \((A,c,\bar c,B,D^2)\) closed-domain/resolvent/
contour theorem is proved.  The surviving result is L0/L1: a rigorous linear
causal/Hadamard BRST complex in the Feynman-type gauge, local perturbative Ward
identities under the anomaly assumptions, and the conditional exact-\(Q\)
doublet lemma above.  It is not an L2 weighted Lorentzian BV density theorem,
not gauge-parameter independence, and not a global trace.

The obstruction is a statement about the **current standard formulation and
available theorems**, not a mathematical impossibility theorem.  Reopening
requires all of the following rather than one more formal heat coefficient:

1. Gate 599's vector-bundle \(u_2/h^0\) completion with canonical contour and
   coefficientwise \(\varepsilon\)-control;
2. a Lorentzian scattering theorem for finite-rank minimal gauge/ghost systems;
3. either a mixed-order complex-power theorem for the retained \((A,B)\)
   Hessian or an explicitly reduced \(B\)-eliminated theorem;
4. BRST pairing of graph domains, resolvents and every resonance projector;
5. a nonminimal \(\xi\)-family or a regulator-compatible local Nielsen/Ward
   proof; and
6. restoration of the chiral determinant phase and any asymptotic boundary
   terms.

### 14.8 Certificate execution

The certificate is created only after the final Gate 599 result, as
preregistered.  Run:

```powershell
python -B scripts/600_bv_brst_lorentzian_supertrace.py
```

Final execution date: **14 August 2026**.

- The first independent post-creation audit reported **93/96** computed/static
  checks, with three prose-needle mismatches and a Python invalid-escape warning.
- After the first scoped probe repair, the audit reported **95/96**; the sole
  remaining mismatch was a Markdown line-break-sensitive projector-pairing
  needle.
- After replacing the invalid escape by a raw string and making only those
  semantic probes line-break robust, the final audit reports **96/96
  computed/static checks passed, 0 failures**.
- **13 literature assertions** are printed separately and are not counted as
  computed results.
- Final script verdict: **EXIT O**.

The intermediate failures were certificate-text matching failures only.  No
exact arithmetic, Schur-complement, principal-symbol, BRST-intertwining,
projector, residue-versus-regular-term, source-scope or exit calculation was
changed; the registered theorem target, assumptions, hard kills and Gate 600
verdict remained fixed.
