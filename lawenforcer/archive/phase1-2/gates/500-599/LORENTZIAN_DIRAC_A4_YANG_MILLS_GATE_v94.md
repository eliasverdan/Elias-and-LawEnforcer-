# Lorentzian Dirac \(a_4\) Yang--Mills gate

## Registration

**Gate 599 -- 2026-08-14**  
**Status at registration:** preregistered before the Gate 599 certificate was
written or executed.  
**Scope:** one twisted Dirac-square operator on a restricted
four-dimensional Lorentzian scattering background.  This gate does not test a
global trace, the full BV/BRST complex, the curved metric fibre, or the
multi-time space \(Y\).

Gate 597 found a genuine but incomplete bridge: the 2024
Dang--Vasy--Wrochna preprint gives a contour complex-power calculus and local
invariants for one Lorentzian Dirac square, but its displayed cutoff expansion
appeared to stop with a remainder at the same four-dimensional order as
\(a_4/u_2\).  Gate 599 asks whether the **current** primary source, read at its
sharpest stated version, actually controls that order strongly enough to prove
the Lorentzian Yang--Mills \(F^2\) density.

The prior is disclosed: Gate 597 makes **EXIT L** below the expected outcome.
That expectation is not evidence; the source and exact order bookkeeping will
decide the gate.

## 1. Frozen operator and background class

Let \(X^4\) be an even-dimensional spin Lorentzian scattering space satisfying
the exact smallness, decay, global hyperbolicity and non-trapping hypotheses of
the current Dang--Vasy--Wrochna source.  Let \(E=S_X\otimes V\) be a finite-rank
Clifford module with a compatible unitary twist \(A\), and set

\[
  P_A=-\not D_A^{,2}.
\]

The source's auxiliary positive fibre product, non-self-adjoint realization,
meromorphic resolvent, resonance strip, admissible contour and smoothing
ambiguity are part of the hypothesis package.  They may not be enlarged to a
generic globally hyperbolic spacetime, to the programme's whole admissible
background class, or to a generic normally hyperbolic system.

The local target is the diagonal density associated with

\[
  f\!\left(h(P_A+i\varepsilon)\right)(x,x),
  \qquad h\downarrow0,
\]

with the source's actual cutoff class, sign convention, contour and order of
limits.  No integration over noncompact \(X\) and no operator trace is required
for the positive exit.

## 2. Frozen formal coefficient target

In four dimensions, the three local spectral orders are

\[
  h^{-2},\qquad h^{-1},\qquad h^0,
\]

corresponding to \(a_0/u_0\), \(a_2/u_1\), and \(a_4/u_2\).  For the unitary
twist, the formal local Yang--Mills target is the part quadratic in
\(F_{\mu\nu}\):

\[
  (4\pi)^{-2}\frac1{360}
  \operatorname{tr}_{S_X\otimes V}
  \left(180E_F^2+30\Omega^F_{\mu\nu}\Omega_F^{\mu\nu}\right).
\]

Gate 270 uses

\[
 \operatorname{tr}_{S_X}(E_F^2)=-2\operatorname{tr}_V(F^2),
 \qquad
 \operatorname{tr}_{S_X}((\Omega^F)^2)=4\operatorname{tr}_V(F^2),
\]

so the formal coefficient is

\[
  -\frac1{24\pi^2}\operatorname{tr}_V(F_{\mu\nu}F^{\mu\nu}).
\]

For
\(S^+=(\mathbf4,\mathbf2,\mathbf1)\oplus
(\overline{\mathbf4},\mathbf1,\mathbf2)\), all three Pati--Salam Dynkin
indices equal two.  Gate 270's Wick/Euclidean local density is therefore

\[
 \frac{\mathcal M_\chi}{12\pi^2}\sum_{i=4,L,R}F_i^2,
 \qquad
 g_i^{-2}=\frac{\mathcal M_\chi}{3\pi^2}.
\]

Gate 599 must recompute these identities exactly, but they count only as the
**formal/local comparison target**.  They do not by themselves transport the
coefficient, phase or cutoff moment to Lorentzian signature.

## 3. Frozen analytic success conditions

All of A1--A6 are required for **EXIT A**.

| ID | Required analytic statement |
|---|---|
| A1 | The current theorem applies to the stated twisted \(P_A=-\not D_A^2\) on the exact restricted background class. |
| A2 | The on-diagonal complex-power or cutoff density is proved meromorphic/defined far enough to isolate \(u_2/a_4\), not only \(u_1/a_2\). |
| A3 | The four-dimensional expansion displays an explicit \(h^0\) coefficient with remainder \(o(h^0)\) or \(O(h^\delta)\), \(\delta>0\); a remainder \(O(h^0)\) fails. |
| A4 | The \(h^0\) coefficient is independent of every admissible resonance contour, or the theorem fixes a canonical contour and proves that its smoothing ambiguity cannot change this coefficient. |
| A5 | The \(\varepsilon\downarrow0\) limit is controlled at \(h^0\), with its order relative to \(h\downarrow0\) and the Lorentzian phase stated. |
| A6 | After the spin/internal trace, the stated coefficient contains quadratic \(F_{\mu\nu}F^{\mu\nu}\) and matches Gate 270 under a declared Wick/sign and cutoff-moment comparison. |

A formal Hadamard transport recursion that defines \(u_2(x,x)\) satisfies none
of A2--A5 by itself.  Conversely, a local density theorem may satisfy this gate
without providing a global trace.

## 4. Preregistered source boundary

Only current primary pages from official publishers or arXiv will be used for
the analytic verdict.  The planned source set is:

1. Dang--Vasy--Wrochna, *Dirac operators and local invariants on perturbations
   of Minkowski space*, arXiv:2412.12714, at the current arXiv version;
2. Dang--Wrochna, *Complex powers of the wave operator and the spectral action
   on Lorentzian scattering spaces*, official JEMS/arXiv version, only for the
   scalar-method comparison;
3. Dang--Wrochna, *Dynamical residues of Lorentzian spectral zeta functions*,
   official JEP/arXiv version, only for the local-Hadamard/residue distinction;
4. an official/arXiv heat-kernel source if needed to cross-check the universal
   formal \(a_4\) polynomial.

Search snippets, secondary summaries and the programme's own prose may locate a
statement but cannot establish A1--A6.

## 5. Preregistered tests and kills

### T0 -- current-source and theorem census

Record the current arXiv version/date and every theorem, proposition or remark
that controls the Dirac-square diagonal density, its poles, its contour
ambiguity and its cutoff expansion.

**Kill K0:** the cited source cannot be obtained from an official/arXiv page or
its current version cannot be identified.

### T1 -- exact four-dimensional order map

Derive \(h^{-2},h^{-1},h^0\) from the source's convention and map them to
\(u_0,u_1,u_2\).  Record the source's actual remainder after specialization to
\(n=4\).

**Kill K1:** counting a coefficient at the same order as the remainder as
proved.  In particular, \(O(h^0)\) does not determine the \(h^0\) coefficient.

### T2 -- formal \(u_2/a_4\) identity

Recompute the universal quadratic-curvature polynomial, the spin trace, the
Pati--Salam Dynkin indices and Gate 270 normalization with exact rational
arithmetic.

**Kill K2:** identifying the source's linear \(u_1/a_2\) Clifford contraction
with quadratic Yang--Mills \(F^2\).  
**Kill K3:** treating a formal Hadamard \(u_2\) recursion as a proved
complex-power residue or cutoff asymptotic.

### T3 -- meromorphic reach and remainder

Determine whether a theorem reaches the complex-power value/pole needed for
\(u_2\), and whether the cutoff expansion isolates the full \(h^0\) term with a
strictly smaller remainder.

**Kill K4:** inferring \(u_2\) from a theorem stated only through \(u_1\).  
**Kill K5:** upgrading a remark, expected continuation or formal expansion into
a theorem.

### T4 -- contour and \(i\varepsilon\) control

Check whether finite-rank smoothing differences between resonance contours can
alter a regular \(h^0\) diagonal term, and whether the source proves contour
independence and the \(\varepsilon\downarrow0\) limit at that order.

**Kill K6:** using residue-independence under smoothing as
coefficient-independence for a regular term.  
**Kill K7:** suppressing the contour, regulator, limit order or Lorentzian
phase from the final claim.

### T5 -- Gate 270 comparison and scope

Compare the rigorously reached Lorentzian statement, if any, with Gate 270's
Wick/Euclidean local coefficient.  State explicitly whether only the formal
polynomial matches.

**Kill K8:** transferring Gate 270 across signature by analogy alone.  
**Kill K9:** claiming a global trace, BV theorem, full-\(Y\) result or physical
fibre spectrum from this local single-operator audit.

### T6 -- certificate integrity

The standard-library certificate must verify the exact order arithmetic,
coefficient arithmetic, source-version strings, theorem-scope phrases, all
kills and the declared exit.  Literature theorems remain sourced assertions;
they are not simulated numerically.

**Kill K10:** any exact/static check fails, a sourced assertion is counted as a
computed theorem, or the note and script disagree about the exit.

## 6. Preregistered exits

### EXIT A -- restricted Lorentzian \(a_4\) bridge proved

All A1--A6 are explicitly supplied by current primary theorems.  The local
four-dimensional Lorentzian Dirac-square density contains the quadratic
Yang--Mills term with controlled contour, remainder, \(i\varepsilon\) limit,
phase and Gate 270 normalization.

### EXIT C -- coefficient conditional on a new contour/renormalization datum

The source reaches \(u_2/h^0\), but the regular coefficient is not canonical
under its allowed contours or limit prescriptions.  A specified extra datum
defines a local coefficient, so the result is conditional rather than proved by
the current theorem.

### EXIT L -- formal local \(u_2\) only; analytic bridge remains open

The universal Hadamard/heat coefficient exists formally and matches Gate 270,
but the proved meromorphic density or cutoff expansion stops before isolating
the four-dimensional \(h^0=a_4/u_2\) term, or lacks the required
contour/\(i\varepsilon\) control.

### EXIT N -- even the formal target fails

The correct formal Lorentzian coefficient is incompatible with the Gate 270
target, or the actual source hypotheses exclude the twisted operator already at
A1.

### EXIT X -- source or certificate failure

An official source cannot be audited, or an exact/static certificate check
fails.

## 7. Hard stop

No exit licenses a global spectral trace, a BRST supertrace, a theorem for the
full Standard Model Hessian, an operator on \(Y\), or a spectrum/kernel claim
for the physical curved-fibre Dirac expression.  If only a formal \(u_2\)
identity survives, the gate stops at **EXIT L** and names the missing analytic
theorem.

---

## 8. Evaluation and result

Registration above this line was frozen before the certificate was written or
executed.

### 8.1 Current primary-source audit

The current record for Dang--Vasy--Wrochna, *Dirac operators and local
invariants on perturbations of Minkowski space*, is
[arXiv:2412.12714v1](https://arxiv.org/abs/2412.12714), submitted 17 December
2024. No later version appears on the record inspected on 14 August 2026. The
[v1 PDF](https://arxiv.org/pdf/2412.12714) gives the following sharp boundary.

- Definition 5.3 includes compatible Clifford-module twists, but only when
  \(P=-\not D^2\) obeys one of its exact non-trapping/smallness/decay
  alternatives. Thus A1 passes only on the stipulated restricted class.
- Theorem 5.7 gives a fixed-\(\varepsilon>0\) on-diagonal meromorphic
  continuation. In \(n=4\), its pole set is exactly \(\{2,1\}\). Its explicit
  coefficient and \(\varepsilon\downarrow0\) theorem are at \(\alpha=1\),
  hence at \(u_1/a_2\), and are linear in the Clifford-contracted twisting
  curvature. The \(u_2/a_4\) level is \(\alpha=0\), which is regular rather
  than a protected residue.
- Lemma 5.6 permits two resonance contours to differ by a finite-rank
  smoothing operator. This protects residues but not a regular constant term.
- Remark 5.8 displays the vector-bundle cutoff expansion only through \(u_1\),
  with remainder \(O(h^{-n+4})\). At \(n=4\) this is \(O(h^0)\), the desired
  \(u_2/F^2\) order. Saying that further terms can be expressed does not
  display \(u_2\), a smaller remainder, contour independence, or the
  \(\varepsilon\downarrow0\) limit.

The strongest scalar comparison is Dang--Wrochna,
[JEMS 27 (2025), Theorems 1.3 and 8.4](https://ems.press/journals/jems/articles/13671012).
It proves an arbitrary-order scalar wave/Klein--Gordon expansion and explicitly
contains \(u_2\), with \(O(\Lambda^{n-5})\) remainder, for
\(f((P+i\varepsilon)/\Lambda^2)\). It is not a theorem for the
non-self-adjoint twisted Dirac square. Gate 599 does not promote Remark 5.8's
phrase that the proof applies verbatim into that missing vector-bundle
theorem.

The local Hadamard/residue distinction is consistent with Dang--Wrochna,
[JEP 9 (2022), Theorem 1.2](https://jep.centre-mersenne.org/articles/10.5802/jep.205/).
The formal \(a_4\) polynomial is cross-checked against Vassilevich,
[arXiv:hep-th/0306138v3, equation (4.28)](https://arxiv.org/abs/hep-th/0306138).

One post-registration adversarial source was checked for current-source
completeness: Zeitoun,
[arXiv:2511.17359v1](https://arxiv.org/abs/2511.17359). It concerns a scalar
wave operator on non-trapping even asymptotically de Sitter spaces, a different
operator/background class, and Remark 8.3 says its Feynman powers are not
uniquely defined. It supplies no A1--A6 credit for this twisted Dirac gate.

### 8.2 Preregistration correction and frozen scale variable

The frozen registration's \(h^{-2},h^{-1},h^0\) list is the correct flat
Fourier scaling for the literal order-two expression \(f(hP)\):

\[
 f(\tau P):\quad
 \tau^{-n/2},\quad \tau^{-n/2+1},\quad \tau^{-n/2+2}.
\]

However, the current Dirac v1 PDF literally prints

\[
 f(h(P+i\varepsilon))(x,x)
 =C_0h^{-n}+C_1h^{-n+2}+O(h^{-n+4}).
\]

Those powers correspond to \(f(h^2(P+i\varepsilon))\), equivalently to the
scalar theorem's \(f((P+i\varepsilon)/\Lambda^2)\) after
\(h=\Lambda^{-1}\). The registration was therefore wrong to call its list the
source convention, while the source has a literal-argument/power mismatch.
Neither is silently repaired.

All conclusions are frozen in the unambiguous cutoff labels

\[
 a_0:\Lambda^4,\qquad a_2:\Lambda^2,\qquad a_4:\Lambda^0.
\]

The target and the Dirac preprint's remainder are both constant order in four
dimensions, so the mismatch does not change the gate exit.

### 8.3 Regular-term, contour, and regulator obstructions

The unweighted pole set in four dimensions is \(\{2,1\}\); \(\alpha=0/u_2\)
is regular. If two contours enclose different resonances, their cutoff
difference has the schematic expansion

\[
 \Delta f(hP)(x,x)
 =\sum_\lambda f(h\lambda)\Pi_\lambda(x,x)
 =f(0)\sum_\lambda\Pi_\lambda(x,x)+O(h).
\]

For \(f(0)\ne0\), the allowed finite-rank smoothing ambiguity changes exactly
the constant term. Residue invariance cannot be reused as \(a_4\) invariance.

Theorem 5.7 controls \(\varepsilon\downarrow0\) only for the \(u_1\) residue;
Remark 5.8 is at fixed \(\varepsilon>0\). There is no vector-bundle theorem
with a smaller \(u_2\) remainder, coefficientwise regulator limit, fixed order
of limits, or constant-term contour independence.

### 8.4 Exact formal coefficient, spin trace, phase, and moment

For a **full four-component spacetime Dirac spin trace**,

\[
 \frac1{(4\pi)^2}\frac{180(-2)+30(4)}{360}
 =-\frac1{24\pi^2}.
\]

A spacetime Weyl trace would give half, \(-1/(48\pi^2)\). Gate 270 uses the
full spacetime Dirac trace; its \(S^+\) is the internal Pati--Salam chiral
representation, not a spacetime-Weyl halving. Its three internal Dynkin
indices are exactly \(2,2,2\), giving the formal Wick/local result

\[
 \frac{\mathcal M_\chi}{12\pi^2}\sum_{i=4,L,R}F_i^2,
 \qquad g_i^{-2}=\frac{\mathcal M_\chi}{3\pi^2}.
\]

Scalar JEMS Theorem 8.4 has \(+i\varepsilon\) phase
\(e^{i(n-2k)\pi/4}/i\). For \(n=4,k=2\), this is \(-i\). Under the same formal
prescription the Lorentzian \(F^2\) density is \(-i\) times the Wick density,
so a physical \(+i\) multiplication would recover the Wick coefficient. That
multiplication remains a declared prescription, not a Dirac \(u_2\) theorem.

The parity-odd chiral phase and any \(F\wedge F\) term are separate from this
parity-even full-Dirac audit. Gate 270's fibre moment \(\mathcal M_\chi\) is
also not automatically the JEMS/DVW cutoff moment \(c_2(f)\); identifying them
is a matching datum.

### 8.5 Hypothesis verdict

| Condition | Verdict | Reason |
|---|---|---|
| A1 | **PASS on the stipulated restricted class** | Definition 5.3 includes compatible twists satisfying its exact alternative. |
| A2 | **FAIL** | The protected poles are \(2,1\); no vector-bundle theorem isolates regular \(\alpha=0/u_2\). |
| A3 | **FAIL** | The displayed remainder is \(O(h^0)\), the target order. |
| A4 | **FAIL** | Finite-rank contour changes can contribute \(f(0)\Pi(x,x)\) at constant order. |
| A5 | **FAIL** | No Dirac \(u_2\) regulator-limit, limit-order, or phase theorem is stated. |
| A6 | **FORMAL ONLY / FAIL analytically** | Exact arithmetic matches Gate 270 subject to spin, phase, and moment conventions, but no proved Dirac asymptotic reaches it. |

### 8.6 Verdict and next theorem

**Gate 599: EXIT L -- formal local \(u_2\) only; the analytic bridge remains
open.** The restricted calculus rigorously reaches a contour complex-power
density and the \(u_1/a_2\) invariant, but not a canonical four-dimensional
\(u_2/a_4\), \(F_{\mu\nu}F^{\mu\nu}\) coefficient.

The next target is a vector-bundle analogue of scalar JEMS Theorem 8.4 for
\(P_A=-\not D_A^2\) in Definition 5.3's class: freeze the scale; display the
complete \(\Lambda^0u_2\) coefficient with \(O(\Lambda^{-1})\) or better
remainder; control the coefficientwise \(\varepsilon\downarrow0\) limit and
phase; and prove contour independence or justify a canonical relative
resonance-projector subtraction. Defining a local Hadamard \(u_2\) counterterm
is a possible conditional route, but is not a derived spectral action.

No Gate 270 cutoff/matching datum is eliminated, and no ledger input is
reduced. The section 7 hard stop remains in force.

### 8.7 Certificate execution

Final command:

    python -B scripts/599_lorentzian_dirac_a4_yang_mills.py

Final result on 14 August 2026:

- **59/59 computed checks passed;**
- **0 computed failures;**
- **12 literature statements reported separately as sourced assertions;**
- **VERDICT = EXIT L.**

An initial pre-final run exposed six overly literal prose needles and one
Python comparison-precedence defect in the certificate. They were corrected
with no change to the source audit, exact arithmetic, registered conditions,
or exit; the final certificate and an independent rerun both pass in full.
