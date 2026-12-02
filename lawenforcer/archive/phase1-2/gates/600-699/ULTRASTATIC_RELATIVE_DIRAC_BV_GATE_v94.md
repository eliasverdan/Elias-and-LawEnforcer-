# Gate 690: one ultrastatic relative Lorentzian Dirac--BV system on \(\mathbb R\times S^3/T^*\) (v94)

**Planned certificate:** `scripts/690_ultrastatic_relative_dirac_bv.py`

**Registration frozen on 2026-08-21 before the Gate-690 certificate was
created or run.**  Author authorization is the in-session instruction
"ok, lets try and construct one rigorous physical Lorentzian Dirac--BV system
and its relative spectral functional on the explicit
\(\mathbb R\times S^3/T^*\) benchmark" (2026-08-21).

Gate 688 has already reserved Gate 689 for the frozen P-ANOM
adjudication.  Gate 690 deliberately does **not** consume, rename or execute
that reserved gate.  Read-only inputs are Gates 383, 591, 597, 599--601 and
604, together with the maintained foundation contract.  This gate may add a
new benchmark theorem; it may not strengthen any of those inputs by wording.

**Scout disclosed at full strength.**  Before registration, a hand reduction
suggested that the tractable object is not an absolute spacetime trace but a
flat-holonomy relative vacuum functional **per unit Lorentzian time**.  The
same scout expects the Wilson carrier decompositions

\[
 \operatorname{Ad}W_{604}=13\chi_0\oplus4\chi_1\oplus4\chi_2,
 \qquad
 W_{604}|_{16}=5\chi_0\oplus10\chi_1\oplus\chi_2
\]

up to simultaneous interchange \(\chi_1\leftrightarrow\chi_2\) in the
fermion convention.  These expectations are on the record before the exact
certificate and cannot be advertised as blind discoveries.

## 1. Frozen question and claim ceiling

On the exact Gate-604 benchmark, can one construct all of the following on
one declared gauge-fixed system?

1. a closed Lorentzian Weyl plus linear BV/BRST operator system;
2. an exact elimination of the Nakanishi--Lautrup field, including its Schur
   normalization, leaving equal-order minimal blocks at \(\xi=1\);
3. a finite, regulator-stated relative spectral functional comparing the
   nontrivial Wilson flat sector with the trivial flat sector;
4. a proof that its Euclidean-cylinder definition and ultrastatic Feynman
   boundary value give the same parity-even vacuum-energy density; and
5. an analytic cancellation of longitudinal/ghost nonzero modes, rather than
   a replacement of Gaussian determinant weights by bare ghost parity?

The maximum positive result is one **parity-even, quadratic, benchmark
relative** theorem.  It is not an absolute Lorentzian spectral action, not a
full interacting quantum theory, not gauge-parameter independence, not a
determinant-phase theorem and not an operator or trace on the \((7,7)\)
metric bundle \(Y\).

## 2. Frozen geometry and the two flat sectors

Let

\[
 X=\mathbb R_t\times\Sigma,
 \qquad \Sigma=S^3_R/T^*,
 \qquad g=-dt^2+h_{\rm rd},
 \qquad |T^*|=24 .
\]

Use the Gate-604 quotient spin structure, observer \(n=\partial_t\), positive
fibre metrics and global gauge group

\[
 K_\Delta=\frac{SU(4)\times SU(2)_L\times SU(2)_R}
                  {\langle(-I_4,-I_2,-I_2)\rangle}.
\]

There are two declared unitary flat holonomies

\[
 \rho_0:T^*\longrightarrow K_\Delta,\quad \rho_0=1,
 \qquad
 \rho_W:T^*\twoheadrightarrow T^*/Q_8\cong\mathbb Z_3
       \longrightarrow K_\Delta,
\]

where a primitive generator is sent to

\[
 W_{604}=\bigl(\operatorname{diag}(\omega,\omega,\omega,1),
 I_2,\operatorname{diag}(\omega,\omega^2)\bigr),
 \qquad \omega=e^{2\pi i/3}.
\]

Write \(P_\rho\), \(\mathfrak g_\rho=\operatorname{ad}P_\rho\), and
\(E_{16,\rho}=P_\rho\times_{K_\Delta}V_{16}\) for the corresponding flat
bundles.  A relative heat-trace difference between the two bundles is allowed;
an operator difference is **not** called trace class unless an actual common
Hilbert-space identification is separately supplied.

## 3. Frozen BV field content and reduction

For each \(\rho\in\{0,W\}\), take the Yang--Mills BV fields at quadratic
order about the flat connection:

\[
 a\in\Omega^1(X;\mathfrak g_\rho),\quad
 c\in\Omega^0(X;\mathfrak g_\rho)[1],\quad
 \bar c\in\Omega^0(X;\mathfrak g_\rho)[-1],\quad
 B\in\Omega^0(X;\mathfrak g_\rho),
\]

together with one complex left Weyl field
\(\psi\in\Gamma(S_X^+\otimes E_{16,\rho})\).  Antifields belong to the BV
cotangent extension but are not counted a second time in the gauge-fixed
Gaussian determinant.  The linear BRST differential is frozen as

\[
 Qa=d_\rho c,\qquad Qc=0,\qquad Q\bar c=B,\qquad QB=0,
 \qquad Q\psi=0
\]

at the free-background level.  The interacting gauge action on \(\psi\) and
the nonlinear terms \(Qc=-\tfrac12[c,c]\) remain present in the classical BV
master action; they are not part of the quadratic spectral functional tested
here.

Choose the background Lorenz gauge fermion

\[
 \Psi_\xi=\int_X\!\langle\bar c,\delta_\rho a+\tfrac\xi2 B\rangle,
 \qquad \xi=1,
\]

with the Gate-604 Wick contour.  Integrate \(B\) out **once** by its exact
Gaussian/Schur identity.  Its order-zero determinant and contour
normalization must be displayed and must cancel between \(\rho_W\) and
\(\rho_0\).  No \(B\) heat trace is then retained.  The reduced minimal
Lorentzian blocks are

\[
 P^L_{1,\rho}=d_\rho\delta_\rho+\delta_\rho d_\rho,
 \qquad
 P^L_{0,\rho}=\delta_\rho d_\rho,
 \qquad
 D^L_{+,\rho}=i\partial_t-H_\rho .
\]

The exact Gaussian weights are fixed as

\[
 w_1=+\tfrac12,\qquad w_{\bar c c}=-1,
 \qquad w_{\rm Weyl\ square}=-\tfrac12.
\]

They are not \((-1)^{\rm gh}\).  The Weyl weight acts on the chiral square;
using \(-\tfrac14\) on a doubled Dirac square at the same time is forbidden.

## 4. Frozen closed domains

On the compact Cauchy surface define

\[
 L_{0,\rho}=d_\rho^*d_\rho,
 \quad
 L_{1,\rho}=d_\rho d_\rho^*+d_\rho^*d_\rho,
 \quad
 H_\rho=-i\sigma^j\nabla_j^\rho,
 \quad
 L_{F,\rho}=H_\rho^2 .
\]

The frozen domains are

\[
 \operatorname{Dom}L_{p,\rho}=H^2(\Sigma;
       \Lambda^pT^*\Sigma\otimes\mathfrak g_\rho),
 \quad
 \operatorname{Dom}H_\rho=H^1(\Sigma;S_\Sigma\otimes E_{16,\rho}),
 \quad
 \operatorname{Dom}L_{F,\rho}=H^2.
\]

The target proof must establish self-adjointness and compact resolvent of all
spatial blocks, Green hyperbolicity of their Lorentzian product operators, and
unitary Cauchy evolution for \(i\partial_t-H_\rho\).  The reduced second-order
direct sum uses the literal Sobolev direct-sum domain \(H^2\oplus H^2\oplus
H^2\); this claim does not reinstate the retained-\(B\) mixed-order system
obstructed at Gate 600.

## 5. Frozen relative functional

Let

\[
 \Theta_\rho(s)=
 \frac12\operatorname{Tr}_{\Omega^1(\Sigma;\mathfrak g_\rho)}
       e^{-sL_{1,\rho}}
 -\frac12\operatorname{Tr}_{\Omega^0(\Sigma;\mathfrak g_\rho)}
       e^{-sL_{0,\rho}}
 -\frac12\operatorname{Tr}_{S_\Sigma\otimes E_{16,\rho}}
       e^{-sL_{F,\rho}},
\]

where the first two terms are the exact ultrastatic reduction
\(\tfrac12(K_1+K_0)-K_0=\tfrac12(K_1-K_0)\) of the four-dimensional vector
plus complex-ghost Gaussian.  Put
\(\Delta\Theta=\Theta_W-\Theta_0\).

The primary candidate is the parity-even relative vacuum energy

\[
 \boxed{
 \mathcal E^{\rm even}_{W|0}
 =-\frac1{2\sqrt\pi}\lim_{\mu\downarrow0}
   \int_0^\infty s^{-3/2}e^{-\mu^2s}\,
      \Delta\Theta(s)\,ds .}
\]

The full, unprimed heat traces are used.  Kernel dimensions must be computed
or bounded, not silently discarded.  The mass \(\mu\) is an infrared
regulator only; the positive exit requires that the displayed limit exists
and is independent of the regulator path.  Residual constant-gauge-group
volumes are a separate non-extensive normalization and are not relabelled as
vacuum energy.

For an even Schwartz cutoff \(f\), the second candidate is

\[
 \frac{\mathcal S^{\rm even}_{f,\Lambda}(W|0)}{T}
 =\sum_{j\in\{1,0,F\}}w_j\int_{\mathbb R}\frac{d\nu}{2\pi}
 \left\{\operatorname{Tr}f\!\left(
 \frac{\nu^2+L_{j,W}}{\Lambda^2}\right)
 -\operatorname{Tr}f\!\left(
 \frac{\nu^2+L_{j,0}}{\Lambda^2}\right)\right\},
\]

with \((w_1,w_0,w_F)=(\tfrac12,-\tfrac12,-\tfrac12)\) after the
ultrastatic gauge/ghost reduction.  This is a density per unit time, not an
absolute trace on \(X\).

## 6. Frozen exact arithmetic tests

Let \(K^p_q(s)\) be the heat trace of the \(p\)-form flat Laplacian in the
character sector \(\chi_q\), and let \(K^F_q(s)\) be the corresponding
spinor-square trace.  The certificate must independently derive, not merely
quote, the following expected identities:

\[
 \begin{aligned}
 \Delta K^p_{\rm ad}
   &=4K^p_1+4K^p_2-8K^p_0,\\
 \Delta K^F_{16}
   &=10K^F_1+K^F_2-11K^F_0.
 \end{aligned}
\]

Complex conjugation should give \(K^p_1=K^p_2\) and
\(K^F_1=K^F_2\) for the squared operators.  If proved, the entire functional
reduces to

\[
 \Delta\Theta(s)=
 4\big[(K^1_1-K^1_0)-(K^0_1-K^0_0)\big]
 -\frac{11}{2}(K^F_1-K^F_0).
\]

Failure of a carrier decomposition changes the formula and prevents the
strong exit; it may not be repaired after seeing a numerical spectrum.

## 7. Frozen analytic success conditions

All A1--A8 are required for the positive exit.

| ID | Required statement |
|---|---|
| A1 | The exact flat bundles, field representations, BRST differential, Gaussian weights and reduced \(B\)-eliminated Hessian are mutually consistent. |
| A2 | The displayed spatial domains give self-adjoint compact-resolvent blocks, and the product Lorentzian equations are Green hyperbolic/unitary in the stated senses. |
| A3 | The method-of-images formula on the free finite quotient proves that the identity-class heat coefficients cancel between equal-rank flat sectors and that \(\Delta\Theta(s)=O(s^{-N}e^{-c/s})\) for some \(N,c>0\) as \(s\downarrow0\). |
| A4 | The large-\(s\) kernel contribution is controlled and the \(s^{-3/2}\) integral converges; the \(\mu\downarrow0\) limit exists without deleting unequal stabilizer dimensions. |
| A5 | Exact Hodge/BRST intertwining cancels every nonzero longitudinal mode against its ghost partner, leaving the coexact physical gauge spectrum plus explicitly named zero-mode/gauge-volume data. |
| A6 | A finite Euclidean cylinder with the frozen Wick contour has a well-defined massive relative Gaussian functional, and the ordered \(\beta\to\infty\), \(\mu\downarrow0\) limit equals \(\mathcal E^{\rm even}_{W|0}\). |
| A7 | Modewise Feynman boundary values and Wick rotation prove the corresponding parity-even Lorentzian vacuum functional; no Hadamard-to-resolvent implication is assumed without proof. |
| A8 | The smooth-cutoff functional is finite for the declared class of \(f\); its local power-law heat coefficients vanish for the flat-vs-flat pair, and this is not confused with a logarithmic or sharp spectral-edge prescription. |

The source audit must use primary operator/heat-kernel/BV references and must
distinguish sourced analytic theorems from finite arithmetic checks.

## 8. Pre-registered kills

- **K0 -- reserved-number violation.**  Gate 689 is overwritten, consumed or
  silently executed as part of this investigation.
- **K1 -- absolute-trace inflation.**  A density per unit time, a heat-kernel
  difference or a Euclidean cylinder is called an absolute Lorentzian trace.
- **K2 -- auxiliary double count.**  \(B\) is both integrated out and included
  as a spectral block, or its Schur normalization is dropped before taking the
  relative ratio.
- **K3 -- wrong weights.**  Gaussian determinant weights are replaced by
  \((-1)^{\rm gh}\), antifields are double counted, or chiral and doubled
  Weyl-square conventions are mixed.
- **K4 -- domain inflation.**  Compact-slice elliptic self-adjointness is
  substituted for spacetime \(L^2\) self-adjointness, a Feynman complex-power
  theorem, or the Gate-600 retained-\(B\) calculus.
- **K5 -- zero-mode deletion.**  Stabilizer, ghost or harmonic modes are
  primed away without an explicit gauge-volume/determinant-line account.
- **K6 -- phase inflation.**  The parity-even square is called the full chiral
  determinant.  The eta/spectral-flow phase and determinant-line
  trivialization remain separate unless actually constructed.
- **K7 -- gauge-family inflation.**  A result at \(\xi=1\) is called
  \(\partial_\xi\)-independence or a Nielsen identity.
- **K8 -- local-coefficient inflation.**  The flat-vs-flat relative functional
  is used to derive the Yang--Mills \(a_4F^2\) coefficient or a physical
  coupling.  Its local coefficients cancel by design.
- **K9 -- Hilbert-space conflation.**  A difference of traces on two flat
  bundles is called a trace-class operator difference without an explicit
  unitary identification.
- **K10 -- regulator conflation.**  Gate-650/651 logarithmic or hard-edge
  behavior is imported into the smooth Schwartz functional, or conversely.
- **K11 -- scope inflation.**  The benchmark result is promoted to the full
  curved-fibre/multi-time \(Y\) operator, cosmological topology, interacting
  S-matrix or vacuum-selection theorem.
- **K12 -- evidence failure.**  A carrier, domain, kernel, heat estimate,
  Wick-rotation or source assertion is not reproducible.

## 9. Registered exits

1. **EXIT A -- RIGOROUS PARITY-EVEN RELATIVE SYSTEM.**  A1--A8 all hold.
   The benchmark has one explicit reduced Lorentzian Dirac--BV system and a
   finite Wilson-vs-trivial parity-even vacuum functional per unit time, with
   exact physical-mode cancellation and Wick/Feynman equivalence.
2. **EXIT R -- EUCLIDEAN/RELATIVE SURVIVOR ONLY.**  The flat-bundle heat
   difference and Euclidean relative functional exist, but the BRST physical
   reduction or Lorentzian Feynman/Wick comparison remains unproved.
3. **EXIT O -- CONSTRUCTION OBSTRUCTED.**  A bundle, domain, Schur, zero-mode,
   trace, contour or phase obstruction prevents even the scoped functional on
   the frozen formulation.
4. **EXIT X -- CERTIFICATE OR SOURCE FAILURE.**  A frozen exact/static check
   fails or a required primary theorem cannot be audited.

## 10. Hard stop and best-next theorem

Even EXIT A leaves two major debts: (i) a determinant-line/eta construction
for the full chiral phase and (ii) an off-flat, renormalized relative
functional whose local \(a_4F^2\) term is matched to the declared Yang--Mills
coupling.  Neither may be folded into Gate 690 after its outcome is known.

Everything above this line was frozen before the Gate-690 certificate was
created or run.

---

## Audited evaluation record

**Execution:** 2026-08-21.  The first certificate run returned **32/33
computed/static and 7/8 sourced**.  Both failures were prose-probe defects:
Markdown emphasis split the registered phrase “does not consume”, and the
Gate-591 source says “no G-invariant reflection-type Hilbert majorant” rather
than the probe's shorter paraphrase.  Only those two needles were repaired.
No field, charge, weight, domain, coefficient, convergence test, source scope,
kill or exit changed.  The second run returned

    COMPUTED/STATIC: 33/33 passed
    SOURCED ASSERTIONS: 8/8 passed (not counted as computations)
    VERDICT: EXIT A -- RIGOROUS PARITY-EVEN RELATIVE SYSTEM
    COMMON_ID=sc690-08dbf0a0a7026ed33234
    PAYLOAD_SHA256=08dbf0a0a7026ed3323445159f50d6a6b52947a44fc63ad632251880f1c225f5

**Post-certificate adversarial repair, disclosed.**  The first evaluation
draft moved from the published static-propagator Wick theorem directly to an
infinite relative trace-log.  That inference was too short: the cited theorem
controls the inverse, not the determinant.  On that draft alone A7 would not
have been proved and the honest exit would have been R.  Sections 12 and 15
were therefore strengthened before canonical propagation with (i) the
joint-spectral closed domains of every second-order reduced BV block, (ii) an
explicit finite-cylinder relative zeta determinant and uniform Poisson
majorant, and (iii) a heat-regulated \(i0\) relative-resolvent lemma normalized
at infinite common mass.  These additions prove the determinant/Feynman
comparison without a bare trace-log.  No frozen field, charge, Gaussian
weight, carrier, heat coefficient, kill, arithmetic result or payload hash
changed.  The certificate was also tightened so “order three” tests
nontriviality and its convergence rows are labelled as finite witnesses rather
than substitutes for the analytic proof.

### 11. Exact flat carriers

Let \(q:T^*\twoheadrightarrow\mathbb Z_3\) and set
\(\rho_W(\gamma)=W_{604}^{q(\gamma)}\).  Direct charge enumeration gives

\[
 \begin{array}{c|ccc}
 &\chi_0&\chi_1&\chi_2\\ \hline
 \mathfrak k_{\Delta,\mathbb C},\ \operatorname{Ad}\rho_W&13&4&4\\
 V_{16},\ \rho_W&5&10&1
 \end{array}
\]

(interchanging the last two fermion columns is the conjugate convention).
For the gauge carrier this follows from

\[
 \mathfrak{su}(4)_\mathbb C: (9,3,3),\qquad
 \mathfrak{su}(2)_{L,\mathbb C}:(3,0,0),\qquad
 \mathfrak{su}(2)_{R,\mathbb C}:(1,1,1).
\]

For the fermion,
\((\mathbf4,\mathbf2,\mathbf1)\) contributes \((2,6,0)\) and
\((\bar{\mathbf4},\mathbf1,\mathbf2)\) contributes \((3,4,1)\).
Subtracting the trivial sectors \(21\chi_0\) and \(16\chi_0\) gives exactly

\[
 \Delta K^p_{\rm ad}=4K^p_1+4K^p_2-8K^p_0,
 \qquad
 \Delta K^F_{16}=10K^F_1+K^F_2-11K^F_0.
\]

Charge conjugation is antiunitary and intertwines the two conjugate flat
line systems.  It therefore makes the **squared** spectra equal,
\(K^j_1=K^j_2\), even though it need not erase the signed-Dirac eta phase.
This proves the frozen reduction

\[
 \boxed{\Delta\Theta(s)=
 4\{(K^1_1-K^1_0)-(K^0_1-K^0_0)\}
 -\frac{11}{2}(K^F_1-K^F_0).}
\]

### 12. The closed Lorentzian operator system

The product structure is fixed as
\(P_\rho=\pi_\Sigma^*P_{\rho,\Sigma}\).  On each spatial Hilbert space the
three Laplace-type blocks on \(H^2\) and the Weyl Hamiltonian on \(H^1\) are
self-adjoint with compact resolvent by symmetric elliptic theory on the
closed manifold \(\Sigma\).  Smooth sections are cores.  The Lichnerowicz
identity for the flat fermion twist is

\[
 H_\rho^2=\nabla_\rho^*\nabla_\rho+\frac{\operatorname{Scal}(h_{\rm rd})}{4}
 =\nabla_\rho^*\nabla_\rho+\frac{3}{2R^2},
\]

so the Weyl square has no kernel in either sector.

There is also a literal closed first-order spacetime realization.  If
\(H_\rho e_{\rho,k}=\lambda_{\rho,k}e_{\rho,k}\), Fourier transformation in
time makes

\[
 K^+_\rho=i\partial_t-H_\rho
\]

multiplication by \(-\nu-\lambda_{\rho,k}\), up to the harmless Fourier-sign
convention.  Its self-adjoint joint-spectral domain is

\[
 \mathscr D_\rho^+=\left\{u:
 \int_{\mathbb R}\sum_k
 |\nu+\lambda_{\rho,k}|^2
 |\widehat u_{\rho,k}(\nu)|^2\,d\nu<\infty\right\}.
\]

The algebraic smooth tensor core is essential.  The often-written space
\(H^1_tL^2_x\cap L^2_tH^1_x\) is a useful core but is not in general the
closed domain: cancellation near the characteristic set
\(\nu=-\lambda_{\rho,k}\) makes the joint-spectral domain larger.  This
closes the physical Weyl evolution without pretending that the chiral
covariant map \(S^+\to S^-\) is itself a self-adjoint endomorphism.

The second-order BV blocks also have literal closed spacetime realizations.
If \(L_{j,\rho}e_{j,\rho,k}=\lambda_{j,\rho,k}e_{j,\rho,k}\), put

\[
 P^L_{j,\rho}=\partial_t^2+L_{j,\rho},
 \qquad j\in\{1,0,F\}.
\]

After Fourier transformation in time this is multiplication by
\(\lambda_{j,\rho,k}-\nu^2\).  Its self-adjoint joint-spectral domain is

\[
 \mathscr D^{(2)}_{j,\rho}=\left\{u:
 \int_{\mathbb R}\sum_k
 |\lambda_{j,\rho,k}-\nu^2|^2
 |\widehat u_{j,\rho,k}(\nu)|^2\,d\nu<\infty\right\}.
\]

Schwartz functions in time tensored with smooth spatial eigensections form a
core.  This operator is not semibounded and is not assigned a Lorentzian heat
semigroup.  Its Feynman object below is the boundary value of its resolvent,
not an ordinary resolvent at a point of the continuous spectrum.  The Hodge
intertwining used below is asserted on the common smooth core; no retained-
\(B\) common closed BV resolvent calculus is inferred.

If a covariant Krein envelope is wanted, one may double **analytically** to

\[
 \mathcal D_\rho=
 \begin{pmatrix}0&\mathcal D^-_\rho\\
                 \mathcal D^+_\rho&0\end{pmatrix},
 \qquad J_n\mathcal D_\rho=K^+_\rho\oplus K^-_\rho,
\]

using the base reflection \(r_n^X(\partial_t)=-\partial_t\),
\(r_n^X|_{T\Sigma}=1\).  Its reflected metric
\(dt^2+h_{\rm rd}\) is complete.  This base reflection is distinct from the
ten-dimensional DeWitt-fibre \(\mathbf1+\mathbf5\) versus
\(\mathbf1+\mathbf3\) bookkeeping at Gate 604.  The analytic double is not a
second propagating \(16\), and it supplies no chiral determinant phase.

The reduced Yang--Mills/ghost operators are normally hyperbolic finite-rank
systems on the globally hyperbolic product, hence have unique advanced and
retarded Green maps.  Their Euclidean rotations are the positive elliptic
operators

\[
 -\partial_\tau^2+L_{1,\rho}+\mu^2,\qquad
 -\partial_\tau^2+L_{0,\rho}+\mu^2,\qquad
 -\partial_\tau^2+H_\rho^2+\mu^2
\]

On \(\mathbb R_\tau\times\Sigma\) their domains are the corresponding
joint-spectral graph domains (equivalently \(H^2\) by elliptic regularity); on
the finite cylinder they are \(H^2(S^1_\beta\times\Sigma)\) with periodic
gauge/ghost and antiperiodic fermion time conditions.  The direct sum is over
field blocks; no spatial \(H^2\) domain is substituted for a spacetime graph
domain.

### 13. Exact \(B\) reduction and physical-mode cancellation

At \(\xi=1\), Gaussian integration of \(B\) uses the finite-dimensional
identity, mode by mode,

\[
 \det\begin{pmatrix}a&g\\g&\xi\end{pmatrix}
 =\xi\det\left(a-\frac{g^2}{\xi}\right).
\]

With one common ultralocal regularization, the order-zero factor has the same
local rank and contour in both flat sectors and cancels in the relative ratio.
This is a regulated Schur normalization, not the construction of an
infinite-dimensional Lebesgue/Gaussian measure.  It is not included again as
a heat block.
The four-dimensional vector splits into a spatial one-form plus a temporal
scalar, so the exact Gaussian combination is

\[
 \frac12(K_1+K_0)-K_0=\frac12(K_1-K_0).
\]

For a unitary flat system, Hodge decomposition gives

\[
 \frac12(K_1-K_0)
 =\frac12K_{\rm coex}+\frac12(h^1-h^0).
\]

Thus every **nonzero** longitudinal mode cancels its ghost partner.  The
cohomology is retained.  Because \(T^*\) is finite, taking
\(T^*\)-invariants is exact over \(\mathbb C\), and

\[
 H^1(\Sigma;E_\rho)
 \cong\bigl(H^1(S^3;\mathbb C)\otimes V_\rho\bigr)^{T^*}=0.
\]

The scalar kernels are the invariant subspaces:

\[
 h^0_{\rho_0}=21,\qquad h^0_{\rho_W}=13,\qquad
 \Delta h^0=-8.
\]

The second number is the dimension of the Wilson centralizer,

\[
 Z_{K_\Delta}(W)^\circ=
 \frac{S(U(3)\times U(1))\times SU(2)_L\times U(1)_R}{\Delta}.
\]

Consequently

\[
 \Delta\Theta(s)\longrightarrow
 -\frac12\Delta h^0=4\qquad(s\to\infty).
\]

This residual constant is not a failure of BRST cancellation.  It is the
explicit unequal stabilizer sector.  It has zero \(\sqrt\lambda\) vacuum
energy as \(\mu\downarrow0\); the corresponding residual gauge-group volume
is a separate, non-extensive normalization.

### 14. Relative heat theorem and convergence

For any of the three lifted Laplace-type squares, the flat-twisted quotient
trace has the finite character/image formula

\[
 K^j_\rho(s)=\frac1{24}\sum_{\gamma\in T^*}
 \overline{\chi_\rho(\gamma)}
 \int_{S^3}\operatorname{tr}
 \left(U^j_\gamma\widetilde K_j(s;x,\gamma x)\right)dx .
\]

The identity term depends locally only on the bundle rank.  It cancels in
each equal-rank Wilson-minus-trivial pair.  Every nonidentity deck
transformation acts freely, and compactness gives

\[
 \ell_*:=\min_{\gamma\ne1}\min_{x\in S^3}d(x,\gamma x)>0.
\]

The off-diagonal Gaussian heat bound therefore gives constants \(C,N,c>0\)
such that

\[
 |\Delta\Theta(s)|\le Cs^{-N}e^{-c/s},
 \qquad 0<s\le1.
\]

Hence every local heat coefficient cancels, not merely \(a_4\).  At the
other endpoint, compact-resolvent heat traces are bounded after their
nonzero spectrum decays, and the preceding calculation fixes the limit to
\(4\).  Therefore

\[
 \int_0^\infty s^{-3/2}|\Delta\Theta(s)|\,ds<\infty.
\]

Dominated convergence proves that the \(\mu\downarrow0\) limit exists along
every positive regulator path and equals

\[
 \mathcal E^{\rm even}_{W|0}
 =-\frac1{2\sqrt\pi}\int_0^\infty
 s^{-3/2}\Delta\Theta(s)\,ds.
\]

Equivalently, this is the heat-defined relative sum

\[
 \sum_jw_j\operatorname{Tr}_{\rm rel}\sqrt{L_j},
 \qquad (w_1,w_0,w_F)=
 \left(\frac12,-\frac12,-\frac12\right).
\]

No ordinary trace-class difference between operators on the two distinct
flat bundles is asserted.

### 15. Cylinder determinant, Feynman boundary value and global-trace no-go

On \(S^1_\beta\times\Sigma\), use periodic time conditions for gauge/ghost
blocks and the antiperiodic spin structure for the fermion.  Write

\[
 \vartheta_{\beta,\alpha}(s)=\frac1\beta
 \sum_{n\in\mathbb Z}e^{-s[2\pi(n+\alpha)/\beta]^2},
 \qquad \alpha\in\{0,\tfrac12\}.
\]

Poisson summation gives

\[
 \vartheta_{\beta,\alpha}(s)\longrightarrow
 \frac1{\sqrt{4\pi s}}
 \qquad(\beta\to\infty)
\]

for either shift, locally uniformly for \(s>0\), together with the uniform
bound

\[
 \vartheta_{\beta,\alpha}(s)\le
 C\bigl(s^{-1/2}+\beta^{-1}\bigr),\qquad \beta\ge1.
\]

The gauge/ghost part is multiplied by \(\vartheta_{\beta,0}\), and the
fermion part by \(\vartheta_{\beta,1/2}\); they are not conflated at finite
\(\beta\).

For \(\mu>0\), define the finite-cylinder relative Gaussian determinant
**per unit circle length** by its relative zeta function,

\[
 \zeta_{\beta,{\rm rel}}(z;\mu)=\frac1{\Gamma(z)}
 \int_0^\infty s^{z-1}e^{-\mu^2s}
 \left\{
 \frac12\vartheta_{\beta,0}(s)
   [\Delta K^1_{\rm ad}(s)-\Delta K^0_{\rm ad}(s)]
 -\frac12\vartheta_{\beta,1/2}(s)\Delta K^F_{16}(s)
 \right\}ds .
\]

For \(\operatorname{Re}z>2\), the four-dimensional Weyl law and Tonelli's
theorem identify this Mellin expression with the weighted difference of the
ordinary traces of the corresponding negative powers.  The displayed
integral supplies its continuation to \(z=0\).

The exponential flat-relative small-time estimate and the massive large-time
factor make this holomorphic at \(z=0\).  Its weighted Gaussian logarithm is
\(-\zeta'_{\beta,{\rm rel}}(0;\mu)\); this is the definition, so no divergent
bare trace-log is being inserted.  The displayed theta bound, the
off-diagonal heat estimate and \(e^{-\mu^2s}\) give a \(\beta\)-independent
integrable majorant.  Dominated convergence therefore gives

\[
 \zeta_{\infty,{\rm rel}}(z;\mu)=
 \frac1{2\sqrt\pi\,\Gamma(z)}
 \int_0^\infty s^{z-3/2}e^{-\mu^2s}\Delta\Theta(s)\,ds
\]

near \(z=0\), and hence

\[
 -\zeta'_{\infty,{\rm rel}}(0;\mu)=
 -\frac1{2\sqrt\pi}\int_0^\infty
 s^{-3/2}e^{-\mu^2s}\Delta\Theta(s)\,ds
 =:\mathcal E^{\rm even}_{W|0}(\mu).
\]

The ordered limit \(\beta\to\infty\) followed by \(\mu\downarrow0\) is the
functional in Section 14.  The order matters: periodic scalar zero modes
produce a finite-cylinder term proportional to
\(\beta^{-1}\Delta h^0\log\mu^2\).  Equivalently one may use primed
determinants and retain the residual gauge volumes explicitly.

It remains to identify this determinant with a genuinely Lorentzian boundary
value rather than infer a determinant theorem from a propagator theorem.  Put
\(u=\mu^2>0\), choose the Feynman branch by approaching the negative real
axis from below, and define the regulated relative Feynman resolvent density
by

\[
 \begin{aligned}
 \mathcal R_F(u):={}&\lim_{\delta\downarrow0}\lim_{\epsilon\downarrow0}
 (-i)\sum_jw_j\int_{\mathbb R}\frac{d\nu}{2\pi}
 \Bigl\{
 \operatorname{Tr}\frac{e^{-\delta L_{j,W}}}
 {L_{j,W}+u-\nu^2-i\epsilon}
 -\operatorname{Tr}\frac{e^{-\delta L_{j,0}}}
 {L_{j,0}+u-\nu^2-i\epsilon}
 \Bigr\},\\
 &(w_1,w_0,w_F)=(\tfrac12,-\tfrac12,-\tfrac12).
 \end{aligned}
\]

For fixed \(\delta>0\) the spatial sums are trace class.  First impose a finite
spatial spectral cutoff, rotate each mode, and remove \(\epsilon\).  Then
remove the finite cutoff on the Euclidean side; the factor
\(e^{-\delta L}\) makes that sum absolutely convergent.  The scalar contour
identity is

\[
 \lim_{\epsilon\downarrow0}(-i)
 \int_{\mathbb R}\frac{d\nu}{2\pi}
 \frac1{a-\nu^2-i\epsilon}=\frac1{2\sqrt a},
 \qquad a>0.
\]

This is exactly the static Feynman-to-Wick rotation, with branch and \(i0\)
fixed.  Applying it before \(\delta\downarrow0\) gives

\[
 \mathcal R_F(u)=\mathcal R_E(u)
 =\frac1{2\sqrt\pi}\int_0^\infty
 s^{-1/2}e^{-us}\Delta\Theta(s)\,ds.
\]

The last integral is absolutely convergent.  To justify removal of the heat
regulator, write its regulated version with
\(\Delta\Theta(s+\delta)\), split at \(2\delta\), use the off-diagonal
exponential bound on \([\delta,2\delta]\), and apply dominated convergence on
\([2\delta,\infty)).  Thus the spatial sums, frequency boundary value and
regulator limit have not been interchanged formally.

Here the interval labels are for the changed variable \(r=s+\delta\).  On
\(\delta\le r\le2\delta\), the integral is bounded by a constant times
\(\delta^{1/2-N}e^{-c/(2\delta)}\), which tends to zero.  On
\(r\ge2\delta\), one has \((r-\delta)^{-1/2}\le\sqrt2\,r^{-1/2}\);
the off-diagonal bound near zero and the massive bound at infinity then give
the claimed dominating function.

At every finite spectral cutoff, \(\mathcal R_F(u)\) is the \(u\)-derivative
of the fixed-branch Gaussian Feynman logarithm.  Removing the regulators as
just proved and fixing the value at infinite common mass therefore determines
that logarithm uniquely.

Normalize the Lorentzian functional at infinite common mass,

\[
 \mathcal W_F(u):=-\int_u^\infty\mathcal R_F(v)\,dv .
\]

The same heat bounds make this integral absolutely convergent.  Fubini's
theorem now gives

\[
 \mathcal W_F(u)=
 -\frac1{2\sqrt\pi}\int_0^\infty
 s^{-3/2}e^{-us}\Delta\Theta(s)\,ds
 =\mathcal E^{\rm even}_{W|0}(\sqrt u).
\]

This proves the fixed-branch parity-even Feynman/Euclidean equality without
an undefined infinite trace-log.  At \(u\downarrow0\), the unequal
stabilizers make \(\mathcal R_F(u)=O(u^{-1/2})\), which is integrable in
\(u\); hence they are retained and the massless limit still exists.  With the
declared \(Z=e^{i\Gamma}\) convention, \(\mathcal W_F\) is the normalized
parity-even Feynman effective-action density per unit time.  The
eta/determinant-line phase is not included.

There is nevertheless **no global Lorentzian trace**.  Every nonzero
time-translation-invariant bounded operator on
\(L^2(\mathbb R)\widehat\otimes\mathcal H_\Sigma\) fails to be compact: after
Fourier transformation it is decomposable over a nonatomic frequency
measure, and disjoint frequency packets give an orthonormal sequence whose
images have no convergent subsequence.  Hence no nonzero
time-translation-invariant full-spacetime heat/resolvent realization is
Schatten; the same remains true of a difference after any separately chosen
time-translation-equivariant measurable identification.  No operator
difference between the two flat bundles is used here.  Moreover the Lorentzian
square is not bounded
below and has no positive heat semigroup.  The proved object is exactly the
per-unit-time Wick/Feynman density and no more.

### 16. Smooth spectral functional and scope

For even \(f\in\mathcal S(\mathbb R)\), compact-resolvent functional calculus
and rapid decay make the frozen \(\nu\)-integral finite.  On the cover, the
identity image again cancels and every nonidentity image is off diagonal;
the Schwartz kernel is therefore \(O(\Lambda^{-M})\) for every \(M\) as
\(\Lambda R\to\infty\).  The flat-pair smooth functional has no local
power-law coefficient.  It can encode a finite nonlocal Wilson/Casimir
quantity, but it cannot derive the Yang--Mills \(a_4F^2\) coefficient.
Log-weighted and sharp spectral-edge regulators are different functional
classes and retain the Gate-650/651 bookkeeping rather than being imported
here.

The following primary sources support the analytic steps at their stated
scope:

1. C. Bär and W. Ballmann, *Guide to Boundary Value Problems for Dirac-Type
   Operators*, [arXiv:1307.3021](https://arxiv.org/abs/1307.3021), for
   complete/compact Dirac-type domains and elliptic regularity.
2. C. Bär, *Green-hyperbolic operators on globally hyperbolic spacetimes*,
   [arXiv:1310.0738](https://arxiv.org/abs/1310.0738), for causal Green maps,
   not spectral traces.
3. J. Dereziński and D. Siemssen, *Feynman Propagators on Static
   Spacetimes*, [arXiv:1608.06441](https://arxiv.org/abs/1608.06441), for the
   static limiting-absorption and Wick-rotation comparison.
4. H. Donnelly, *Asymptotic expansions for the compact quotients of properly
   discontinuous group actions*, **Illinois J. Math. 23** (1979), 485--496,
   especially Theorems 3.3, 4.3 and 4.8, for quotient heat kernels and their
   asymptotics (the paper explicitly notes the bundle-coefficient extension).
5. A. Strohmaier, *On Noncommutative and Semi-Riemannian Geometry*,
   [doi:10.1016/j.geomphys.2005.01.005](https://doi.org/10.1016/j.geomphys.2005.01.005),
   for the chosen-reflection Krein result; it supplies no canonical observer
   and no trace theorem.

### 17. Verdict and dependency effect

**VERDICT: EXIT A -- RIGOROUS PARITY-EVEN RELATIVE SYSTEM.**  All A1--A8 hold
on the two frozen flat sectors.  The programme now owns one explicit
physical base benchmark with:

- a self-adjoint Weyl Hamiltonian and a closed joint-spectral Lorentzian
  evolution operator;
- a reduced \(\xi=1\) BV/BRST Gaussian with exact \(B\)-Schur normalization;
- exact nonzero longitudinal/ghost cancellation and explicit stabilizer
  residue;
- a UV-finite Wilson-vs-trivial heat functional and vacuum energy per unit
  time; and
- a proved static Wick/Feynman comparison.

The result does **not** close the foundation-contract node S3-LOR: there is
still no absolute/global Lorentzian trace, full chiral phase,
gauge-parameter family, off-flat renormalized \(a_4F^2\) bridge, interacting
BV quantum master theorem, or operator on the multi-time metric bundle
\(Y\).  Gate 689 remains reserved and untouched.  The best next theorem is
the determinant-line/eta phase for this same pair; only after that should an
on-shell off-flat background and its renormalized relative \(F^2\)
coefficient be attempted.
