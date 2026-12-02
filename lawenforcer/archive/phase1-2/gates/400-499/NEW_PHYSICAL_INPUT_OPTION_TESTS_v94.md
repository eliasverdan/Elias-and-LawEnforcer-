# Tests of candidate new physical inputs for vacuum selection (v94)

**Gates 431--433 -- 2026-08-04**  
**Consumes:** `VACUUM_SELECTION_HIERARCHY_CC_GATE_v94.md` and all later
committed boundary/ALE, discrete-APS, and CC-state certificates.  
**Certificates:**

- `scripts/431_boundary_master_projection_rank.py` -- 20/20;
- `scripts/432_discrete_critical_selection_test.py` -- 24/24;
- `scripts/433_lorentzian_cc_state_measure_test.py` -- 32/32.

All three are deterministic proof/consistency certificates, not exploratory
scans. Observed suppressions enter only after the structural tests.

## 1. Executive result

Three candidate input classes were tested:

1. a fixed-wall boundary/ALE master functional;
2. a discrete APS/index/spectral-flow selection law;
3. a Lorentzian state measure or discrete de Sitter-radius spectrum.

None closes within the committed framework.

| Candidate | Result | Precise reason |
|---|---|---|
| Canonical fixed-wall boundary/ALE functional | **NO-GO** | Its requested vacuum, quadratic, and purity projections have counterterm rank three. The unique canonical mediator realization is additionally killed by exact empty-node/lepton flatness, \(v_2=0\), giving \(\hat\gamma=0/0\). |
| General noncanonical boundary master functional | **CONDITIONAL** | It requires a new lepton-active microscopic sector, two identities reducing projection rank, an absolute normalization, and a separate coexistence principle. |
| Committed discrete labels | **NO-GO** | Characters coexist as identical local blocks; index and spectral flow fix counts/crossings but not a gap, slope, or displacement; \(\eta\) data are zero or order one. |
| Hartle--Hawking state measure | **RECLASSIFIED** | It fixes branch, sign, and preference for \(\rho\to0^+\), but every finite power-law prefactor leaves the measure non-normalizable. |
| Tunneling-sign control | **NO-GO** | The only scale-free normalizable power measures peak at the Planck scale unless a \(10^{125}\)-class exponent is inserted; the sign is also not the committed branch. |
| Damped finite-saddle measure | **CONDITIONAL** | It produces a finite saddle only by introducing a new damping coefficient that sets the answer. |
| Discrete radius/entropy spectrum | **NO-GO** | Quantization supplies allowed states but no state-selection law; the physical integer would be \(10^{42}\)--\(10^{123}\)-class and is simply the CC datum in discrete form. |

The tests sharpen the answer to “what new physical input?” The missing input
cannot be just a boundary coefficient, an APS label, a prior, or an integer. It
would have to be a **new constraint theorem plus a state-selection law**.

## 2. Option I -- fixed-wall boundary/ALE master functional

### 2.1 The requested projection map

The smallest source-dependent object is the Gate-321 functional

\[
 \Gamma_\partial[S,H,\Phi,\eta_L,\eta_R;\ldots].
\]

For hierarchy/vacuum selection, its relevant projections are schematically

\[
 \Pi(\Gamma_\partial)=
 \left(
 c_{H^2},\ c_Q,\ c_{\mathbf1}
 \right),
\]

where \(c_{H^2}\) is the complete light-quadratic projection,

\[
 c_Q=\operatorname{Coeff}_{\mathsf P_-}
 \Gamma^{(4)}_{H\bar H H\bar H},
\qquad
 Q(X)=(\operatorname{tr}X)^2-\operatorname{tr}X^2,
\]

and \(c_{\mathbf1}=\Gamma_\partial[0]\) is the field-independent projection.

The allowed Pati--Salam-invariant local completion contains

\[
 \delta\Gamma_\partial=\int_\partial\sqrt\gamma\,
 \left[
 \delta\sigma_\partial
 +\delta m_h^2 h^\dagger h
 +\delta c_\partial Q(H^\dagger H)
 \right].
\]

These terms have different source degrees: zero, two in \(h\), and four in
\(H\), equivalently eight in fundamental \(\Delta\).

### 2.2 Exact projection-rank test

Evaluating the basis \((1,h^\dagger h,Q)\) at the zero background, a unit
quadratic background, and \(X=\operatorname{diag}(1,1,0,\ldots)\) gives

\[
 \begin{pmatrix}
 1&0&0\\
 1&1&0\\
 1&0&2
 \end{pmatrix},
 \qquad \det=2.
\]

Hence

\[
 \boxed{\operatorname{rank}\Pi=3.}
\]

This has a simple meaning: “one master functional” packages three Taylor
coefficients but does not relate them. Every proposed relation among them can
be shifted by an allowed finite counterterm. A genuine one-parameter projection
ray would require two independent Ward/anomaly/matching identities, and a
prediction of the CC would additionally require an absolute normalization.

Strict relative normalization may set \(\Gamma[0]=0\), reducing the phase-
difference calculation to rank two. This is subtraction, not linkage: it
removes the absolute vacuum projection and therefore cannot predict it.

### 2.3 Single-trace and exterior-square test

The exact identity

\[
 Q(X)=2\operatorname{Tr}_{\wedge^2W}(X\otimes X)
\]

is positive and vanishes on rank one. A one-copy cyclic trace gives only
\(\operatorname{tr}X^2\). It cannot produce \(Q\) with a universal coefficient:
rank one would force that coefficient to zero, while
\(X=\operatorname{diag}(1,1)\) has \(Q=2\).

Thus the purity projection is genuinely a two-copy/multi-trace channel, not a
coefficient secretly tied to the quadratic term.

### 2.4 The apparent Gate-415 exception

Gate 415 found a restricted invariant-scalar ansatz

\[
 T=c\mathbf1_{318},\qquad (C_S,C_6)=(9c,150c),
\]

where one \(c\) above a calculable threshold repairs the parent \(S\)-mass and
purity defects. This is not a counterexample to the rank-three result:

- \(C_S\) is the parent \(S\)-mass, not the complete two-Higgs light Hessian;
- there is no identity/vacuum projection;
- independent local counterterms still shift the requested coefficients;
- its strength \(c\) is not selected;
- Gate 418 kills its unique canonical ALE realization.

At the committed affine-\(E_6\) background the lepton framing lies at the empty
node \(v_2=0\). Therefore the lepton source is exactly zero and

\[
 L_{\rm lep}^{T}H^{-1}L_{\rm lep}=0,
 \qquad \hat M_{\rm lep}^2=0,
 \qquad \hat\gamma=0/0.
\]

This is an exact structural closure, not a failed numerical estimate.

### 2.5 Verdict and required evasion

**Canonical option: NO-GO.** The constructed fixed-wall mediator does not
generate the linked selection equation.

**General option: CONDITIONAL.** To revive it requires all of:

1. a new lepton-active boundary object that does not factor through the empty
   node--equivalently a changed framing/dimension vector, an added carrier, or a
   new noncanonical operator;
2. two physical identities forbidding or fixing the independent quadratic,
   purity, and identity counterterms;
3. a derived absolute normalization;
4. a phase-coexistence or other state-selection law.

Merely assigning values to \((c_{H^2},c_Q,c_{\mathbf1})\) is a fit.

## 3. Option II -- discrete spectral-flow or index selection

### 3.1 Index does not determine a gap

Consider

\[
 T_\varepsilon:\mathbb C^3\to\mathbb C^2,
 \qquad T_\varepsilon=\begin{pmatrix}1&0&0\\0&\varepsilon&0\end{pmatrix}.
\]

For every \(\varepsilon>0\),

\[
 \operatorname{ind}T_\varepsilon=1,
 \qquad s_{\min}^{+}(T_\varepsilon)=\varepsilon.
\]

The index stays one while the nonzero gap varies arbitrarily. At
\(\varepsilon=0\), kernel and cokernel both jump by one and the index still
stays one. This is the finite-dimensional shadow of the committed APS fact:
index fixes chirality/kernel-minus-cokernel, not an eigenvalue magnitude.

### 3.2 Spectral flow does not determine displacement

For

\[
 A_{a,d}(t)=\operatorname{diag}(a(t-d),M),\qquad a>0,
\]

the oriented spectral flow is \(+1\) on every interval crossing \(d\), for all
slopes \(a\) and crossing positions \(d\). A physical eigenvalue away from the
crossing is

\[
 \lambda_{\rm phys}=a(t_{\rm phys}-d).
\]

Spectral flow supplies neither factor. It marks a zero/crossing count, not a
small nonzero displacement.

### 3.3 Actual committed character data

The physical local operator has the family form

\[
 D_{\rm phys}=D_X\otimes1_3,
 \qquad K=\chi_0\oplus\chi_1\oplus\chi_2.
\]

Consequently the local Higgs blocks are identical:

\[
 P_aQ_H^{\rm loc}P_a\simeq Q_{H,X},\qquad a=0,1,2,
\]

and normalized Haar tracing cancels the multiplicity three. The affine
relabelings \(a\mapsto\pm a+c\) are unitary conventions, not alternative
vacua.

The exact \(\eta\)-data are

\[
 \eta_a=\frac1{144}(167,-25,-25),\qquad
 \sum_a\eta_a=\frac{13}{16}.
\]

Their only splittings are zero and \(4/3\). They distinguish sectors and one
integer unit of spectral flow, but provide no small real displacement. On a
gapped chamber \(\eta\) is locally constant; at a crossing it jumps.

The determinant-orientation route also closes: the charged line is canonically
oriented, while a surviving global sign shifts

\[
 \Gamma\mapsto\Gamma+i\pi
\]

and has zero Higgs Hessian. The FI ray is an auxiliary regulator with the same
fixed-wall Riesz projector.

### 3.4 What discreteness can genuinely do

Pointed-McKay data can select a direction/support such as \(C_{0L}\). Scaling
that selected tensor by \(t\), however, leaves its direction fixed while its
norm changes as \(t^2\). This is the useful positive lesson:

\[
 \boxed{\text{discreteness can select an eigenvector or sector without
 selecting its eigenvalue.}}
\]

The same applies to the current \(n\)-fork and \(w\)-identification. Deck
phases/permutations preserve the Frobenius-norm quantity defining \(n\), while
\(w/M_{\rm KK}\) is a continuous matching ratio in the Pati--Salam breaking
sector. Neither is a hidden character branch.

### 3.5 Verdict and required evasion

**Verdict: NO-GO.** No committed discrete label selects a nonzero EW
displacement.

A genuine evasion must derive:

\[
 q_n=q_0+n\Delta q,qquad
 \lambda_n=\lambda_{\min}Q_H(q_n),
\]

including the origin \(q_0\), spacing \(\Delta q\), slope of the crossing, and
an intrinsic rule selecting one physical \(n\). Best-case resolution of the
EW quadratic hierarchy requires a dimensionless spacing/offset of at most
\(2.2\times10^{-13}\). Supplying that spacing is not a derivation.

For the \(n\)-fork, the minimally useful new object is the complete derived
generalized eigenproblem

\[
 M^2u=\lambda Gu,
\]

whose eigenvector could fix the two-Higgs overlap. For \(w/M_{\rm KK}\), it is
joint radion--breaking-field stationarity or a derived mass-radius
quantization law. Neither by itself fixes the light quadratic subtraction.

## 4. Option III -- Lorentzian state measure

Put

\[
 x=\rho/M_{\rm Pl}^4,
 \qquad A=12\pi^2.
\]

### 4.1 Hartle--Hawking with general power measure

The broad scale-free family is

\[
 dP_{\rm HH}\propto x^p e^{A/x}\,dx.
\]

For every finite \(p\), the integral diverges at \(x\to0^+\). On
\([\varepsilon/2,\varepsilon]\), it has a lower bound whose logarithm is

\[
 \frac{A}{\varepsilon}+O(\log\varepsilon)\longrightarrow+\infty.
\]

A power-law determinant modulus therefore cannot normalize the HH endpoint.
Any finite stationary point for \(p>0\) is a minimum, not a maximum. The
committed HH branch selects positive sign and the direction \(x\to0^+\), not a
finite value.

### 4.2 Tunneling-sign control

For comparison,

\[
 dP_{\rm T}\propto x^p e^{-A/x}\,dx
\]

is normalizable on \((0,\infty)\) only for \(p<-1\). Its unique mode is

\[
 x_*=\frac{A}{|p|}.
\]

For \(|p|=O(1\text{--}100)\), this is Planck-class. Matching the observed
Planck suppression would require

\[
 |p|\simeq1.2\times10^{125},
\]

which simply inserts the hierarchy into the measure. Moreover, the physical
signature-change construction selects HH rather than this opposite sign.

### 4.3 A normalizable finite-saddle extension

The minimal two-sided example

\[
 dP\propto x^p\exp\left(-\frac{A}{x}-Bx\right)dx,
 \qquad B>0,
\]

has the positive stationary point

\[
 x_*=rac{p+\sqrt{p^2+4AB}}{2B}.
\]

This proves that a finite state-selected CC is mathematically possible. It
also identifies the problem: \(B\) is new physical measure data and sets the
answer. For \(p=0\), obtaining the observed Planck ratio requires
\(B\sim10^{248}\). A prior containing that number is the CC input in another
form.

### 4.4 Additive-shift theorem

Let

\[
 \Gamma_C(\ell)=\Gamma_0(\ell)+C V_4(\ell),
 \qquad V_4(\ell)\propto\ell^4.
\]

If the same finite \(\ell_*\) were stationary for arbitrary additive constant
\(C\), subtracting the stationarity equations for two values of \(C\) would
require

\[
 V_4'(\ell_*)=0.
\]

But \(V_4'(\ell)>0\) for finite \(\ell>0\). Exact relative subtraction restores
shift invariance by cancelling this channel; it therefore cannot use that
channel to determine the residual integration constant.

The \(\eta\)-invariant cannot help. For

\[
 D_\ell=\ell^{-1}D_1,
\]

positive rescaling preserves eigenvalue signs, so

\[
 \eta(0,D_\ell)=\eta(0,D_1).
\]

It supplies a phase/sector condition, not a radius.

### 4.5 Self-consistency and radius quantization

The committed Casimir equation

\[
 3M_{\rm Pl}^2H^2=\frac{C}{2\pi^2}H^4
\]

has \(H=0\) and, for \(C>0\),

\[
 \frac{H}{M_{\rm Pl}}=\sqrt{\frac{6\pi^2}{C}}.
\]

With \(C=1761/640\), this is \(4.64\), not a small de Sitter solution.
Adding the integration constant merely makes \(H\) depend on that unfixed
constant.

If \(\ell_n=n\ell_0\) and \(\rho_n/\rho_0=1/n^2\), the spectrum includes an
unsuppressed \(n=1\) state and provides no rule selecting \(n\). Matching the
compact-scale suppression needs \(n\sim10^{42}\); the Planck comparison needs
\(n\sim3\times10^{61}\). Entropy quantization \(x=1/N\) needs
\(N\sim10^{123}\).

For an unbounded radius spectrum, ordinary polynomial weights cannot normalize
the HH sum

\[
 \sum_n\mu_n e^{\kappa\ell_n^2}.
\]

A finite spectrum makes HH choose the supplied largest radius. In either case,
the cutoff or state integer replaces \(\ell_{\rm cc}\).

### 4.6 Verdict and required evasion

**Committed option: RECLASSIFIED/NO-GO for magnitude.** HH supplies the branch,
sign, and endpoint preference, but no normalizable finite prediction.

A genuine new CC input would have to be one of:

1. a canonically derived, additive-shift-consistent Lorentzian measure with
   fixed two-sided asymptotics and an isolated finite saddle, with every
   coefficient derived;
2. a compact Henneaux--Teitelboim four-volume coordinate with a derived period,
   plus a dynamical rule selecting one finite quantum number;
3. new topology/flux sectors that derive both a radius spectrum and its state
   selection.

An arbitrary damping coefficient, prior, period, cutoff, or integer is not
closure.

## 5. Input-count result

| Tested construction | Input before | Replacement/new input | Reduction? |
|---|---|---|---:|
| Canonical ALE mediator | \(\delta_{\rm EW}\) | None generated; exact zero | No |
| General master functional | \(\delta_{\rm EW}\) | \(c_{H^2},c_Q,c_{\mathbf1}\) plus coexistence | Worse |
| Index/spectral flow | \(\delta_{\rm EW}\) | gap/slope/offset | No |
| Discrete EW lattice | \(\delta_{\rm EW}\) | \(q_0,\Delta q,n\) | Worse unless all are derived |
| HH | \(\ell_{\rm cc}\) | Endpoint only | No |
| Damped measure | \(\ell_{\rm cc}\) | \(B\) or equivalent measure coefficient | No |
| Radius quantization | \(\ell_{\rm cc}\) | selected \(n\), period \(\ell_0\) | No |

The hierarchy-specific count remains

\[
 \boxed{\{\delta_{\rm EW},\ell_{\rm cc}\}:\ 2\text{ continuous inputs}.}
\]

## 6. Ranked next tests

If the programme is to continue without fitting either observed hierarchy,
the next tests should be ranked as follows:

1. **Two-Higgs generalized eigenproblem.** Derive the complete \((M^2,G)\)
   from committed data and test whether its eigenvector fixes the \(n\)-fork.
   This may improve the EW calculation but does not by itself select the light
   eigenvalue.
2. **Joint radion--breaking-field stationarity.** Compute
   \(\partial_w\Gamma=\partial_R\Gamma=0\) to test the
   \(w/M_{\rm KK}\) identification. Again, this fixes matching structure, not
   automatically the EW hierarchy.
3. **Explicitly new boundary topology test.** Classify the smallest change of
   affine-\(E_6\) framing/dimension vector that makes the lepton node active,
   and count every new degree of freedom and coefficient. This is a new theory
   branch and must re-audit all existing index/flavour results.
4. **HT compactness theorem.** Test whether the committed Lorentzian boundary
   structure makes the four-volume conjugate coordinate compact with a derived
   period. Without that theorem, radius quantization is not present.

The first two are conservative improvements to the EW matching calculation.
The latter two are the smallest identifiable genuine new-physics branches.

## 7. Reproduction

```powershell
python scripts/431_boundary_master_projection_rank.py
python scripts/432_discrete_critical_selection_test.py
python scripts/433_lorentzian_cc_state_measure_test.py
```

No monolith, stocktake, predictions ledger, or current-state ledger was edited.

