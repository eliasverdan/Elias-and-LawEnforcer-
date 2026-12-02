# Strong-CP repair handoff — 2026-09-07

This supplies precise manuscript and ledger replacements for the integrating
agent. The monolith and canon were not edited by the strong-CP repair agent.
The live sources and scripts owned by this repair have already been corrected.

## Applied files and verification

* `scripts/138_strong_cp_denote.py`: replaced the unconditional theorem and
  forward-prediction checks with 11 named finite identities/counterexamples.
  Physical status is `OPEN -- conditional tree theorem; no radiative prediction`.
* `scripts/641_phase_ledger_audit.py`: 8 corrective checks; source inventory is
  provenance only, not proof. Corrected relocated paths. Scientific verdict is
  `EXIT H -- NOT ADJUDICABLE` with `scientific_closure: false`.
* `topics/STRONG_CP_DENOTE_v94.md`: corrected conditional theorem, branch/lift/
  vacuum/phase premises, and further physical work.
* `gates/600-699/PHASE_LEDGER_AUDIT_GATE_v94.md`: original sections 1–10 retained;
  dated section 11 explicitly withdraws the historical `EXIT F` and immunity claim.
* `audits/STRONG_CP_REPAIR_REGISTRATION_2026-09-07.md`: disclosed preregistration
  for the corrective checks, including already-known counterexamples.

Both scripts passed their human-readable runs (11/11 and 8/8). Successful check
counts validate the stated algebra/counterexamples, not a physical closure.
JSON execution and historical-prefix preservation are recorded separately in
`audits/STRONG_CP_REPAIR_VERIFICATION_2026-09-07.json`.
Original owned files were snapshotted before modification under
`tmp/whole_construction_repair_2026-09-07/strong_cp/`.

## Main replacement: complete strong-CP subsection

In `paper/sm_from_lorentzian_metrics_standalone_clean.tex`, replace from the
subsection labelled `sec:Hermitian-Yukawa` through the end of `rem:nEDM`, stopping
before the subsection on the conditional nu-field kinetic term. This also repairs
the immediate consumers `rem:CKM` and `rem:nEDM`.

```tex
\subsection{\texorpdfstring{Hermitian Yukawas and conditional strong CP}
  {Hermitian Yukawas and conditional strong CP}}\label{sec:Hermitian-Yukawa}

The cotangent-fibre reflection exchanges the two algebraic Hodge sectors of
$\so(4)$. It does not by itself establish a physical spacetime parity or
antiunitary time-reversal symmetry of the independent gauge theory. If a
supplied physical lift acts on the Yukawas as $Y\mapsto Y^\dagger$ in
identified flavour bases, its fixed matrices are Hermitian. The scalar vacuum
must additionally preserve the required physical mass conditions. Hermiticity
gives a real determinant, whose sign need not be positive. The corrected
\texttt{scripts/138\_strong\_cp\_denote.py} verifies these conditional facts
and explicit counterexamples; it does not certify a physical strong-CP solution.

\begin{theorem}[Conditional tree-level zero strong-CP branch]
\label{thm:theta-phys}
Consider a specified matched low-energy QCD theory with nonsingular quark
mass matrices and a fixed topological-charge normalization. Assume:
\begin{enumerate}
\item a physical parity or time-reversal lift is defined on the spacetime,
fields, gauge bundles, self-adjoint domains, regulator and measure, with its
correct unitary or antiunitary action; the action respects that lift and its
breaking and matching are accounted for;
\item the selected scalar vacuum and Yukawa transformations give Hermitian
physical quark mass matrices;
\item in one consistent anomalous phase convention the selected branch has
$\theta_{\rm gauge}=0\pmod{2\pi}$ and $\det(M_u)\det(M_d)>0$;
\item the complete heavy-sector and exponentiated relative $\eta$/Chern--Simons
matching has a trivial residual QCD topological character, with no double
counting of the light-quark determinant and with the required global
determinant/Pfaffian trivialization on the physical category.
\end{enumerate}
Then $\bar\theta_{\rm tree}=0\pmod{2\pi}$. These are sufficient physical
premises; the metric-bundle construction has not established all of them.
\end{theorem}

\begin{proof}
With the stipulated matching convention,
\[
 e^{i\bar\theta_{\rm tree}}
 =e^{i\theta_{\rm gauge}}
 \frac{\det(M_u)\det(M_d)}{|\det(M_u)\det(M_d)|}
 e^{i\Delta\theta_{\rm match}}.
\]
Each factor is unity under the stated branch and matching premises. Here
$\Delta\theta_{\rm match}$ denotes the separately matched QCD topological
character, not a raw $\eta$ value or a field-independent phase. The result
is therefore an implication of the supplied premises, not a derivation of them.

The former proof failed in three places. Internal conjugation preserves the
gauge invariant trace pairing and does not reverse spacetime orientation.
For integral charges, genuine parity invariance permits both $\theta=0$ and
$\theta=\pi$. Also, $M_u=\diag(-1,2,3)$ and $M_d=\diag(4,5,6)$ are Hermitian
with positive singular masses but determinant product $-720$. Making the
negative mass positive by an anomalous axial change shifts the gauge theta
convention, preserving $\bar\theta$. Finally, a real $\eta$ invariant can
produce a nontrivial complex phase: in a common complex-fermion convention,
$\eta=1/2$ gives $e^{-i\pi\eta/2}=e^{-i\pi/4}$. Cancellation requires the actual
weights, domains, regulators and global phase matching. The correction to
Gate~641 consequently leaves the physical phase open.
\end{proof}

\begin{remark}[Weak CP remains possible]\label{rem:CKM}
Hermitian mass matrices are diagonalised by unitary transformations. For three
families their relative mixing matrix permits three angles and one weak-CP
phase, but Hermiticity fixes none of their measured values. Positive Hermitian
mass matrices can have a nonzero Jarlskog invariant while their determinant
product is positive; commuting Hermitian matrices can instead give zero
Jarlskog. Thus the conditional zero strong-CP branch permits weak CP, but
neither $\bar\theta=0$ nor Hermiticity implies real flavour couplings or the
vanishing of every CP-odd flavour operator.
\end{remark}

\begin{remark}[EDM and radiative status]\label{rem:nEDM}
The theorem conditionally sets only the tree-level QCD-theta contribution to
zero. It does not predict the total neutron EDM or its loop corrections.
The historical substitution into
$g_L^2|J|m_t^2\log(M_R^2/m_t^2)/(16\pi^2M_R^2)$ returns about
$8.76\times10^{-22}$ at supplied $M_R=10^{10}$~GeV, but neither a complete
model-dependent bound nor its saturation has been derived. The number is
an unproved ansatz, not a forward prediction. Radiative matching must include
\[
 \delta\bar\theta=\delta\theta_{\rm gauge}
 +\im\Tr(M_u^{-1}\delta M_u+M_d^{-1}\delta M_d)
 +\delta\Delta\theta_{\rm match},
\]
including scalar vacuum shifts and thresholds. Independent gauge instantons
are not controlled merely by metric-fibre homotopy or by a gravitational
instanton action. A quantitative EDM test requires the physical gauge sectors
and all relevant CP-odd operator coefficients.
\end{remark}
```

## Summary Steps 16 and 21

Replace the complete Step 16 paragraph, stopping before Step 17:

```tex
\noindent\textbf{Step 16.} Conditional parity and strong CP:
the internal reflection $r=\diag(-1,-1,-1,+1)$ exchanges the two Hodge
sectors of $\so(4)$. A physical parity or antiunitary time-reversal lift
on the independent gauge theory, its measure and domains is additional
data. Hermitian Yukawas follow only from the supplied physical transformation;
their real determinants may have either sign, and scalar vacuum phases must
also be controlled. The zero strong-CP branch is the conditional statement
of Theorem~\ref{thm:theta-phys}, not a consequence of positive singular masses.
```

Replace the complete Step 21 paragraph, stopping before Step 22:

```tex
\noindent\textbf{Step 21.} Strong-CP status:
Theorem~\ref{thm:theta-phys} gives $\bar\theta_{\rm tree}=0$ only after
the physical symmetry lift, branch, vacuum and full phase-matching premises
are supplied. Hermitian masses permit weak CP but do not predict the CKM
matrix. The former $9\times10^{-22}$ radiative value was a substitution
into an unproved ansatz; it is withdrawn as a forward prediction.
The corrected scripts~\texttt{138} and~\texttt{641} verify finite algebra
and counterexamples while leaving physical and radiative closure open.
```

## `rem:strong-CP` and gauge-splitting consumer

Replace the complete remark labelled `rem:strong-CP` with:

```tex
\begin{remark}[Conditional strong-CP programme]\label{rem:strong-CP}
The internal left--right exchange is an algebraic ingredient for a parity
completion. A physical spacetime lift, invariant action and compatible vacuum,
the zero-theta/positive-determinant branch, and complete exponentiated phase
matching remain the premises of Theorem~\ref{thm:theta-phys}. Neither positive
singular masses nor real $\eta$ invariants supply those premises. No numerical
radiative strong-CP prediction is currently derived.

If the supplied physical symmetry combines spacetime orientation reversal
with $L\leftrightarrow R$, then
$\Tr_LF\wedge F-\Tr_RF\wedge F$ is even and the corresponding sum is odd.
This is an operator-parity classification. It does not establish a choice
of periodic topological branch or prove that all matching effects vanish
after the physical vacuum breaks the symmetry.
\end{remark}
```

In the gauge-coupling status remark, replace the claim starting
`(ii)~\textbf{strong CP is unaffected}` and ending `never used gauge-coupling
equality.` with:

```tex
(ii)~\textbf{strong-CP protection requires rechecking}: real gauge couplings
are CP-even individually, but unequal coefficients of the two exchanged
gauge kinetic terms do not preserve exact left--right parity. A symmetric
parent followed by controlled thresholds may yield a split; that realization
and its vacuum and radiative phase matching must be derived before the
conditional theorem~\ref{thm:theta-phys} can be applied. A real split alone
is neither a proof of protection nor a calculation of nonzero $\bar\theta$.
```

## Canonical prediction row 5 and other numerical consumers

Suggested replacement for the entire row 5 in `canon/PREDICTIONS_LEDGER_v94.md`:

```markdown
| 5 | Strong CP | A conditional tree-level zero branch exists if a physical parity/time-reversal lift, compatible vacuum, theta-zero and positive determinant-product branch, and trivial residual QCD-relative phase are supplied. The former theta-bar ~ 9e-22 value is an unproved ansatz, not a prediction. | **[COND]/[OPEN]**; scripts 138 and 641 corrected 2026-09-07. The geometric internal Hodge exchange does not establish the physical lift, determinant-sign branch or full phase cancellation. | Neutron-EDM and other CP-odd observables, after complete matching of the physical completion. | No quantitative framework exclusion threshold is currently derived. A confirmed QCD-theta contribution would test a completion only after it establishes the branch, vacuum and radiative phase bounds; a total neutron EDM can have other sources. |
```

The row 11 phrase `strong CP survives EXACTLY (real couplings CP-even)` must
be replaced by `strong-CP protection remains conditional: real unequal gauge
couplings do not themselves preserve an exchanging parity; a symmetric parent,
thresholds and phase matching must be supplied`.

In the monolith prediction table, replace the theta-phys result cell with
`Conditional zero tree branch; physical symmetry/vacuum/phase premises open;
no derived radiative value` and the falsification status accordingly. Search
all live monolith occurrences of `9\times 10^{-22}` and `9\times10^{-22}`:
the original table near line 18756, summary near 19401 and limitations near
20196 still promoted that substitution at the time of inspection. Replace
each current prediction with the same conditional/open status. Preserve any
number only when explicitly labelled a withdrawn historical ansatz. Replace
the `LRParityNote` dependency-table row's `De-noted` assertion with:

```tex
\texttt{LRParityNote} & 35 & Historical parity/strong-CP source.
  Script~\texttt{138} now verifies internal algebra, counterexamples and a
  conditional zero branch; script~\texttt{641} withdraws phase immunity.
  The physical lift, branch, vacuum, full phase and radiative matching
  remain open. \\
```

## Further failures discovered while tracing consumers

### Strong-CP zero was incorrectly used to force real flavour couplings

Under `Consequences of Proposition~\ref{prop:e6-cubic}`, the text says
`For real couplings (guaranteed by theta_phys=0...)`. This implication is
false even in a completion satisfying the repaired theorem. Positive Hermitian
Fourier-mixed mass matrices have unit determinant phase and
`J=sqrt(3)/18`, while their entries are complex. Replace the parenthesis with
`an additional real-coupling slice, not implied by theta_phys=0`.
Consequently any degeneracy claim using this slice must retain it as a premise.

The same invalid implication appears in `rem:GJ-status` and the residual-up
selector discussion (original inspection near lines 30341 and 33392): the text
equates `theta-bar_tree=0` with every Galois/CP-odd flavour kernel being zero,
then uses that to explain a second-order mixing suppression. Those statements
must be withdrawn. Exact group-integral or self-dual-boundary no-go results
may survive on their specified domain, but cannot acquire an extra universal
premise from strong CP. Suggested replacement sentence:

```tex
Any vanishing result here must follow from the specified boundary operator,
profile and self-duality assumptions. The conditional zero strong-CP branch
does not set every CP-odd flavour kernel to zero and supplies no independent
proof of the proposed second-order mixing suppression.
```

Near the orientation-squared flavour discussion (original line 33635), replace
`Hermitian Yukawa keeps theta-bar_tree=0 while J!=0` with
`Hermitian Yukawas permit nonzero J; zero strong CP further requires the
branch, vacuum and matching premises of thm:theta-phys`.

The total/relative Pontryagin discussion in `rem:LR-one-mechanism` also says
opposite operator parities ensure complete decoupling, followed immediately
by a symmetry-breaking orientation/vacuum choice. An unbroken Ward identity
can constrain the invariant action. Once the selected vacuum or physical
thresholds break it, CP-odd spurions must be included in the effective action;
operator parity alone does not prove all-order decoupling. Replace the absolute
decoupling/protection assertion with a conditional operator classification and
the need for matching in the selected vacuum.

### Physical next steps, in useful order

1. Write a single physical symmetry transformation for the independent gauge,
   fermion and scalar system, including boundaries and the regulator, and check
   its action on both gauge kinetic coefficients. Distinguish parity from
   antiunitary time reversal rather than transferring an internal determinant.
2. Compute the scalar vacuum and the actual quark mass matrices, including
   complex VEVs and the determinant-sign branch. A simple declared real vacuum
   can supply a conditional example; it does not prove vacuum selection.
3. Complete the global phase tuple already requested by the successor eta
   audits. Determine the actual topological charge lattice/periodicity and
   weighted exponentiated phase, and then whether a QCD theta character remains.
4. Compute radiative mass/vacuum thresholds with
   `Im Tr(M_u^{-1} delta M_u + M_d^{-1} delta M_d)` and the remaining matched
   phase, in a scheme where anomalous mass conventions are consistent.
5. Propagate only that result to EDM operators. Do not identify the complete
   neutron EDM with QCD theta or use the gravitational instanton scale to bound
   all independent gauge effects.

These are open completion obligations, not evidence that every completion has
nonzero theta. Primary context for the model dependence of vacuum phases and
loop order: [Zhang et al.](https://arxiv.org/abs/0712.4218) and
[de Vries, Draper and Patel](https://arxiv.org/abs/2109.01630). For exponentiated
eta and global phases see [Witten](https://arxiv.org/abs/1508.04715).
