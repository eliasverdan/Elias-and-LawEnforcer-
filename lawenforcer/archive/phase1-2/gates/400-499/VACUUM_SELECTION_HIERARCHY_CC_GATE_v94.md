# Vacuum selection, the electroweak hierarchy, and the cosmological constant (v94)

**Gate 430 -- 2026-08-04**  
**Certificate:** `scripts/430_vacuum_selection_hierarchy_cc_gate.py`  
**Certificate type:** proof/consistency, not an exploratory scan.  
**Scope:** committed v94 geometry, finite/dynamical spectral action, boundary/ALE
data, and relative-vacuum Lorentzian EFT. No measured hierarchy is used in a
selection equation.

## 1. Executive verdict

The committed framework contains **no intrinsic state-selection equation that
fixes either hierarchy**. It contains several legitimate state, boundary, and
reference labels, but none is a common physical variable with a derived action
whose stationarity or discreteness fixes both the light-Higgs displacement and
the de Sitter radius.

The smallest honest hierarchy-specific input ledger therefore remains

\[
 \boxed{\delta_{\rm EW}\quad\hbox{and}\quad \ell_{\rm cc}},
\]

where \(\delta_{\rm EW}\) is the one light quadratic subtraction (equivalently
the renormalized light eigenvalue or displacement from the EW critical
surface), and \(\ell_{\rm cc}\) is the Lorentzian integration constant/state
datum, \(\Lambda_{\rm cc}=3/\ell_{\rm cc}^{2}\). These are two independent
continuous inputs. Calling their ordered pair \(q\) does not reduce the input
count.

The mechanism verdicts are:

| Mechanism | Verdict | Reason |
|---|---|---|
| A. EW critical-surface selection | **NO-GO** | The committed labels either are fixed/discrete and have no derived light-mass displacement, or are continuous representative/regulator data with no state functional. A free \(q-q_c\) merely renames the EW input. |
| B. Phase-degenerate selection | **CONDITIONAL** | A nonzero broken-phase coexistence equation requires both a new physical degeneracy postulate and a matched phase-dependent boundary/ALE functional. Existing projections are independent Wilson data. |
| C. Lorentzian CC state selection | **RECLASSIFIED** | The relative determinant removes the absolute UV bulk term and leaves \(\ell_{\rm cc}\) as a state/integration constant. HH/no-boundary selects sign and the endpoint \(\Lambda\to0^+\), not the observed nonzero magnitude. |
| D. Cross-moment constraint | **NO-GO** | Under the committed cutoff axioms, \(F_2\) and \(F_4\) are independent positive-function moments. No Ward, anomaly, determinant-line, or normalization identity in the record evades gate 427. |

Accordingly:

- **EW hierarchy status:** not derived; a protected but unexplained light
  quadratic remains one continuous boundary/matching datum. This is a no-go for
  mechanisms A--D under the committed assumptions, not a theorem against every
  possible future ultraviolet completion.
- **CC magnitude status:** reclassified, not derived; one continuous
  Lorentzian integration constant/state datum remains.
- **Joint-selection status:** no-go in the committed architecture; there is no
  common selecting variable and no predictive elimination relation.
- **Remaining hierarchy-specific continuous inputs:** exactly two,
  \(\{\delta_{\rm EW},\ell_{\rm cc}\}\). Attempts to implement B introduce
  further boundary coefficients rather than removing these two.

No focused positive-mechanism gate is created because no concrete mechanism
survives without a new postulate or datum.

## 2. Evidence order and supersedure

The requested gates were read together with later gates and certificates. The
following supersedures matter:

1. `SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md` correctly found that a smooth
   polarization was not selected. `VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md`
   later demoted the FI ray to an auxiliary regulator for the fixed-wall
   compression theorem, while proving that ten complex period dimensions still
   remain unselected pointwise. Thus an FI ray is not an EW vacuum selector.
2. `HIGGS_IDENTITY_ANALYSIS_v94.md` established the two-Higgs/object split and
   the finite EW tuning. Gates 423--429 later localized the complete quadratic
   uncertainty: the canonical quadratic is degenerate, the orphan-octet sector
   dominates the declared threshold band, and the derived metric--spectral
   cross quartic does not give exact closure. The \(n\)-fork remains the Higgs
   mass-chain blocker, but it supplies no vacuum-selection rule.
3. The line in `CURRENT_STATE_LEDGER.md` that describes EW and CC as welded is
   superseded for the 4D quadratic sector by
   `ONE_KNOB_MERGE_GATE_v94.md` and script 427. The weld survives only as the
   Y14 fibre-side supertrace statement. It does not transport to the independent
   4D \(F_2/F_4\) channels.
4. `BOUNDARY_DEFORMED_PARENT_VACUUM_GATE_v94.md` predates the later boundary/ALE
   correlator classifications. Those classifications strengthen, rather than
   remove, its conditional status: the positive mass and purity projections
   are not supplied by one committed coefficient.

## 3. What can the vacuum variable \(q\) actually be?

No single scalar \(q\) exists in the committed theory. The smallest admissible
description is a typed collection of inequivalent labels:

| Candidate | Mathematical role | Current status | Can it select a magnitude? |
|---|---|---|---|
| Boundary character / APS sector \(\chi_a\) | Discrete domain and determinant-line sector | Three characters fixed by the cover/boundary construction | No derived map to a \(10^{-13}\) light eigenvalue or to \(\ell\) |
| Determinant-line phase / orientation | Discrete phase/sign of a relative determinant | Charged orientation canonically fixed; a global neutral sign drops from self-energies | No magnitude |
| Spectral-flow / index label | Discrete kernel and chirality count | Index and rank data fixed; no small nonzero eigenvalue follows from an index | Fixes zero crossing/count only |
| K3 period / boundary polarization | Continuous geometric representative | A ten-complex-dimensional period domain remains; fixed-wall compression is chamberwise | Representative-dependent overlaps, not a selected physical point |
| FI/resolution ray | Smooth-regulator direction | Demoted to an auxiliary regulator by the fixed-wall/Riesz theorem | A regulator choice is not vacuum selection |
| Relative reference vacuum \(q_{\rm ref}\) | Defines subtraction and perturbative expansion | Chosen reference of the relative EFT | Changing it is scheme/background choice unless a state rule selects it |
| Lorentzian saddle/Stokes sector | Choice of contour/branch/state | HH branch and de Sitter sign can be selected | Selects sign/end behavior, not finite \(\ell\) |
| de Sitter radius \(\ell\) | Integration constant/state datum | Continuous and unfixed | This is the CC input itself |

The only common notation that is faithful to the record is therefore

\[
 q=(q_{\partial}^{\rm disc},q_{\rm rep}^{\rm cont},q_{\rm ref},
 q_{\rm state},\ell),
\]

not a one-dimensional dynamical coordinate. Most components are fixed,
auxiliary, or categorical. The remaining magnitude-bearing components do not
share a committed functional.

### Distinctions that must not be collapsed

- Minimizing \(V(h;q)\) in \(h\) is ordinary field minimization.
- Choosing an APS domain, polarization, or Lorentzian state is global
  state/boundary selection.
- Choosing \(q_{\rm ref}\) defines a relative subtraction.
- Choosing \(\ell\) fixes the gravitational integration constant.
- Choosing a cutoff function fixes a regulator and its moments.

None of the last four operations follows from the first.

## 4. Dependency diagram

```mermaid
flowchart TD
    G["Committed geometry and finite triple"] --> D["Discrete APS / character / index data"]
    G --> R["Continuous K3 representative data"]
    G --> SA["4D spectral action"]
    G --> RV["Relative-vacuum Lorentzian EFT"]
    D --> I["Ranks, phases, signs, zero-crossing counts"]
    R --> REG["Chamberwise regulator / wavefunction representatives"]
    SA --> F2["F2 channel: light quadratic"]
    SA --> F4["F4 channel: local vacuum coefficient"]
    RV --> SUB["Absolute UV bulk subtraction"]
    RV --> ELL["ell_cc: surviving integration constant"]
    F2 --> DEW["delta_EW: one light subtraction"]
    DEW --> EW["EW scale after ordinary minimization"]
    F4 --> LOCAL["Renormalized local vacuum term"]
    SUB --> LOCAL
    ELL --> CC["Lambda_cc = 3 / ell_cc^2"]
    I -. "no derived displacement" .-> DEW
    REG -. "no state functional" .-> DEW
    F2 -. "gate 427: independent moments" .-> F4
    DEW -. "no common q" .-> ELL
```

The broken arrows are exactly the missing selection equations. Geometric
sharing of the metric section does not supply them.

## 5. Effective functional and selection equations

For any admissible label collection \(q\), write

\[
 V_{\rm eff}(h;q)=\rho_0(q)+m_H^2(q)|h|^2+
 \lambda_H(q)|h|^4+\Delta V(h;q).
\]

On the quartic broken branch,

\[
 v^2(q)=-\frac{m_H^2(q)}{2\lambda_H(q)},\qquad
 \rho_{\rm vac}(q)=\rho_0(q)-
 \frac{m_H^4(q)}{4\lambda_H(q)}+\cdots .
\]

These equations minimize in \(h\); they do not select \(q\). A genuine
selection mechanism must add one of

\[
 q\in\mathcal Q_{\rm discrete},\qquad
 \frac{\partial\Gamma_{\rm state}}{\partial q}=0,\qquad
 \mathcal N(q)<\infty,\qquad
 \operatorname{Hol}\det D(q)=1,
\]

and then prove that it has an isolated physical solution. No such equation in
the committed record depends on the complete light quadratic operator and
\(\ell\) in a way that fixes either required displacement.

## 6. Mechanism A -- EW critical-surface selection

### 6.1 Required operator

The relevant object would be the canonically normalized Hessian

\[
 Q_H(q)=Q_{\rm metric\,10}+Q_{\nu\,16}+Q_{\rm mix}(\Delta)
 +Q_{\Delta\text{-exchange}}+Q_{\partial/{\rm ALE}}+Q_{\rm th},
\]

including the two Higgs-like sectors, the derived cross quartic of gate 429,
the \(w^2\)-class physical mixing, all \(\Delta\)-exchange terms, orphan-octet
thresholds, and declared scheme bands. A critical surface obeys

\[
 \lambda_{\min}(Q_H(q_c))=0.
\]

### 6.2 Adjudication

The committed quadratic analysis supplies a universal canonical quadratic and
shows that exactly one subtraction produces the light mode. It does **not**
supply a physical variable whose discrete spectrum or stationary equation fixes
that subtraction. In a local normal form

\[
 \lambda_{\min}(Q_H(q))=a(q-q_c)+O((q-q_c)^2),
\]

the equation \(\lambda_{\min}=0\) fixes the critical point, not a small nonzero
physical displacement. Taking \(q-q_c\) free and choosing it to obtain
\(10^{-13}\) is the original tuning in new coordinates.

The known discrete labels do not help: an index can force a zero-mode count but
does not derive a small nonzero eigenvalue. The known continuous K3/FI data do
not help: they are unselected representatives or regulator directions, and the
fixed-wall theorem removes their physical input role rather than turning them
into a potential. Gate 429 derives the interface quartic but misses exact Higgs
closure; it does not create a state equation. The \(n\)-fork and \(w\)
identification likewise remain matching ambiguities, not candidate stationary
conditions.

**Verdict: NO-GO.** Under the committed assumptions there is no admissible
state variable with a derived equation selecting \(q_c\) and a nonzero
\(10^{-13}\)-class displacement. Evasion requires a new microscopic
\(q\)-dependent boundary/state functional or a genuinely discrete spectrum of
the full \(Q_H\), neither of which is currently present.

## 7. Mechanism B -- phase-degenerate selection

For the elementary quartic alone,

\[
 \Gamma[v;q]-\Gamma[0;q]=-
 \frac{m_H^4(q)}{4\lambda_H(q)}.
\]

Exact degeneracy therefore forces the critical limit unless a phase-dependent
boundary term exists. The nontrivial equation would be

\[
 \Delta\Gamma_{\partial}(q_*)=
 \frac{m_H^4(q_*)}{4\lambda_H(q_*)}+O(h^6).
\]

The smallest known parent-vacuum completion already demonstrates the
coefficient problem. It needs separately

\[
 a\,\operatorname{tr}Y,qquad
 c\big[(\operatorname{tr}X)^2-\operatorname{tr}X^2\big],
\]

with \(a>2\mu\) and \(c>1/2\). The first repairs the unstable neutral direction;
the second selects the rank-one orbit. Later boundary/ALE classifications show
that no single fixed-leg 1PI correlator produces both structures: the quadratic,
purity/orbit, and field-independent projections live on different polynomial
supports and admit independent counterterms. Adding a vacuum projection makes
the independence stronger, not weaker.

Thus a proposed master correlator has at least the projection vector

\[
 \mathcal C_{\partial}\longmapsto
 (c_{H^2},c_{\rm purity},c_{\bf1}),
\]

and no committed symmetry fixes the ratios. Choosing those three projections
to satisfy coexistence would be matching/fitting unless a microscopic
calculation and a physical phase-coexistence principle are supplied.

**Verdict: CONDITIONAL.** The mechanism can work given two clearly named new
ingredients: (i) a physical postulate requiring coexistence of the symmetric
and broken phases, and (ii) a computed Pati--Salam-invariant relative
boundary/ALE master functional whose three projections are linked. Neither is
committed. Without them, degeneracy is imposed rather than derived.

## 8. Mechanism C -- Lorentzian state selection of the CC

The selected relative EFT subtracts the common absolute UV bulk coefficient.
This is genuine degravitation of the old bulk term. It does not subtract the
finite global compact/Casimir dependence and, more importantly, it leaves

\[
 \Lambda_{\rm cc}=\frac{3}{\ell^2}
\]

as an integration constant/state datum. The six required tests give:

| Candidate | Fixes finite \(\ell\)? | Normalizable? | Additive-shift test | New structure? |
|---|---:|---:|---:|---:|
| Global Lorentzian regularity | No; round dS is regular for every \(\ell>0\) | Not a measure by itself | Does not fix the shifted constant | No |
| HH/no-boundary weight | No; prefers \(\Lambda\to0^+\) | No at the zero endpoint without cutoff/prior | Absolute action normalization remains decisive | No, but a cutoff/prior would be new |
| Determinant-line triviality / \(\eta\) | Fixes consistency, phases, or signs | Yes as a discrete condition | Insensitive to the needed absolute magnitude | No |
| Stokes/thimble rule | Selects a contour/branch | Does not supply a probability density for \(\ell\) | No scale follows | A nonperturbative contour rule is uncommitted |
| Self-consistency \(g_q=\langle\hat g\rangle_{\Psi_q}\) | Tautological unless the state functional is independently known | Unknown | A constant shift changes the semiclassical curvature equation | New state functional required |
| Discrete dS-radius spectrum | Could fix \(\ell\) | Potentially | Depends on construction | Requires absent flux/topology/sector data |

For HH,

\[
 \log\mathcal P(\rho)\sim \frac{A}{\rho},\qquad A>0,
\]

so \(d\log\mathcal P/d\rho=-A/\rho^2\) has no finite positive stationary
point. The weight diverges at \(\rho\to0^+\). “Select the smallest positive
value” predicts a value only after a new lower cutoff or discrete spectrum has
already been supplied.

An additional invariant test is decisive. Adding a constant \(C\) to the local
matter action leaves ordinary Higgs minimization unchanged but shifts the
absolute vacuum energy by \(C\). A rule invariant under this addition can
degravitate the constant but cannot also predict its residual value; a rule
that is not invariant must specify the absolute normalization it claims to
derive.

**Verdict: RECLASSIFIED.** The framework explains why the absolute UV trace is
not the observable CC and fixes the de Sitter sign/HH branch. It does not fix a
finite nonzero \(\ell\), normalize a probability measure over it, or remove the
integration constant.

## 9. Mechanism D -- genuine cross-moment constraint

In the committed 4D expansion,

\[
 m_H^2\sim F_2\Lambda^2,\qquad \rho_0\sim F_4\Lambda^4.
\]

For the positive cutoff family

\[
 f_b(s)=e^{-s}(1-2bs+bs^2),\qquad 0\le b\le0.8,
\]

the polynomial has minimum \(1-b>0\), while

\[
 F_0=f_b(0)=1,\qquad
 F_2=\int_0^\infty f_b(s)\,ds=1,\qquad
 F_4=\int_0^\infty s f_b(s)\,ds=1+2b.
\]

Thus fixed \((F_0,F_2)\) admits a continuum of \(F_4\). Script 427 further
proves that the finite triple's fermionic supertrace tower cancels by KO-six
pairing, so it supplies no missing bridge. The Y14 fibre weld uses a different,
curvature-broken supertrace and cannot be imported into the bosonic 4D moment
channels.

No committed Ward identity acts on regulator moments; local BRST/anomaly
identities constrain allowed operators and anomaly classes, not the numerical
values of independent Wilson coefficients. Determinant-line identities constrain
phases/holonomies. State normalization can weight physical states only after the
renormalized action is defined and cannot turn regulator choice into a physical
prediction.

The exact assumption needed to evade gate 427 is therefore explicit:

> add a new physical restriction on the admissible cutoff/Wilson functional,
> or a microscopic identity that reduces the allowed positive cutoff family.

That is absent from the committed geometry. Selecting one cutoff because its
moments fit the hierarchies would be a regulator convention.

**Verdict: NO-GO.** No committed physical condition relates \(F_2\) and \(F_4\).
Radiative renormalization reinforces the separation because the scalar mass and
identity operator have independent counterterms.

## 10. Unified elimination test

A predictive common-variable construction would require

\[
 m_H^2=m_H^2(q),\qquad
 \Lambda_{\rm cc}=\Lambda_{\rm cc}(q),
\]

with the same physically selected \(q\), followed by elimination:

\[
 \Lambda_{\rm cc}=
 \mathcal F(m_H^2,\lambda_H,\Lambda_{\det},\ldots).
\]

No such elimination exists. The most economical committed map is instead

\[
 m_H^2=m_H^2(\delta_{\rm EW};F_2,\hbox{threshold data}),\qquad
 \Lambda_{\rm cc}=3/\ell_{\rm cc}^2,
\]

with \(\delta_{\rm EW}\) and \(\ell_{\rm cc}\) independent. Eliminating the tuple
\(q=(\delta_{\rm EW},\ell_{\rm cc})\) is impossible because two independent
components map to two observables.

| Quantity appearing in a proposed relation | Classification |
|---|---|
| \(\lambda_H\) at a declared scale | Derived/conditional within the gate-429 scheme and threshold bands; not a vacuum selector |
| \(\Lambda_{\det}\) | Previously declared/derived-on-branch determinant scale |
| \(F_2,F_4\) | Independent regulator/Wilson data in the 4D spectral action |
| orphan-octet threshold masses/portals | Previously declared unmatched EFT inputs |
| \(w\leftrightarrow M_{\rm KK}\) identification | Unresolved matching identification |
| \(n\) overlap fork | Unresolved Higgs-chain branch, not a selecting equation |
| \(\delta_{\rm EW}\) | Remaining continuous hierarchy input |
| \(\ell_{\rm cc}\) | Remaining continuous CC state input |
| coexistence prior or lower HH cutoff | Newly introduced input |

No proposed relation reduces the independent input count.

## 11. Input-count table

The table counts only hierarchy-specific continuous inputs. Additional nuisance
matching coefficients are shown separately because they can only increase the
count.

| Proposal | Before | After | New postulate/data | Net result |
|---|---:|---:|---|---|
| Committed baseline | 2: \(\delta_{\rm EW},\ell_{\rm cc}\) | 2 | None | Neither hierarchy derived |
| A with free \(q-q_c\) | 2 | 2: \(q-q_c,\ell_{\rm cc}\) | Renamed EW displacement | No reduction |
| A with a hypothetical intrinsic discrete displacement | 2 | 1 | New discrete/full-operator theorem | EW derived conditionally; CC free |
| B with imposed coexistence only | 2 | at least 3 | Coexistence postulate plus unmatched boundary projection(s) | Count worsens |
| B with computed linked master correlator | 2 | 1 or 2 | New microscopic theorem still required | Could derive EW only; no CC consequence follows |
| C relative subtraction | 2 | 2 | None | UV term removed; CC reclassified |
| C with HH weight alone | 2 | 2 | None | Endpoint preference, no finite value |
| C with an added discrete radius/cutoff | 2 | 2 | New radius quantum/cutoff replaces \(\ell\) | Renaming unless independently derived |
| D fitted cutoff relation | 2 | 2 | Cutoff-function choice | Regulator fit, not physics |
| Genuine common-\(q\) theorem | 2 | 0 | Not present | Would derive both |

## 12. Quantitative comparison

These numbers are comparison targets only and do not appear in any selection
condition in this gate.

Using the established finite soft scale and physical quadratic comparison,

\[
 \frac{|\mu_H|}{m_{\rm soft}}=3.35\times10^{-7},\qquad
 \frac{|\mu_H|^2}{m_{\rm soft}^2}=1.12\times10^{-13}.
\]

Using the compact-scale CC reading
\(\rho_{\rm natural}=[(1761/640)/(2\pi^2)]M_{\rm KK}^4\), one obtains a
\(10^{-84}\)-class suppression (the exact exponent moves by order unity across
the declared compact-scale readings). The two requirements differ by more than
seventy orders in their dimensionless quadratic/vacuum suppressions. Gate 427's
direct subtraction audit finds the corresponding \(F_2\)-knob requirements
separated by about \(10^{72}\).

No numerical proximity between an existing exponent and either target changes
the verdict because no state equation transports that exponent into
\(Q_H\) or \(\ell\).

## 13. Robustness and radiative stability

### EW side

- Gate 423 proves the universal canonical quadratic structure, but also the
  orphan theorem: the dominant heavy threshold class is not supplied by the
  spectral traces.
- Gate 424 shows that the declared threshold band remains essentially unchanged
  because 95.7% of its portal weight lies in the orphan class.
- Gate 429 derives \(\kappa_x\) and excludes exact closure at that interface;
  the residual is within the declared band, not selected by it.
- A critical point not protected by a symmetry, index pinning of the full
  eigenvalue, or a derived stationarity condition receives additive threshold
  shifts. Retuning \(q-q_c\) order by order is not radiative stability.

### CC side

- The identity operator has its own additive counterterm. Relative subtraction
  makes local differences meaningful but cannot fix the integration constant.
- Any state rule that is invariant under adding a constant to the matter action
  cannot predict the absolute residual; any rule that is not invariant must
  derive an absolute normalization.
- HH endpoint preference is stable as a direction, but not as a finite
  prediction. A regulator or prior that normalizes it introduces the scale it
  was meant to derive.

### Joint side

The scalar mass and identity operator renormalize independently. Therefore even
a tree-level numerical relation between them would require a Ward identity or
other protecting principle to survive loops. No such identity is committed.

## 14. What has and has not been derived

### Derived or certified here/from the committed gates

- the distinction between field minimization, state selection, reference-vacuum
  choice, integration-constant choice, and regulator choice;
- the broken-branch formulas for \(v^2\) and \(\rho_{\rm vac}\);
- elementary-potential degeneracy implies the critical limit unless a
  phase-dependent term is present;
- existing discrete labels can fix sectors, counts, phases, or signs, but no
  committed map fixes a small light eigenvalue;
- the relative determinant removes the absolute UV bulk vacuum term;
- the surviving CC is an integration constant/state datum;
- HH/no-boundary has no finite positive stationary value and is non-normalizable
  at \(\Lambda\to0^+\) without new input;
- \(F_2\) and \(F_4\) are independent moment channels;
- the hierarchy-specific continuous input count remains two.

### Not derived

- a physical \(q\)-dependent full light-scalar Hessian with an isolated
  state-selected critical crossing;
- the nonzero physical displacement giving \(10^{-13}\);
- a microscopic phase-coexistence principle;
- a linked boundary/ALE correlator fixing quadratic, orbit, and vacuum
  projections;
- a normalizable Lorentzian probability measure that selects finite nonzero
  \(\ell\);
- a cross-moment identity;
- any relation that reduces the joint EW/CC input count.

## 15. Next highest-leverage calculation

The highest-leverage calculation is **not** a scan over a continuous \(q\), and
not another numerical comparison. It is a source-level classification of the
smallest Pati--Salam-invariant relative boundary/ALE master functional with
three external projections:

\[
 \mathcal C_{\partial}^{(2,4,0)}
 \longmapsto
 \left(
 \frac{\delta^2\Gamma_\partial}{\delta h^\dagger\delta h},
 \frac{\delta^4\Gamma_\partial}{\delta\Delta^4}\bigg|_{\rm purity},
 \Gamma_\partial[0]
 \right).
\]

The calculation must determine whether one microscopic determinant/correlator
fixes all three projections or whether independent local counterterms span them.
It should use the fixed-wall orbifold operator, so no FI/polarization regulator
is mistaken for a physical state variable. If the projection map has rank three
under admissible counterterms, mechanism B closes as a no-go. If it has rank one
with a derived normalization, then and only then should the complete two-Higgs
\(Q_H\) be assembled and its discrete spectral flow tested.

This calculation can potentially derive the EW hierarchy alone. It has no
automatic bearing on \(\ell_{\rm cc}\); a CC result would still require an
independent Lorentzian state-normalization theorem.

## 16. Reproduction

Run:

```powershell
python scripts/430_vacuum_selection_hierarchy_cc_gate.py
```

The certificate contains explicit assertions, prints a pass count, labels
observed numbers as post-derivation comparisons, and identifies itself as a
proof/consistency certificate rather than an exploratory scan.

## 17. Proposed propagation list -- not executed

No monolith, stocktake, predictions ledger, or current-state ledger was edited.
After author review, the following separate propagation is proposed:

1. `CURRENT_STATE_LEDGER.md`: supersede the 4D reading of the EW/CC “one knob”
   with the gate-427 scope distinction; retain the Y14 fibre weld.
2. `PROGRAMME_STOCKTAKE_v94_CURRENT.md`: record two remaining
   hierarchy-specific continuous inputs, \(\delta_{\rm EW}\) and \(\ell_{\rm cc}\).
3. `PREDICTIONS_LEDGER_v94.md`: state that neither hierarchy is predicted and
   that HH fixes sign/endpoint preference only.
4. `DYNAMICAL_SPECTRAL_ACTION_WORKPLAN.md` and
   `QUADRATIC_SECTOR_WORKPLAN.md`: link the next calculation to the rank of the
   three-projection boundary/ALE master functional.
5. Monolith: distinguish the Y14 supertrace weld from the independent 4D
   \(F_2/F_4\) channels and carry the CC reclassification consistently.

