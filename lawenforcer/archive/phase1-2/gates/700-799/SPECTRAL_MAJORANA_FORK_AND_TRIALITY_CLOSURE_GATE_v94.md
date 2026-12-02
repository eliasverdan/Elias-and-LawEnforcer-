# Gate 748: spectral Majorana fork and faithful triality closure (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/748_spectral_majorana_fork_and_triality_closure.py`  
**Workplan:** `workplans/SPECTRAL_MAJORANA_FORK_AND_TRIALITY_CLOSURE_GATE748_WORKPLAN.md`  
**Dependency:** Gate 747  
**Status:** **EXIT C -- SPECTRAL MAJORANA FORK AND FAITHFUL TRIALITY ANOMALY DERIVED; CURRENT DYNAMICS EXCLUDE THE REQUIRED COMPOSITE VACUUM; GATE-742 HYBRID EXCLUDED**

## Executive result

The baryon track is now reduced to one precise but nontrivial deformation
problem, after correcting the scalar completion.

The recovered finite geometry does not generate the Gate-742 field set
\(\Phi+\Delta_R+X_R\) as one inner-fluctuation branch.  It gives a strict
fork.

1. With the already committed pointed, Standard-Model-first-order Majorana
   seed, the independent scalars are \(\Phi\) and \(\Delta_R\), and the whole
   right-Majorana arrow is the derived composite
   \[
   H_R(\Delta)_{aI,bJ}=k_R\Delta_{aJ}\Delta_{bI}.
   \]
   There is no independent \(X_R\).
2. If the right-Majorana seed is changed to a generic symmetric kinematic
   block, the same generalized fluctuation calculus makes \(H_R\) fundamental,
   but it forces the complete multiplet
   \[
   H_R=(10,1,3)\oplus(6,1,1)
   \]
   in the project convention \((SU(4),SU(2)_L,SU(2)_R)\).  Thus the desired
   \(X_R=(10,1,3)\) comes with a complex sextet \(S_R=(6,1,1)\).  If the
   already-derived unified Dirac seed is retained, its separate \(\Phi\)
   fluctuation is retained as well.  A fully generic Dirac seed would instead
   enlarge that neutral arrow to \((1+15,2,2)\).

These two tested seed classes are disconnected alternatives in the present
perturbation semigroup.  Adding an independent \(X_R\) to the composite branch and then
deleting its spectral companions is an EFT declaration, not a derivation.
The Gate-742 mediator cubic \(X_R^\dagger\Delta_R\Delta_R\) therefore belongs
to that declared hybrid and is not forced by the current finite calculus.

This correction does not damage the Gate-747 charge theorem.  Both irreducible
pieces of \(H_R\) occupy the same \(PR\leftrightarrow AR\) arrow and have
particle/CPT charge two.  The composite satisfies the same rule because
\(q(\Delta_R)=1\).  Once the Majorana arrow is treated as a transforming field,
the fermion action and every cyclic spectral trace are exactly covariant.

The full quantum anomaly audit closes.  The anomalous continuous particle phase
leaves \(\mathbb Z_{12}\); its \(\mathbb Z_4\) subgroup is precisely the gauged
\(SU(4)\) centre, leaving physical \(\mathbb Z_3\).  For the specified faithful
group
\[
 K_\Delta\times\mathbb Z_{3,\mathrm{deck}}
 \times\mathbb Z_{3,\mathrm{PA}},
\]
the complete Dai--Freed character is trivial.  At a rank-one,
Standard-Model-aligned composite vacuum, a gauge-compensated generator survives
and acts on gauge singlets as \(4B\pmod3\).  Conditional on that vacuum and an
exact Ward-preserving matching prescription, every \(\Delta B=1\) or \(2\)
operator is absent to all orders.  Electroweak sphalerons with
\(\Delta B=3\) remain allowed.

This condition cannot yet be deleted.  In the generic fundamental branch the
forced sextet has a charged gauge-singlet Pfaffian.  A pair condensate can
break triality without a colour-breaking one-point VEV and can dress the
otherwise forbidden baryon operators.  On the strict composite cone that
Pfaffian vanishes identically by the Pluecker relation, and the analogous
\((10,3)\) invariant vanishes on the aligned rank-one locus.  But the current
spectral dynamics do worse than leave that locus unselected: the spectral-
moment Scheme A quartic favours the colour-breaking equal-rank-two orbit by a
factor of four at fixed norm, while the committed strict-matching Scheme B has
\(\Delta=0\) as its global vacuum.  The anomaly is not the obstruction; the
present vacuum dynamics actively miss the required orbit.

The only spectrally derived branch worth trying to repair is therefore the
existing composite \(H_R=\Delta_R\Delta_R\) branch.  It is not a viable vacuum
completion in the current dynamics: it needs a new particle-phase-invariant
rank selector and activation mechanism.  The fundamental branch is a
legitimate, small axiom change, but it is not scalar-minimal and is not selected
by the present metric data.

Nothing here insulates the Higgs.  The bidoublet has charge zero and the
spectral action contains its high-scale quadratic term.  The baryon problem is
now structurally separated from the still-open Higgs-emergence problem.

## 1. The exact finite-calculus fork

### 1.1 Kinematic right-Majorana space

On the right particle/CPT pair the kinematic Majorana block is a complex
symmetric form on
\[
 V_R=\mathbb C_R^2\otimes\mathbb C^4.
\]
Therefore
\[
 H_R\in\operatorname{Sym}^2(V_R),\qquad
 \dim_{\mathbb C}\operatorname{Sym}^2(\mathbb C^8)=36.
\]
The Cauchy decomposition is
\[
 \operatorname{Sym}^2(2\otimes4)
 =\bigl(\operatorname{Sym}^2 2\otimes\operatorname{Sym}^2 4\bigr)
 \oplus
 \bigl(\Lambda^2 2\otimes\Lambda^2 4\bigr),
\]
hence
\[
 \boxed{\operatorname{Sym}^2(2_R\otimes4)
 =(3_R,10)\oplus(1_R,6)}.
\]
The dimensions are \(3\cdot10+1\cdot6=36\) complex, or \(72\) real.  In the
project ordering these are
\[
 X_R=(10,1,3),\qquad S_R=(6,1,1).
\]

The \(X_R\)-only subspace is gauge-equivariant, but no extra arrow grading or
finite-calculus projector selecting it has been derived.

### 1.2 The committed composite branch

The current seed is pointed in the right-neutrino direction and satisfies the
first-order condition relative to the embedded Standard-Model algebra.  The
project's exact semigroup theorem gives
\[
 H_{aI,bJ}=k_R\Delta_{aJ}\Delta_{bI},
 \qquad \Delta\in M_{2\times4}(\mathbb C).
\]
This is a proper 16-real-dimensional crossed-square cone inside the
72-real-dimensional kinematic block.  Its independent scalar content is the
tied bidoublet \(\Phi\) plus \(\Delta_R\); \(H_R\) is composite.

The crossed square is not generically a pure \((3_R,10)\).  Let
\(\Delta_{11}=\Delta_{22}=1\) and all other entries vanish.  Then
\[
 H_{1,2;2,1}=1,\qquad H_{2,2;1,1}=0,
\]
so the antisymmetric-weak/antisymmetric-colour projection is
\[
 (P_{1,6}H)_{1,2;2,1}
 =\frac12\bigl(H_{1,2;2,1}-H_{2,2;1,1}\bigr)=\frac12.
\]
Thus even the composite arrow contains the sextet channel away from the
rank-one locus.  At the desired rank-one neutral VEV that component vanishes;
it is not an independent particle there.

### 1.3 The fundamental branch

Drop the Standard-Model-relative first-order restriction only on the
right-Majorana seed and take a generic/full-orbit
\[
 M_0\in\operatorname{Sym}^2(\mathbb C_R^2\otimes\mathbb C^4),
\]
while keeping the left Majorana block zero.  The zero left block is stable
under the perturbation semigroup.  The generalized fluctuation
\[
 D_A=D+A_{(1)}+JA_{(1)}J^{-1}+A_{(2)}
\]
then gives an independent fundamental \(H_R\) in the full
\((3_R,10)\oplus(1_R,6)\).  The quadratic term \(A_{(2)}\) is mandatory; it is
what restores covariance when first order is not imposed.

Changing only the right-Majorana seed does not require changing the independent
Dirac seed.  With the committed unified \(Y\), the tied
\(\Phi=(1,2,2)\) remains the complete Dirac-arrow fluctuation.  Only if \(Y\)
is also made generic does one obtain
\[
 \Sigma=(2_R,2_L,1+15),
\]
including \(H_{15}=(15,2,2)\) in project order.  In neither fundamental
Majorana case is there a separate fundamental \(\Delta_R\) field.

### 1.4 Hybrid obstruction

The present semigroup therefore supplies
\[
 \begin{array}{c|c|c}
 \text{branch}&\text{independent scalar arrows}&\text{Majorana arrow}\\
 \hline
 \text{committed/pointed}&\Phi,\Delta_R&H_R=\Delta_R\Delta_R\\
 \text{generic right }M\text{, fixed }Y&\Phi,\ H_R&H_R=(10,1,3)\oplus(6,1,1)\\
 \text{fully generic }M,Y&(1+15,2,2),\ H_R&H_R=(10,1,3)\oplus(6,1,1)
 \end{array}
\]
and not
\[
 \Phi+\Delta_R+X_R\quad\text{as the complete independent field set}.
\]

The table does not claim an exhaustive classification of every non-generic,
rank-stratified seed.  It does prove that neither the committed seed nor a
generic right-Majorana seed gives the Gate-742 hybrid.  Obtaining that hybrid
would require at least a doubled/separate Majorana
arrow or a new equivariant projector together with a proof that the modified
fluctuation space is closed.  It cannot be justified by choosing convenient
couplings in the potential.

## 2. Exact particle-phase covariance

Gate 747 derived
\[
 Q_{PA}=\operatorname{diag}(+1,+1,-1,-1)_{PL,PR,AL,AR}.
\]
For any finite block \(T:{\cal H}_j\to{\cal H}_i\), its charge is the endpoint
difference \(q_i-q_j\).  Hence
\[
 q(L,R^c,\Phi,\Delta_R,H_R)=(1,2,0,1,2)\pmod3.
\]
Both \(X_R\) and \(S_R\) inherit \(q=2\), because representation decomposition
does not alter arrow endpoints.  Likewise
\[
 q(\Delta_R\Delta_R)=2q(\Delta_R)=2.
\]

For the total fluctuated operator,
\[
 U_{PA}D_A(\Phi,\Delta,H_R)U_{PA}^{-1}
 =D_A(\Phi,e^{i\theta}\Delta,e^{2i\theta}H_R).
\]
The fermions transform with \(U_{PA}\), so their bilinear is invariant.  The
bosonic action is a function of cyclic traces of \(D_A\); conjugation leaves
every trace unchanged.  Equivalently, every trace word is a closed finite-graph
walk and its arrow charges telescope to zero.

This statement requires the Majorana arrow to transform.  If a nonzero
Majorana matrix is frozen and not integrated as a field, the nontrivial phase
is absent and only fermion parity remains.

## 3. Operator theorem and the forced-sextet loophole

The required interactions are neutral:
\[
 LR^c\Phi,\qquad R^cR^cH_R,
 \qquad R^cR^c\Delta_R\Delta_R.
\]
The complete \(H_R\), including \(S_R\), may therefore carry all gauge-required
Majorana/diquark components.  Scalars do not affect the chiral anomaly.

Before symmetry breaking, every nonzero-\(Q_{PA}\) local operator is excluded
provided the complete action and regulator obey the Ward identity.  This
includes the Gate-745 representatives
\[
 LL\Delta_R\Delta_R,\qquad
 R^cR^c\Delta_R^\dagger\Delta_R^\dagger,
\]
as well as the bare holomorphic fourth powers and four-fermion
\(\Delta B=1,2\) classes.

For a fully generic fundamental sextet, however, define
\[
 K_6=\epsilon_{ABCD}S_R^{AB}S_R^{CD}.
\]
It is a Pati--Salam singlet with continuous particle charge \(J=4\), hence
\(q_{PA}(K_6)=1\).  The pure fundamental branch has no independent \(\Delta\),
so its relevant neutral dressings are the dimension-eight combinations
\[
 L^4K_6^\dagger,
 \qquad (R^c)^4K_6
\]
are gauge and particle-phase neutral.  If \(\langle K_6\rangle\ne0\), the
vacuum has spontaneously broken triality and the forbidden four-fermion
\(\Delta B=1,2\) classes return.
This can happen as a gauge-singlet pair condensate even when
\(\langle S_R\rangle=0\), so merely forbidding a colour-breaking elementary
VEV is insufficient.  The \((10,1,3)\) sector has an analogous charged
holomorphic fourth-order invariant.

The strict composite cone removes the sextet loophole algebraically.  Writing
the two weak rows of \(\Delta\) as colour vectors \(u,v\), its sextet component
is
\[
 S_R=u\wedge v.
\]
Hence
\[
 K_6\propto(u\wedge v)\wedge(u\wedge v)=0
\]
identically: this is the Pluecker relation for a decomposable two-form.  At a
rank-one aligned \(\Delta\) vacuum, \(u\wedge v=0\) itself, and the dangerous
\((10,3)\) holomorphic invariant also vanishes by rank.

At such a symmetry-preserving vacuum the useful theorem is stronger than a
finite operator list.  The surviving operation acts on every gauge-invariant
low-energy operator as
\[
 \omega^{4B},\qquad \omega=e^{2\pi i/3}.
\]
Therefore
\[
 \boxed{\Delta B=1,2\ \Longrightarrow\ \text{operator coefficient}=0}
\]
in the symmetry-closed effective action.  Insertions of invariant VEVs and
loops of coloured companions cannot change the charge.  \(\Delta B=3\) is
allowed, as required for the Standard-Model electroweak anomaly.

What remains unproved is that the quantum vacuum really lies on this
rank-one composite orbit and has no charged invariant condensate.  Trace
cyclicity alone does not classify arbitrary external-fermion EFT counterterms;
the Ward identity must also be retained by regularisation, matching and RG.

## 4. The VEV-preserving remnant

Let
\[
 h_B=\operatorname{diag}
 \left(e^{2\pi i/9},e^{2\pi i/9},e^{2\pi i/9},\omega^2\right)
 \in SU(4).
\]
The leptonic \(\Delta_R\) component receives \(\omega\) from
\(\mathbb Z_{3,PA}\) and \(\omega^2\) from \(h_B\).  The neutral
\(X_R^{44}\) component receives \(\omega^2\) from particle triality and
\((\omega^2)^2=\omega\) from \(h_B\).  Thus either the composite rank-one VEV
or an aligned fundamental \(X_R\) VEV is invariant under the combined operation.

Moreover
\[
 h_B^3=\operatorname{diag}(\omega,\omega,\omega,1)
\]
is the unbroken colour centre.  The combined operation consequently has
physical order three.  The sextet and colour-adjoint companions must have zero
one-point VEV in an SM-preserving vacuum.  In the fundamental branch one must
additionally prove that the charged singlets \(K_6\) and the \((10,3)\)
holomorphic invariant do not condense.  No such general vacuum theorem is
presently available.

In the composite branch the Pluecker identity removes \(K_6\), but Gate 410's
crossed spectral quartic actively anti-selects the required rank-one orbit:
at fixed \(r\), \((r^2-2q)^2\) on equal rank two is one quarter of its rank-one
value.  Gate 412 then finds the colour-breaking rank-two global minimum in
spectral-moment Scheme A and \(\Delta=0\) in the committed strict-matching
Scheme B, including the one-loop audit.  Gate 743 constructs a rank-one witness
only for the declared \(\Delta+X\) hybrid, so it cannot be imported as a proof
for the strict composite spectral branch.  A new \(Q_{PA}\)-invariant selector
must overcome both the activation and purity obstructions.

## 5. Faithful Dai--Freed completion

### 5.1 The exact combined group

The continuous particle phase has three-family weak-instanton coefficients
\(+12\) and \(-12\), so its exact quantum subgroup is
\(\mathbb Z_{12}^{PA}\).  Let \(u\) generate this group and let
\[
 c=[(i1_4,1,1)]\in Z(K_\Delta),\qquad \operatorname{ord}(c)=4.
\]
On every field, \(u^3=c\).  Hence
\[
 \frac{K_\Delta\times\mathbb Z_{12}^{PA}}
 {\langle(c^{-1},u^3)\rangle}
 \cong K_\Delta\times\mathbb Z_{3}^{PA},
\]
because \(\mathbb Z_{12}\cong\mathbb Z_4\times\mathbb Z_3\).

The family deck cannot overlap this factor: a nonzero deck power is
family-dependent, whereas the centre and \(PA\) action are family-blind.
Thus, if the deck is promoted from a geometric label to a genuine internal
symmetry, the faithful group is
\[
 G=K_\Delta\times\mathbb Z_{3}^{\rm deck}
 \times\mathbb Z_{3}^{PA}.
\]

### 5.2 Prime-separated bordism audit

Write \(A=\mathbb Z_3^{\rm deck}\times\mathbb Z_3^{PA}\).

At the prime two, \(BA\) is locally contractible.  The anomaly reduces to the
\(K_\Delta\) character already obtained by restricting the anomaly-free
\(\operatorname{Spin}(10)\) chiral spinor.  Both weak factors see twelve
doublets, so both Witten characters vanish.

At the prime three, the central cover
\[
 SU(4)\times SU(2)_L\times SU(2)_R\longrightarrow K_\Delta
\]
has fibre \(\mathbb Z_2\) and is therefore a 3-local equivalence.  In total
degree five, the spin-bordism Atiyah--Hirzebruch spectral sequence has only
the \(q=0,4\) rows.  Since
\(H_4(B\widetilde K;\mathbb Z_{(3)})=\mathbb Z_{(3)}^3\), one obtains
\[
 \Omega_5^{\rm Spin}(BG)_{(3)}
 \cong
 \underbrace{\mathbb Z_9^2}_{\text{two cubic/gravity classes}}
 \oplus
 \underbrace{\mathbb Z_3^2}_{\text{two finite cross classes}}
 \oplus
 \underbrace{\mathbb Z_3^6}_{\text{two finite generators times three }K^2\text{ classes}}.
\]
There is no rank-three type-III class because \(A\) has rank two, and no
mixed 2--3-primary class.

### 5.3 Evaluation on the fermions

With multiplicity eight per family block, the pure sums are
\[
 \begin{array}{c|cc}
 &S_1&S_3\\ \hline
 \text{deck}&48&144\\
 PA&72&216
 \end{array}
\]
and therefore \(S_1=0\pmod3\), \(S_3=0\pmod9\) for both generators.  The two
finite cross invariants are
\[
 \sum d^2p=120=0\pmod3,
 \qquad
 \sum dp^2=120=0\pmod3.
\]

In the integer \(2T(\mathbf{fund})=1\) normalization, the six mixed
gauge-squared coefficients are
\[
 \begin{array}{c|ccc}
 &SU(4)^2&SU(2)_L^2&SU(2)_R^2\\ \hline
 \text{deck}&12&12&12\\
 PA&18&12&24
 \end{array}
 \equiv0\pmod3.
\]
These values exhaust every generator above, so the Dai--Freed character is
trivial on the full faithful group.  By naturality, the VEV-preserving
diagonal baryon-triality subgroup is anomaly-free as well.

This is a conditional statement only in the normal sense that the chosen
global form, line data and promotion of a discrete action are physical inputs.
For proton protection, only \(\mathbb Z_3^{PA}\) must be genuine; if the deck
remains a geometric family label, its extra anomaly audit is simply not
invoked.

## 6. Which branch is the no-fit choice?

The composite branch is the only present no-fit branch on which exact
protection is structurally plausible, but current dynamics rule out its needed
vacuum unless a new derived deformation is found:

- it is already the exact orbit of the committed finite seed;
- its field charges follow from arrow endpoints;
- its Majorana carrier is \(\Delta_R\Delta_R\), not a new particle;
- its baryon Ward identity and faithful anomaly close at an aligned,
  symmetry-preserving vacuum; and
- it avoids the independent sextet spectrum, and also the
  \((15,2,2)\) sector of the fully generic-\(Y\) option.

The fundamental branch is still mathematically natural.  It changes one clear
axiom--the restriction on the right-Majorana seed--and then accepts every field
that follows.  It is not a fit.  What is not natural is selecting only its
\((10,1,3)\) summand, combining it with \(\Delta_R\) from the other branch, and
silently discarding the companions.

Gate 742 remains usable as a declared benchmark EFT, but it is superseded for
claims of spectral origin.  Gates 743--745 remain conditional calculations of
that benchmark, not predictions of the no-fit branch.

## 7. Higgs result: still negative

Every Dirac/bidoublet arrow has
\[
 q_{PA}(\Phi)=0.
\]
Therefore \(\Phi^\dagger\Phi\), its high-scale quadratic and every Hermitian
norm portal are allowed.  In fact the spectral action explicitly contains
\[
 -\frac{F_2\Lambda^2}{4\pi^2}\operatorname{Tr}\Phi_F^2.
\]
The right-Majorana fundamental branch retains the same unprotected
\(\Phi\); making the Dirac seed generic enlarges the problem further by adding
\((15,2,2)\).  Neither choice creates a shift symmetry.

Thus Gate 748 supplies a sharply constrained research candidate for proton
stability, not a viable current vacuum, a completed protection theorem or a
mechanism for the weak scale.  The Higgs
track still needs a genuinely absent/emergent low-energy doublet, an
index-forced kernel jump and a Ward identity eliminating the positive-power
high-scale threshold.  No Higgs mass is predicted here.

## 8. Decision and next step

The gate selects
\[
 \boxed{\text{EXIT C -- the spectral fork and faithful anomaly close;
 the composite-vacuum Ward theorem remains}.}
\]

This is a real change of course:

- retain \(\Phi+\Delta_R\) and the composite Majorana arrow only as the no-fit
  branch to test for a newly derived rank selector, not as a viable current
  vacuum;
- do not use an independent \(X_R\) or its mediator parameters in claims of
  derivation;
- if a renormalizable fundamental Majorana theory is later desired, reopen
  the finite seed and include \(S_R\); include \(H_{15}\) as well only if the
  independent Dirac seed is also made generic;
- prove a rank-one, SM-aligned global vacuum and Ward-preserving matching/RG
  before claiming exact proton protection; and
- keep the Higgs-emergence problem separate.

The next gate should first derive, rather than fit, a particle-phase-invariant
activation and purity deformation of the strict composite spectral potential
whose unique global minimum is the rank-one SM orbit and which overcomes the
certified Scheme-A rank-two and Scheme-B zero minima; it should then prove the
Pluecker/rank ideal and compensated \(\mathbb Z_3\)
survive matching and RG, and exclude charged singlet condensation.  Only then
should it enumerate and run the independent composite-branch coefficients.
It must not reuse the Gate-742 \(M_X,\mu_X,y^X\) thresholds as though they were
spectral data.

There is no coefficient fit and no proton-lifetime number in this gate.

## 9. Sources and internal anchors

- `spectral_algebra_paper/y14_dynamical_spectral_action.tex`, especially the
  72-real kinematic Majorana block, the full-Pati--Salam first-order
  obstruction, and the crossed-square theorem.
- `scripts/410_inner_fluctuation_scalar_sector.py`, for the exact
  16-real \(\Delta\) fluctuation space, semigroup orbit and factor-four
  rank-one anti-selection.
- `scripts/412_dynamical_vacuum_test.py` and Gate 425, for the colour-breaking
  rank-two Scheme-A minimum, the committed Scheme-B zero vacuum and the
  independent gravity-scale exclusion of Scheme A.
- Gate 747 and `scripts/747_spectral_particle_grading_and_higgs_birth.py`, for
  \(Q_{PA}\), arrow charges, trace closure and the preliminary anomaly sums.
- Gates 258 and 593, for the \(K_\Delta\to\operatorname{Spin}(10)\) anomaly
  character and the faithful global-form conventions.
- [Beyond the Spectral Standard Model: Emergence of Pati--Salam
  Unification](https://arxiv.org/abs/1304.8050), for generalized quadratic
  inner fluctuations and the composite/fundamental fork.
- [Grand Unification in the Spectral Pati--Salam
  Model](https://arxiv.org/abs/1507.08161), equations (19)--(24) and Table 2,
  for the forced fundamental scalar representations.
- [Dai--Freed anomalies in particle
  physics](https://arxiv.org/abs/1808.00009), for the refined
  baryon-triality anomaly.
- [Discrete gauge anomalies
  revisited](https://arxiv.org/abs/1808.02881), for the necessary-and-sufficient
  \(\operatorname{Spin}\times\mathbb Z_3\) conditions.
- [Global anomalies in the Standard Model(s) and
  Beyond](https://arxiv.org/abs/1910.11277), for the spin-bordism/AHSS audit of
  Pati--Salam groups.

## 10. Machine-readable payload

~~~json
{"baryon":{"exact_quantum_triality_at_selected_vacuum":false,"faithful_group":"K_Delta x Z3_deck x Z3_PA when deck is promoted","faithful_product_dai_freed_complete":true,"fundamental_branch_condensate_loophole":true,"operator_zero_scope":"all DeltaB=1,2 operators conditional on the strict composite rank-one vacuum and exact Ward-preserving matching","vev_compensated_remnant_exists":true},"decision":{"current_composite_vacuum":"Scheme A selects colour-breaking rank two; committed Scheme B selects Delta=0","fundamental_alternative":"generic H_R=(10,1,3)+(6,1,1), retaining Phi when the unified Y seed is fixed","gate742_hybrid_is_spectral_branch":false,"selected_no_fit_candidate":"committed composite H_R(Delta)=Delta Delta","status":"spectral fork and anomaly closed; current dynamics exclude the required composite vacuum; Higgs track open"},"dependency":{"gate747_common_id":"sc747-bb4087dcb86758bb42be"},"exit":"C","finite_calculus":{"branch_fork_disconnected":true,"committed_composite_branch_derived":true,"composite_sextet_pfaffian_identically_zero":true,"fully_generic_Y_adds_H15":true,"fundamental_X_only_derived":false,"generic_fundamental_requires_seed_axiom_change":true,"left_majorana_zero_block_semigroup_stable":true,"sextet_forced":true},"gate":748,"higgs":{"insulated_from_high_scale":false,"particle_triality_protects_mass":false,"reason":"the neutral bidoublet and its high-scale spectral quadratic remain present"},"scope":{"coefficient_fit_performed":false,"fundamental_branch_selected":false,"higgs_mass_predicted":false,"proton_lifetime_computed":false,"rank_one_composite_vacuum_derived":false,"rank_one_requires_new_pa_invariant_selector":true}}
~~~

**VERDICT: EXIT C.**
