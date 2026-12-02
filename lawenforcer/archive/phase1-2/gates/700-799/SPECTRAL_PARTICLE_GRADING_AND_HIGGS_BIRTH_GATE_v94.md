# Gate 747: spectral particle grading and Higgs-birth obstruction (v94)

**Date:** 2026-08-28  
**Certificate:** scripts/747_spectral_particle_grading_and_higgs_birth.py  
**Workplan:** workplans/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE747_WORKPLAN.md  
**Dependency:** Gate 746  
**Status:** **EXIT P -- PARTICLE/CPT GRADING DERIVED, PROTECTION CONDITIONAL; HIGGS BIRTH OBSTRUCTED**

## Executive result

This attempt makes genuine progress on the baryon problem, but not on the
Higgs problem.

The Gate-746 baryon charges were not an arbitrary lucky assignment.  They are
forced by a canonical distinction already present in the recovered finite
module: particle blocks versus their CPT-conjugate blocks.  The corresponding
operator is

\[
 Q_{\rm PA}=\operatorname{diag}(+1,+1,-1,-1)_{PL,PR,AL,AR}.
\]

It is built from the central support projectors of the finite Pati--Salam
algebra.  Its phase is also the real lift of the central \(U(1)\subset U(4)\)
whose local gauge direction is removed by unimodularity.  It is family blind
and commutes with the independent family deck action.

The finite Dirac graph then forces

\[
 q(L,R^c,\Phi,\Delta,X)=(1,2,0,1,2)\pmod3.
\]

Every spectral trace word is a closed finite-graph walk.  Its arrow charges
telescopes, so a cyclic spectral action contains only charge-zero words.
This is the sought structural reason that \(X^4\), the two unwanted
dimension-five classes and the dangerous four-fermion classes are absent
from a symmetry-closed Majorana-arrow completion.

There is one precise caveat.  A fixed nonzero Majorana operator is not
invariant under this phase: its block transforms with charge two.  The strict
fixed-\(D_F\) triple therefore retains only fermion parity.  The continuous
phase becomes an actual covariance only when the Majorana arrow is a
dynamical equivariant field.  The existing composite
\(M(\Delta)\sim\Delta\Delta\) branch has exactly this covariance.  The
independent Gate-742 \(X_R=(10,1,3)\), however, is a declared field and has
not yet been derived as that finite-calculus arrow.  A faithful
product-group Dai--Freed audit also remains open.  Thus the charge origin and
trace theorem are derived, while exact proton protection for the chosen
fundamental-\(X\) completion remains conditional.

The same structure does nothing for the Higgs.  The Higgs arrow is neutral,
the Hermitian norm portal remains allowed, and the Gate-410 spectral action
already contains a high-scale quadratic term for the bidoublet.  No current
projector, boundary condition or Wilson sector makes a Higgs doublet absent
above \(w\) and present below it.

There is also an exact internal-\(SO(5)\) obstruction.  The current ambient
algebra contains no colourless weak four that could extend the weak
\(SO(4)\) to \(SO(5)\).  The smallest genuine metric-carrier enlargement is
\(SO(6,5)\), but it requires mirror matter and completed heavy scalar
multiplets and still does not protect the Higgs against \(O(w)\) custodial
spurions.

Gate 747 therefore selects **EXIT P**.  The baryon charge ledger is now
structural rather than invented.  The next baryon task is narrow.  The Higgs
task remains a genuinely new low-energy operator/index problem.

## 1. Canonical origin of the grading

Write

\[
 {\cal A}_{PS}=M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R
\]

and let \(e_4,e_L,e_R\) be its three central unit projectors.  In the recovered
block representation,

\[
\begin{aligned}
 p_P&=\pi(e_L+e_R)=\operatorname{diag}(1,1,0,0),\\
 p_A&=\pi(e_4)=\operatorname{diag}(0,0,1,1).
\end{aligned}
\]

They are complementary, so their difference is canonical:

\[
 Q_{\rm PA}=p_P-p_A
 =\operatorname{diag}(+1,+1,-1,-1).
\]

It obeys

\[
 [Q_{\rm PA},\pi({\cal A}_{PS})]=0,\qquad
 [Q_{\rm PA},\gamma_F]=0,\qquad
 J_FQ_{\rm PA}J_F^{-1}=-Q_{\rm PA}.
\]

Because \(J_F\) is antiunitary, the last minus sign cancels the conjugation of
\(i\).  Hence

\[
 U_{\rm PA}(\theta)=e^{i\theta Q_{\rm PA}},
 \qquad
 J_FU_{\rm PA}(\theta)J_F^{-1}=U_{\rm PA}(\theta).
\]

This is not a name assigned after seeing the answer.  Let

\[
 z_\phi=(e^{i\phi}1_4,1,1)\in U({\cal A}_{PS}).
\]

Its real lift is

\[
 \pi(z_\phi)J_F\pi(z_\phi)J_F^{-1}
 =e^{-i\phi Q_{\rm PA}}.
\]

Script 409 independently identifies this same central \(u(1)\subset u(4)\)
as the direction removed from the local Pati--Salam gauge algebra by
unimodularity.  The natural interpretation is therefore a constant/global
particle phase left by geometry, not a newly invented charge.

For three generations,

\[
 \pi^{(3)}(a)=\pi^{(1)}(a)\otimes1_3,
\]

so \(Q_{\rm PA}\) is tensored with \(1_3\).  It commutes with the old family
deck and cannot be reduced to a relabelling of it.

### 1.1 Uniqueness

Let a family-blind phase act on the four sectors as

\[
 (u_{PL},u_{PR},u_{AL},u_{AR}).
\]

Compatibility with \(J_F\) requires

\[
 u_{AL}=\overline{u}_{PL},\qquad
 u_{AR}=\overline{u}_{PR},
\]

and a neutral nonzero Dirac edge requires \(u_{PL}=u_{PR}=u\).  Thus, up to
fermion parity, the only continuous phase is

\[
 (u,u,\bar u,\bar u)=e^{i\theta Q_{\rm PA}}.
\]

The mod-three enumeration gives only

\[
 (0,0,0,0),\quad(1,1,2,2),\quad(2,2,1,1).
\]

So the nontrivial \(\mathbb Z_3\) direction is unique up to inversion.

## 2. The field charges are arrow differences

For a block \(T:{\cal H}_j\to{\cal H}_i\),

\[
 U_{\rm PA}T U_{\rm PA}^{-1}
 =e^{i\theta(q_i-q_j)}T.
\]

In the all-left physical convention, \(L\) lies in \(PL\) and
\(R^c=J_F(PR)\) lies in \(AR\).  Therefore

\[
 q(L)=+1,\qquad q(R^c)=-1.
\]

The Dirac/Higgs arrow joins \(PL\) to \(PR\), so

\[
 q(\Phi)=q(PR)-q(PL)=0.
\]

The Majorana arrow is \(AR\to PR\), so

\[
 q(M)=q(PR)-q(AR)=2.
\]

There are then two possible realizations.

1. A fundamental Majorana-arrow field \(X\) must have \(q(X)=2\).
2. In the derived generalized inner-fluctuation branch,
   \(M(\Delta)\sim\Delta\Delta\), so
   \(2q(\Delta)=2\pmod3\), uniquely giving \(q(\Delta)=1\).

This reproduces the complete Gate-746 ledger:

| field | \(L\) | \(R^c\) | \(\Phi\) | \(\Delta\) | \(X\) |
|---|---:|---:|---:|---:|---:|
| derived \(q_{\rm PA}\) | 1 | 2 | 0 | 1 | 2 |

The required operators are neutral:

\[
\begin{array}{c|c}
 LR^c\Phi & 1+2+0=0\\
 R^cR^cX & 2+2+2=0\\
 X^\dagger\Delta\Delta & -2+1+1=0\\
 R^cR^c\Delta\Delta & 2+2+1+1=0
\end{array}
\quad(\bmod 3).
\]

The unwanted operators are charged:

\[
\begin{array}{c|c}
 LL\Delta\Delta & 1\\
 R^cR^c\Delta^\dagger\Delta^\dagger & 2\\
 X^4 & 2\\
 L^4 & 1\\
 (R^c)^4 & 2
\end{array}
\quad(\bmod 3).
\]

Nothing in this calculation uses a fitted coefficient or observed proton
lifetime.

## 3. Spectral closed-walk theorem

The four finite sectors are vertices of a directed graph and the nonzero
blocks of the fluctuated Dirac operator are its arrows.  Every monomial
contributing to

\[
 \operatorname{Tr}D_F^n
\]

is a closed finite-graph walk.  If its successive arrows have charges
\(q_{i_{k+1}}-q_{i_k}\), their total is

\[
 \sum_k(q_{i_{k+1}}-q_{i_k})=0.
\]

The sum telescopes because the final vertex equals the initial vertex.
Moreover the Majorana arrow is the only bridge between the particle and CPT
halves, so every closed walk contains equal numbers of \(M\) and
\(M^\dagger\).

This abstract result is visible in the exact Gate-410 formulas:

\[
\begin{aligned}
 \operatorname{Tr}D_F^2
 &=4\operatorname{Tr}(Y^\dagger Y)
   +2\operatorname{Tr}(M^\dagger M),\\
 \operatorname{Tr}D_F^4
 &=4\operatorname{Tr}(Y^\dagger Y)^2
   +2\operatorname{Tr}(M^\dagger M)^2
   +8\operatorname{Tr}(YY^\dagger MM^\dagger).
\end{aligned}
\]

There is no holomorphic \(M^4\) word.  Consequently, if \(X\) is the
Majorana-arrow field and the ultraviolet bosonic action is the cyclic
spectral closure, \(X^4\) cannot be generated.  With the same exact Ward
restriction, counterterms carrying nonzero \(Q_{\rm PA}\) charge are absent
to every perturbative order.

### 3.1 The exact caveat

For a fixed Majorana matrix,

\[
 U_{\rm PA}(\theta)D_F(Y,M)U_{\rm PA}(\theta)^{-1}
 =D_F(Y,e^{2i\theta}M).
\]

Thus a fixed nonzero \(M\) is invariant only when \(u^2=1\).  This is the
strict fixed-\(D_F\) commutant result already found at Gate 590: the connected
Dirac-plus-Majorana graph collapses a commuting weight to a scalar.  A
nontrivial \(\mathbb Z_3\) is therefore not an automorphism of that fixed
triple.

The correct distinction is:

- the composite \(M(\Delta)=\Delta\Delta\) fluctuation space is closed under
  the phase and carries the derived charge \(q(\Delta)=1\);
- a fundamental \(X_R\) completion is covariant only after \(X_R\) is
  identified with the \((10,3)\) Majorana-arrow component;
- Gate 742 supplies \(X_R\) as a declared EFT scalar, but does not derive that
  finite-calculus identification.

The minimal missing baryon datum is therefore an **equivariant Majorana-arrow
completion**: derive the relevant bundle section and prove that the complete
UV action is closed under its canonical \(U_{\rm PA}\) covariance.  This is a
structural representation choice, not a coefficient fit.

## 4. Why the quantum remnant is baryon triality

The continuous particle phase has three-family mixed \(SU(2)\) anomaly
coefficients \(+12\) and \(-12\) in the integer \(2T({\bf2})=1\)
normalisation.  Its instanton-safe subgroup is therefore \(\mathbb Z_{12}\).

At \(\theta=\pi/2\), the phase acts as

\[
 (L,R^c,\Delta,X)\longmapsto(i,-i,i,-1),
\]

which is precisely the action of the gauged \(SU(4)\) centre on
\({\bf4},\bar{\bf4},{\bf4},{\bf10}\).  Dividing by this gauge redundancy gives

\[
 \mathbb Z_{12}/\mathbb Z_4\cong\mathbb Z_3.
\]

On gauge singlets this is \(J=4B\), hence baryon triality.  Electroweak
sphalerons with \(\Delta B=3\) are allowed, while \(\Delta B=1,2\) operators
are not.

The direct modern anomaly check agrees.  With 24 left-Weyl components of
charge one and 24 of charge two,

\[
 \Delta s_1=72=0\pmod3,\qquad
 \Delta s_3=216=0\pmod9.
\]

The mixed Pati--Salam coefficients are

\[
 (A_{SU(4)^2J},A_{SU(2)_L^2J},A_{SU(2)_R^2J})
 =(18,12,24)=0\pmod3.
\]

Every one of the eight nonzero characters of
\(\mathbb Z_3^{\rm deck}\times\mathbb Z_3^{\rm PA}\) passes the same
linear/cubic test, and the ordinary mixed cubic sums are

\[
 \sum d^2J=\sum dJ^2=120=0\pmod3.
\]

These results go beyond Gate 746's local arithmetic, but they do not yet
constitute the full faithful-quotient product-group Dai--Freed theorem.
Until that last global audit and the equivariant-arrow completion are done,
the programme should say “derived grading with conditional exact
protection,” not “installed discrete gauge symmetry.”

## 5. Why this does not insulate the Higgs

The grading fixes the Higgs arrow to be neutral:

\[
 q_{\rm PA}(\Phi)=0.
\]

It therefore leaves both \(\Phi^\dagger\Phi\) and every Hermitian norm portal
neutral.  More strongly, the spectral branch already produces the bidoublet
above Pati--Salam breaking.  Gate 410 has an eight-real-dimensional
\(\Phi\) inner-fluctuation manifold and the exact spectral potential

\[
 V_{\rm spec}
 =-\frac{F_2\Lambda^2}{4\pi^2}\operatorname{Tr}\Phi_F^2
  +\frac{F_0}{8\pi^2}\operatorname{Tr}\Phi_F^4.
\]

So the same trace principle that helps the baryon side explicitly generates
a high-scale Higgs quadratic.  It cannot be the missing Higgs protection
mechanism.

The exhaustive current carrier audit gives:

- \(\Phi_{\rm EFT}\) is a declared elementary bidoublet already present above
  the heavy thresholds;
- the supplied \(\nu\)-field is also a local field and has no derived
  physical zero-mode theorem;
- the rigorous ADE/orbifold kernels are fixed-rank Pati--Salam-singlet family
  spaces, not Higgs doublets;
- the Wilson representation variety is finite and infinitesimally rigid, so
  it has no continuous Wilson modulus;
- the physical fibre Hilbert majorant and \(w\)-dependent self-adjoint domain
  needed for a spectral-flow theorem have not been constructed.

For a norm-resolvent-continuous Fredholm family with a gap, a Riesz-projector
rank is locally constant.  A Higgs channel cannot change from rank zero above
\(w\) to one complex doublet below \(w\) without either an index-forced
spectral crossing or a genuine domain/topology transition.  No such family,
crossing or transition exists in v94.

The logically first missing result is therefore an **\(X_R\)-dependent Higgs
kernel-jump lemma**:

1. construct a positive physical Hilbert bundle and a self-adjoint Fredholm
   family \(L_x\);
2. prove rank zero in the Higgs channel before breaking;
3. prove exactly one normalisable positive-residue complex doublet at
   \(x=w\), with a gap to all other modes; and
4. force the jump by an equivariant index or derived boundary/domain change,
   rather than a tuned eigenvalue crossing.

The **second missing lemma** would then derive a nonlinear shift or
large-gauge Ward identity and prove Gate 746's positive-power-\(w\) mass
projector vanishes.  It is premature to compute a threshold before the first
lemma exists.

## 6. Exact obstruction to reusing an internal \(SO(5)\)

Complexifying the current ambient algebra gives

\[
 \mathfrak{so}(10,\mathbb C)
 =(\mathbf{15},\mathbf1)
  \oplus(\mathbf1,\mathbf6)
  \oplus(\mathbf6,\mathbf4)
\]

under \(\mathfrak{so}(6)\oplus\mathfrak{so}(4)\).  A custodial
\(SO(5)/SO(4)\) Higgs would require a colourless
\((\mathbf1,\mathbf4)\).  Its multiplicity is zero.

Equivalently,

\[
 C_{\mathfrak{so}(6,4)}(\mathfrak{so}(6))
 =\mathfrak{so}(4),
\]

whose dimension is six, not the ten needed for \(\mathfrak{so}(5)\).
Choosing a direction inside the available
\((\mathbf6,\mathbf4)\) breaks \(SU(4)\); after
\(\mathbf6\downarrow SU(3)=\mathbf3+\bar{\mathbf3}\), it also breaks colour.
It is not a colourless Higgs.

The unique minimal compact Lie-algebra enlargement adding exactly the missing
four generators is

\[
 \mathfrak{so}(6)\oplus\mathfrak{so}(5)
 \subset\mathfrak{so}(6,5),
\]

with global candidate

\[
 K_{\Delta,5}
 =\frac{\operatorname{Spin}(6)\times\operatorname{Spin}(5)}
 {\langle(-1_6,-1_5)\rangle}.
\]

This means adding one real negative-norm carrier direction.  It is small at
the Lie-algebra level but not in matter content.  A chiral
\((4,2,1)+(\bar4,1,2)\) family does not form one
\(\operatorname{Spin}(5)\) multiplet; completing it introduces mirror halves.
Likewise \(\Delta_R\) needs its left partner, and \(X_R\) needs
\((10,3,1)\) and \((10,2,2)\) partners.

Most importantly, the physical \(O(w)\) breaker VEVs are still custodial
spurions unless that full completion and its Ward identity are proved.
Therefore merely enlarging to \(SO(6,5)\) does not protect the Higgs.
Its centre also supplies no new \(\mathbb Z_3\), so it does not replace the
independent baryon grading.

## 7. MacDowell--Mansouri correction

The present monolith contains two statements about the same induced Lorentz
embedding that cannot both be true.

Its proved branching is

\[
 \mathfrak{so}(6,4)\downarrow_{\rho(\mathfrak{so}(1,3))}
 =(2,1)\oplus(1,2)\oplus(1,1)\oplus(1,0)\oplus(0,1),
\]

which contains no Lorentz vector
\((\tfrac12,\tfrac12)\).  Elsewhere it states that the same induced Lorentz
embedding extends canonically to \(\mathfrak{so}(1,4)\) or
\(\mathfrak{so}(2,3)\) by four translation generators transforming as that
vector.  But every such extension necessarily restricts as

\[
 \mathfrak{so}(1,4)\downarrow\mathfrak{so}(1,3)
 =\mathfrak{so}(1,3)\oplus(\tfrac12,\tfrac12).
\]

Thus the claimed extension of the same induced Lorentz embedding does not
exist.  A different Cartan/soldering embedding could be supplied, but it
would be new structure.  Its tetrad would in any case be a spacetime
vector-valued one-form, not an internal scalar Higgs.

This correction blocks reuse of the monolith's gravitational
\(SO(5)/SO(4)\) language as Higgs protection.  It does not invalidate the
particle/CPT grading theorem above.

## 8. Decision, naturalness and next step

The baryon result is technically natural:

- its generator is a canonical central-support difference;
- its field charges are arrow differences;
- its selection rule follows from trace cyclicity;
- its \(\mathbb Z_3\) remnant follows from the three-family anomaly modulo a
  gauged centre.

What remains is not freedom to adjust charges.  It is the concrete question
whether the chosen Majorana carrier is truly the equivariant finite arrow and
whether the faithful global anomaly vanishes.

The Higgs result is negative for the current programme.  Adding \(SO(6,5)\)
would be mathematically minimal but physically substantial.  The cleaner
course remains a genuinely low-energy emergent Higgs sector whose
kernel-jump and Ward identities are derived before matching.

Accordingly:

\[
 \boxed{\text{EXIT P -- canonical baryon grading derived; exact completion
 conditional; current Higgs birth obstructed}.}
\]

There is no Higgs mass prediction and no proton lifetime in this gate.

The next no-fit gate should address only the **equivariant Majorana-arrow
completion**.  If it closes, run the faithful
\(K_\Delta\times\mathbb Z_3^{\rm deck}\times\mathbb Z_3^{\rm PA}\)
Dai--Freed audit.  The Higgs track should pause until an actual
\(w\)-dependent Fredholm family or low-scale collective sector is proposed.

## 9. Sources and internal anchors

- scripts/409_ps_finite_triple_complete.py, for the four-sector
  representation, real structure, unimodularity and finite Dirac blocks.
- scripts/410_inner_fluctuation_scalar_sector.py, for
  \(M(\Delta)=\Delta\Delta\) and the exact trace formulas.
- gates/500-599/FINITE_TRIPLE_WEIGHT_VACUUM_GATE_v94.md, for the strict
  fixed-\(D_F\) commutant obstruction.
- gates/200-299/THREE_GENERATION_FINITE_TRIPLE_GATE_v94.md, for the family
  tensor factor.
- gates/500-599/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md, for the
  \(\operatorname{Spin}\times\mathbb Z_3\) conditions.
- gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md and
  gates/500-599/HOSOTANI_TRANSMUTATION_GATE_v94.md, for the scalar and Wilson
  inventories.
- [The Spectral Action Principle](https://arxiv.org/abs/hep-th/9606001).
- [Grand Unification in the Spectral Pati--Salam
  Model](https://arxiv.org/abs/1507.08161).
- [Discrete gauge anomalies revisited](https://arxiv.org/abs/1808.02881).

## 10. Machine-readable payload

~~~json
{"baryon":{"Q_PA":"diag(+1,+1,-1,-1) on (PL,PR,AL,AR)","charge_ledger_intrinsic":true,"composite_Delta_branch_covariant":true,"continuous_origin":"real lift of the central U(1) in U(4), removed from the local gauge algebra by unimodularity","faithful_product_dai_freed_complete":false,"family_deck_independent":true,"field_charges_mod3":{"Delta":1,"L":1,"Phi":0,"Rc":2,"X":2},"fixed_majorana_triple_has_nontrivial_Z3":false,"fundamental_X_identification_derived":false,"operator_zeros_conditional":true,"spectral_closed_walk_selection":true,"spin_times_Z3_anomaly_pass":true},"decision":{"derived":"canonical particle/CPT grading and spectral closed-walk charge theorem","next":"derive the equivariant Majorana-arrow completion, then the faithful product anomaly; do not fit coefficients","not_derived":"fundamental-X finite-calculus origin, faithful product Dai-Freed theorem, Higgs birth and Ward identity","status":"partial structural derivation"},"dependency":{"gate746_common_id":"sc746-4b4dc0f22ea0e9ac923f"},"exit":"P","gate":747,"higgs":{"MM_same_embedding_consistent":false,"current_SO5_extension_exists":false,"elementary_Phi_present_above_w":true,"first_missing_lemma":"X_R-dependent equivariant Higgs kernel jump, followed by an exact Ward identity","gate410_quadratic_term_present":true,"kernel_birth_family_defined":false,"minimal_extension_closes_threshold":false,"minimal_metric_extension":"SO(6,5) with Spin(6)xSpin(5) maximal compact","particle_grading_protects_mass":false},"scope":{"coefficient_fit_performed":false,"higgs_mass_predicted":false,"proton_lifetime_computed":false,"strict_metric_bundle_closed":false}}
~~~

**VERDICT: EXIT P.**
