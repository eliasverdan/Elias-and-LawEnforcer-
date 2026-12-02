# Gate 746: structural Higgs insulation and baryon triality (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/746_higgs_insulation_and_baryon_triality.py`  
**Workplan:** `workplans/HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE746_WORKPLAN.md`  
**Dependency:** Gate 745  
**Status:** **EXIT C -- STRUCTURAL BRANCH IDENTIFIED, NOT YET DERIVED**

## Executive result

There is no structural Higgs protection theorem in the current completion.
There is, however, a precise change of course that is natural in the technical
sense and makes a sharp theorem target.

The negative result is general.  If the Higgs and a high-scale breaker are
ordinary linearly realised scalar fields, every internal, family, deck,
parity and CP symmetry leaves their Hermitian norms invariant.  It therefore
also leaves

\[
  (H^\dagger H)(S^\dagger S)
\]

invariant.  On the frozen Pati--Salam card, shared gauge bosons then generate
this portal additively.  No reassignment of ordinary charges can make the
elementary bidoublet natural.

The viable structural escape is stronger:

> **The physical Higgs must not be a local elementary scalar in the
> \(w\)-scale theory.  It must appear only below Pati--Salam breaking as a
> normalisable collective, boundary or holonomy mode with an exact nonlinear
> shift/large-gauge Ward identity.**

Then the coefficient of \(w^2H^\dagger H\) is absent, not cancelled.  The
current metric bundle does not yet derive that mode or Ward identity.  Its
proved symmetric-space flatness belongs to a different coset field, and its
present discrete Wilson line has no continuous Higgs modulus.  Thus this is a
new theorem target, not a reinterpretation of an old result.

The baryon side is more advanced.  The Gate-745 interactions admit the
family-blind grading

\[
 J(L)=1,\qquad J(R^c)=-1,\qquad J(\Delta)=1,\qquad
 J(X)=2,\qquad J(H)=0.
\]

Its independent \(\mathbb Z_3^J\) subgroup preserves the required Dirac,
Majorana and mediator vertices while forbidding the two Gate-745
dimension-five classes, \(X^4\), \(L^4\) and \((R^c)^4\).  The elementary
mixed-gauge, gravitational and cubic anomaly sums vanish, and the scalar VEVs
preserve a diagonal remnant with a broken \(SU(4)\) transformation.  On gauge
singlets \(J=4B\), so the rule is baryon triality: \(\Delta B=0\pmod3\).

This symmetry is **not** the existing family deck.  Replacing the old lift by
one diagonal combination merely swaps the dangerous flavour masks.  Exact
protection requires a genuinely independent, family-blind rule, or an
equivalent spectral trace-word theorem.  Its metric-bundle origin and full
faithful-quotient anomaly audit remain open.

Accordingly Gate 746 selects **EXIT C**.  We have found a coherent structural
branch and a no-fit pass criterion, but not yet derived the two load-bearing
structures from the metric bundle.

## 1. Frozen dependency and no-fit rule

Gate 745 is pinned by

| item | value |
|---|---|
| note SHA-256 | `a2c1958e43e58f2ebfb424f2e082f1b8fc45a26827748750c9515c5b86e69502` |
| common id | `sc745-29f6dc547b1ae4e4fc88` |
| high scale | \(w=5.61\times10^9\,\mathrm{GeV}\) |
| gauge readings | \(g_R=0.458,0.570,0.663\) |

No portal, threshold, Wilson coefficient, low scale or observable is adjusted
in this gate.  A proposed protection passes only if a symmetry identity makes
the entire \(O(w^2)\) heavy contribution vanish for arbitrary allowed heavy
couplings.

## 2. A no-go for ordinary scalar charges

Let an ordinary symmetry \({\cal S}\) act linearly and unitarily on a scalar
\(H\).  Its kinetic term supplies the invariant Hermitian norm

\[
  p=H^\dagger H,\qquad p\longmapsto p.
\]

For any high-scale scalar \(S\), the same argument gives
\(r=S^\dagger S\mapsto r\).  Hence \(pr\) is invariant under every such
symmetry.  For a phase charge this is simply

\[
 q(H^\dagger H)=-q_H+q_H=0,
 \qquad q(S^\dagger S)=-q_S+q_S=0.
\]

This includes continuous and discrete phases, family symmetries, the deck
action, parity and CP.  On the frozen card
\(\Phi=(1,2,2)\) and \(\Delta=(4,1,2)\) are inequivalent gauge
representations, so a symmetry commuting with Pati--Salam cannot mix them into
one irreducible multiplet to evade the norm argument.

The same obstruction survives a breaker swap.  With
\(X=(10,1,3)\), an elementary \(\Phi\) still shares \(SU(2)_R\), and Gate 745
found

\[
 (16\pi^2)\beta_{\eta_{\Phi X}}\big|_{\eta_{\Phi X}=0}=6g_R^4.
\]

Thus an \(X\)-only high-scale branch is cleaner for Majorana breaking but does
not protect an elementary Higgs.  The supplied \(\nu\)-field alternative is
also an ordinary scalar and shares \(SU(4)\) with the high-scale carriers.

The Gate-745 loop unit corresponds to a characteristic heavy scalar mass

\[
 m_{\rm heavy}\sim
 \sqrt{\frac{g_R^4}{16\pi^2}w^2}
 =\frac{g_R^2w}{4\pi}
 =(9.36\times10^7\text{--}1.96\times10^8)\,\mathrm{GeV}.
\]

This is \(7.5\times10^5\)--\(1.6\times10^6\) times 125 GeV before
order-one representation coefficients.  Moving a Goldstone or Wilson-line
mechanism to the same scale \(w\) is therefore not enough by itself; the first
explicit symmetry-breaking scale felt by the physical Higgs must be much
lower or further structurally suppressed.

## 3. Why the current geometric claims do not yet close the problem

Four existing ingredients were checked.

1. **Symmetric-space flatness.**  The proved transitive-isometry argument acts
   on the metric/coset coordinate.  The scalar ledger separately classifies
   the propagating \(\nu\)-doublet as supplied field data.  No field-identity
   map transports the flatness theorem to that physical scalar or to Gate
   742's \(\Phi\).
2. **The existing Goldstone sector.**  The noncompact adjoint direction is a
   coloured \((6,2,2)\), not a colourless Higgs bidoublet.
3. **The Pati--Salam connection.**  Its adjoint is
   \[
   (15,1,1)\oplus(1,3,1)\oplus(1,1,3),
   \]
   with zero \((1,2,2)\) multiplicity.  An internal component of the present
   connection cannot be the Higgs.
4. **The current Wilson line.**  The order-three holonomy is discrete and
   infinitesimally rigid.  Its Wilson modes contain no Higgs doublet, so
   Hosotani protection cannot be imported by name.

The smallest familiar representation target is

\[
 SO(5)/SO(4):\qquad 10=6\oplus4,qquad 4=(2,2).
\]

It supplies exactly four real Goldstone coordinates, i.e. one SM complex
doublet after identifying the conjugate column.  It is a useful target because
it says exactly what a new low-energy bundle/connection sector would have to
produce.  It is **not** presently contained in the committed geometry.
In particular, the programme's existing MacDowell--Mansouri
\(SO(5)/SO(4)\) is a gravitational coset: its \(SO(4)\) is Euclidean
Lorentz, not the internal custodial group.  Equality of the group labels is
not a physical bridge.

There is also a high-scale spurion firewall.  Under an internal custodial
\(Spin(5)\), the frozen breaker \(\Delta_R=(4,1,2)\) is only the
\((1,2)\) half of a spinor
\((2,1)\oplus(1,2)\); \(X_R=(10,1,3)\) is likewise an incomplete
custodial multiplet.  Their VEVs and the heavy \(W_R\) spectrum are therefore
physical \(O(w)\) symmetry-breaking spurions.  Merely writing the
\(SO(5)/SO(4)\) coset cannot insulate the Higgs.  The mode must genuinely
emerge or localise below \(w\), or a form-factor/large-gauge calculation must
show that these physical spurions produce no positive-power \(w\) threshold.
Pseudo-Goldstone Higgs models realise this representation logic, while
gauge-Higgs models replace the shift symmetry by large-gauge invariance; see
[Agashe--Contino--Pomarol](https://arxiv.org/abs/hep-ph/0412089) and
[Hosotani](https://arxiv.org/abs/hep-ph/0607064).

## 4. Exact Higgs pass condition

The successor Higgs theorem must establish all of the following.

1. No propagating local \((1,2,2)\), or equivalent SM Higgs doublet, is present
   in the theory at or above \(w\).
2. A normalisable positive-kinetic Higgs mode appears only in the broken-phase
   low-energy Hilbert space.
3. With explicit SM-breaking spurions switched off, its 1PI action obeys an
   exact nonlinear shift or large-gauge Ward identity.
4. Let \(\Gamma_w\) be the 1PI matching functional after every \(O(w)\)
   state has been integrated out.  The positive-power high-scale projector
   onto the canonically normalised Higgs mass matrix vanishes symbolically,
   \[
   {\mathsf P}_{w^{p>0}}
   \left[Z_H^{-1}\frac{\delta^2\Gamma_w}
   {\delta H_a\,\delta H_b}\right]_{H=0}=0
   \qquad\hbox{for all }a,b,
   \]
   including terms proportional to \(w^2\) times couplings or logarithms, for
   arbitrary values of every symmetry-allowed heavy coupling and at the
   physical \(\Delta_R/X_R\) spurions.
5. The first nonzero Higgs potential depends on a derived low scale \(f\), not
   on a fitted cancellation against \(w\).

Equivalently the answer may depend on a derived IR scale \(f\) and on
\(\log(w/f)\), but it may contain no \(w^2G(s)\) term.  Failure of item 4
kills the branch.  Choosing parameters so that several
nonzero terms cancel is not a pass.

## 5. Independent baryon triality

Write all charges modulo three as

| field | \(L\) | \(R^c\) | \(H\) | \(\Delta\) | \(X\) |
|---|---:|---:|---:|---:|---:|
| \(q_J\) | 1 | 2 | 0 | 1 | 2 |

The required interactions are neutral:

| required operator | charge |
|---|---:|
| \(LR^cH\) | \(1+2+0=0\) |
| \(R^cR^cX\) | \(2+2+2=0\) |
| \(X^\dagger\Delta\Delta\) | \(-2+1+1=0\) |

The unwanted operators are not:

| unwanted operator | charge |
|---|---:|
| \(LL\Delta\Delta\) | 1 |
| \(R^cR^c\Delta^\dagger\Delta^\dagger\) | 2 |
| \(X^4\) | 2 |
| \(L^4\) | 1 |
| \((R^c)^4\) | 2 |

The result is independent of family.  On a Pati--Salam gauge singlet the total
\(B-L\) generator \(T\) vanishes, while

\[
 B=\frac{J+T}{4}.
\]

Consequently \(J=4B\equiv B\pmod3\), and exact
\(\mathbb Z_3^J\) invariance is precisely
\(\Delta B=0\pmod3\).  Proton decay and neutron--antineutron conversion are
forbidden, while a three-generation electroweak sphaleron event with
\(\Delta B=3\) remains allowed.  Discrete gauge baryon triality is a known
proton-protection mechanism; see
[Dreiner--Luhn--Murayama--Thormeier](https://arxiv.org/abs/hep-ph/0610026).

### 5.1 Local anomaly arithmetic

Using signed lifts \(q_J(L)=+1\), \(q_J(R^c)=-1\) and the integer
normalisation \(2T(\mathrm{fund})=1\), the three-family sums are

\[
 A_{SU(4)^2J}=3(2-2)=0,
\]

\[
 A_{SU(2)_L^2J}=3\cdot4=12=0\pmod3,
 \qquad
 A_{SU(2)_R^2J}=-3\cdot4=-12=0\pmod3.
\]

The gravitational and cubic sums cancel between the eight components of
\(L\) and the eight of \(R^c\) in each family.  The ordinary mixed polynomial
conditions for the product with the existing family deck also vanish modulo
three; in nonnegative representatives,
\(\sum d^2J=\sum dJ^2=120=0\pmod3\).

These are strong consistency checks, not a completed global theorem.  The
faithful Pati--Salam quotient, spin structure and full product-group
Dai--Freed anomaly must still be audited.  The relevant modern anomaly
framework is [Hsieh](https://arxiv.org/abs/1808.02881).

### 5.2 The VEV does not break the physical remnant

Let \(\omega=e^{2\pi i/3}\) and define

\[
 h_B=\operatorname{diag}
 \left(e^{2\pi i/9},e^{2\pi i/9},e^{2\pi i/9},\omega^2\right)
 \in SU(4).
\]

The leptonic \(\Delta\) component gets \(\omega\) from
\(\mathbb Z_3^J\) and \(\omega^2\) from \(h_B\).  The neutral
\(X^{44}\) component gets \(\omega^2\) from \(\mathbb Z_3^J\) and
\((\omega^2)^2=\omega\) from \(h_B\).  Both VEVs are invariant.  Moreover

\[
 h_B^3=\operatorname{diag}(\omega,\omega,\omega,1),
\]

which lies in the unbroken colour centre, so the physical combined operation
has order three.

### 5.3 Why the old deck cannot simply be renamed

The committed family deck has

\[
 d(L_{\tau,\mu,e})=(0,1,2),\qquad
 d(R^c_{\tau,\mu,e})=(1,2,0),
\]

and neutral scalars.  It leaves the Gate-745 flavour masks nonempty.  Nor does
the diagonal relabelling \(\widehat q=J+2d\) solve the problem.  It gives
\(\widehat q(L)=\widehat q(R^c)=(1,0,2)\) and permits

\[
 {\cal O}_L:\{\tau\mu,ee\},\qquad
 {\cal O}_R:\{\tau\tau,\mu e\},
\]

as well as \(L_\mu^4\) and \((R^c_\mu)^4\).  It has merely exchanged one
dangerous mask for another.  The family deck and baryon triality must therefore
be independent constraints, unless a stronger spectral trace-word theorem is
proved.

## 6. Optional simplification of the heavy branch

An \(X_R=(10,1,3)\)-only breaker is now the preferred heavy-sector candidate,
but not part of this gate's derived result.  Its colour-singlet component has
\(B-L=-2\) and can choose \(T_R^3=+1\), so

\[
 Y=T_R^3+\frac{B-L}{2}=0.
\]

At Lie-algebra level its VEV has the SM stabiliser and directly gives

\[
 (M_R)_{ij}=y^X_{ij}\langle X_R\rangle
\]

through \(R^cR^cX_R\).  Removing \(\Delta\) removes the two explicit
Gate-745 dimension-five carrier classes and the induced-VEV matching chain.

It does **not** by itself protect the Higgs: an elementary \(\Phi\) still has
the additive \(6g_R^4\) portal source.  It also does not forbid \(X^4\) or
four-fermion baryon violation.  Its global vacuum, coloured Hessian and
faithful stabiliser are unproved.  It is therefore a sensible successor card
only together with an IR-emergent Higgs and independent baryon triality.

## 7. Decision and scope

The structural package selected for attempted derivation is

\[
 \boxed{
 \begin{gathered}
 \text{no elementary Higgs above }w,\\
 \text{IR-emergent shift/large-gauge protected Higgs},\\
 \text{independent exact }\mathbb Z_3^J\text{ baryon triality},\\
 \text{optionally }X_R\text{-only high-scale breaking/Majorana mass}.
 \end{gathered}}
\]

This is not coefficient matching.  The two desired zeros follow from Ward and
selection identities if those identities can be derived.  Today they have not
been derived from the metric bundle, so no Higgs mass prediction and no proton
lifetime is asserted.

The decisive successors are:

1. **Higgs emergence/Ward gate:** construct the physical mode and prove the
   positive-power threshold projector in Section 4 vanishes at the physical
   high-scale spurions.
2. **Baryon grading gate:** derive \(\mathbb Z_3^J\) from the bundle/Dirac trace
   algebra and close the faithful global anomaly audit.
3. **Heavy vacuum gate:** if desired, prove the \(X_R\)-only global minimum,
   Hessian and exact stabiliser.

## 8. Sources and internal anchors

- `gates/700-799/NO_FIT_SCALAR_NATURALNESS_AND_PROTON_GATE_v94.md`, especially
  the portal beta functions and baryon-operator witnesses.
- `gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md`, for the distinction
  between the metric section, supplied propagating scalar and Wilson modes.
- `paper/sm_from_lorentzian_metrics_standalone_clean.tex`, for the
  symmetric-space flatness and current Wilson/coset decompositions.
- [The Minimal Composite Higgs Model](https://arxiv.org/abs/hep-ph/0412089).
- [All-order Finiteness of the Higgs Boson Mass in Dynamical Gauge-Higgs
  Unification](https://arxiv.org/abs/hep-ph/0607064).
- [Baryon Triality and Neutrino Masses from an Anomalous Flavor
  \(U(1)\)](https://arxiv.org/abs/hep-ph/0610026).
- [Discrete gauge anomalies revisited](https://arxiv.org/abs/1808.02881).

## 9. Machine-readable payload

```json
{"baryon":{"candidate":"independent family-blind Z3_J","charges":{"Delta":1,"L":1,"Phi":0,"Rc":2,"X":2},"diagonal_relabel_sufficient":false,"existing_family_deck_sufficient":false,"faithful_global_anomaly_audit_complete":false,"gate745_dimension5_forbidden":true,"geometric_origin_derived":false,"perturbative_discrete_anomaly_sums_pass":true,"required_vertices_allowed":true,"vevs_preserve_diagonal_remnant":true,"X4_and_four_fermion_forbidden":true},"decision":{"current_geometry":"does not yet protect the physical Higgs","selected_branch":"late-emergent shift-protected Higgs plus independent Z3_J","status":"structural target identified, not derived","x_only_heavy_branch":"preferred simplification pending vacuum gate"},"dependency":{"gate745_common_id":"sc745-29f6dc547b1ae4e4fc88"},"exit":"C","gate":746,"heavy_branch":{"x_only_alone_protects_higgs":false,"x_only_alone_protects_proton":false,"x_only_direct_majorana":true,"x_only_rep_level_breaking_to_SM":true,"x_only_vacuum_certified":false},"higgs":{"current_metric_flatness_transports_to_physical_higgs":false,"current_PS_adjoint_contains_bidoublet":false,"current_wilson_line_is_continuous_higgs_modulus":false,"fit_performed":false,"minimal_representation_target":"SO(5)/SO(4)=(2,2)","ordinary_linear_symmetry_forbids_norm_portal":false,"required_mechanism":"H absent above w and emergent below w with exact shift or large-gauge Ward identity","w2_threshold_coefficient_derived_zero":false},"scope":{"new_low_scale_installed":false,"new_symmetry_installed":false,"proton_lifetime_computed":false}}
```

**VERDICT: EXIT C.**
