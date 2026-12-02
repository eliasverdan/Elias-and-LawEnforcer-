# Gate 745: no-fit scalar naturalness, proton and coefficient-budget gate (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/745_no_fit_scalar_naturalness_and_proton.py`  
**Workplan:** `workplans/NO_FIT_NATURALNESS_GATE745_WORKPLAN.md`  
**Dependencies:** Gates 742--744 (Gates 736 and 741 are transitive)  
**Status:** **EXIT T -- NO-FIT NATURAL-UV TEST FAILS; TUNED CARRIER MODULE SURVIVES**

## Executive result

This gate performs no fit. It keeps the Gate-742 field card and asks whether
the Gate-743 light-Higgs surface is preserved by interactions already in that
card. It is not.

The Pati--Salam/Majorana carrier and heavy vacuum remain legal. The failure is
specific: an elementary bidoublet Higgs at \(v=246\,\mathrm{GeV}\), coupled
to a \(w=5.61\times10^9\,\mathrm{GeV}\) sector, is not technically natural
in this nonsupersymmetric completion. Shared \(SU(2)_R\) gauge exchange
generates an allowed portal transverse to the tree alignment. The dangerous
coordinate is the *departure* from that alignment,

\[
a_H\equiv\lambda_s-\frac14\lambda_t,
\]

not either portal coefficient separately. On the Gate-743 surface \(a_H=0\),

\[
(16\pi^2)\beta_{a_H}\big|_{a_H=0}
=\frac94g_R^4,\qquad
(16\pi^2)\beta_{\lambda_t}^{\mathrm{gauge}}\big|_0=0.
\]

The largest positive alignment-breaking portal compatible with the electroweak stationary
point is

\[
a_{H,\mathrm{crit}}=\frac{m_h^2}{2w^2}
=2.48235739\times10^{-16}.
\]

The frozen loop unit \(g_R^4/(16\pi^2)\) is \(2.79\times10^{-4}\) to
\(1.22\times10^{-3}\), already \(1.12\times10^{12}\) to
\(4.93\times10^{12}\) times \(a_{H,\mathrm{crit}}\) before the exact \(9/4\)
beta coefficient. The carrier module may be matched by cancelling this with a
boundary mass. That is precisely the fit this gate forbids.

Gauge plus deck symmetry also permits dimension-five baryon-number violation,
so exact proton safety needs an independent UV selection rule or suppression
scale. Finally, the five exact-deck neutral coefficients give an exactly
degenerate light-neutrino pair for every value of those coefficients. This
reconfirms Gate 732's rejection of the no-lifting descendant.

The **T** exit is scoped only to the reusable scalar/Majorana carrier module:
its heavy vacuum is not mathematically excluded, although its Higgs boundary
must be tuned. The complete frozen exact-deck no-lifting descendant receives
the branch-local **R** subverdict. The completion therefore fails as a
minimal natural ultraviolet dynamics; **T is not a survival verdict for the
full descendant**.

## 1. Frozen card and integrity pins

\[
G_{\mathrm{PS}}=
\frac{SU(4)_C\times SU(2)_L\times SU(2)_R}{\mathbb Z_2},
\]

\[
L=(4,2,1),\quad R^c=(\bar4,1,2),\quad
\Phi=(1,2,2),\quad \Delta_0=(4,1,2),\quad X_R=(10,1,3).
\]

All three scalars have total deck charge zero, while

\[
q(L_{\tau,\mu,e})=(0,1,2),\qquad
q(R^c_{\tau,\mu,e})=(1,2,0).
\]

The selected vertices remain

\[
\frac12y^X_{ij}R^c_iR^c_jX_R+
\mu_X X_R^\dagger(\Delta_0\Delta_0)_{(10,3)}
+\mathrm{h.c.}
\]

No field, symmetry, threshold order or observable-selected coefficient is
added. The dependency notes are pinned:

| gate | note SHA-256 | common id |
|---|---|---|
| 742 | `41dd0e006eafde4c34d8539da8e4110406affcc74eb29b4fd12ad0485ceaf612` | `sc742-dbc965c69c7254ec74f8` |
| 743 | `364bcf4f2de91fe838acdfd9f4a9a824f4146f96c8da66e964b35a3472e8432a` | `sc743-270d852a60b4abb23ce2` |
| 744 | `0a81e613682415b28634b4afb3186374655a5c24db3e56db85a823fe624ecfe5` | `sc744-189ca55ddde487f49dc1` |

The sensitivity arithmetic uses only the registered values

\[
w=5.61\times10^9\,\mathrm{GeV},\quad
v=246\,\mathrm{GeV},\quad m_h=125\,\mathrm{GeV},
\]

\[
\lambda_\Delta=\zeta=\kappa_\Delta=1,\qquad
\lambda_\Phi=\frac{m_h^2}{2v^2}=0.12909809\ldots .
\]

## 2. Renormalisable nonderivative scalar-potential census

A Weyl-character constant-term calculation at every
field/conjugate multidegree of total degree at most four gives **34 real
coefficients**, excluding vacuum energy:

| sector | real coefficients |
|---|---:|
| quadratic | 5 |
| cubic | 2 |
| quartic, \(\Phi\) | 6 |
| quartic, \(\Delta\) | 2 |
| quartic, \(X\) | 7 |
| \(\Phi\)--\(\Delta\) | 4 |
| \(\Phi\)--\(X\) | 4 |
| \(\Delta\)--\(X\) | 4 |
| **total** | **34** |

The representation checks include

\[
\operatorname{Sym}^2(4,2)=(10,3)\oplus(6,1)
\]

for the two \(\Delta^2(\Delta^\dagger)^2\) norms, and

\[
\operatorname{Sym}^2(10,3)=
(35,5)\oplus(35,1)\oplus(20',5)\oplus(20',1)\oplus(45,3)
\]

for the five \(X^2(X^\dagger)^2\) norms. In addition,

\[
\dim[\operatorname{Sym}^4(10,3)]^{G_{\mathrm{PS}}}=1,
\]

so the potential contains one complex holomorphic \(X^4\) coefficient.

This is the complete **nonderivative scalar-potential invariant-space dimension
through degree four in the canonical field basis**. It is not a claim that all
34 tensors are algebraically independent generators of the unrestricted
invariant ring, nor is it a count of derivative counterterms. The certificate
computes the full potential Hilbert coefficients through degree four; an
explicit indexed basis and 34-coefficient beta/matching system remain open.

Because \((2,2)\) is a real gauge representation, holomorphic
\(\Phi\)--\(\widetilde\Phi\) kinetic mixing is also gauge allowed. Canonical
kinetic terms are a scale-dependent basis convention, not a protecting
symmetry.

## 3. Portal ledger and RG obstruction

Define

\[
p=\operatorname{Tr}\Phi^\dagger\Phi,\qquad
r=\operatorname{Tr}\Delta^\dagger\Delta,
\]

\[
j_\Phi^a=\Phi^\dagger t^a\Phi,\qquad
j_\Delta^a=\Delta^\dagger t^a\Delta,\qquad
t^a=\frac{\sigma^a}{2}.
\]

The four real portal directions may be written

\[
V_{\Phi\Delta}
=\lambda_spr+\lambda_tj_\Phi^aj_\Delta^a
+[\kappa_{\Phi\Delta}\det\Phi\,r+\mathrm{h.c.}],
\]

where \(\kappa_{\Phi\Delta}\) is complex. Thus there are four real portal
directions. The exact \(SU(2)\) identity is

\[
\operatorname{Tr}_R[(\Phi^\dagger\Phi)(\Delta\Delta^\dagger)]
=\frac12pr+2j_\Phi\!\cdot j_\Delta.
\]

Gate 743 therefore chooses

\[
\lambda_s=\frac{\zeta}{2},\qquad
\lambda_t=2\zeta,\qquad
\lambda_s=\frac{\lambda_t}{4}
\]

to leave one column \(H_1\) light and give the other
\(m_{H_2}^2=\zeta w^2\). This is a valid tree witness, not a Ward identity.
Equivalently, the light direction is controlled by

\[
a_H\equiv\lambda_s-\frac14\lambda_t,
\qquad a_H=0\quad\hbox{on the Gate-743 alignment surface}.
\]

With all mixed scalar coefficients set to zero, simultaneous fundamental
\(SU(2)_R\) backgrounds give

\[
(M_V^2)^{ab}
=g_R^2\sum_\varphi\varphi^\dagger\{t^a,t^b\}\varphi
=\frac{g_R^2}{2}(p+r)\delta^{ab},
\]

\[
\operatorname{Tr}M_V^4=\frac34g_R^4(p+r)^2.
\]

In the vector Coleman--Weinberg term, the \(pr\) pole/log residue is

\[
\frac{1}{16\pi^2}\frac98g_R^4pr.
\]

RG differentiation doubles the pole/log coefficient. Since the gauge-only
additive current-portal beta vanishes, the beta normal to the alignment
surface is

\[
(16\pi^2)\beta_{a_H}\big|_{a_H=0}
=(16\pi^2)\left(\beta_{\lambda_s}-\frac14\beta_{\lambda_t}\right)
=\frac94g_R^4.
\]

The gauge-only additive \(\beta_{\lambda_t}\) is zero because the fundamental
anticommutator is proportional to \(\delta^{ab}\). Gauge flow is therefore
**transverse** to the Gate-743 alignment line. The corresponding
\(\Phi\)--\(X\) norm portal has

\[
(16\pi^2)\beta_{\eta_s}\big|_0
=3C_2(3)g_R^4=6g_R^4.
\]

A full beta system can alter a trajectory but cannot erase these additive
sources without a cancellation or an extra symmetry.

### Frozen sensitivity table

| \(g_R\) | \(g_R^4/(16\pi^2)\) | loop unit / \(a_{H,\mathrm{crit}}\) | \((9/4)\) source per e-fold |
|---:|---:|---:|---:|
| 0.458 | \(2.78639\times10^{-4}\) | \(1.12248\times10^{12}\) | \(6.26938\times10^{-4}\) |
| 0.570 | \(6.68467\times10^{-4}\) | \(2.69287\times10^{12}\) | \(1.50405\times10^{-3}\) |
| 0.663 | \(1.22359\times10^{-3}\) | \(4.92913\times10^{12}\) | \(2.75307\times10^{-3}\) |

This table evaluates the beta vector on the proposed alignment surface; it
does not select a logarithmic interval.

## 4. Heavy thresholds and the tuning

After \(\Delta\) obtains \(w\), the alignment-breaking coordinate adds
\(a_Hw^2\) to the light-Higgs quadratic term. The desired positive stationary
point requires

\[
a_H<a_{H,\mathrm{crit}}
=\lambda_\Phi\frac{v^2}{w^2}
=\frac{m_h^2}{2w^2}
=2.48235739\times10^{-16}.
\]

Ten-percent stability of \(v^2\) needs approximately

\[
|a_H|\lesssim2.48\times10^{-17}.
\]

Heavy-vector matching has the power counting

\[
\delta m_H^2\sim
c_V\frac{g_R^4}{16\pi^2}w^2,\qquad c_V=O(1),
\]

with a scheme- and spectrum-dependent finite \(c_V\). At \(g_R=0.663\),

\[
\frac{g_R^4w^2}{16\pi^2}
=3.8508\times10^{16}\,\mathrm{GeV}^2,
\]

whereas \(m_h^2/2=7.8125\times10^3\,\mathrm{GeV}^2\). This is a ratio
\(4.93\times10^{12}\). It is physical heavy-threshold sensitivity, not a
quadratic-cutoff argument.

The scalar witness is at least as exposed. Its \(\zeta=1\) portal couples
\(H_1\) to rank-lifting \(\Delta\) modes of mass
\(O(\kappa_\Delta w^2)\), so scalar matching generically contributes
\(O(\zeta\kappa_\Delta w^2/(16\pi^2))\). The exact multiplicity is
convention- and spectrum-dependent and is not claimed by this certificate.
The \(\lambda_\Phi\) quartic also couples \(H_1\) to heavy \(H_2\).
Removing \(X\) does not cure the problem: \(\Phi+\Delta\) already fails.

A fitted boundary cancellation is a legitimate EFT renormalisation
condition. A geometric derivation of that number would count as a natural
explanation only if it also supplied an RG/threshold Ward identity.

## 5. Vacuum robustness

For the controlled trace-portal family,

\[
F(r,s)=\lambda_\Delta(r-w^2)^2+
\lambda_\Phi\left(s-\frac{v^2}{2}\right)^2+a_Hrs,
\]

the stationary point is

\[
r_*=\frac{\lambda_\Phi(4\lambda_\Delta w^2-a_Hv^2)}
{4\lambda_\Delta\lambda_\Phi-a_H^2},
\qquad
s_*=\frac{2\lambda_\Delta(\lambda_\Phi v^2-a_Hw^2)}
{4\lambda_\Delta\lambda_\Phi-a_H^2}.
\]

It is the desired global orbit in this slice when

\[
|a_H|<2\sqrt{\lambda_\Delta\lambda_\Phi},\qquad
a_H<\lambda_\Phi\frac{v^2}{w^2},\qquad
a_H<4\lambda_\Delta\frac{w^2}{v^2}.
\]

The interval \(|a_H|<10^{-17}\) works for both signs and gives

\[
0.959715712<\frac{v_*^2}{v^2}<1.040284288,
\]

while changing \(r_*/w^2\) only at \(O(10^{-32})\). The heavy rank-one
vacuum is robust; the light-Higgs part is an ultra-thin slab.

One correction to Gate 743 is required. Its witness contains no \(X\)-only
quartic, so

\[
-\epsilon(X^\dagger X)^2,\qquad\epsilon>0,
\]

makes it unbounded along \(\Phi=\Delta=0\), \(X\to\infty\). The witness is
locally Morse--Bott stable but is not an interior point of the full global
BFB cone. Positive coercive \(X\) quartics can move to a nearby open region,
but its global radius has not been certified.

The \(\Delta\)--\(X\) square equality is less serious. After eliminating
\(X\), define

\[
\rho=\lambda_P-\frac{|\mu_X|^2}{m_X^2},\qquad
V_{\mathrm{eff}}\supset\rho\,p_\Delta,\qquad
0\le p_\Delta\le r^2.
\]

A sufficient bound is \(\rho>-\lambda_\Delta\). Thus \(\rho=0\) is a
convenient square, not a required hierarchy. The fatal thin direction is the
Higgs portal.

## 6. Baryon and proton ledger

### Renormalisable partial protection

The displayed vertices admit

\[
J(L)=1,\quad J(R^c)=-1,\quad J(\Delta)=1,\quad
J(X)=2,\quad J(\Phi)=0.
\]

Then \(LR^c\Phi\), \(R^cR^cX\), and \(X^\dagger\Delta\Delta\) conserve
\(J\). With \(T=B-L\),

\[
B=\frac14(J+T),\qquad L_{\mathrm{lep}}=\frac14(J-3T).
\]

The lepton-direction \(\Delta\) VEV has \(J=1,T=-1\), hence \(B=0\).
The apparent \(\epsilon\Delta^4\) vanishes because a single \(4\times2\)
\(\Delta\) matrix has rank at most two.

There is one complex holomorphic \(X^4\) invariant:

\[
I_{X^4}=
\epsilon_{ACEG}\epsilon_{BDFH}
X_m^{AB}X_n^{CD}X_p^{EF}X_q^{GH}
(\delta^{mn}\delta^{pq}+\delta^{mp}\delta^{nq}
+\delta^{mq}\delta^{np}).
\]

For \(X_1=M\), \(X_2=X_3=0\), with \(M\) invertible symmetric,
\(I_{X^4}\propto\det M\ne0\). It has \(J=8\), hence permits
\(\Delta B=2\), while perturbative single-proton decay remains absent at
renormalisable level. The generic potential has baryon parity, not continuous
\(U(1)_J\).

### Dimension five defeats exact protection

Gauge and deck symmetry allow

\[
({\cal O}_L)_{ij}
=\epsilon_{ABCD}\epsilon_{ab}\epsilon_{\dot a\dot b}
\epsilon^{\rho\sigma}
(L_i^{Aa})_\rho(L_j^{Bb})_\sigma
\Delta^{C\dot a}\Delta^{D\dot b},
\]

and, in the all-left convention,

\[
({\cal O}_R)_{ij}
=\epsilon^{ABCD}\epsilon_{\dot a\dot b}\epsilon_{\dot c\dot d}
\epsilon^{\rho\sigma}
(R^c_{iA}{}^{\dot a})_\rho(R^c_{jB}{}^{\dot b})_\sigma
(\Delta_C^\dagger)^{\dot c}(\Delta_D^\dagger)^{\dot d},
\]

with coefficients \(C^B_{L,R}/\Lambda_B\) and conjugates. Here \(a,b\) are
\(SU(2)_L\) indices, dotted indices are \(SU(2)_R\), and \(\rho,\sigma\)
are left-Weyl Lorentz indices. Both words have neutral \(SU(4)\) centre
charge: four fundamentals for \({\cal O}_L\), and four antifundamentals for
\({\cal O}_R\). Each doublet pair is contracted through the unique
antisymmetric \(SU(2)\) singlet. Lorentz antisymmetry plus fermion statistics
makes the fermion pair antisymmetric in its \(SU(4)\) indices; the commuting
scalar pair is also antisymmetric because of its \(SU(2)\) epsilon. The
result is nonzero and symmetric in family indices. The certificate explicitly
enumerates a nonzero component, rather than inferring existence from the deck
mask alone. Their deck masks
are

\[
{\cal O}_L:\{\tau\tau,\mu e\},\qquad
{\cal O}_R:\{\tau\mu,ee\}.
\]

Each symmetric family tensor retains two complex coefficients. In particular,
the first-family \(ee\) right operator is neutral. After breaking, these
operators supply diquark couplings of coloured \(\Delta\); the selected
baryon-conserving Majorana carrier supplies its leptoquark coupling.
Coloured-\(\Delta\) exchange can then generate \(\Delta B=1\) four-fermion
operators.

The symmetric \(X_R=(10,1,3)\) does not tree-generate these classes; the
minimal scalar tree completion is an antisymmetric \(6\), excluded by Gate
742. Nevertheless, the EFT symmetries do not forbid their Wilson
coefficients. Setting them to zero restores the accidental selection and is
perturbatively stable, but it is an extra UV boundary assumption until the
metric bundle derives it. Dimension-six \(\epsilon LLLL\) and
\(\epsilon R^cR^cR^cR^c\) are also deck allowed; \(R_e^{c\,4}\) is neutral.

No proton lifetime is computed. A high \(\Lambda_B\) may make the frozen
\(w\) safe, but \(\Lambda_B\), coloured masses, flavour rotations and Wilson
coefficients are not fixed. The result is **UV proton protection unproved**,
not “proton decay excluded” and not “proton stable”.

## 7. Independent neutral coefficients: no-fit budget

\[
M_D=\begin{pmatrix}0&0&a\\0&b&0\\c&0&0\end{pmatrix},\qquad
M_R=\begin{pmatrix}0&\alpha&0\\\alpha&0&0\\0&0&\beta\end{pmatrix}.
\]

These are **five independent complex boundary coefficients**, ten raw real
numbers before rephasings. All five phases can be removed in the isolated
sparse neutral action; phases relative to charged sectors require a joint
analysis.

\[
\kappa=2M_DM_R^{-1}M_D^T
=2\begin{pmatrix}
a^2/\beta&0&0\\
0&0&bc/\alpha\\
0&bc/\alpha&0
\end{pmatrix}.
\]

Only \(a^2/\beta\) and \(bc/\alpha\) survive, with singular values

\[
2\left(|a^2/\beta|,|bc/\alpha|,|bc/\alpha|\right).
\]

Thus three complex raw directions are invisible to the leading light matrix,
and an exact pair degeneracy remains for every coefficient choice. It has
only one independent nonzero mass-squared splitting. Fitting the five
coefficients cannot create the missing solar lifting. Gate 732 already found
no licensed lifting source of sufficient size in the exact-deck branch.

A later predictive test must freeze

\[
(a,b,c)=y_0(\hat a,\hat b,\hat c),\qquad
(\alpha,\beta)=M_0(\hat\alpha,\hat\beta)
\]

before data. At most the two positive dimensional normalisations \(y_0,M_0\)
may be calibration inputs across light and heavy sectors. The two Dirac
ratios, one Majorana ratio, relevant relative phases, lifting operator and RG
transport must be predicted or declared independently. At least one
observable must remain held out. Otherwise the construction is a
parametrisation, not a prediction.

## 8. Exit adjudication and course change

| exit | condition | result |
|---|---|---|
| **P** | protected RG surface, small thresholds, natural vacuum, exact proton rule | fails |
| **T** | legal carrier survives, but Higgs needs a thin slice or proton safety an independent assumption | **selected** |
| **R** | whole carrier branch excluded independently of coefficients | not global; selected for the no-lifting descendant |
| **O** | insufficient information to distinguish the above | fails; the additive portal source decides the naturalness question |
| **X** | integrity failure | does not fire |

What is now closed:

- complete nonderivative scalar-potential singlet count through degree four
  in the canonical field basis;
- negative light-Higgs RG/threshold naturalness result;
- negative no-fit result for the exact-deck no-lifting neutrino descendant.

What remains open:

- the explicit 34-coefficient tensor beta and threshold system;
- the full global scalar phase diagram;
- a derived UV proton rule and any proton lifetime.

The honest course change is to stop treating this card as natural ultraviolet
dynamics. Keep only its reusable carrier module as a matched-EFT reference
unless a genuine protecting
mechanism is derived: a Higgs emerging below Pati--Salam breaking, a pNGB
shift symmetry, supersymmetry, or a new breaking/Majorana card. Testing the
\(10\) itself as the breaker is a new branch, not a repair of Gate 742.

## 9. Primary technical sources

1. M. E. Machacek and M. T. Vaughn, scalar quartic RG,
   [doi:10.1016/0550-3213(85)90040-9](https://doi.org/10.1016/0550-3213(85)90040-9).
2. S. Coleman and E. Weinberg, one-loop effective potential,
   [doi:10.1103/PhysRevD.7.1888](https://doi.org/10.1103/PhysRevD.7.1888).
3. T. P. Dutka and J. Gargalionis, dimension-five Pati--Salam baryon
   violation, [arXiv:2211.02054](https://arxiv.org/abs/2211.02054).
4. C. Murgui and M. B. Wise, scalar Pati--Salam baryon violation,
   [arXiv:2105.14029](https://arxiv.org/abs/2105.14029).

## 10. Machine-readable payload

```json
{"decision":{"carrier_module":"survives with tuned Higgs boundary and UV proton assumption","exact_deck_no_lift_subverdict":"R","heavy_PS_Majorana_vacuum":"retained","natural_UV_completion":"fails no-fit test"},"dependencies":{"gate742_common_id":"sc742-dbc965c69c7254ec74f8","gate743_common_id":"sc743-270d852a60b4abb23ce2","gate744_common_id":"sc744-189ca55ddde487f49dc1"},"exit":"T","gate":745,"higgs_naturalness":{"aHcrit":"m_h^2/(2*w^2)=2.48235739e-16","alignment_breaking_coordinate":"a_H=lambda_s-lambda_t/4","alignment_surface_rg_invariant":false,"beta_aH_16pi2_on_alignment":"(9/4)*gR^4","beta_lambda_t_gauge_16pi2_at_zero":"0","gR_loop_units":["2.7863918e-4","6.6846657e-4","1.2235857e-3"],"loop_unit_over_aHcrit":["1.1224781e12","2.6928700e12","4.9291278e12"],"ten_percent_alignment_width":"2.48e-17","threshold_power_counting":"delta_mH2~c*gR^4*w^2/(16*pi^2), c=O(1)"},"neutral_coefficient_budget":{"allowed_complex_coefficients":["a","b","c","alpha","beta"],"exact_pair_degeneracy":true,"leading_combinations":["a^2/beta","b*c/alpha"],"maximum_scale_calibrations":["y0","M0"],"raw_complex_count":5,"raw_real_count":10,"three_shape_ratios_must_be_predicted":true},"proton":{"dimension5_component_witness_nonzero":true,"dimension5_contractions_checked":["SU4","SU2","Lorentz","statistics"],"dimension5_deck_masks":{"OL":["tau-tau","mu-e"],"OR_all_left":["tau-mu","e-e"]},"dimension5_gauge_and_deck_allowed":true,"exact_UV_safety_proved":false,"holomorphic_X4_complex_count":1,"proton_decay_rate_asserted":false,"renormalizable_deltaB1":false,"renormalizable_deltaB2_allowed":true},"scalar_counterterm_census":{"complete_indexed_tensor_beta_system":false,"complete_nonderivative_potential_degree_le4_singlet_count":true,"cubic_real":2,"kinetic_mixing_warning":true,"quadratic_real":5,"quartic_by_sector":{"Delta":2,"Delta-X":4,"Phi":6,"Phi-Delta":4,"Phi-X":4,"X":7},"quartic_real":27,"total_real_excluding_vacuum":34},"scope":{"exit_scope":"reusable scalar/Majorana carrier module","fit_performed":false,"full_exact_deck_descendant_exit":"R","new_fields":false,"new_symmetries":false,"observable_selected_thresholds":false},"vacuum":{"controlled_global_interval":"|a_H|<1e-17","exact_gate743_point_interior_of_full_BFB_cone":false,"full_global_phase_diagram_closed":false,"heavy_local_hessian_open":true,"light_higgs_slice":"open but ultra-thin"}}
```

**Final result: select EXIT T for the reusable carrier module; select EXIT R
for the complete exact-deck no-lifting descendant.**
