# Protected phase matching with an explicitly added compact axion

**2026-09-07. Status: constructive, conditional quantum EFT completion.**

An explicit axion extension removes dependence on an arbitrary constant colour
theta parameter, including constant quark and heavy-threshold determinant phases,
provided its anomalous shift Ward identity holds. This result survives weak CP:
it does not require real Yukawa matrices. It does not imply that every CP-odd
observable vanishes, or that the vacuum's residual effective theta is exactly zero
when other CP-odd interactions are retained.

The construction below supplies an invariant action, a common-regulator matching
rule and an integral anomaly on closed spin manifolds with the faithful SM gauge
group. In particular it does not merely assume that an eta invariant is real and
therefore harmless. Exact PQ symmetry, the added particles and their scales are
**new input**, not consequences of the metric-bundle construction. Its quality
against symmetry-breaking operators and its cosmology remain additional work.

## 1. Scope and relation to the current modules

The earlier `PHYSICAL_CP_FLAVOUR_COMPLETION_2026-09-07.md` gives an elementary
Gate-742 parity/flavon example, with Hermitian scalars S,T and a complex Phi. Its
allowed scalar operator

\[
 K_\Phi=i(\det\Phi-\det\Phi^*)(r_R-r_L),\qquad
 r_A=\operatorname{Tr}\Delta_A^\dagger\Delta_A,
 \tag{1}
\]

is gauge, deck and parity invariant. A coefficient alpha shifts the real Phi
vacuum and hence the quark determinant phase. This extension does **not** assert
that alpha is radiatively zero. It permits that phase and removes the resulting
arbitrary constant QCD angle dynamically.

Here the new fields live in a four-dimensional EFT **below PS breaking**, with
\(G_{SM}=[SU(3)\times SU(2)\times U(1)_Y]/\mathbb Z_6\). Their masses and the
PQ scale lie within that EFT's supplied cutoff. They are not silently inserted as
incomplete multiplets in an unbroken PS theory. A PS parent for this extension is
not constructed. Nor is the elementary Phi identified with the Gate-761B Wilson
connection Higgs. The graph's common operator, domain and regulator must be matched
to this EFT separately, including the phase, if the modules are to describe one
theory. New charged thresholds also require new gauge-running and phenomenology
calculations; earlier threshold fits cannot automatically be retained.

We first prove finite matching, then specify the anomaly completion, then state
precisely which quantum conclusions follow.

## 2. Heavy/light matching: the invariant is a phase, not a chosen logarithm

Use the convention \(\bar\theta=\theta_3+\arg\det M\) for ordinary massive
colour-fundamental Dirac flavours. All phase equalities below are exponentiated;
angles modulo 2 pi are a notation on the ordinary integral-QCD-charge sector.

For one common finite regulator and invertible heavy block,

\[
 \mathcal M=\begin{pmatrix}m&B\\C&M_H\end{pmatrix},\quad
 m_{\rm eff}=m-BM_H^{-1}C,\quad
 \det\mathcal M=\det M_H\det m_{\rm eff}.
 \tag{2}
\]

Multiplying by block-triangular matrices of determinant one proves the last
identity without assuming Hermiticity or positivity. It includes arbitrary
complex light-heavy mixing. At zero external momentum it gives the leading
Wilsonian mass; at nonzero momentum the entire regulated Schur operator, including
derivative terms and interactions, must be retained for an exact functional
identity. Replacing it by a constant mass loses those interactions.

Let \(\delta\theta_{\rm reg}\) denote the coefficient of the colour topological
character introduced in translating from the common UV regulator to the declared
IR regulator. Then the finite mass contribution obeys

\[
 \theta_{3,IR}=\theta_{3,UV}+\arg\det M_H+\delta\theta_{\rm reg},\qquad
 e^{i\bar\theta_{IR}}=
 e^{i(\theta_{3,UV}+\delta\theta_{\rm reg})}
 {\det\mathcal M\over|\det\mathcal M|}.
 \tag{3}
\]

Other colour representations have their appropriate anomaly weights, and on
general gauge bundles the full vector of topological characters must be matched.
In particular a quark chiral redefinition may also shift hypercharge, weak or
gravitational phases. Equation (3) singles out its QCD component; it is not a
complete global phase formula for a chiral SM determinant.

For positive Hermitian kinetic matrices,
\(m_c=Z_L^{-1/2}m_{\rm eff}Z_R^{-1/2}\) has the same determinant phase: the two
extra determinants are positive real. For a passive unitary basis change
\(m'=U_L^\dagger m U_R\), its phase changes by
\(-\arg\det U_L+\arg\det U_R\); the anomalous theta shift is the opposite.
This fixes the convention for the Jacobian. Neither the Schur phase, a basis
choice nor a regulator counterterm is separately observable.

There are three necessary limits on this statement:

* Singular light masses require a massless-flavour treatment; arg det is then
  undefined. Singular heavy blocks require changing the light/heavy split.
* Separately zeta-regularized infinite operators need not obey (2) with no local
  matching term. A common regulator and compatible operator domains supply the
  correct identity; changing them requires matching the determinant phase as
  well as the magnitude.
* A remaining determinant-line or eta phase \(P[A]\) is not a number called
  theta until its QCD-character component has been identified. A phase depending
  on other topology, fields or boundaries remains in the effective action.

### 2.1 A positive-mass regulator convention that really computes a phase

For the added vectorlike fermions on a **closed spin four-manifold**, let
\(\mathscr D\) be the anti-Hermitian Euclidean Dirac operator with
\(\{\mathscr D,\gamma_5\}=0\). In root's self-adjoint spectral convention
one can write \(\mathscr D=-iD_E\). Define the reference determinant with
positive real mass and a vectorlike, gauge-covariant Pauli-Villars regulator of
positive mass. Define \(I_V=n_+-n_-\) in the same chirality/orientation convention
as the theta term. A constant chiral mass obeys

\[
 {\det(\mathscr D+m e^{i\phi\gamma_5})\over
   \det(\mathscr D+m)}=e^{i\phi I_V},\qquad m>0.
 \tag{4}
\]

Indeed each nonzero pair gives \(\lambda^2+m^2>0\), while a zero mode of
chirality plus or minus contributes \(m e^{\pm i\phi}\). This proves (4)
with its reference phase and signs. It does not follow from Hermiticity alone.
On an APS boundary the index includes its boundary correction, and a domain not
preserved by chirality invalidates this simple pairing proof. Complete boundary
data and gluing, or the original massive fermions, must then be supplied.

## 3. The actual lowest flavour source is not generically Jarlskog degree six

This distinction matters for the programme's claim of phase suppression. Write
\(A=S/M_F\), \(B=T/M_F\). Both are Hermitian. Under the existing family deck
\(D=\mathrm{diag}(1,\omega,\omega^2)\), they transform by simultaneous
conjugation. The three real projectors onto its distinct charge subspaces are
\(P_1,P_2,P_3\). They are available invariant family tensors in this theory;
full continuous U(3) flavour symmetry has not been imposed.

Consequently, for i unequal to j,

\[
 I_{2,ij}=\operatorname{Im}\operatorname{Tr}(P_i A P_j B)
          =\operatorname{Im}(A_{ij}B_{ji})
 \tag{5}
\]

is real, deck invariant and odd under the CP spurion conjugation
\((S,T)\mapsto(S^*,T^*)\). It is unchanged by a passive family-basis change
when the projectors are transformed as well. There is no degree-one imaginary
invariant using only these real projectors and one Hermitian matrix. Equation
(5) is therefore a lowest-degree polynomial CP-odd source in the two-flavon,
deck-projector class. Additional independent complex couplings can be CP-odd
already as coefficients, so even this minimality is explicitly scoped.

An explicit allowed parent operator is

\[
 \Delta V=c_{ij} I_{2,ij} K_\Phi,\quad c_{ij}\in\mathbb R.
 \tag{6}
\]

It is parity invariant because S,T and the projectors are parity even and
\(K_\Phi\) is parity even. With CP acting on these scalar spurions by complex
conjugation, both factors are CP odd, so their product is CP even. In terms of
dimension-one S,T, this is a dimension-six scalar operator divided by \(M_F^2\).
After a CP-breaking flavon vacuum, it contributes
\(\alpha_{\rm eff}=c_{ij}\langle I_{2,ij}\rangle\). This exhibits a permitted
source; it neither computes its Wilson coefficient nor establishes a loop order.

For the particular earlier witness, \(A=(2Y_u-Y_d)/3\),
\(B=(2Y_d-Y_u)/3\) and \(Y_u\) is diagonal in the deck basis. Then every
\(I_{2,ij}\) vanishes because the off-diagonal A and B entries are real
multiples of the same entry of \(Y_d\). This accidental vanishing is not a
symmetry protection. Already

\[
 I_{3}=\operatorname{Im}\operatorname{Tr}(P_1 A P_2 A P_3 A)
       =\operatorname{Im}(A_{12}A_{23}A_{31})
 \tag{7}
\]

is deck invariant and nonzero in the Fourier-mixing witness used earlier.
\(I_3K_\Phi\) is dimension seven divided by \(M_F^3\). Neither example is
a calculation of a neutron EDM or a numerical lower bound on theta.

Only if there are **no projectors or other family tensors** and the coefficient
functions respect common U(3) conjugation does the first two-Hermitian-matrix
polynomial CP-odd trace occur at degree six, for example

\[
 I_6={1\over6i}\operatorname{Tr}[A,B]^3.
 \tag{8}
\]

Index contractions reduce to products of traces of words. Complex conjugation
reverses each word. Every binary cyclic word of length below six is equivalent
to its reversal, whereas AABABB at length six is not. Thus all shorter traces
are real; the checker exhausts this finite word statement and verifies a
nonzero (8). For physical left-handed SM spurions use
\(H_u=Y_uY_u^\dagger,H_d=Y_dY_d^\dagger\): degree six in H is degree twelve
in Yukawas. This convention-independent use of mass commutators is the
[Jarlskog construction](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.55.1039).
It cannot justify deleting (5) in a theory with explicit deck projectors, nor
eliminate independent Majorana/flavour tensors or CP-odd Wilson coefficients.

## 4. One definite axion completion and its action

Add a complex gauge singlet
\(S_{PQ}=(f_a+\rho)e^{it}/\sqrt2\), \(t=a/f_a\sim t+2\pi\), of PQ charge +1.
The name distinguishes it from the Hermitian flavour scalar S. Add the following
vectorlike Dirac representations; both Lorentz chiralities have the listed SM
representation and a common heavy vector number +1, whereas all old fields have
heavy vector number zero. All old fields, including the flavons, are PQ neutral.

| Field | Copies | SM representation | PQ charge L,R | Mass source |
|---|---:|---|---|---|
| D | 3 | (3,1,-1/3) | (+1,0) | S_PQ |
| E | 1 | (1,1,-1) | (-1,0) | S_PQ dagger |
| N | 8 | (1,1,0) | (-1,0) | S_PQ dagger |

These SM representations all descend through the faithful quotient. The
renormalizable additional terms are positive covariant kinetic terms and

\[
\begin{split}
 V_{PQ}&=\lambda_{PQ}(|S_{PQ}|^2-f_a^2/2)^2,\\
 \mathcal L_{\rm heavy}&=-\sum_{r=1}^3 y_{Dr}S_{PQ}\bar D_{Lr}D_{Rr}
 -y_E S_{PQ}^*\bar E_LE_R
 -\sum_{s=1}^8 y_{Ns}S_{PQ}^*\bar N_{Ls}N_{Rs}+\mathrm{h.c.}
 \tag{9}
\end{split}
\]

Here \(\lambda_{PQ},f_a,y_{Dr},y_E,y_{Ns}>0\) are declared parameters.
\(S_{PQ}\mapsto e^{i\beta}S_{PQ}\), the left fields acquire their tabulated
phases, and the right fields do not transform. Every term in (9) is invariant.
The heavy vector number forbids mixing with light SM fermions and neutral
Majorana masses. Accordingly the actual witness has B=C=0 in (2); (2) remains
the general matching rule for an extension that consistently allows mixing.
The radial mass squared is \(2\lambda_{PQ}f_a^2\), and the heavy Dirac masses
are \(y f_a/\sqrt2\). PQ-invariant portals involving \(|S_{PQ}|^2\) may be
included; they renormalize the radial/flavon potential and need matching. They
do not create a nonderivative t potential perturbatively.

This is a supplied heavy-fermion realization of the
[Peccei-Quinn mechanism](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.38.1440),
in the spirit of [Kim's singlet/heavy-fermion construction](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.43.103).
The extra E and N fields serve the specific anomaly cancellations proved next.
They and the exact heavy number introduce phenomenological questions, including
heavy relic abundances. No acceptable relic history or UV origin of the symmetry
is inferred from writing (9).

### 4.1 Local anomaly coefficients and their global completion

With \(2T(3)=1\), the PQ-colour coefficient is N=3. The PQ-hypercharge-squared
coefficient is \(3\cdot3(1/3)^2-1=0\); the PQ-gravitational coefficient is
\(3\cdot3-1-8=0\), and the weak coefficient is zero. All physical gauge anomalies
of the new fermions cancel because they are vectorlike. There is a nonzero mixed
PQ-squared-hypercharge anomaly, \(-4\) in the table's charge normalization.
PQ is not gauged. In a background-PQ-field formalism the Bardeen counterterm
convention must preserve physical gauge currents and put this anomaly in the global
current; it matters for general
PQ backgrounds and strings. We do not claim the full background anomaly polynomial
vanishes. With no PQ background curvature it does not add a term to the constant
shift Ward identity on physical SM and gravitational backgrounds.
This is the ultraviolet anomaly statement. It does not set the low-energy
axion-photon interaction to zero: QCD meson mixing and its matching must also be
included before extracting physical photon couplings.

The quotient issue can be solved directly for this content. Let E_D be the
rank-three associated bundle of (3,1,-1/3). Its determinant line is precisely the
bundle for (1,1,-1). This remains true when an SU3 bundle and a hypercharge line
do not separately exist. On a closed oriented spin four-manifold X the index is

\[
 I(V)=\int_X\left[\operatorname{ch}_2(V)-{\operatorname{rank}(V)\over24}p_1(TX)\right].
 \tag{10}
\]

Hence the total mass-phase index of (9) is

\[
\begin{split}
 I_{PQ}&=3I(E_D)-I(\det E_D)-8I(1)\\
 &=\int_X\bigl[c_1(E_D)^2-3c_2(E_D)\bigr]=3Q_3,\\
 Q_3&=\int_X\left[\operatorname{ch}_2(E_D)-{c_1(E_D)^2\over6}\right]
     =\int_X\left[{c_1(E_D)^2\over3}-c_2(E_D)\right].
 \tag{11}
\end{split}
\]

This defines the orientation/sign convention for Q3. In a separately lifted SU3
bundle it is the usual fundamental index charge, up to that common orientation
convention. The trace-U1 contribution and the gravitational contribution have
cancelled exactly. Although Q3 can have thirds on quotient bundles, \(I_{PQ}\)
is an integer, so

\[
 P_{\rm heavy}(t;A)/P_{\rm heavy}(0;A)
 =e^{it I_{PQ}}=e^{i3tQ_3},\qquad P_{\rm heavy}(t+2\pi)=P_{\rm heavy}(t).
 \tag{12}
\]

Equations (4) and (10)-(11) prove this result; local triangle counting alone
would not settle the quotient periodicity. Independent theta angles can have
correlated periodicities on the full charge lattice; a 2-pi period for theta3
alone at fixed other angles has not been assumed. The need to respect this
charge lattice agrees with the general
[axion-coupling quantization analysis](https://arxiv.org/abs/2309.03937).

For spacetime-dependent compact t, the UV massive fermions supply the definition
of the phase. A local expression t times the topological density is only a chart
description; winding configurations require its patched/inflow completion. At
axion strings \(S_{PQ}=0\) and the heavy gap closes, so the integrated-out EFT
alone is insufficient. Keeping (9) is one concrete way to retain the core fields;
the defect spectrum and any extension to boundaries still require calculation.

## 5. What is protected to all orders within this quantum EFT

Assume a gauge-invariant quantum measure exists for the original light sector,
the new vectorlike sector is regulated as above, and all local counterterms obey
the PQ Ward identity except for the anomaly (11). Include the full compact axion
zero mode, with no fixed axion boundary value. Any fixed, well-defined residual
light determinant phase or CP-odd light interaction is permitted, provided it
is PQ neutral and independent of the bare theta parameter.

At constant theta3, the joint functional integral has the form

\[
 Z(\theta_3,c)=\int \mathcal Dt\,\mathcal D\Xi\;
 e^{-S_{\rm inv}[\Xi,\partial t;c]}
 e^{i(\theta_3+3t)Q_3},
 \tag{13}
\]

where the last notation includes the fully defined spacetime-dependent phase,
and c denotes all other fixed couplings and neutral determinant phases. A constant
translation \(t'=t+\theta_3/3\) is a bijection of the compact field space with
the same measure, winding sectors and derivative action. Its change in the
anomalous phase is exactly (12). Therefore

\[
 Z(\theta_3,c)=Z(0,c),
 \quad\langle\mathcal O\rangle_{\theta_3,c}
 =\langle\mathcal O\rangle_{0,c}
 \quad\hbox{for shift-invariant observables }\mathcal O.
 \tag{14}
\]

An equivalent derivation changes variables by the original PQ transformations
in (9) and uses their regulated index Jacobian. Thus this is a quantum change-of-
variables identity, not a tree-level minimization ansatz or a loop truncation.
The integer anomaly coefficient is fixed by the supplied fermion measure. Terms
with extra scalar dependence multiplying a nonderivative t and Q3 would change
the Ward identity and are forbidden in this declared EFT. PQ-invariant derivative
couplings, neutral phase counterterms, and weak CP interactions remain allowed.

Equation (14) also shows why an unknown *constant matched QCD character* is not a
new free physical angle here: it translates the axion origin. It does not define
an anomalous original measure or orient a previously undefined Pfaffian line.
Nor does it remove the non-QCD component of an arbitrary residual phase.

A spacetime-dependent phase \(\vartheta(S,T,\Phi)(x)\) in the light mass
determinant can be shifted into t locally only at the price of derivative
couplings and, globally, possibly nontrivial patching. The identity (14) removes
the arbitrary constant parameter, not the dynamics of those scalar fields. At a
constant neutral scalar vacuum their constant phase is compensated, with the
coupled scalar/axion stationarity conditions still to be solved.

### 5.1 Zero strong phase in the CP-even QCD limit; weak-CP displacement

For vectorlike QCD with positive nonzero quark masses and no other CP-odd sources,
the reference Euclidean measure is positive. The elementary inequality
\(|Z(\Theta)|\leq Z(0)\) makes \(\Theta=0\) a vacuum-energy minimum when the
usual thermodynamic vacuum energy exists. This is the relevant positivity
ingredient of [Vafa and Witten's QCD analysis](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.53.535).
Write

\[
 \Theta=\theta_{3,UV}+\arg\det m_{\rm light}
       +\theta_{\rm matched}+3\langle t\rangle.
 \tag{15}
\]

In that CP-even limit the axion can place the vacuum at \(\Theta=0\).
Assuming positive susceptibility \(\chi=\partial_\Theta^2 E|_0>0\),
\(m_a^2=9\chi/f_a^2\) at leading derivative order. Susceptibility and the
validity of a low-energy derivative expansion are QCD inputs, not derived here.
The ordinary trivial-electroweak-bundle QCD potential contains three
symmetry-related \(\Theta=0\) minima per \(t\in[0,2\pi)\); there are exactly
three if QCD has no additional degenerate minima in one \(2\pi\) period.
This is the usual domain-wall-number-three setting; full
quotient sectors and monopole/defect effects require their global treatment,
so a universal count of all physical vacuum sectors is not asserted.

With weak CP or other CP-odd operators, define the real vacuum-energy derivative
\(\kappa_{CP}(c)=\partial_\Theta E(0,c)\). Near a stable CP-even minimum,

\[
 E(\Theta,c)=E(0,c)+\kappa_{CP}(c)\Theta
             +\tfrac12\chi\Theta^2+\cdots,\qquad
 \Theta_{\min}=-{\kappa_{CP}(c)\over\chi}+\cdots.
 \tag{16}
\]

Equivalently \(\kappa_{CP}\) is fixed by the appropriate connected topological-
charge/CP-odd-operator correlation functions in the same EFT. Equation (16)
requires no assumption about a particular loop order. It can be nonzero while
(14) remains exact: the location of t changes with bare theta, but the residual
\(\Theta_{\min}\) and shift-invariant observables do not. No CKM phase or
CP-odd Wilson coefficient has been set to zero. In particular (5)-(8) can source
\(\kappa_{CP}\) if their matched interactions generate the relevant correlator;
symmetry permission alone proves neither a nonzero value nor its size.

## 6. Quality: an explicit correction and a testable inequality

Exact PQ is an added assumption, not an explanation of its own UV quality.
For example an allowed-by-SM but PQ-breaking operator
\(c_nS_{PQ}^{n}/M^{n-4}+\mathrm{h.c.}\), n greater than four, produces an
extra potential with amplitude
\(\Lambda_b^4=2|c_n|(f_a/\sqrt2)^n/M^{n-4}\). Its phase can be written

\[
 \Delta V=\Lambda_b^4[1-\cos(nt+\delta)].
 \tag{17}
\]

The danger from such operators is the
[axion quality problem](https://arxiv.org/abs/hep-th/9202003).
For the illustrative leading QCD potential \(\chi[1-\cos\Theta]\), take
\(\theta_c=\theta_{3,UV}+\arg\det m+\theta_{\rm matched}\). The exact
stationarity equation is

\[
 3\chi\sin\Theta+n\Lambda_b^4\sin(nt+\delta)=0,
 \quad\Theta=\theta_c+3t.
 \tag{18}
\]

Near branch \(t_k=(-\theta_c+2\pi k)/3\), for
\(n^2\Lambda_b^4\ll9\chi\),

\[
 \Theta_{\min,k}-2\pi k
 =-{n\over3}{\Lambda_b^4\over\chi}
    \sin\!\left(\delta-{n\theta_c\over3}+{2\pi nk\over3}\right)
 +O\!\left((\Lambda_b^4/\chi)^2\right).
 \tag{19}
\]

For fixed n the remainder is controlled by the positive unperturbed curvature;
which branch is global is chosen by its energy, not by the local equation alone.
An additional small weak-CP term adds \(-\kappa_{CP}/\chi\) at leading order.
Unlike (16), (19) can depend on the arbitrary theta input because the shift Ward
identity has been explicitly broken. To obtain a target tolerance epsilon without
phase tuning, a sufficient leading-order quality condition is
\((n/3)\Lambda_b^4/\chi\ll\epsilon\), together with control of
\(|\kappa_{CP}|/\chi\). No framework-derived bound on these quantities is
claimed. A gauged/discrete UV protection of this assumption remains to be built.

## 7. What this closes, and the remaining common-domain obligations

The finite Schur matching rule, the deck-allowed low-degree spurion sources, the
invariant heavy action, its pure-colour index on the stated closed spin quotient
bundles, and the exact constant-theta Ward identity are supplied here. They are
stronger statements than imposing a zero scalar phase at one tree-level vacuum.

The following work is still necessary for a single physical completion of the
programme:

* Match the graph and elementary/low-energy EFTs with a common gauge-covariant
  regulator and full domains. Identify the QCD-character part of their heavy
  phase, and retain all other threshold interactions.
* Give a well-defined light determinant/Pfaffian line on the desired category.
  For root's flat BdG sector, the proposed relations for an antisymmetric Delta
  and positive Hermitian K provide pointwise particle-hole symmetry. They must
  hold for the full augmented operator and its domain. A continuous orientation
  can be fixed on an invertible contractible parameter patch; a loop can still
  carry mod-two spectral flow or determinant-line holonomy. Positive Euclidean
  Schur determinants alone do not remove this obligation.
* Extend the closed-spin index construction to the desired boundaries, defects,
  non-spin/Pin structures or varying domains, if those are included. APS eta and
  zero-mode terms must be matched with their exponent and gluing law. The axion
  cancels a defined colour angle; it cannot cancel an undefined measure or an
  uncancelled physical gauge anomaly.
* Determine the actual coupled scalar/axion vacuum, the remaining flavour
  coefficients and CP-odd correlators. This construction supplies no unique
  flavour selector and no forward neutron-EDM or residual-theta prediction.
* Supply PQ quality, viable heavy relic and axion cosmology, and threshold/
  naturalness matching. In particular the new heavy fields cannot inherit the
  old framework's numerical fits without recalculation.

The companion checker verifies finite determinant matching, kinetic and basis
invariance, the spectral phase identity, local anomaly arithmetic and the exact
characteristic-class identity, low-degree CP-source witnesses, and the shift and
quality formulas in explicit periodic potentials. It does not turn these remaining
functional/global/physical obligations into numerical PASS statements.
