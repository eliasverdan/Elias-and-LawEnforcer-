# Gate 761A `Q=0` neutral Nambu response derivation

**Date:** 2026-09-01  
**Scope:** exact chart-free Pfaffian algebra and coefficient-to-source census for
the electrically neutral Gate-761A fermion sector  
**Canonical effect:** none; this is a noncanonical implementation audit and
does not alter Gates 758--762, the frozen Card-A schema, the synthetic card or
either charged-slice protocol  
**Status:** **THE CAP-COMPLETED PFAFFIAN FORMULA IS DERIVED, BUT THE CURRENT
CARD IDENTIFIERS DO NOT DEFINE A UNIQUE NEUTRAL REAL/NAMBU DOMAIN**

## 1. Executive result

The connected neutral sector is larger than the serialized six-singlet
Majorana block.  Before Nambu doubling it has four three-family source slots,

\[
 (\nu_{hL},N_{hR};L^0_{lR},N_{lL}),
\]

where the first two live on the short/high edge and the last two are the two
neutral components of the long `L_m` spinor.  In a literal all-left basis this
is

\[
 \chi=(\nu_h,N_h^c;(L_l^0)^c,N_l).
\tag{1}
\]

Thus there are twelve family/species amplitudes, twenty-four components after
restoring the two-component Weyl spinor, and a `48 x 48` finite boundary Nambu
kernel.  Its high and long Nambu blocks are each `24 x 24`.

The Card-A complex-symmetric `6 x 6` matrix fills only the
`(N_h^c,N_l)` subspace.  The neutral component of `lambda_ell` also belongs to
the connected sector.  In a literal all-left description it is a symmetric
pairing between `nu_h` and `(L_l^0)^c`; it is not an ordinary
number-conserving entry of the same `K` that contains Weyl kinetics.  This
distinction is hidden by the one-helicity, mixed-chirality notation used by
the charged engines.

Once a compatible Real/charge-conjugation lift has supplied an ordinary
boundary chart

\[
 K=B-D^{-1}N
\tag{2}
\]

and an antisymmetric pairing `P`, the complete fixed-source cap and boundary
Pfaffian can be combined into the analytic matrix

\[
 \boxed{
 \overline{\mathcal A}_N=
 \begin{pmatrix}
 P&-C^T\\
 C&D_s\bar P D_s^T
 \end{pmatrix},\qquad
 C=D_sB_s-N_s .}
\tag{3}
\]

Here `D_s,N_s,B_s` include both Weyl-spin components.  In a declared frame in
which the two singular-value sheets are identical,
`D_s=1_2 tensor D`, and similarly for `N_s`.  Equation (3) is antisymmetric,
contains the cap, is finite at a Weyl-response chart pole, and obeys

\[
 \operatorname{Pf}\overline{\mathcal A}_N
 =\det D_s\,\operatorname{Pf}\mathcal A_N
\tag{4}
\]

up to the one fixed ordering orientation.

This removes an algebraic obstacle, but it does not yet define a unique
engine.  The frozen records do not specify the neutral Spin(5) matrix basis,
the charge-conjugation map from the mixed-chirality edge sources to (1), the
sign/conjugation with which `lambda_ell` enters the all-left pairing, or an
actual eta/Pfaffian orientation.  The strings `synthetic-nambu-domain-v1` and
`synthetic` are identifiers, not definitions of those maps.  A
positive-Pfaffian-magnitude diagnostic can be run after explicitly freezing
one such realization, but it would not pass the eta/global-anomaly part of
test `T8` and would not be a full Card-A engine or an electroweak-breaking
result.

## 2. Source spaces and exact dimensions

Use the same coordinates, Euclidean gamma matrices, outward-normal signs and
ordinary Darboux polarizations as the charged-lepton domain map.  On the
physical mixed-chirality source space, make the substitutions

\[
 (\ell_L,e_R;L_R,E_L)
 \longrightarrow
 (\nu_L,N_R;L_R^0,N_L).
\tag{5}
\]

Per family, the source and complementary traces are therefore

\[
\begin{aligned}
 x_{J,h}&=(\nu_L,\widehat N_R),
 &y_{J,h}&=(-\widehat\nu_R^{(\Psi_L)},
              N_L^{(\Psi_R,\mathrm{comp})}),\\
 x_{J,l}&=(\widehat L^0_{R,d},N_{L,s}),
 &y_{J,l}&=(L^0_{L,d},-\widehat N_{R,s}).
\end{aligned}
\tag{6}
\]

The labels in the first high complementary pair are schematic component
labels: the unambiguous definition is the polarization matrices
`P_L^(-)` for `Psi_L` and `P_R^(-)` for `Psi_R`, exactly as in the `Q=-1`
map.  Equation (6) must not be read as adding new fields.

The long internal labels are

- `d=(2,1)`: its neutral component is the right-handed doublet source
  `L_R^0` at `J`; and
- `s=(1,2)`: its neutral component is the left-handed singlet source `N_L`
  at `J`.

The opposite far projector allows `d_L+s_R`.  This is the same projector
pattern as the charged component; only the electric-charge component selected
inside the two Spin(4) multiplets changes.

For the Majorana form use the all-left species order

\[
 \boxed{a=(\nu_h[1{:}3],N_h^c[1{:}3],
                 (L_l^0)^c[1{:}3],N_l[1{:}3]).}
\tag{7}
\]

Use spin-major ordering for the Weyl vector,

\[
 n=(\chi_{\alpha=1}^{a=1{:}12};
     \chi_{\alpha=2}^{a=1{:}12}),
\qquad \dim_{\mathbb C}n=24,
\tag{8}
\]

and the paired-momentum Nambu vector

\[
 \Xi(p)=(n(p),\bar n^{,T}(-p)),
 \qquad \dim_{\mathbb C}\Xi=48.
\tag{9}
\]

The dimension ledger is then

| object | high | long | total |
|---|---:|---:|---:|
| family/species sources, before spin | 6 | 6 | 12 |
| Weyl components | 12 | 12 | 24 |
| boundary Nambu kernel | 24 | 24 | 48 |
| fully unreduced `(x,y)` Nambu matching vector | 48 | 48 | 96 |

The last `96`-component object is not needed if the cap-completed analytic
`48 x 48` matrix (3) is constructed correctly.  It remains the independent
fallback for checking (3) near a singular chart.

## 3. Card-A coefficient injection

### 3.1 The six-singlet blocks

In the serialized basis

\[
 (N_h^c[1{:}3],N_l[1{:}3]),
\]

write the Hermitian kinetic contact and complex-symmetric mass as

\[
 Z_6=\begin{pmatrix}Z_{hh}&Z_{hl}\\
                     Z_{hl}^\dagger&Z_{ll}\end{pmatrix}=Z_6^\dagger,
\tag{10}
\]

\[
 \mathcal M_6=
 \begin{pmatrix}M_{hh}&M_{hl}\\M_{hl}^T&M_{ll}\end{pmatrix}
 =\mathcal M_6^T,
 \qquad \lambda_N=M_{hl}^T
\tag{11}
\]

in the Card-A convention.  The derivative block `Z_hl` and mass block
`M_hl` are independent data and may not be merged by notation.

### 3.2 The complete neutral pairing matrix

Let `C_ell(lambda_ell)` be the all-left image of the literal junction term

\[
 \bar\nu_L\lambda_\ell L_R^0+\mathrm{h.c.}
\tag{12}
\]

in the convention used to define (7).  Then the complete symmetric species
pairing is

\[
 \boxed{
 \widehat M_{12}=
 \begin{pmatrix}
 0&0&C_\ell&0\\
 0&M_{hh}&0&M_{hl}\\
 C_\ell^T&0&0&0\\
 0&M_{hl}^T&0&M_{ll}
 \end{pmatrix}=\widehat M_{12}^T .}
\tag{13}
\]

Every displayed entry is `3 x 3`.  In the standard two-component convention
`r^c=epsilon r^*`, with the plus sign in (12) and the usual ordering of its
Hermitian conjugate, one obtains

\[
 C_\ell=\lambda_\ell^*
\tag{14}
\]

up to the common sign fixed by the convention for `epsilon` and for the
Grassmann bilinear.  Equation (14) is not presently encoded in the frozen
domain identifiers.  That missing sign/conjugation map matters when
`lambda_ell`, `M_hl` and the diagonal Majorana blocks carry relative complex
phases.

The antisymmetric spin-pairing blocks are

\[
 P=\epsilon\otimes\widehat M_{12},\qquad
 \bar P=\epsilon^*\otimes\widehat M_{12}^\dagger,
 \qquad P^T=-P,\quad\bar P^T=-\bar P.
\tag{15}
\]

Thus the statement that the `6 x 6` Majorana form is merely injected into an
otherwise number-conserving neutral kernel is incomplete in a literal
all-left implementation: the neutral `lambda_ell` component supplies the
additional off-singlet pairing in (13).

### 3.3 Number-conserving contact form

Before restoring the Weyl symbol, the species contact form compatible with
(7) is

\[
 R_J^{(0)}=L
 \begin{pmatrix}
 Z^J_{\ell h}&0&0&0\\
 0&Z_{hh}&0&Z_{hl}\\
 0&0&(Z^J_{\ell l})^T&0\\
 0&Z_{hl}^\dagger&0&Z_{ll}
 \end{pmatrix}.
\tag{16}
\]

The transpose on the conjugated right-handed long doublet is required by the
field map in (7).  Since `Z_ell,l` is Hermitian, its transpose is again
Hermitian.  The exact momentum-space block is obtained with the declared
left-Weyl symbol, not by blindly replacing it by `p R_J` before the two spin
sheets and charge-conjugation map have been fixed.

Standard-Model invariance forbids contacts between the doublet slots
`nu_h,(L_l^0)^c` and the singlet slots `N_h^c,N_l`.  It does not forbid the
singlet cross block `Z_hl`.

## 4. Family covariance fixes the conjugations

Let the old bulk fields be related to new family coordinates by the four
unitaries used by Card A.  On (7), the induced species transformation is

\[
 S=\operatorname{diag}
 (U_{\Psi_L},U_{\Psi_R}^*,U_{L_m}^*,U_{L_m}).
\tag{17}
\]

The complete blocks must transform together as

\[
 K\mapsto S^\dagger KS,\qquad
 \widehat M_{12}\mapsto S^T\widehat M_{12}S.
\tag{18}
\]

For example, the `(nu_h,(L_l^0)^c)` block transforms as

\[
 \lambda_\ell^*\mapsto
 U_{\Psi_L}^T\lambda_\ell^*U_{L_m}^*,
\]

which is precisely the complex conjugate of the serialized rule
`lambda_ell -> U_PsiL^dagger lambda_ell U_Lm`.  The singlet top-right block
transforms as

\[
 M_{hl}\mapsto U_{\Psi_R}^\dagger M_{hl}U_{L_m}.
\]

With `S_s=1_2 tensor S`, the Nambu change of coordinates is

\[
 R_S=\operatorname{diag}(S_s,S_s^*),\qquad
 \mathcal A_N\mapsto R_S^T\mathcal A_NR_S.
\tag{19}
\]

The Pfaffian gains `det R_S`, a theta-independent factor that cancels in the
registered ratio.  A numerical covariance test must transform the conjugated
slots with `U*`, not reuse the charged-engine transformation on all four
slots.

## 5. Edge transfer and Wilson placement

The raw high transfers are exactly those already checked in the charged
engine:

\[
 \mathcal T_{\Psi_L}(\ell_w;p,M_{\Psi_L}),\qquad
 \mathcal T_{\Psi_R}(\ell_w;p,M_{\Psi_R}),
\]

with `P_L^(-/+)` and `P_R^(-/+)`, respectively.  Their far contacts are
`L Z_short,PsiL` and `L Z_short,PsiR`; after an all-left conversion of the
right-handed neutral source, the latter family form is transposed.

For the long edge, retain the raw order

\[
 (L_d^0,L_s^0,R_d^0,R_s^0)
\]

and the same junction/far selectors as the charged engine,

\[
 x_J=(R_d^0,L_s^0),\quad y_J=(L_d^0,-R_s^0),
\]

\[
 x_F=(\widetilde L_d^0,\widehat{\widetilde R}_s^0),
 \quad y_F=(\widehat{\widetilde R}_d^0,-\widetilde L_s^0).
\tag{20}
\]

The Wilson rotation acts at the physical far endpoint before the unequal
`L_m_(2,1)` and `L_m_(1,2)` kinetic matrices.  It cannot be commuted through
them.

The charged map froze one real two-component matrix for its `Q=-1` internal
pair.  A neutral implementation still needs the corresponding explicit
matrix `U_theta^(0)` in a named Spin(5) gamma basis.  The abstract expression

\[
 U_s(\theta)=\exp[\tfrac\theta2\Gamma_4\Gamma_5]
\]

determines it once that basis and the neutral component phases are supplied,
but those data are not serialized.  Choosing the same real `2 x 2` rotation
as the charged slice is a consistent convention candidate; it is not a
consequence of the literal identifiers in the synthetic card.  With general
complex Majorana matrices, changing a relative component phase is not safely
discarded unless every junction block is transformed with it.

There is a second, more important lift issue.  The ordinary edge response is
complex-linear in the mixed-chirality source `(R_d^0,L_s^0)`.  Converting
only `R_d^0` to `(R_d^0)^c` is anti-linear on half that source.  The Wilson-
mixed long response therefore becomes a particle--hole/Nambu response; it is
not obtained by merely relabelling the `6 x 6` charged-engine matrices
`N_l,D_l`.  The safe construction is:

1. Nambu-double the raw five-dimensional high and long Dirac transfers;
2. fix the Euclidean charge-conjugation/Real matrix on the raw spinor and
   internal spaces;
3. apply the physical far Wilson rotation and far kinetic forms;
4. conjugate to the all-left source order (7); and only then
5. extract the neutral Nambu `(N,D)` data.

No current file defines step 2.  This is the principal obstruction to a
unique executable neutral block.

### 5.1 Exact partial particle--hole construction

There is a clean way to avoid pretending that the all-left edge response is
complex-linear.  It also gives the preferred chart-free implementation once
one explicit Euclidean Real convention is frozen.

First form the **bulk-plus-far response only** in the physical
mixed-chirality order

\[
 \psi=(\nu_{hL},N_{hR},L^0_{lR},N_{lL}).
\tag{20a}
\]

Do not include any junction kinetic, `lambda_ell` or `M_6` entry at this
stage.  Restore both spin sheets and write

\[
 K_0=-D_s^{-1}N_s,
 \qquad
 \mathcal A_0=
 \begin{pmatrix}0&-K_0^T\\K_0&0\end{pmatrix}.
\tag{20b}
\]

The transpose in (20b) means the declared reflected `-p` block; it may be
written literally as displayed only in a frame where that identification has
been proved.

Let `P_R` project on the two physical right-handed species slots
`(N_hR,L_lR^0)` in (20a), let `P_L=1-P_R`, and define on spin times species

\[
 Q={\bf1}_2\otimes P_L,
 \qquad E=\epsilon\otimes P_R,
 \qquad
 \mathscr S=
 \begin{pmatrix}Q&E\\-E&Q\end{pmatrix}.
\tag{20c}
\]

For the convention `epsilon^2=-1`,

\[
 Q E=E Q=0,\qquad E^2=-({\bf1}_2\otimes P_R),
 \qquad \mathscr S^T=\mathscr S,qquad \mathscr S^2=1.
\tag{20d}
\]

The top half of `S Xi_mix` leaves the left slots alone and sends each selected
right slot to `epsilon` times its hole.  It therefore realizes precisely the
partial particle--hole change from (20a) to (7).  The all-left edge kernel is

\[
 \mathcal A_{0,L}=\mathscr S^T\mathcal A_0\mathscr S.
\tag{20e}
\]

Now add the local all-left junction kernel once and only once,

\[
 \mathcal A_J=
 \begin{pmatrix}
 P_J&-K_J^T\\K_J&\bar P_J
 \end{pmatrix},
\tag{20f}
\]

where `K_J` is the full Weyl-symbol lift of (16), and

\[
 P_J=\epsilon\otimes\widehat M_{12},
 \qquad \bar P_J=\epsilon^*\otimes\widehat M_{12}^\dagger
\]

with (13).  The complete all-left boundary kernel is

\[
 \mathcal A_L=\mathcal A_{0,L}+\mathcal A_J.
\tag{20g}
\]

This construction resolves the apparent conflict between the mixed-
chirality charged response and the all-left Card-A neutral forms: the Wilson-
mixed edge response is transformed as a whole Nambu object, while the local
all-left coefficients are inserted only after that transformation.

It remains conditional because the particular `epsilon` and the absence of
an additional Spin(5), `U(1)_X` or phase matrix in `E` are choices.  A general
Real lift replaces `E` by its declared unitary/symplectic component map.  The
physical Euclidean charge-conjugation square and the fixed Pfaffian
orientation must be checked rather than inferred from the convenient
identity `S^2=1`.

## 6. Conditional boundary Pfaffian

This section isolates a simpler form of the exact algebra that becomes
available when the Real lift has additionally reduced the all-left response
to an ordinary complex particle block.  The partial particle--hole
construction (20a)--(20g) is more general and should be used when this
reduction is unavailable.

Suppose one compatible chart has produced even-in-`|p|` complex matrices
`N,D,B` on the twelve-dimensional species source space, with

\[
 K=B-D^{-1}N.
\tag{21}
\]

Here `D=diag(D_h,D_l)` and `N=diag(N_h,N_l)` contain the far relation, while
`B` contains only number-conserving local junction terms in the same
all-left convention.  In a spin frame where both singular-value sheets use
the same matrices, set

\[
 D_s={\bf1}_2\otimes D,\quad
 N_s={\bf1}_2\otimes N,\quad
 B_s={\bf1}_2\otimes B,\quad
 K_s=B_s-D_s^{-1}N_s.
\tag{22}
\]

The finite boundary kernel is

\[
 \boxed{
 \mathcal A_N=
 \begin{pmatrix}
 P&-K_s^T\\K_s&\bar P
 \end{pmatrix},\qquad \mathcal A_N^T=-\mathcal A_N .}
\tag{23}
\]

If the chosen full-spin convention instead gives distinct `p` and `-p`
blocks, (23) must read `-K_s^T(-p)` in the upper-right and use the matching
charge-conjugate `D_s(-p)` below.  A literal transpose is justified only
after the reflection identification has been declared and checked.

The neutral Gaussian is `Pf_eta A_N`.  Its positive magnitude is

\[
 |\operatorname{Pf}\mathcal A_N|
 =\det(\mathcal A_N^\dagger\mathcal A_N)^{1/4}.
\tag{24}
\]

Equation (24) determines the real, CP-even spectral magnitude.  It does not
determine the eta phase.

## 7. Exact chart-free cap completion

### 7.1 General form after the partial particle--hole map

The preferred construction cap-completes the mixed edge response before
adding the local all-left terms.  Define

\[
 R_0=\operatorname{diag}({\bf1}_{24},D_s^T),
 \qquad
 \overline{\mathcal A}_0=R_0^T\mathcal A_0R_0,
\tag{24a}
\]

and transport this cap map into the all-left coordinates,

\[
 R_L=\mathscr S R_0\mathscr S.
\tag{24b}
\]

Because `S^T=S=S^-1`, direct multiplication gives the analytic full kernel

\[
 \boxed{
 \overline{\mathcal A}_L
 =R_L^T\mathcal A_LR_L
 =\mathscr S^T\overline{\mathcal A}_0\mathscr S
  +R_L^T\mathcal A_JR_L .}
\tag{24c}
\]

No inverse `D_s^-1` remains in (24c).  Moreover,

\[
 \det R_L=\det R_0=\det D_s,
\]

and therefore

\[
 \boxed{
 \operatorname{Pf}\overline{\mathcal A}_L
 =\det D_s\operatorname{Pf}\mathcal A_L .}
\tag{24d}
\]

The general chart-free positive ratio is consequently

\[
 \boxed{
 \log{\rho_N(p,\theta)\over\rho_N(p,0)}
 ={1\over4}\log
 {\det[\overline{\mathcal A}_L^\dagger(p,\theta)
             \overline{\mathcal A}_L(p,\theta)]
  \over
  \det[\overline{\mathcal A}_L^\dagger(p,0)
             \overline{\mathcal A}_L(p,0)]}.}
\tag{24e}
\]

There is no additional cap multiplier in (24e).

Equations (24c)--(24d) remain valid when `S` and `D_s` do not commute.  That
is precisely why the local term is dressed by `R_L` rather than inserted into
a relabelled charged response by hand.  The fixed sign `det S` is a
Pfaffian-orientation datum; it cancels from the positive theta ratio but must
be recorded for the eta phase.

### 7.2 Simplified complex-block form

Define

\[
 C_s=D_sB_s-N_s=D_sK_s,
\tag{25}
\]

and make the congruence

\[
 R_D=\operatorname{diag}({\bf1}_{24},D_s^T).
\]

Then

\[
\begin{aligned}
 R_D^T\mathcal A_NR_D
 &=
 \begin{pmatrix}
 P&-K_s^TD_s^T\\
 D_sK_s&D_s\bar P D_s^T
 \end{pmatrix}\\
 &=
 \boxed{
 \begin{pmatrix}
 P&-C_s^T\\
 C_s&D_s\bar P D_s^T
 \end{pmatrix}}
 =\overline{\mathcal A}_N .
\end{aligned}
\tag{26}
\]

All four blocks in (26) are analytic in the transfer entries and
`Abar_N^T=-Abar_N`.  The Pfaffian congruence identity gives

\[
 \boxed{
 \operatorname{Pf}\overline{\mathcal A}_N
 =\det D_s\operatorname{Pf}\mathcal A_N .}
\tag{27}
\]

Thus `det D_s` is precisely the full two-spin fixed-source cap in this
convention.  Since `D_s=1_2 tensor D`,

\[
 \det D_s=(\det D)^2.
\]

This spin square must not be multiplied by another ad hoc spin degeneracy in
the eventual potential.

The registered chart-free positive ratio is therefore

\[
 \boxed{
 \log{\rho_N(p,\theta)\over\rho_N(p,0)}
 ={1\over4}\log
 {\det[\overline{\mathcal A}_N^\dagger(p,\theta)
             \overline{\mathcal A}_N(p,\theta)]
  \over
  \det[\overline{\mathcal A}_N^\dagger(p,0)
             \overline{\mathcal A}_N(p,0)]}.}
\tag{28}
\]

No separate cap term is added to (28); it is already present through (26).
At a zero of `D_s`, equation (26), not (23), is primary.  The fully unreduced
`96 x 96` Nambu matching system supplies an independent continuity check.

In the number-conserving limit `P=bar P=0`,

\[
 \operatorname{Pf}\overline{\mathcal A}_N
 \doteq\det C_s
 =\det D_s\det K_s,
\tag{29}
\]

so the construction reduces to the two-spin complex determinant and provides
a decisive normalization anchor.

## 8. Pfaffian Schur form

After reordering either the general matrix (24c) or, when applicable, its
simplified form (26) into high and long Nambu variables,

\[
 \overline{\mathcal A}_N=
 \begin{pmatrix}
 \overline{\mathcal A}_h&\overline{\mathcal B}_{hl}\\
 -\overline{\mathcal B}_{hl}^T&\overline{\mathcal A}_l
 \end{pmatrix},
\]

where each diagonal block is `24 x 24`.  When the high block is invertible,

\[
 \operatorname{Pf}\overline{\mathcal A}_N
 =\operatorname{Pf}\overline{\mathcal A}_h\,
  \operatorname{Pf}\left(
   \overline{\mathcal A}_l+
   \overline{\mathcal B}_{hl}^T
   \overline{\mathcal A}_h^{-1}
   \overline{\mathcal B}_{hl}\right).
\tag{30}
\]

The plus sign in (30) follows from the displayed antisymmetric block order.
The Schur complement is itself antisymmetric.  Direct evaluation of (24c),
or of (26) only when its extra hypothesis holds, must remain primary at a
high-block zero; (30) is a cross-check and a stable chart, not the definition
of the spectrum.

## 9. Reality, self-adjointness and phase tests

A conforming positive-magnitude slice must establish all of the following.

1. **Coefficient algebra.**  `Z_6=Z_6^dagger`, every other contact is
   Hermitian, `M_6=M_6^T`, and the full matrix (13) is symmetric.
2. **Nambu antisymmetry.**  The mixed and all-left kernels (20b), (20g) and
   (24c), as well as the simplified forms (23) and (26) when used, obey
   `A+A^T=0` to the registered numerical tolerance.
3. **Reflection reality.**  The fixed Euclidean charge conjugation gives the
   declared relation between the `p` and `-p` transfer blocks and implies
   conjugate pairing of nonreal eigenvalues.
4. **Doubled Green domain.**  The Nambu junction relation is maximal
   isotropic for the doubled Dirac Green form.  Symmetry of `M_6` alone does
   not prove this without the actual Real trace/jump map.
5. **Cap identity.**  Away from chart poles, the log magnitudes from (20g)
   plus `det D_s` and from (24c) agree to at most `1e-10`.  The simplified
   pair (23)/(26) must pass the same check if it is used.
6. **Dirac and bare anchors.**  First set `M_hh=M_hl=M_ll=0` but retain
   `lambda_ell`: the all-left Pfaffian must equal the direct mixed-basis
   two-spin Dirac determinant with the neutral `lambda_ell` bridge.  Then set
   `lambda_ell=0` as well and recover the opposite-projector Wilson roots.
7. **Basis covariance.**  Apply (17)--(19) to every bulk, far, junction and
   pairing block.  The theta-subtracted log magnitude must change by at most
   `1e-10`.  Leaving either `lambda_ell` or `Z_hl` untransformed must be a
   successful negative control.
8. **Large gauge and reflection.**  The magnitude is even and `2 pi`
   periodic only after the neutral Wilson matrix and all component phases
   have been fixed.  This test does not certify the Pfaffian phase.
9. **Ultraviolet control.**  The cap-completed theta-subtracted ratio must
   have exponential, not power-law, large-`p` decay.
10. **Domain stability.**  The full Euclidean matrix has no contour zero;
    the continued poles have positive residues and the first unwanted pole
    remains separated from zero.

For the full complex Pfaffian, one must additionally follow spectral flow
from the reference angle, use a declared spectral cut and Pfaffian
orientation, and combine it with the matching regulator signs and
Chern--Simons representative.  An integer stored under
`branch_integer_by_sector.neutral_nambu` is not enough unless the operator
whose spectral flow it orients has been defined.

## 10. Exact implementation blockers

The algebra above leaves four concrete missing definitions.

### N0-REAL

No file supplies the Euclidean charge-conjugation matrix on the five-
dimensional spinor, its square, its action on the Spin(5) spinor and `U(1)_X`
representation, or its induced map on `(x,y)`.  Consequently the all-left
conversion and the doubled Green form are not executable.

### N0-BRIDGE

The card records `lambda_ell` in a high-row/long-column Dirac convention and
`M_6` in an all-left symmetric convention, but it does not record the map
`C_ell` in (13).  The shorthand in the full Schur audit that places neutral
`lambda_ell` inside a number-conserving `K_N` is compatible with a
mixed-chirality helicity chart, not simultaneously with the literal
all-left statement used for `M_6` and `Z_6`, unless the missing Nambu
permutation is supplied.

### N0-WILSON

The charged domain map fixes only the charged two-component realization of
the Spin(5) Wilson rotation.  The neutral component matrix and its basis
phases have not been frozen.  The abstract generator expression is
sufficient for a derivation only after an explicit gamma/internal basis is
named.

### N0-ETA

The synthetic eta, faithful-quotient lift and Pfaffian-orientation strings do
not define a spectral-flow branch.  They permit a magnitude-only diagnostic,
not a global phase or anomaly-safety claim.

The ordinary sign convention `y+B x=0` fixed by the `Q=-1` domain audit is
useful but does not resolve these four Nambu-specific items.

## 11. Decision and next executable step

The exact general cap-completed Pfaffian identity is ready for a machine
algebra test:

\[
 \boxed{
 \overline{\mathcal A}_L=R_L^T\mathcal A_LR_L,
 \qquad
 \operatorname{Pf}\overline{\mathcal A}_L
 =\det D_s\operatorname{Pf}\mathcal A_L.}
\]

But an engine that simply relabels the charged `N,D` matrices, injects the
`6 x 6` mass only on the singlets and places `lambda_ell` in the same
number-conserving block would mix two incompatible conventions.  It could
produce numbers, but they would not yet be numbers of a uniquely declared
self-adjoint Card-A theory.

The next legitimate protocol must freeze, before its first run:

1. an explicit five-dimensional Euclidean charge-conjugation/Real matrix and
   Nambu Green form;
2. the map (12)--(14), including its overall Grassmann sign;
3. the neutral `U_theta^(0)` in the same Spin(5) basis;
4. the Nambu lift of every high/long far kinetic and junction cross kinetic;
5. one genuine eta spectral cut and Pfaffian orientation; and
6. the ten tests in Section 9, with (24c) primary.

Until those are frozen, the correct result is

\[
 \boxed{\text{NEUTRAL CHART-FREE ALGEBRA: DERIVED; UNIQUE Q=0 ENGINE:
 NOT YET DEFINED}.}
\]

This result does not evaluate a Wilson potential, demonstrate electroweak
breaking, pass the full Card-A engine, reopen Gate 761 or license Gate 762.
