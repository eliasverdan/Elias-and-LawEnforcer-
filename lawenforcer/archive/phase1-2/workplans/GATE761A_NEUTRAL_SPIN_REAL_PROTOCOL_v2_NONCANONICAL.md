# Gate 761A neutral Spin/Real protocol v2

**Status:** noncanonical successor protocol; not frozen  
**Scope:** neutral Gaussian/Pfaffian magnitude in the already-declared Card-A
theory; no coefficient retuning, eta-phase claim, potential integration or
Gate-761 reopening  
**Supersession:** this repairs the relative pairing convention of v1 but does
not modify the frozen v1 protocol or engine

## 1. Decision

The version-2 neutral magnitude problem is algebraically defined with **no new
continuous matched datum beyond Card A**.  In the charged Euclidean frame the
only repair is

\[
 A_{22}:\quad +\epsilon^*\otimes\widehat M^\dagger
 \longrightarrow-\epsilon^*\otimes\widehat M^\dagger .
\]

The partial particle--hole map, cap completion and family-covariance rules
then form exact Nambu congruences.  The sign-repaired full diagnostic passes
without changing a Card coefficient, and the old synthetic contour zeros are
lifted on the tested slices.

This is a no-fit **magnitude** result.  A physical two-edge Real lift, the
neutral Spin(5) component map, doubled Green-domain proof and eta/Pfaffian
orientation remain derivational tasks.

## 2. Native Euclidean convention

Retain the charged-domain coordinates and outward normals,

\[
 x_w=-y,\qquad x_H=y,\qquad
 \epsilon_J=-1,\qquad\epsilon_F=+1
\]

on both edges.  Use

\[
 \sigma_E^a=\bar\sigma_E^a=\sigma^a\ (a=1,2,3),\qquad
 \sigma_E^4=iI_2,\qquad\bar\sigma_E^4=-iI_2,
\]

\[
 \epsilon=i\sigma_2=
 \begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad \epsilon^2=-I_2.
\]

By four-dimensional rotational invariance evaluate the magnitude in the
frame \(p_\mu=(0,0,0,p)\), \(p>0\).  Then

\[
 i\bar\sigma_E\!\cdot p=+pI_2.
\]

The compatible spin seed is

\[
 U_{5,\mathrm{Card}}=\operatorname{diag}(-\epsilon,+\epsilon),
\qquad U_{5,\mathrm{Card}}U_{5,\mathrm{Card}}^*=-I_4.
\]

It fixes the spin-matrix convention but is not, by itself, a Real lift on the
two edge gauge bundles.

## 3. Exact partial charge-conjugation map

Before adding any junction term, order the mixed-chirality species as

\[
 \psi_{\rm mix}=(\nu_{hL},N_{hR},L^0_{lR},N_{lL}),
\]

with three families in each slot.  The all-left order is

\[
 n=(\nu_{hL},N_h^c,(L^0_{lR})^c,N_{lL}).
\]

Use spin-major order and paired momenta,

\[
 \Xi_{\rm mix}(p)=
 \binom{\psi_{\rm mix}(p)}{\bar\psi_{\rm mix}^{\,T}(-p)},\qquad
 \Xi_L(p)=\binom{n(p)}{\bar n^{\,T}(-p)}.
\]

On the twelve-dimensional species space set

\[
 P_R=\operatorname{diag}(0_3,I_3,I_3,0_3),\qquad P_L=I_{12}-P_R,
\]

\[
 Q=I_2\otimes P_L,\qquad E=\epsilon\otimes P_R,\qquad
 \boxed{\mathscr S=
 \begin{pmatrix}Q&E\\-E&Q\end{pmatrix}.}
\tag{1}
\]

Then

\[
 QE=EQ=0,\quad E^2=-I_2\otimes P_R,\quad
 \mathscr S^T=\mathscr S=\mathscr S^{-1},\quad
 \mathscr S^\dagger\mathscr S=I_{48},\quad\det\mathscr S=+1.
\tag{2}
\]

The vectors are related in either direction by the involution

\[
 \Xi_{\rm mix}=\mathscr S\Xi_L,\qquad
 \Xi_L=\mathscr S\Xi_{\rm mix}.
\tag{3}
\]

Equation (3) means, slot by slot:

- on \((\nu_{hL},N_{lL})\), particle maps to particle and hole to hole;
- on \(r=(N_{hR},L^0_{lR})\),
  \[
  r=\epsilon\,\bar n_r,\qquad \bar r=-\epsilon\,n_r,
  \]
  equivalently
  \[
  n_r=\epsilon\,\bar r,\qquad \bar n_r=-\epsilon\,r.
  \]

Thus charge conjugation is not a relabelling inside the particle block: it
exchanges the selected particle and hole blocks with the two correlated
epsilon signs.  Dropping either sign destroys (2).

## 4. Reduced native Nambu kernel

First construct the bulk-plus-far mixed response only.  Do not yet insert a
junction kinetic, \(\lambda_\ell\), \(Z_6\) or \(M_6\).  With the charged
edge convention,

\[
 N_s=I_2\otimes N,\qquad D_s=I_2\otimes D,\qquad
 K_0=-D_s^{-1}N_s,
\]

\[
 \mathcal A_{0,\rm mix}=
 \begin{pmatrix}0&-K_0^T\\K_0&0\end{pmatrix},\qquad
 \boxed{\mathcal A_{0,L}=
 \mathscr S^T\mathcal A_{0,\rm mix}\mathscr S.}
\tag{4}
\]

In a general momentum frame the upper-right block means the declared
reflected \(-p\) response.  A literal transpose is licensed here only by the
fixed \(p_4\) evaluation convention; a future physical Real lift must verify
the complete \(p,-p\) reflection identity.

Now form the all-left Card-A local matrices:

- \(K_J=K_J^\dagger\), containing the high and long lepton contacts and the
  complete Hermitian \(Z_6\), including \(Z_{hl}\);
- \(\widehat M_{12}=\widehat M_{12}^T\), containing
  \(C_\ell=\lambda_\ell^*\) once and the complete symmetric \(M_6\) once.

Set

\[
 K_{J,s}=I_2\otimes K_J,\qquad
 P_J=\epsilon\otimes\widehat M_{12},\qquad
 \bar P_J=\epsilon^*\otimes\widehat M_{12}^\dagger .
\]

The version-2 native local kernel is

\[
 \boxed{
 \mathcal A_J^{(2)}=
 \begin{pmatrix}
 P_J&-K_{J,s}^T\\
 K_{J,s}&-\bar P_J
 \end{pmatrix}.}
\tag{5}
\]

The lower minus follows from the order-reversing conjugation of the two odd
fields.  The reduced kernel is

\[
 \boxed{\mathcal A_{\rm red}^{(2)}
 =\mathscr S^T\mathcal A_{0,\rm mix}\mathscr S+\mathcal A_J^{(2)}.}
\tag{6}
\]

For one channel with \(K=pI_2\), (5) gives the mandatory free anchor

\[
 \operatorname{Pf}
 \begin{pmatrix}m\epsilon&-K^T\\K&-m^*\epsilon^*\end{pmatrix}
 =-(p^2+|m|^2).
\tag{7}
\]

The exact relation to the alternative plus-pairing display is a congruence,
not a kinetic patch.  On the full 24-dimensional spin--species particle
space let

\[
 H=\operatorname{diag}(I_{24},iI_{24}).
\]

Then

\[
 \boxed{
 H^T
 \begin{pmatrix}P_J&-K_{J,s}^T\\K_{J,s}&-\bar P_J\end{pmatrix}
 H
 =
 \begin{pmatrix}P_J&-(iK_{J,s})^T\\
                 iK_{J,s}&+\bar P_J\end{pmatrix}.}
\tag{7a}
\]

Every bulk, bridge, boundary and reflection block must be transported by the
same \(H\).  Here \(\det H=i^{24}=1\), so the complete 12-species Pfaffian is
unchanged; a one-channel display has the familiar orientation factor
\(i^2=-1\).  Version 2 keeps the native left-hand side of (7a).

## 5. Exact chart-free congruence

Define

\[
 R_0=\operatorname{diag}(I_{24},D_s^T),\qquad
 R_L=\mathscr S R_0\mathscr S,
\]

\[
 \overline{\mathcal A}_{0,\rm mix}
 =R_0^T\mathcal A_{0,\rm mix}R_0
 =\begin{pmatrix}0&N_s^T\\-N_s&0\end{pmatrix}.
\]

Then the primary chart-free matrix is

\[
 \boxed{
 \overline{\mathcal A}^{(2)}_L
 =\mathscr S^T\overline{\mathcal A}_{0,\rm mix}\mathscr S
  +R_L^T\mathcal A_J^{(2)}R_L
 =R_L^T\mathcal A_{\rm red}^{(2)}R_L.}
\tag{8}
\]

No inverse of \(D_s\) occurs in the first expression.  Exactly,

\[
 \det R_L=\det D_s,\qquad
 \boxed{\operatorname{Pf}\overline{\mathcal A}^{(2)}_L
 =\det D_s\,\operatorname{Pf}\mathcal A_{\rm red}^{(2)}.}
\tag{9}
\]

The CP-even registered quantity is

\[
 \boxed{
 \log{\rho_N(p,\theta)\over\rho_N(p,0)}
 ={1\over4}\log
 {\det[\overline{\mathcal A}^{(2)\dagger}_L(p,\theta)
              \overline{\mathcal A}^{(2)}_L(p,\theta)]
  \over
  \det[\overline{\mathcal A}^{(2)\dagger}_L(p,0)
              \overline{\mathcal A}^{(2)}_L(p,0)]}.}
\tag{10}
\]

There is no separate cap multiplier in (10).

## 6. Basis covariance

For an all-left species change

\[
 U_L=\operatorname{diag}
 (U_{\Psi_L},U_{\Psi_R}^*,U_{L_m}^*,U_{L_m}),
\qquad U_s=I_2\otimes U_L,
\]

use the full Nambu matrix

\[
 T_L=\operatorname{diag}(U_s,U_s^*),\qquad
 \mathcal A\longmapsto T_L^T\mathcal A T_L.
\tag{11}
\]

The mixed bulk frames must simultaneously use their mixed-chirality
unitaries.  Explicitly, set

\[
 U_{\rm mix}=\operatorname{diag}
 (U_{\Psi_L},U_{\Psi_R},U_{L_m},U_{L_m}),\qquad
 T_{\rm mix}=\operatorname{diag}
 (I_2\otimes U_{\rm mix},I_2\otimes U_{\rm mix}^*).
\]

If both coordinate systems are changed, the partial-conjugation matrix
transports as

\[
 \mathscr S\longmapsto T_{\rm mix}^{-1}\mathscr S T_L.
\tag{12}
\]

In consistently induced frames (12) again has the canonical form (1).
Changing a Real-intertwiner phase while leaving the Card matrices fixed is
therefore not a new theory parameter; it is an inconsistent half-change of
basis.

## 7. Diagnostic cross-check

The independent sign override changes no coefficient and does not edit the
frozen engine.  Its full v1 test harness, with only (5) substituted, returned:

- exit code zero and all ten registered magnitude tests passed;
- the chart-free compact scan evaluated all \(65\times65=4225\) points;
- its minimum relative singular margin was
  \(1.1963893147548055\times10^{-8}\), at
  \((q,\theta)=(8,\pi)\), above the registered \(10^{-10}\) floor; and
- no Card-A coefficient changed.

The eta phase was not evaluated and a physical two-edge Real map was not
claimed.

The separate old-zero recheck returned
PASS / OLD-FROZEN-ZEROS-LIFTED-ON-DIAGNOSTIC-SLICES:

- no Pfaffian sign-change root on the sampled
  \(\theta=0,\ 0.7,\ \pi\) slices over \(0.03\le q\le8\);
- all six previously reported \(\theta=\pi\) roots acquire relative singular
  margins between \(3.51\times10^{-3}\) and \(1.53\times10^{-1}\);
- no coefficient changed.

This is a finite-grid diagnostic, not an interval zero theorem.

## 8. What remains a choice

| item | kind | version-2 treatment |
|---|---|---|
| outward-normal signs, sigma basis, Nambu order, converted slots and lower-pairing sign | discrete convention fixed by the charged frame and Grassmann order | fixed above; no fit |
| sign of epsilon and species permutations | discrete coordinate/orientation changes | allowed only as complete congruences of every block |
| common hole phase and phases of irreducible charge-conjugation intertwiners | continuous \(U(1)\) basis redundancy | fix the representatives in (1) and (7a); absorb any change into the Card matrices |
| four family frames | continuous \(U(3)\) basis redundancy | quotient by (11); already tested numerically |
| bulk masses, lengths, kinetic forms, bridges and \(M_6\) | continuous physical EFT data | already present in Card A; no new entry |
| neutral Spin(5) component phases and Real action on the high/long gauge bundles | structural representation choice | must be derived or explicitly frozen; not a continuous Gaussian coefficient |
| spectral cut within a gap | continuous computational convention | physical change is only its discrete spectral-flow jump |
| faithful-quotient lift, Chern--Simons level, eta branch and Pfaffian orientation | discrete/quantized topological data | still unevaluated |

Therefore:

\[
 \boxed{\text{extra continuous matched Gaussian data beyond Card A}=0.}
\]

This statement is limited to the neutral magnitude.  If anomaly cancellation
were eventually to require an unfixed finite local counterterm, that would be
new UV matching; version 2 neither assumes it nor proves it absent.

## 9. Remaining decisive gates

Before calling this a physical neutral determinant:

1. derive the doubled five-dimensional Real operator on both gauge bundles
   and verify its full \(p,-p\) reflection identity;
2. prove that (1) maps the doubled Dirac Green domain to a maximal isotropic
   self-adjoint domain with the fixed outward normals;
3. derive the neutral Spin(5) Wilson matrix in the same gamma/component
   basis;
4. construct the regulator, spectral flow, eta phase and Pfaffian-line
   orientation and check localized anomaly/inflow compatibility; and
5. replace the finite zero scan by an interval or analytic gap certificate.

Only after those gates should the neutral magnitude be combined with the
charged and gauge sectors and integrated to test Wilson-line electroweak
breaking.

## 10. Provenance

| input | SHA-256 |
|---|---|
| workplans/GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_PROTOCOL_v1.md | A7A3E974F4276D39DAC8BCB9133B8A75EA5865D0815EBCC168CFA46553B356F2 |
| audits/GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py | C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB |
| audits/GATE761A_NEUTRAL_NATIVE_PAIRING_SIGN_DIAGNOSTIC.py | A38BAD10728751333D8D7EA2CC9D656293A2D28E931EA9BB08ED90AF5B389BAB |
| audits/GATE761A_NEUTRAL_NATIVE_SIGN_OLD_ZERO_RECHECK.py | F0612D2BCDC46B3620256129ADACD4D9BCEA4483BF6FA9B6A177FD28C991FBDE |
| audits/GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md | FA8CF7EAB9C7FA7CE97E29F401F1757CF217C19B35A02B79D1C216D8120D7359 |
| audits/GATE761A_NEUTRAL_NAMBU_RELATIVE_SIGN_AUDIT.md | 2EA08E3A365D8F531D83ECF1D1EEC386CFAD83535DBBEEA7C16EF83E868ED994 |
