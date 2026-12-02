# Gate 761A neutral Nambu relative-sign audit

**Status:** noncanonical convention audit; no frozen or canonical file was
modified.

## Verdict

**YES: in the already-fixed Card/charged Euclidean Weyl frame, the frozen
neutral Nambu block is missing the relative minus on the conjugate Majorana
pairing.**  The native one-channel block is

\[
 \boxed{
 \mathcal A_-(K,m)=
 \begin{pmatrix}
  m\epsilon&-K^T\\
  K&-m^*\epsilon^*
 \end{pmatrix}.}
\tag{1}
\]

The alternative display with `K=i p I_2` and a plus lower pairing is
congruent to (1), not a distinct physical repair.  It is legitimate only if
the complete hole/Real basis and the Pfaffian orientation are rephased with
it.  Inserting that `i` only into the neutral kinetic block would mix the
charged and neutral conventions.

This fixes a convention-level algebra error without fitting a coefficient.
It does **not** supply the still-missing two-edge Real bundle map or a global
Pfaffian-line orientation.

## 1. The fixed Weyl frame decides where the sign must sit

The charged-domain convention already declares

\[
 \sigma_E^4=iI_2,\qquad \bar\sigma_E^4=-iI_2.
\]

Therefore, for momentum on the positive Euclidean-four axis,

\[
 K=i\bar\sigma_E\!\cdot p=+pI_2.
\tag{2}
\]

For

\[
 \mathcal A_s(K,m)=
 \begin{pmatrix}
  m\epsilon&-K^T\\ K&s\,m^*\epsilon^*
 \end{pmatrix},\qquad s=\pm1,
\]

in the declared order `(particle spin 1, particle spin 2, hole spin 1,
hole spin 2)`, direct evaluation gives

\[
 \operatorname{Pf}\mathcal A_s=s|m|^2-\det K.
\tag{3}
\]

Using (2), the frozen choice `s=+1` gives

\[
 \operatorname{Pf}\mathcal A_+=|m|^2-p^2,
\]

and hence a spurious zero at the real Euclidean momentum `p=|m|`.  The
native choice `s=-1` gives

\[
 \boxed{\operatorname{Pf}\mathcal A_-=-(p^2+|m|^2)},\qquad
 \det\mathcal A_-=(p^2+|m|^2)^2.
\tag{4}
\]

The overall minus in (4) is a Pfaffian-orientation convention.  The absence
of a real-Euclidean zero is invariant.

## 2. Grassmann/Real conjugation gives the same minus

Let `dagger` be the ordinary order-reversing anti-involution and let
`bar psi` denote the conjugate odd variables in the same component order.
Since `epsilon^T=-epsilon`,

\[
 \begin{aligned}
 (\psi^T\epsilon\psi)^\dagger
 &=\sum_{ij}\bar\psi_j\epsilon_{ij}^*\bar\psi_i\\
 &=\sum_{ij}\bar\psi_i\epsilon_{ji}^*\bar\psi_j
 =-\bar\psi^T\epsilon^*\bar\psi .
 \end{aligned}
\tag{5}
\]

Thus a Real pair written with the **same component epsilon** on the two
Nambu halves has opposite matrices.  Equivalently one may define the dotted
spinor metric as

\[
 \epsilon_{\dot\alpha\dot\beta}=-\epsilon^*_{\alpha\beta}
\]

and then write a plus coefficient.  The frozen block did neither: it used the
same `epsilon*` and a plus coefficient.  Equation (5) identifies the missing
datum precisely.

This relative sign is also compatible with the spin seed already extracted
from script 223,

\[
 U_{5,\mathrm{Card}}=\operatorname{diag}(-\epsilon,+\epsilon),
\]

whose two chiral halves carry opposite antisymmetric metrics.  That
compatibility is not a derivation of the full edge Real map, for the support
and partial particle--hole morphisms listed in the inheritance audit remain
absent.

## 3. Why the apparent `i` repair is equivalent

Set

\[
 S=\operatorname{diag}(I_2,iI_2).
\]

Then, exactly,

\[
 S^T\mathcal A_-(pI_2,m)S
 =
 \begin{pmatrix}
  m\epsilon&-(ipI_2)^T\\
  ipI_2&+m^*\epsilon^*
 \end{pmatrix}.
\tag{6}
\]

Moreover

\[
 \operatorname{Pf}(S^T\mathcal A_-S)
 =\det(S)\operatorname{Pf}(\mathcal A_-)
 =-\operatorname{Pf}(\mathcal A_-),
\]

because `det S=-1`.  Hence the two displays produce respectively
`-(p^2+|m|^2)` and `+(p^2+|m|^2)`: the same gapped Gaussian with opposite
coordinate orientation.

Consequently the earlier isolated test `K(p)^dagger=K(-p)` cannot by itself
choose between these displays.  Under (6), the Real/reflection matrix and the
hole coordinates change too.  Applying the old reflection formula after
changing only `K` is not basis covariant.  The physical reflection test must
be imposed on the complete paired-`p,-p` Nambu operator in one declared Real
basis.  Euclidean Majorana reality generally involves such a nontrivial
complex structure and Euclidean reflection; it is not componentwise reality
(see <https://arxiv.org/abs/1002.3556>).

## 4. Required correction in a successor protocol

Keeping the charged-domain frame and the declared Nambu order, replace

\[
 \begin{pmatrix}
 \epsilon\otimes\widehat M_N&-K_N^T\\
 K_N&+\epsilon^*\otimes\widehat M_N^\dagger
 \end{pmatrix}
\]

by

\[
 \boxed{
 \begin{pmatrix}
 \epsilon\otimes\widehat M_N&-K_N^T\\
 K_N&-\epsilon^*\otimes\widehat M_N^\dagger
 \end{pmatrix}.}
\tag{7}
\]

The same sign must propagate to `bar P` in the cap-completed formula.  The
antisymmetry, chart-free congruence and Pfaffian-cap identities are otherwise
unchanged.  Before loading any matched Card coefficients, a successor engine
must pass (4) for arbitrary complex `m`, then the free Dirac anchor, and only
then the full two-edge response.

If instead the `K=ipI_2`, plus-pairing display is selected, (6) must be
applied to every Nambu response, bridge, boundary map, Real/reflection map and
orientation.  It cannot be introduced as a neutral-sector kinetic patch.

## 5. Consequence for Gate 761A

The synthetic Card-A contour zeros produced by the frozen combination
`K=pI_2`, `A22=+m*epsilon*` are not physical exclusions of its Majorana
coefficients.  They test a convention that fails the free massive anchor.
No retuning is licensed.

The narrow result is therefore

\[
 \boxed{\text{RELATIVE NAMBU SIGN: DERIVED IN THE FIXED CARD FRAME; FULL
 REAL/ETA COMPLETION: STILL OPEN}.}
\]

## Provenance

| Input | SHA-256 |
|---|---|
| `audits/GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md` | `FA8CF7EAB9C7FA7CE97E29F401F1757CF217C19B35A02B79D1C216D8120D7359` |
| `audits/GATE761A_FULL_FERMION_SCHUR_DERIVATION.md` | `8CF0AF1ED386A0627773C2F51D4D4ED6A223D3F61ED09505056886052973918A` |
| `audits/GATE761A_NEUTRAL_EUCLIDEAN_WEYL_SYMBOL_PROBE.py` | `2E45538D5D3D943DBAA0364E5B469CEAF91839F087B5B9A5043D293AD4F1053D` |
| `audits/GATE761A_CL77_REAL_AND_PFAFFIAN_INHERITANCE_AUDIT.md` | `62D68BE8895DE77C0501178E000F6361DE762874C92A93011BBF7C7B32F8BCD5` |
| `workplans/GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_PROTOCOL_v1.md` | `A7A3E974F4276D39DAC8BCB9133B8A75EA5865D0815EBCC168CFA46553B356F2` |
| `audits/GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py` | `C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB` |
