# Gate 761A Route-H coexact gauge principal-symbol audit

Date: 2026-09-01  
Status: **noncanonical decisive cross-check**  
Canonical/frozen files changed: none  
Decision code: `761A-ROUTE-H-ABELIAN-PRINCIPAL-PASS-FULL-GAUGE-OPEN`

## 1. Hard verdict

At fixed nonzero Euclidean four-momentum, the graph-Hodge BFV plane plus the
Card-A Hermitian shear has an exact scalar factorization:

| question | result |
|---|---|
| BRST-exact longitudinal/`A_5` modes versus ghosts | **PASS**: equal nonzero spectra for every Hermitian `Z`; the shear is the identity on exact modes |
| physical scalar left after that cancellation | **PASS**: one gauge-invariant coexact Wentzell pencil |
| which part of `Z` enters that pencil | **PASS**: only `C=P_W ZP_W|_W` |
| parameter ellipticity and positivity | **PASS iff `C>=0`** in the conormal convention below |
| full Card-A gauge determinant | **NOT EVALUATED**: transverse response, tangential junction kinetics, caps, zero modes, `B` normalization and non-Abelian backgrounds remain |

No new continuous datum is introduced.  This closes the narrow Abelian
principal-symbol question left open by the full-BFV audit; it does not close
the full gauge engine.

## 2. Conventions and boundary plane

Let `q=|p|>0`, let `sigma` be the normalized four-dimensional longitudinal
component and let `a=A_5` be the oriented normal component.  Primes denote the
BFV outward-conormal derivative, with `a` oriented so that

\[
 h=\sigma'-qa,\qquad g=a'-q\sigma                              \tag{1}
\]

and the scalar quadratic action and its junction Green form are

\[
 S_{\rm sc}^{(2)}={1\over2}\int (|h|^2+|g|^2),\qquad
 \delta S_{\rm sc}^{(2)}\big|_J
 =\operatorname{Re}(h^\dagger\delta\sigma+g^\dagger\delta a). \tag{2}
\]

Both bulk fields therefore obey

\[
 L_q u=\lambda u,\qquad L_q=-\partial_5^2+q^2.                 \tag{3}
\]

Write `U` for the normalized diagonal edge line and `W=U^perp` for the
relative line.  The longitudinal component of the shifted connection
`Q=A+ZE`, together with the graph-Hodge BFV plane, gives

\[
 \mathcal Q=\sigma+Zh\in U,\qquad h\in W,
 \qquad a\in W,\qquad g\in U.                                 \tag{4}
\]

Equivalently,

\[
 P_W(\sigma+Zh)=0,\quad P_Uh=0,
 \quad P_Ua=0,\quad P_Wg=0.                                   \tag{5}
\]

Set

\[
 C=P_WZP_W\big|_W=C^\dagger.                                  \tag{6}
\]

In the ordered boundary vector

\[
 v=(\sigma_U,\sigma_W,a_U,a_W,h_U,h_W,g_U,g_W)^T,
\]

the junction matrix is

\[
 B_Cv=0,\qquad
 B_C=
 \begin{pmatrix}
 0&I_W&0&0&0&C&0&0\\
 0&0&0&0&I_U&0&0&0\\
 0&0&I_U&0&0&0&0&0\\
 0&0&0&0&0&0&0&I_W
 \end{pmatrix}.                                                \tag{7}
\]

Thus `Z_UU`, `Z_UW` and `Z_WU` do not alter this isolated bare scalar
domain.  The `W -> U` part only changes the displayed common value of
`mathcal Q`; it can matter again once junction matter or a tangential
boundary action is restored.

## 3. Exact ghost pairing is exact

Let a ghost eigenfunction `chi` obey the standard graph-scalar domain

\[
 L_q\chi=\lambda\chi,\qquad \chi\in U,\qquad \chi'\in W.       \tag{8}
\]

Its BRST-exact one-form is

\[
 \sigma=q\chi,\qquad a=\chi'.                                 \tag{9}
\]

Then

\[
 h=0,\qquad g=\chi''-q^2\chi=-\lambda\chi.                   \tag{10}
\]

All four conditions (4) hold, including after the shear, and the scalar
eigenvalue remains `lambda`.  Hence every nonzero exact scalar mode is paired
with a ghost mode with the same eigenvalue for arbitrary Hermitian `Z`.
The constant `q=0` ghost is a separate residual gauge-volume zero mode, not
part of this determinant statement.

## 4. The uncancelled coexact factor

For a coexact potential `phi`, take

\[
 \sigma=\phi',\qquad a=q\phi,
 \qquad L_q\phi=\lambda\phi.                                  \tag{11}
\]

Then

\[
 g=0,\qquad h=\phi''-q^2\phi=-\lambda\phi.                    \tag{12}
\]

Equations (4) reduce to the gauge-invariant boundary pencil

\[
 P_U\phi=0,
 \qquad P_W\phi'-\lambda C\phi=0.                             \tag{13}
\]

For one relative channel this is simply

\[
 \phi_U=0,\qquad \phi'_W-\lambda c\phi_W=0.                  \tag{14}
\]

This is a Wentzell/dynamic boundary condition.  It is physical: it is not in
the BRST image and is not cancelled by the ghost when `C` is nonzero.

Denote the Kirchhoff ghost realization by `L_gh(q)` and (13), with the same
far-end/cap conditions, by `L_coex,C(q)`.  With the same Gaussian and `B`
normalization assumed in the full-BFV audit, the nonzero scalar-plus-ghost
factor is therefore

\[
 \mathcal Z_{\rm sc+gh}^{\rm phys}(q)
 =\left[{\det}'L_{\rm gh}(q)
       \big/{\det}'L_{\rm coex,C}(q)\right]^{1/2},             \tag{15}
\]

or equivalently

\[
 \Gamma_{\rm sc+gh}^{(1)}(q)
 ={1\over2}\log{\det}'L_{\rm coex,C}(q)
 -{1\over2}\log{\det}'L_{\rm gh}(q)                         \tag{16}
\]

up to `q`-independent cap and zero-mode normalization.  At `C=0`, the
positive Kirchhoff and anti-Kirchhoff spectra on the two-edge tree coincide,
so (15) is one after the separate zero-mode treatment.

Here `L_coex,C` means the augmented Wentzell realization (bulk plus its
boundary state on `Ran C`), not an ordinary bulk Laplacian with a
spectral-parameter-independent Robin domain.  Equation (15) is a structural
factorization; a regulator-compatible numerical determinant is still part of
the full engine.

## 5. Strong parameter ellipticity and positivity

For spectral parameter `zeta` off the nonnegative real cut, the decaying
collar solution has

\[
 \kappa=(q^2-\zeta)^{1/2},\qquad \operatorname{Re}\kappa>0.
\]

The coexact boundary symbol on `W` is

\[
 b_C(\zeta,q)=\kappa I_W-\zeta C.                              \tag{17}
\]

The complementing condition is

\[
 \det b_C(\zeta,q)\ne0
 \quad\hbox{for}\quad \zeta\notin[0,\infty),
 \quad(q,\zeta)\ne(0,0).                                     \tag{18}
\]

Diagonalizing Hermitian `C`, an eigenvalue `c` can violate (18) only through
`kappa=zeta c`.  If `c>=0`, its decaying root lies only on the excluded
positive spectral ray.  If `c<0`, there is a decaying root at negative real
`zeta`, so parameter ellipticity and positivity fail.  Therefore

\[
 \boxed{\ C=P_WZP_W|_W\succeq0\ }                              \tag{19}
\]

is necessary and sufficient for this isolated Hermitian principal pencil in
the stated conormal convention.  Zero eigenvalues give the ordinary
anti-Kirchhoff sector; strict positivity is needed only on directions treated
as genuinely dynamical boundary degrees of freedom.  Reversing the conormal
or shear sign replaces (19) by `-C>=0`.

The same sign follows from the Wentzell Rayleigh identity: (13) puts the
positive boundary term `C` in the augmented norm.  It also agrees with the
positive trace-form condition in the strict canonical-shear audit.  Positivity
of the full `2x2` edge matrix `Z` is sufficient but is stronger than required
for this bare scalar block; only its relative compression occurs here.

## 6. Comparison with the full-BFV audit and stopping line

This calculation upgrades three entries of the prior full-BFV audit, but
only at Abelian/background-flat principal-symbol level:

1. its formal exact/ghost pairing is now explicit and `Z`-independent;
2. its previously unnamed coexact block is the pencil (13), with physical
   factor (15); and
3. its open scalar ellipticity condition is precisely (19), in this sign
   convention.

It does **not** determine the complete gauge contribution.  A full engine
still needs the non-Abelian background BRST operator, the transverse gauge
response, any nonzero tangential junction kinetic matrix, the far-cap mixed
domains, the exact `B` Schur/measure convention, and regulated zero modes.
In particular, tangential junction terms can enlarge the physical quotient
beyond `C`, so (6) must not be promoted to a generic reduction of the whole
Card-A normal ledger.

## 7. Provenance

- `GATE761A_FULL_BFV_CANONICAL_SHEAR_LIFT_AUDIT.md`  
  SHA-256 `A6CC8858390A671B5499CFC83ED600128B426509855C5FFBE5ACDE12593D23AA`
- `GATE761A_STRICT_GRAPH_BFV_CANONICAL_SHEAR_AUDIT.md`  
  SHA-256 `70D1D18B6572BABBE2DC57FAEAD7B2DB02B695AC6FD8DBF2E2CB9770D1DE3978`
- `GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md`  
  SHA-256 `67276AA712C5EB9C49AE5C35D3D72ED07C066A763AB9D749F0C9975B02AAA1F3`
- `GATE761A_SYNTHETIC_VALIDATION_CARD.json`  
  SHA-256 `B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65`
