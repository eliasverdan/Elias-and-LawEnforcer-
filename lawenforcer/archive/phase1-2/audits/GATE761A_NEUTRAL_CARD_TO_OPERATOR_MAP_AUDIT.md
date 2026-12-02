# Gate 761A neutral Card-to-operator map audit

**Date:** 2026-09-01  
**Scope:** noncanonical, no-fit implementation audit; the frozen Card-A
fixture, schema, specification and charged engines are not modified  
**Question:** does the synthetic Card supply the full neutral input, and what
exact numerical operator should a first neutral engine build?

## Decision

The frozen fixture supplies **every continuous coefficient** needed for a
provisional calculation of the complete neutral **Pfaffian magnitude**.  No
new kinetic, bridge or Majorana number has to be chosen.

It does **not** yet supply a complete physical Nambu operator.  In particular,
the strings `synthetic-nambu-domain-v1`, `synthetic`, and the integer eta
branch `0` do not define the charge-conjugation map, the neutral Spin(5)
basis phases, the Real structure, the Pfaffian orientation, or a spectral-flow
algorithm.  The card also records
`normal_derivative_reduction_checked=false`.  Those are missing domain and
regulator definitions, not missing fit parameters.

There is also an important counting point.  The six entries
`(high.Nc[1:3],long.N[1:3])` are only the singlet subspace on which the
coupled kinetic and Majorana matrices live.  They are **not** the complete
electric-neutral sector.  The neutral component of `lambda_ell` connects
that subspace to the neutral lepton-doublet channel.  The complete boundary
source space has four family triplets, hence twelve complex source amplitudes
before two-component spin and Nambu doubling.

Consequently:

\[
 \boxed{\text{continuous ledger: complete}},\qquad
 \boxed{\text{provisional magnitude: implementable after one frozen map}},
\]

\[
 \boxed{\text{physical Pfaffian phase/full neutral engine: not yet defined}}.
\]

## 1. Proposed source basis

Extend the already implemented `Q=-1` closed-quadratic-form convention to the
neutral principal block.  At the junction use the ordered response sources

\[
 x_h=(\nu_{L,h}^{1:3},N^c_h{}^{1:3}),\qquad
 x_l=(L^0_{R,l}{}^{1:3},N_l^{1:3}),
\]

and `x=(x_h,x_l)`.  Here `L^0_R` is the neutral member of the long
`(2,1)` source slot and `N_l` is the neutral member of the long `(1,2)`
source slot.  Right-handed traces are put in the common numerical helicity
space by the same hat/charge-conjugation map used by the charged domain.

This gives four component slots times three families:

| full-source slot | parent field/frame | card data |
|---|---|---|
| `nu_L,h` | `Psi_L` | `M_Psi_L`, short-far `Psi_L`, junction high `ell` |
| `N_h^c` | charge conjugate of `Psi_R` | `M_Psi_R`, short-far `Psi_R`, neutral `K_hh`, `M_hh` |
| `L_R^0,l` | long `L_m.(2,1)` | `M_Lm`, long-far `L_m_2_1`, junction long `ell` |
| `N_l` | long `L_m.(1,2)` | `M_Lm`, long-far `L_m_1_2`, neutral `K_ll`, `M_ll` |

The long neutral pair uses the same `Spin(5)` two-component transfer and
far-end Wilson placement as the `Q=-1` engine.  This is consistent with the
two identical principal blocks of the Spin(5) spinor determinant at the
magnitude level.  Relative basis phases must nevertheless be fixed before a
Majorana phase calculation.

## 2. Exact coefficient map

Let

\[
 Z_6=\begin{pmatrix}Z_{hh}&Z_{hl}\\Z_{hl}^\dagger&Z_{ll}\end{pmatrix}
\]

be `boundary_fermion_kinetics.junction.neutral_6x6`, split after its first
three rows and columns.  Let

\[
 M_6=\begin{pmatrix}M_{hh}&M_{hl}\\M_{hl}^T&M_{ll}\end{pmatrix}
\]

be `junction_masses.neutral_6x6`; the card convention is
`lambda_N=M_hl^T`.  Boundary kinetic coordinates become
`R=L Z`, exactly as in the charged engine.

With high rows and long columns, the proposed number-conserving junction
blocks are

\[
 B_{hh}=pL\,\operatorname{diag}(Z^J_{h,\ell},Z_{hh}),\qquad
 B_{ll}=pL\,\operatorname{diag}(Z^J_{l,\ell},Z_{ll}),
\]

\[
 B_{hl}=\begin{pmatrix}
 \lambda_\ell&0\\0&pL Z_{hl}
 \end{pmatrix},\qquad B_{lh}=B_{hl}^\dagger.
\]

If `Omega_h` and `Omega_l(theta)` are the exact first-order edge responses,
the twelve-dimensional Dirac response is

\[
 K_D(p,\theta)=
 \begin{pmatrix}
 \Omega_h+B_{hh}&B_{hl}\\
 B_{hl}^\dagger&\Omega_l(\theta)+B_{ll}
 \end{pmatrix}.
\]

Let `E_s:C^6 -> C^12` inject the ordered singlets `(N_h^c,N_l)` into slots
two and four.  The anomalous pairing matrix is

\[
 \widehat M=E_sM_6E_s^T.
\]

Thus `M_hh`, `M_hl` and `M_ll` occur **once**, in `widehat M`.  In particular,
`M_hl`/`lambda_N` must not also be inserted as an ordinary bridge in `B_hl`;
doing so would double count the same Card coordinate.  Conversely,
`lambda_ell` belongs in `B_hl` and must not be omitted merely because the
six-singlet mass form is present.

After choosing a two-spinor convention with
`epsilon=[[0,1],[-1,0]]`, one explicit species-major Nambu lift is

\[
 {\cal A}_N=\begin{pmatrix}
 \widehat M\otimes\epsilon&-(K_D\otimes {\bf1}_2)^T\\
 K_D\otimes {\bf1}_2&\widehat M^\dagger\otimes\epsilon^*
 \end{pmatrix}.
\]

It is a `48 x 48` antisymmetric matrix: twelve family/component amplitudes,
two spin components and Nambu doubling.  A helicity-reduced implementation
is allowed only after proving its determinant and cap multiplicities agree
with this lift.

The fixed-source cap is derived from the Nambu lift of the same high and long
`(N,D)` transfer data.  It is not a new Card entry.  The unreduced Nambu
matching matrix must remain the primary expression at `D`-chart poles.

## 3. Fixture completeness check

The fixture supplies:

- `long_length=1`, `short_length=0.25`;
- all three bulk mass spectra for `Psi_L`, `Psi_R` and `L_m`;
- both high far contacts and both `L_m` far contacts;
- high and long `ell` junction contacts;
- the complete Hermitian `Z_6`, including nonzero `Z_hl`;
- nonzero `lambda_ell`;
- the complete complex-symmetric `M_6`, including nonzero high--high,
  high--long and long--long blocks; and
- regulator signs and a declared neutral eta-branch integer.

Direct checks on the frozen values give

```text
eig(Z_6) = 0.1532918, 0.16, 0.16, 0.16, 0.16, 0.1667082
||Z_hl||_F = 0.0067082039
||lambda_ell||_F = 0.1397533542
||M_hh||_F = 0.8774964387
||M_hl||_F = 0.0854400375
||M_ll||_F = 1.3928388277
||M_6-M_6^T||_F = 0
```

Therefore no zero block or missing continuous coefficient prevents a first
magnitude calculation.

## 4. Unresolved semantic data

The following choices are not encoded by the fixture and may not be guessed
inside an engine:

1. **All-left conjugation.**  `N_h^c` is the charge conjugate of the
   `Psi_R` source.  The expected induced family frame is
   `U_h=U_PsiR*`, and its edge response should be an explicitly declared
   transpose/conjugate of the `Psi_R` response.  The schema only writes
   `U_h`; it never binds it to `U_PsiR*`.
2. **Right-source hat map.**  The numerical identification of `L_R^0` with
   the two-spinor source used in `K_D`, including its momentum-reflection
   phase, is absent.
3. **Neutral Spin(5) phases.**  The existing charged map fixes one real
   `2 x 2` Wilson rotation.  The statement that the neutral block is an
   identical principal block is only up to fixed basis phases.  Those phases
   are invisible in an uncoupled determinant but are physical relative to a
   complex Majorana matrix.
4. **Real/Pfaffian data.**  `pfaffian_orientation_id="synthetic"`,
   `faithful_quotient_lift_id="synthetic"`, and
   `fermion_nambu_domain_id="synthetic-nambu-domain-v1"` have no referenced
   definitions.  Branch integer zero alone does not define the Pfaffian
   phase through spectral flow.
5. **Reduced boundary basis.**  The card itself says normal-derivative
   reduction has not been checked.  The frozen fixture therefore cannot
   become `engine-ready`, even if a provisional matrix test passes.

These are genuine operator-definition gaps.  They do not justify adding or
fitting another scalar coefficient.

## 5. No-fit tests to freeze before implementation

Use the frozen synthetic card without retuning and register a new protocol
before the first result is inspected.

1. **Map and antisymmetry:** recover every displayed block exactly to
   `1e-13`, and require
   `||A_N+A_N^T||_F/max(1,||A_N||_F) <= 1e-12`.
2. **Zero-pairing anchor:** with `M_6=0`, require the Pfaffian magnitude to
   equal the determinant of the full number-conserving neutral kernel, with
   the registered spin multiplicity, to relative error `<=1e-10`.
3. **Bare tower anchor:** with all junction contacts, bridges and Majorana
   entries zero, reproduce the same-projector high towers and both
   opposite-projector long principal blocks on the charged protocol's
   `5 x 5` `(q,theta)` grid to absolute log-ratio error `<=1e-10`.
4. **Chart-free cap identity:** compare the unreduced Nambu matching
   Pfaffian with `cap x boundary Pfaffian` on that grid, excluding only
   `cond(D)>1e12`; require at least twenty points and error `<=1e-10`.
5. **Pfaffian algebra:** require `Pf(A_N)^2=det(A_N)` to relative error
   `<=1e-10` and compare the positive magnitude with
   `det(A_N^dagger A_N)^(1/4)` to `<=1e-10`.
6. **Family covariance:** with a preregistered QR seed, use independent
   `U_PsiL`, `U_PsiR`, `U_Lm`, the induced
   `U_N=diag(U_PsiR*,U_Lm)`, conjugation for `Z_6` and congruence for `M_6`.
   Require ratio change `<=1e-10`.  Leaving the `Psi_R -> N^c` conjugation,
   `lambda_ell`, `Z_hl`, or `M_hl` transformation undone must change at
   least one registered point by `>=1e-8`.
7. **Wilson symmetries and UV:** retain the charged protocol grids and
   thresholds: evenness and `2 pi` periodicity `<=1e-10`,
   `|log R(12)|<=1e-7`, and
   `|log R(12)|<=0.1|log R(10)|` at `theta=1.17`.
8. **Completeness negative controls:** on preregistered points, separately
   erase `lambda_ell`, `Z_hl`, `M_hh`, `M_hl`, `M_ll`, and the imaginary
   part of `M_6`.  Each operation must change at least one full result by
   `>=1e-8`; this is an insertion test, not a physical comparison.
9. **Compact zero diagnostic:** on the charged protocol's `65 x 65` grid,
   require the unreduced Nambu matching matrix to have
   `sigma_min/sigma_max > 1e-10`.  As before, this is not an interval proof
   of full `T7`.
10. **Eta/phase test:** keep this explicitly blocked until the Real map and
    orientation are defined.  Once defined, continuous phase transport from
    `theta=0`, charge-conjugation reflection, and the `2 pi` closed spectral
    flow plus Chern--Simons phase must agree modulo `2 pi` to `1e-10`.

No test may integrate or minimize the Wilson potential, select a coefficient
from observed Higgs or neutrino data, or change the card after a failure.

## Status

\[
 \boxed{\text{NEUTRAL NUMERICAL COEFFICIENTS: COMPLETE;}}
\]

\[
 \boxed{\text{ALL-LEFT/REAL/ETA DOMAIN: MUST BE FROZEN BEFORE EXECUTION;}}
\]

\[
 \boxed{\text{FULL CARD-A ENGINE AND GATE-761 RE-ENTRY: NOT EARNED}.}
\]
