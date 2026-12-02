# SC235 — Nonlinear closure of the trace-compatible Weyl subsector

Date: 2026-07-14  
Status: abstract algebra closed; physical nonlinear truncation fails generically  
Verification: `scripts/235_nonlinear_weyl_subsector_closure.py`

## Question

SC234 left one unchanged-geometry possibility: perhaps the nonlinear five-term
field equations preserve the channel-diagonal and normalized-Weyl operators
affiliated with the SC228 crossed product.  SC235 tests this as a genuine
consistent truncation, including the gauge and matter sources of the assembled
Lorentzian action.

The answer has two parts:

1. the **abstract crossed-product algebra is nonlinearly closed**;
2. the **actual local five-term field theory does not preserve it for generic
   matter configurations**.

The difference between those statements is the spectral support of the
operators.

## 1. Finite character closure

Let `H=(Z/2)^2={0,eta12,eta13,eta14}` and grade the relevant representations by
their `M`-characters.  SC228 gave

\[
\mathfrak{so}(4)|_M=2\eta_{12}\oplus2\eta_{13}\oplus2\eta_{14},
\]

with no trivial component, and

\[
\mathfrak p|_M=3\cdot1\oplus2\eta_{12}
\oplus2\eta_{13}\oplus2\eta_{14}.
\]

Direct matrix calculation gives the exact grading rules

\[
[\mathfrak g_\eta,\mathfrak g_\zeta]
\subset\mathfrak g_{\eta\zeta},
\qquad
[\mathfrak g_\eta,\mathfrak p_\zeta]
\subset\mathfrak p_{\eta\zeta}.
\]

The individual nontrivial `so(4)` grades are abelian, while any two different
grades bracket to the third.  Therefore the curvature nonlinearity
`F=dA+A wedge A`, the covariant derivative `D epsilon`, and every polynomial
Dirac-square term preserve the finite `H` grading.

Likewise, normalized Weyl intertwiners obey the cocycle law

\[
J_\eta J_\zeta=c(\eta,\zeta)J_{\eta\zeta},
\]

so the group-measure-space von Neumann algebra is closed under products,
commutators, adjoints, base derivatives, and functional calculus.  There is no
abstract algebraic failure.

## 2. Spectral-support mismatch

SC234 determined that the geometrically supplied fields are fibre-constant
local operators.  A local component of nontrivial character `eta` has kernel

\[
K^{\rm loc}_\eta(\lambda,\lambda')
=B_\eta\delta(\lambda'-\lambda),
\]

whereas a trace-compatible normalized Weyl transition has kernel

\[
K^{\rm W}_\eta(\lambda,\lambda')
=j_\eta(\lambda)\delta(\lambda'-w_\eta\lambda).
\]

Away from the Weyl fixed hyperplanes these supports are disjoint.  Hence, on
the regular Plancherel set,

\[
\mathcal L_{\rm local,\eta}\cap
\mathcal N_{{\rm grp},\eta}=\{0\},
\qquad \eta\ne1.
\]

Multiplying local operators never repairs this: it produces another kernel on
`lambda'=lambda`.  Multiplying normalized Weyl operators produces the correct
composed Weyl graph.  Thus the local and Weyl nonlinear closures are distinct
operator algebras even though they carry the same finite `H` labels.

This is the point the finite `K4` graph alone cannot see.

## 3. Gauge equation: immediate leakage

The assembled action contains all 21 Pati–Salam gauge fields and gives

\[
D_\nu F^{a,\nu\mu}=J^{a,\mu},
\]

with fermion, coset, and Shiab currents.  Generic fermion bilinears have a
nonzero projection onto every nontrivial character grade.  In the explicit
`so(4)` model a current is represented by

\[
J_{ij}=x_i y_j-x_j y_i.
\]

For generic `x,y`, all six components — two in each nontrivial grade — are
nonzero.  But the local trace-compatible intersection has no nonzero `so(4)`
component at all, because `so(4)|M` contains no trivial character.

Set the forbidden local gauge components to zero at an initial slice.  Then
`F_eta=0`, while their equations give

\[
\bigl(D_\nu F^{\nu\mu}-J^\mu\bigr)_\eta
=-J^\mu_\eta\ne0
\]

generically.  The vector field defined by the Euler–Lagrange equations is not
tangent to the proposed subsector.  The forbidden local gauge components are
immediately regenerated, and with them terms (a) and (c).

## 4. Coset/Yukawa equation: independent leakage

The coset kinetic term and the interactions

\[
y_1\bar\psi[\varepsilon,\psi]
+y_2\bar\chi\varepsilon\psi\chi
\]

give a schematic equation

\[
D_\mu(\varepsilon^{-1}D^\mu\varepsilon)
=J_\varepsilon(\psi,\chi).
\]

A generic symmetric traceless bilinear

\[
S_{ij}=x_i y_j+y_i x_j-\frac12(x\cdot y)\delta_{ij}
\]

has nonzero projections onto all three nontrivial `p` grades.  Thus restricting
`epsilon` to the three diagonal/maximal-flat axes is also not dynamically
closed with generic matter.  Moreover, once a gauge component `A_eta` is
sourced,

\[
[A_\eta,\varepsilon_1]\in\mathfrak p_\eta
\]

for a generic diagonal `epsilon_1`; term (d) is regenerated even without the
direct Yukawa source.

## 5. Consistent-truncation verdict

The trace-compatible Weyl/diagonal subsector is **not preserved** by the
nonlinear five-term Euler–Lagrange equations with the physical matter sector.
The obstruction occurs already at first time derivative through the source
terms, before questions of APS domains or heat calculus arise.

There is an exceptional truncation:

- `A=0` in the `so(4)` channel;
- `epsilon` restricted to the diagonal maximal flat;
- all nontrivial gauge and coset currents set identically to zero.

This includes the source-free vacuum.  It is not the desired interacting
theory: generic `16` and adjoint matter violates the current constraints, and
the truncation removes the non-Abelian gauge dynamics responsible for the
Standard Model sector.

Artificially replacing every local source by a normalized Knapp–Stein operator
would restore crossed-product closure, but it changes the local action and is
new nonlocal dynamical input rather than a consequence of v94.

## Programme consequence

SC235 closes the final unchanged-geometry trace-compatible truncation route.
At this stage the programme had two honest choices for the full nonlinear theory:

1. introduce a compact quotient/discrete fibre spectrum; or
2. construct a new covariant weight/averaging framework capable of handling
   the local channel-mixing delta kernels, and then determine whether a cyclic
   relative functional survives.

The latter is the only route that retains the unquotiented fibre, but it cannot
be an ordinary semifinite trace extending SC226: SC228–SC234 already exclude
that possibility.  SC236 subsequently constructs the canonical nontracial
weight and proves that it fails bounded imaginary-time analyticity and ordinary
local gauge/BRST covariance.  The unquotiented branch therefore survives only
after replacing the existing dynamics by a new twisted modular gauge theory.
