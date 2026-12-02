# Gate 761A minimal renormalized gauge-graph basis audit

**Date:** 2026-09-01  
**Scope:** the two-edge shared gauge sector and the status of the Card-A
normal \(F_{\mu5}\) ledger  
**Canonical effect:** none

## Decision

There is a principled strict-graph basis, but it is **not** obtained by
interpreting a Hermitian \(2\times2\) matrix \(Z_\perp\) as a canonical point
interaction.

For one shared irreducible gauge sector:

1. self-adjointness plus the existence of the constant diagonal zero mode
   leaves one real relative-channel point parameter, of delta-prime type;
2. the Gate-758 requirement that the junction carry one actual diagonal
   gauge connection fixes that parameter to the Kirchhoff value zero;
3. independently, for a non-Abelian factor, the nonlinear BRST ghost domain
   is not closed for a nonzero delta-prime parameter; and
4. the remaining local quadratic junction response is the common-trace
   tangential kinetic operator already represented by \(z_3,z_2,z_1\), with
   its gauge-fixing and ghost partners derived rather than fitted.

Thus

\[
 \boxed{Z_\perp\longmapsto\hbox{delta-prime graph datum}
        \quad\hbox{is not canonical},}
\]

and, in the strict shared non-Abelian graph sector,

\[
 \boxed{q_-=0,\qquad
        \pi_+ + z_\parallel D^\nu F_{\nu\mu,J}=0}
\]

is the minimal BRST-compatible basis.  It contains no independent normal-jet
matrix.

This licenses a **conditional change of Card**, not an equivalence theorem
for the present thirty-number ledger.  One may adopt a declared
order-by-order renormalization scheme in which orthogonal-derivative point
operators are eliminated and their induced local terms retained.  A finite
or nonperturbative use of a nonzero normal coefficient still needs a UV
regulator or an enlarged boundary phase space.  The physical \(A_5\)/Wilson-
Higgs sectors must be matched separately and cannot be discarded by the
shared-vector argument.

## 1. Complete two-edge self-adjoint classification

For one four-dimensional polarization and one shared Lie-algebra generator,
write the two boundary traces and outward conormal fluxes as

\[
 q=(q_w,q_H)^T,\qquad \pi=(\pi_w,\pi_H)^T .
\]

The bulk Green form is

\[
 \Omega((q,\pi),(\widetilde q,\widetilde\pi))
 =q^\dagger\widetilde\pi-\pi^\dagger\widetilde q .
\]

Every local self-adjoint point domain is a maximal isotropic plane, hence can
be written

\[
 Aq+B\pi=0,\qquad
 \operatorname{rank}(A,B)=2,\qquad AB^\dagger=BA^\dagger,
\]

or, after choosing a reference length \(\ell_*\),

\[
 (U-I)q+i\ell_*(U+I)\pi=0,\qquad U\in U(2).
\]

This is the standard metric-graph classification; see Kostrykin and
Schrader, [*Kirchhoff's Rule for Quantum Wires*](https://arxiv.org/abs/math-ph/9806013).

Introduce diagonal and relative variables

\[
 q_\pm={q_w\pm q_H\over\sqrt2},\qquad
 \pi_\pm={\pi_w\pm\pi_H\over\sqrt2}.
\]

Requiring the constant diagonal mode means that the vector
\((q_+,q_-,\pi_+,\pi_-)=(1,0,0,0)\) belongs to the boundary plane.
Symplectic orthogonality to that vector then forces \(\pi_+=0\) for every
element of the plane.  After quotienting by the free \(q_+\) direction, only
one one-dimensional Lagrangian line remains:

\[
 \pi_+=0,\qquad
 \sin\alpha\,q_-+\ell_*\cos\alpha\,\pi_-=0 .
\]

Away from the separated-Neumann endpoint this is

\[
 q_-=\beta\pi_-,\qquad \beta\in\mathbb R .
\]

It is the delta-prime family.  The limit \(\beta=0\) is ordinary continuity
plus Kirchhoff flux conservation.  The endpoint \(\pi_-=0\) admits a second
constant zero mode and therefore fails the requirement that the diagonal
connection be the unique massless copy.

This classification is already enough to reject the proposed parameter
identification.  A real-symmetric \(2\times2\) \(Z_\perp\) has three real
coordinates (a Hermitian one has four), whereas a self-adjoint point domain
that preserves the diagonal zero mode has only the single \(\beta\).  If
strict connection continuity is retained, it has none.

## 2. BRST selects the Kirchhoff member

Gate 758 requires more than the existence of one diagonal eigenfunction.  It
identifies the two restrictions as one connection at \(J\):

\[
 q_w=q_H=q_J .
\]

That is exactly \(q_-=0\), hence \(\beta=0\).  A nonzero delta-prime relation
allows the two connection traces to differ for every excited mode and changes
the boundary gauge group or introduces a relative adjoint boundary mode.

There is also a direct nonlinear BRST obstruction.  Suppose the ghost domain
were assigned the same delta-prime conditions

\[
 \pi_+(c)=0,\qquad q_-(c)=\beta\pi_-(c).
\]

For two ghosts \(c,d\), take \(\pi_-(c)=t\) and \(\pi_-(d)=s\).  With equal
trace conventions, the outward-flux sum of their Lie bracket contains

\[
 \pi_+([c,d])=\sqrt2\,\beta[t,s].
\]

It is generically nonzero for \(SU(3)\) or \(SU(2)\).  The ghost domain is
therefore not closed under the bracket entering \(s c=-\tfrac12[c,c]\)
unless \(\beta=0\).  At \(\beta=0\), continuity and Kirchhoff flux are closed
under the bracket.  Abelian linear BRST alone does not eliminate \(\beta\),
but exact diagonal connection continuity still does; retaining an Abelian
\(\beta\) would be an extra domain choice, not a consequence of
\(Z_\perp\).

The BRST-compatible tangential junction kinetic changes only the common-flux
equation,

\[
 q_-=0,\qquad
 \pi_+^\mu+z_\parallel D_\nu F_J^{\nu\mu}=J_J^\mu ,
\]

with the longitudinal, \(A_5\), ghost, antighost and auxiliary domains fixed
by one gauge-fixing fermion.  At zero four-momentum it reduces to Kirchhoff,
so the diagonal mode remains massless.  This is precisely the structure
already written in Gate 758 and serialized by the three physical junction
coefficients \(z_3,z_2,z_1\).

## 3. Why \(Z_\perp\) does not canonically produce \(\beta\)

Even if strict continuity were relaxed, only a projected relative
combination could enter the delta-prime family.  Schematically it would have
to depend on

\[
 P_-\,G^{-1}Z_\perp G^{-1}P_-,
\]

where \(G\) fixes the conversion from normal field strength to conormal
momentum.  Turning that projection into \(\beta\) still requires all of:

- a reference length and normalization convention;
- a boundary polarization or an auxiliary canonical pair;
- a prescription for zero or singular eigenvalues;
- a choice of whether the relative trace is a new connection, a Stückelberg
  field, or a regulator jet; and
- compatible nonlinear gauge and ghost maps.

The diagonal and mixed projections of a full \(Z_\perp\) do not survive as
independent data in the zero-mode-preserving Lagrangian plane.  Conversely,
choosing an arbitrary Cayley transform from a Hermitian matrix to \(U(2)\)
supplies the missing length and polarization by hand.  It does not derive
them from the coefficient matrix.

This agrees with the direct collar audit: the positive normalized collar has
identity transfer in the shrinking limit, while every nontrivial alternative
needs additional scaling, transport or boundary phase-space data.

## 4. Renormalized redundancy versus a UV regulator

The point functional

\[
 (\partial_5 A_\mu|_J)^\dagger Z_\perp
 (\partial_5 A^\mu|_J)
\]

is not a closed form on the ordinary \(H^1\) graph domain because the normal
derivative has no continuous boundary trace there.  Calling it an
equation-of-motion operator does not by itself repair the problem.

There are two legitimate readings.

### 4.1 Truncated renormalized graph EFT

At a fixed order in \(1/\Lambda\), one may use local field redefinitions,
integration by parts and lower-order equations of motion to eliminate chosen
orthogonal-derivative operators.  The redefinition generates correlated
tangential, bulk and contact counterterms.  If those terms are kept and the
BRST/BV transformation is carried through, this defines a valid
renormalization basis.  In that basis the strict shared-vector sector has no
normal-jet coordinate.

This is an order-by-order scheme statement.  It requires a declared power
counting and an explicit cohomological reduction at each retained order.  It
does not prove that the thirty Card-A numbers are physical predictions, nor
that setting them to zero is exact over the current open parameter region.

### 4.2 Finite or nonperturbative normal contact

Singular field redefinitions generate products of distributions at second
and higher orders and a correlated counterterm tower.  Orthogonal brane
kinetic terms are known to exhibit precisely such \(\delta(0)\) singularities
and to require classical renormalization; see del Aguila, Perez-Victoria and
Santiago, [*Bulk fields with general brane kinetic terms*](https://arxiv.org/abs/hep-th/0302023).
Their discrete analysis also finds generally nonanalytic continuum spectra
as functions of the brane coefficients
([*Discrete regularisation of localised kinetic terms*](https://arxiv.org/abs/hep-ph/0410082)).

Therefore any claim that a finite nonzero \(Z_\perp\) changes the exact KK
spectrum, pole residues or Wilson potential needs a specified smooth collar,
lattice, link/parallel transport, or auxiliary boundary phase space.  Its
profile, scaling and counterterms are UV matching data.

## 5. Consequence for the thirty-coordinate Card-A ledger

The result separates three cases.

| sector | strict renormalized graph treatment |
|---|---|
| shared \(SU(3)\) and \(SU(2)\) vectors | impose connection continuity and weighted Kirchhoff/Wentzell response; no independent normal \(2\times2\) block |
| shared hypercharge direction | the same after deriving the canonically normalized hypercharge trace; an Abelian delta-prime parameter is an optional new domain datum, not forced |
| broken-vector / physical \(A_5\) directions, including the Wilson-Higgs | the shared-vector proof does not delete them; either prove an order-by-order BRST cohomology reduction and retain every induced Wilson/scalar kinetic term, or give a UV regulator |

Degree-one endpoints obey the same logic: their declared Dirichlet/Neumann
projectors already fix the ordinary self-adjoint point domain.  A quadratic
normal jet is not an additional point-form coefficient without enlarged
boundary data.

Accordingly, the whole thirty-coordinate block cannot be silently replaced
by zeros while claiming the same maximal Card.  The honest successor is a
new **minimal renormalized graph card** with:

1. the Gate-758 projector and connection-continuity data;
2. the bulk gauge coefficients;
3. the common-trace tangential junction coefficients \(z_3,z_2,z_1\);
4. no independent normal-jet matrices in strict shared-vector sectors;
5. a separately classified BRST-cohomology ledger for physical Wilson/
   \(A_5\) operators at a stated EFT order; and
6. an explicit declaration that finite normal-contact effects are UV-matched,
   not scanned as regulator-free graph parameters.

## 6. Final verdict

**Decisive answer:** a Hermitian \(2\times2\) \(Z_\perp\) does not
canonically induce a delta-prime relation.  Self-adjointness and one diagonal
zero mode retain only one projected relative parameter; exact diagonal
connection continuity and non-Abelian BRST set even that parameter to zero.

Normal-derivative brane terms may be removed as redundant data only
order-by-order in a declared renormalized EFT basis, with their induced
operators retained.  They cannot be used as finite exact coefficients
without a UV regulator/completion.  Hence a minimal graph card is principled
and lower-dimensional, but it is a new registered scheme and still needs a
separate Wilson-Higgs/\(A_5\) cohomology audit before the full gauge/ghost
engine can be called evaluator-ready.
