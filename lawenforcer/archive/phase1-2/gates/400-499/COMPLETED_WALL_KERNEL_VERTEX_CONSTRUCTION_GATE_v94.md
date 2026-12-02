# Explicit normalized completed-wall kernel/vertex construction (v94)

**Script:** `scripts/460_completed_wall_kernel_vertex_construction.py`

**Consumes:** the canonical completed-wall/transmission operator and its
rank-one projectors, Gate C2 of the compression ledger, the Gate-453
counterterm census, and the Gate-458 identifiability obstruction.

## 1. Scope and distinction fixed before computation

There are two different meanings of an "explicit kernel representative" and
they must not be conflated.

1. **Compressed/coefficient representative.**  Once
   (K_{m ADE}=igoplus_{a\in\mathbb Z_3}\ker A_a\simeq\mathbb C^3) and its
   three orthogonal rank-one projectors are fixed, one may choose normalized
   unit vectors (e_a) in those lines.  This gives exact matrix units,
   charge sectors, scalar modes, and phase-covariant compressed overlaps.
2. **Spatial completed-wall representative.**  A physical
   (psi_a(w)\in\ker A_a) is an (L^2)-normalized section on the selected
   wall/orbifold geometry.  Computing it requires a serialized representative
   of (g_0), the harmonic connections (A_{a,0}), a Dirac discretization or
   analytic formula, the Calderon/APS trace maps, and normalized scalar
   profiles.  An abstract spectral projector does not supply its coordinate
   eigenfunction.

Script 460 is required to construct everything in the first tier and the full
internal (10\cdot16\cdot16) vertex exactly.  It may claim the second tier
only if the corresponding operator-data package is present and the residual,
boundary-trace, and normalization tests run.

## 2. Preregistered construction targets

### K — normalized family kernel normal form

- construct (psi_a^{\rm comp}=e_a\in\mathbb C^3),
  (P_a=e_ae_a^\dagger), and certify normalization, orthogonality,
  completeness, rank one, and the (mathbb Z_3) character action;
- construct normalized matrix-unit scalar modes and the four charged
  symmetric Majorana modes
  ((0,1),(0,2),(1,1),(2,2)), separately from the two invariant modes
  ((0,0),(1,2));
- construct the two real normalized quadratures of the one complex charged
  Higgs-doublet mixing slot.

### V — normalized internal (10\cdot16\cdot16) Clebsch map

- build ten Euclidean Clifford generators on (mathbb C^{32}) and the
  positive-chiral (16);
- build a charge-conjugation matrix (C) and the ten symmetric chiral
  bilinears (B_\mu=(C\Gamma_\mu)|_{S_+});
- normalize (widehat B_\mu=B_\mu/4), verify Frobenius orthonormality,
  Spin(10) covariance for all 45 generators, and verify that their span is a
  rank-ten orthogonal projector inside ({\rm Sym}^2(16));
- select explicit unit Higgs and two unit (Delta)-spinor representatives
  with a nonzero normalized vertex.

### P — phase-sensitive compressed overlaps

- evaluate complex Majorana and charged-doublet matrix elements, not their
  magnitudes alone;
- verify their transformation under independent family rephasings;
- construct and test the rephasing-invariant phase
  [
  \Phi_{\rm inv}=\arg\!\left({d_2b_1^2\over d_1b_2^2}\right).
  ]

### S — spatial Gate-C2 exit

A positive spatial exit requires all of:

1. a selected completed-wall metric and harmonic connections in a machine
   readable operator package;
2. normalized numerical or analytic sections (psi_a(w));
3. Dirac residuals and Calderon/APS boundary-trace residuals below the stated
   tolerance;
4. normalized scalar/(Delta)/Higgs spatial profiles;
5. evaluated complex overlap integrals on the wall/cap geometry.

If any item is absent, the script must print **SPATIAL C2 NOT EXECUTED**.  It
may still certify the compressed normal form and internal Clebsch tensor, but
it must not call (e_a) the physical wavefunction or use its finite matrix
element as a cap integral.

## 3. Preregistered exits

- **Exit 1 — full construction:** K, V, P, and S all close.
- **Exit 2 — exact algebraic construction / spatial obstruction:** K, V, and
  P close, but S is not executable because the selected operator/profile data
  are absent or fail residual tests.
- **Exit 3 — representation obstruction:** the normalized
  (10\cdot16\cdot16) tensor fails symmetry, covariance, or rank.
- **Exit 4 — kernel-normal-form obstruction:** the committed rank-one
  projector data are internally inconsistent.

The grade is reported separately for the algebraic construction and the
physical spatial construction.  A passing software certificate is not, by
itself, a positive Gate-C2 exit.

*(Everything above this line was written before script 460 was run.)*

---

## 4. Result (run of 2026-08-04)

**Exit 2 — exact algebraic construction / spatial obstruction.**  The
software certificate passes **37/37** checks, partitioned as K 13/13, V 12/12,
P 6/6, and S-audit 6/6.  This is not a positive spatial Gate-C2 grade:
the machine-readable spatial deliverables are **0/5 present**.

### 4.1 What was constructed

The completed rank-one carrier now has an explicit normalized compressed
normal form

\[
 \psi^{\rm comp}_0=(1,0,0)^T,\qquad
 \psi^{\rm comp}_1=(0,1,0)^T,\qquad
 \psi^{\rm comp}_2=(0,0,1)^T,
 \qquad P_a=\psi_a^{\rm comp}(\psi_a^{\rm comp})^\dagger .
\]

The script verifies orthogonality, completeness, rank one, and the exact
(mathbb Z_3) character action.  It constructs all normalized matrix-unit
scalar modes, the two invariant symmetric Majorana modes
((0,0),(1,2)), the four charged modes
((0,1),(0,2),(1,1),(2,2)), and the two orthonormal Hermitian quadratures of
the one complex Higgs-mixing slot.

For the internal vertex, ten explicit (32\times32) Euclidean gamma matrices
and a symmetric unitary charge-conjugation matrix give

\[
 \widehat B_\mu={1\over4}(C\Gamma_\mu)|_{S_+},
 \qquad
 \langle\widehat B_\mu,\widehat B_\nu\rangle_F=\delta_{\mu\nu}.
\]

All ten matrices are symmetric.  Their covariance residual over all 45
Spin(10) generators is numerically zero at machine precision; their span is a
rank-ten Hermitian idempotent projector in ({\rm Sym}^2(16)).  One explicit
unit-mode witness is

\[
 H=e_0\in\mathbf{10},\qquad
 \Delta_L=e_0,\quad\Delta_R=e_7\in\mathbf{16},\qquad
 H^\mu\Delta_L^T\widehat B_\mu\Delta_R={1\over4}\ne0.
\]

The construction also retains complex phases.  Under
(psi_a\mapsto e^{i\theta_a}\psi_a), the four charged Majorana overlaps obey
(Y_{ab}\mapsto e^{i(\theta_a+\theta_b)}Y_{ab}).  Their phase-charge matrix
has rank three, leaving exactly one invariant phase,

\[
 \Phi_{\rm inv}
 =\arg\!\left({d_2b_1^2\over d_1b_2^2}\right).
\]

The script verifies this directly under a nontrivial three-angle rephasing.
It likewise constructs the Hermitian charged-doublet operator with its complex
(m_{12}^2) phase intact.

### 4.2 What remains uncomputed

No files are present for the selected wall metric/mesh, harmonic connections,
spatial kernel representatives and Dirac residuals, Calderon/APS trace
projectors, or normalized scalar/(Delta)/Higgs spatial profiles and
quadrature.  Therefore the script does **not** compute
(psi_a(w)), cap traces, or the five physical complex overlap integrals.

The important advance is a clean factorization of the remaining problem:

\[
 \text{physical five-slot vertex}
 =\underbrace{\text{completed internal Clebsch/charge tensor}}_{\text{now explicit}}
 \times
 \underbrace{\text{spatial wall/cap overlap}}_{\text{operator package absent}}.
\]

Thus the representation-theory part of Gate C2 is closed, including its phase
quotient.  The spatial eigenproblem is now the only honest positive route.
