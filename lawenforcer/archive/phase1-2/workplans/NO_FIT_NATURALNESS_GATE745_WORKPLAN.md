# Gate 745 no-fit naturalness workplan (v94)

**Commissioned:** 2026-08-28 after Gates 742--744.

Gate 745 is a kill gate for the frozen minimal-plus-mediator branch. It may
not fit an observable, alter the field content, choose a threshold ordering
for convenience, impose equality between independent neutral coefficients,
or add a symmetry after seeing the result.

## Frozen input

The parent gauge theory and fields are exactly those of Gate 742:

\[
G_{\rm PS}=
\bigl(SU(4)_C\times SU(2)_L\times SU(2)_R\bigr)/\mathbb Z_2,
\]

\[
\Phi=(1,2,2),\qquad
\Delta_0=(4,1,2),\qquad
X_R=(10,1,3),
\]

with all-left-Weyl \(L=(4,2,1)\), \(R^c=(\bar4,1,2)\), the exact
deck-\(\mathbb Z_3\) charges of Gates 736 and 742, and the two vertices

\[
\frac12y^X_{ij}R^c_iR^c_jX_R+
\mu_X X_R^\dagger(\Delta_0\Delta_0)_{(10,3)}+\mathrm{h.c.}
\]

No \(H_{15}\), supersymmetric partner, pNGB sector, new sequestering field or
extra baryon symmetry is active in this gate.

## Mandatory tests

1. Exhibit the independent \(\Phi\)--\(\Delta_0\) portal directions and test
   whether shared \(SU(2)_R\) gauge interactions generate a light-Higgs mass
   or portal when its tree coefficient is set to zero.
2. Give a scheme-honest heavy-threshold power-counting bound using only the
   frozen scale/coupling range; no cancellation is permitted.
3. Separate the open heavy-vacuum neighborhood around the Gate-743 witness
   from the width of the one-light-Higgs slice.
4. Test accidental fermion/baryon number in the renormalizable action and
   exhibit the lowest-dimension gauge-and-deck-allowed operator that defeats
   exact proton protection, if one exists.
5. Count, without fitting, the raw independent neutral Majorana/Dirac
   boundary coefficients and state the calibration/holdout rule required for
   any later prediction.

A complete all-field scalar Hilbert basis is desirable but is not required
to register a naturalness obstruction: one unavoidable radiative
communication channel is sufficient to fail technical naturalness. The gate
must state explicitly whether it has produced a full basis or only a
decisive lower-bound obstruction.

## Pre-registered exits

- **EXIT P -- protected:** an exact symmetry or geometric identity makes the
  light-Higgs surface RG invariant and suppresses every heavy threshold,
  the desired vacuum occupies an open coefficient region of natural size,
  and proton safety follows from an exact selection rule.
- **EXIT T -- tuned matched EFT:** the field card and vacuum remain usable,
  but an allowed radiative threshold or coefficient direction requires a
  parametrically thin light-Higgs slice, or proton safety requires an
  independent Wilson-coefficient assumption.
- **EXIT R -- reject:** an unavoidable operator or instability excludes the
  branch independently of unknown coefficients.
- **EXIT O -- incomplete:** the available representation/operator data do
  not decide any of the previous exits.
- **EXIT X -- integrity failure:** a dependency, charge, group-theory,
  arithmetic or payload check fails.

## No-fit rule

Every numerical quantity used here must already be frozen by a dependency or
serve only as a conservative sensitivity estimate. No coefficient is chosen
to reproduce \(m_h\), neutrino data or a proton lifetime. Later matching is
predictive only if its field content, operator basis, scheme, parameter
count, calibration observables and held-out observables are frozen first.

## Outcome

Gate 745 returns **EXIT T** for the reusable carrier module with 29/29
computed/static and 16/16 sourced/written checks
(`sc745-29f6dc547b1ae4e4fc88`).  The full exact-deck no-lifting descendant
returns the pre-registered **EXIT R** subverdict.

- The nonderivative scalar-potential census closes at 34 real coefficients in
  the canonical field basis.
- Shared \(SU(2)_R\) exchange makes the light-Higgs alignment non-invariant;
  for \(a_H=\lambda_s-\lambda_t/4\), its loop and threshold sensitivity is
  \(10^{12}\)--\(10^{13}\) times the allowed Higgs mass parameter.
- The heavy rank-one vacuum remains viable, but the light slice is
  ultra-thin and the exact witness is not interior to the full BFB cone.
- Renormalisable baryon parity is partial; exact proton safety requires UV
  Wilson information.
- The exact-deck leading seesaw has an unavoidable pair degeneracy, so its
  missing lifting cannot be produced by fitting the five allowed entries.

The frozen scalar/Majorana carrier module is retained only as a tuned matched
EFT reference.  It is rejected as a minimal natural ultraviolet Higgs
completion, and the complete no-lifting descendant is rejected independently.
