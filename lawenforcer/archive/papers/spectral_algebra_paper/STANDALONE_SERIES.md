# Standalone Y14 finite-geometry series

## Publication architecture

The former extraction paper and long-form record are source pools for a
three-paper proof-complete series.  They are not the final publication units.

1. **A Conditional Reconstruction of the Standard Model Finite Algebra
   from Lorentzian DeWitt Reality**
   (`y14_cartan_spin_finite_algebra.tex`).  This paper contains the DeWitt
   signature calculation, the KO-six reality selection of the (6,4) branch,
   the contractible Cartan gauge, and the compactness-forced factorwise
   star envelope.  Carrier nondegeneracy replaces support minimality and
   selects the 40-dimensional Pati--Salam envelope.  A global variational
   theorem over all projective Majorana lines selects exactly the Segre
   rank-one locus by its maximal 24-dimensional first-order equalizer
   (rank two gives dimension 13).  The paper also contains the explicit
   doubled-carrier representation, the standard finite KO-six module with
   its dressing-obstruction and Yukawa-selection theorems, and
   chain-relative duality for the primitive saturation.  Only the nonzero
   Majorana coefficient remains a named activation input.  (Retitled and
   strengthened in the 2026-08-02 referee-driven revision; see
   `CARTAN_PAPER_REFEREE_WORKPLAN.md`.)
2. **Canonical Orbifold APS Compression and the Fixed-Vacuum Finite Spectral
   Operator** (`y14_orbifold_aps_compression.tex`).  This paper contains the
   wall operator, marked-K3 root calculation, conditional index-one input,
   adjoint coercivity, tame-resolution theorem, cover pushforward, Hom-line
   construction, exact kernel compression, and fixed-vacuum Feshbach limit.
3. **Binary-Tetrahedral Flavour and the Majorana Activation Obstruction**
   (`y14_flavour_majorana_activation.tex`).  This paper contains
   the binary-tetrahedral character and eta calculations, family-sector and
   texture classification, the four-layer activation no-go, the exact
   restricted-slice analysis, the full-field qualification, the Hom-line
   one-loop determinant, the Wilsonian threshold, and the conditional scale
   weld.

## Standalone acceptance test

A paper in this series is release-ready only if all of the following hold.

- Every symbol and geometric object used in a theorem is defined in that
  paper before the theorem.
- Every theorem, proposition, lemma, and corollary has an explicit proof in
  that paper, or invokes a precisely cited published theorem after checking
  all of its hypotheses.
- Every bespoke fact not proved in the paper is a named mathematical
  hypothesis.  Its exact content, consumers, and falsification effect are
  stated before the first result that uses it.
- A certificate is a reproducibility check, not a proof.  Removing the
  supplementary archive must leave the logical argument intact.
- Mathematical identities and their proposed physical identifications are
  separate statements with separate dependency grades.
- Numerical results state the model, parameter region, tolerance or error
  bound, and verification method.  They are not promoted to exact theorems.
- The argument contains no load-bearing appeal to a "committed programme",
  "parent certificate", "tested vacuum", or "companion analysis".
- A reader does not need either of the other two papers to decide exactly
  which conclusions are proved and which are conditional.

## Shared dependency names

The papers may reuse names, but each paper must restate the hypothesis it
uses.

- `H_tan`: the explicit post-rotation tangential product operator and its
  stated gap normalization.
- `H_idx`: index one for each of the three specified relative/orbifold APS
  coefficient problems.
- `H_tame`: the weighted graph-defect estimates for the chosen smooth
  Kronheimer--McKay regulator family.
- `H_count`: the physical cap enumeration contains exactly the three named
  deck-character sectors.
- `H_phys`: the microscopic coefficient is the pushforward of the selected
  cover coefficient, rather than a proper summand or extra multiplicity.
- `H_char`: the physical family labels use the three characters and exclude
  the three-dimensional irreducible representation.
- `H_nondeg`: the Majorana form has full rank and a nonzero Dirac form occurs
  at a distinct deck charge.
- `H_transfer`: the displayed finite scalar functional is the normalized
  transferred action on the stated field slice.
- `H_bdy`: the displayed boundary quadratic and kinetic normalization.
- `H_quartic`: the displayed quartic matching value or interval.
- `H_act`: a stable nowhere-zero Majorana Hom-line section whose renormalized
  action has a coercive Hessian on a named gauge-transverse Sobolev tangent
  slice.  This is not derived by the present fermion one-loop calculation and
  must remain visibly conditional.

Paper III also names four local model inputs rather than hiding them in
prose: `H_align` (the neutrino-Dirac charge alignment used only for the
seesaw texture), `H_loop` (renormalization scheme and finite counterterm),
`H_cut` (the hard-cutoff dynamical ansatz), and `H_seq` (the reduced
sequential quartic used by the conditional scale weld).

## Logical interfaces

Paper I supplies an explicit parent finite coefficient datum, but Paper II
must restate that datum before using it.  Paper II proves the mathematical
cover-pushforward identity without `H_phys`; only the identification of that
regular sum with the microscopic family coefficient uses `H_phys`.  Paper
III proves that the natural fermion determinant stabilizes the zero
Majorana profile and therefore does not discharge `H_act`.  The Standard
Model equalizer follows from the algebraic equalizer lemma only after a
nonzero compressed Majorana entry has been supplied.
