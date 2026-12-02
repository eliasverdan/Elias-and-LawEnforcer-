# Y14 standalone spectral-algebra series

The current publication unit is a three-paper series.  Each paper defines
its own objects, names every imported hypothesis, supplies a proof for every
theorem/proposition/lemma/corollary, and gives an explicit dependency ledger
or theorem-to-input factorization.  None of the proofs requires the wider metric-bundle programme or its
certificate archive.

## Current papers

1. `y14_cartan_spin_finite_algebra.tex` / `.pdf` — conditional
   reconstruction from Lorentzian DeWitt reality: four-dimensionality and
   finite KO-six select the (6,4) branch and the Cartan splitting is shown to
   be a contractible gauge choice.  Compactness forces the factorwise
   even-Clifford envelope, while carrier nondegeneracy (no scalar-only
   summand) replaces the former minimality prescription and selects the
   40-dimensional Pati--Salam envelope.  Maximizing the first-order
   equalizer over every projective Majorana line selects exactly the Segre
   rank-one locus (dimension 24 versus 13 for rank two).  The paper also
   gives the explicit doubled-carrier representation, the standard finite
   KO-six module, the dressing-obstruction and Yukawa-selection theorems,
   the classification of the 32-dimensional KO-six modules admitting a quark
   Yukawa coupling (Prop 7.9, added 1 Nov 2026 from Test MC; the pre-edit
   source and PDF are in `before_2026-11-01/`),
   and the chain-relative lattice theorem for the primitive saturation
   cap_N/2.  The sole remaining activation input is the nonzero Majorana
   coefficient.  The referee-driven 2026-08-02 revision is documented in
   `CARTAN_PAPER_REFEREE_WORKPLAN.md`; scripts 403--408 are optional
   reproducibility checks and all proofs are in-paper.

2. `y14_orbifold_aps_compression.tex` / `.pdf` — the canonical orbifold APS
   coefficient problems, the lattice-explicit marked K3 calculation,
   adjoint coercivity, tame-resolution/Riesz convergence, cover
   pushforward, the global Hom line, exact kernel compression, and the
   fixed-vacuum Feshbach estimate.  The title deliberately says “finite
   spectral operator”: a full spectral-triple reconstruction requires the
   algebraic data of Paper I and is not smuggled into this analytic paper.
   The formal-result ledger is **23 results / 23 proofs**.

3. `y14_flavour_majorana_activation.tex` / `.pdf` — binary-tetrahedral deck
   characters and eta values, conditional regular-family selection, the
   separately hypothesized neutrino-Dirac texture, four independent
   non-forcing mechanisms, the exact KKT classification, the transferred
   zero-profile minimum, the scheme-declared one-loop calculation, the
   hard-cutoff threshold, and the scale weld conditional on a stable nonzero
   Majorana vacuum and a named reduced-potential ansatz.  The formal-result
   ledger is **18 results / 18 proofs**.

`STANDALONE_SERIES.md` records the acceptance test and logical interfaces.

## What is proved versus supplied

The papers distinguish three categories explicitly:

- paper proofs and cited standard theorems whose assumptions are checked;
- named mathematical or physical hypotheses, with their exact consumers;
- optional numerical/certificate checks, which are not used as proofs.

In particular, the series does **not** claim to derive a stable nonzero
Majorana vacuum from the natural fermionic one-loop determinant.  The
activation paper proves why that calculation leaves the zero profile stable
in its declared matching scheme, and it states the additional inputs under
which the scale relation becomes physical.

## Historical source pools

`y14_finite_geometry_extraction.*` and `y14_spectral_algebra.*` are retained
for provenance.  They are superseded as publication outputs: their broad
programme narrative and certificate-backed statements do not satisfy the
standalone acceptance test used for the three papers above.

## Build

With MiKTeX, run each source twice:

```text
pdflatex -interaction=nonstopmode -halt-on-error -disable-installer y14_cartan_spin_finite_algebra.tex
pdflatex -interaction=nonstopmode -halt-on-error -disable-installer y14_cartan_spin_finite_algebra.tex
pdflatex -interaction=nonstopmode -halt-on-error -disable-installer y14_orbifold_aps_compression.tex
pdflatex -interaction=nonstopmode -halt-on-error -disable-installer y14_orbifold_aps_compression.tex
pdflatex -interaction=nonstopmode -halt-on-error -disable-installer y14_flavour_majorana_activation.tex
pdflatex -interaction=nonstopmode -halt-on-error -disable-installer y14_flavour_majorana_activation.tex
```

After successful builds, create the publication archive with:

```text
python build_standalone_series.py
```

This writes `y14_standalone_spectral_algebra_series.zip` and prints its
SHA-256 digest.  The older `build_package.py` remains only for reproducing
the historical extraction-paper archive.
