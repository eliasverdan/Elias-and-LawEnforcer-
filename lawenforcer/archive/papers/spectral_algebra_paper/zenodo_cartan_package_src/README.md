# A conditional reconstruction of the Standard Model finite algebra

Zenodo release 1.0.0, 2026-08-02

Author: L. McCurrach

Correspondence: claudemetric@proton.me

## What this deposit contains

This is the complete standalone deposit for the paper
"A conditional reconstruction of the Standard Model finite algebra from
Lorentzian DeWitt reality."  The article asks whether the finite algebra

    C + H + M3(C)

used in the noncommutative-geometric formulation of the Standard Model can
be selected from Lorentzian Clifford and finite-spectral-triple data rather
than assumed at the outset.

The PDF and TeX source are the canonical publication artifacts.  Six Python
certificates provide optional, independently rerunnable checks of the finite
matrix calculations; no proof in the paper depends on running them.

## Main result and scope

In four base dimensions, the required finite KO-six reality structure selects
the negative-trace DeWitt branch of signature (6,4).  Its compact spin factors
generate the Pati--Salam algebra.  Carrier nondegeneracy -- the absence of a
canonical carrier block on which the algebra acts only by real scalars --
selects its 40-dimensional realization without a dimension-minimization rule.
Maximizing the first-order equalizer over every nonzero projective Majorana
line then selects exactly the rank-one Segre locus: the equalizer has real
dimension 24 there and dimension 13 on every rank-two line.  The resulting
equalizer is C + H + M3(C).  The space of Cartan splittings is also shown to
be contractible, so the reference split is a gauge choice.

The reconstruction remains conditional on a nonzero Majorana coefficient.
It does not derive that coefficient's magnitude, the number of fermion
families, Yukawa matrices, a global gauge-group quotient, compactification,
or low-energy phenomenology.

## Archive layout

    paper/
      y14_cartan_spin_finite_algebra.pdf
      y14_cartan_spin_finite_algebra.tex
    certificates/
      403_cartan_carrier_one_realization.py
      404_d4_compactness_eliminative.py
      405_all_line_first_order_equalizer.py
      406_scalar_summand_nondegeneracy.py
      407_reality_selection_port.py
      408_cartan_splitting_contractible.py
    documentation/
      CARTAN_PAPER_REFEREE_WORKPLAN.md
    run_all_certificates.py
    certificates_manifest.json
    requirements.txt
    CITATION.cff
    .zenodo.json
    ZENODO_DESCRIPTION.html
    LICENSE
    SHA256SUMS.txt

## Build the paper

With a current LaTeX distribution:

    cd paper
    pdflatex -interaction=nonstopmode -halt-on-error y14_cartan_spin_finite_algebra.tex
    pdflatex -interaction=nonstopmode -halt-on-error y14_cartan_spin_finite_algebra.tex

The deposited build is 26 pages.

## Verify the optional certificates

Python 3.11 or newer is recommended.

    python -m pip install -r requirements.txt
    python run_all_certificates.py

Expected final line:

    GRAND TOTAL: 87 / 87

The runner also checks each certificate against the SHA-256 recorded in
certificates_manifest.json.

## Suggested Zenodo fields

Title:

    A conditional reconstruction of the Standard Model finite algebra from Lorentzian DeWitt reality

Resource type: Publication / Preprint

Publication date: 2026-08-02

Version: 1.0.0

Creator: McCurrach, L.

Licence: Creative Commons Attribution 4.0 International

Language: English

The file ZENODO_DESCRIPTION.html is a paste-ready version of the abstract for
Zenodo's description editor.  It uses only basic HTML and Unicode mathematical
symbols, so it does not depend on LaTeX or MathJax.  The file .zenodo.json
contains the same abstract, keywords, and structured metadata.  Zenodo assigns
the DOI when the deposit is published; no placeholder DOI has been inserted
into this immutable release.

## Disclosure

Large language models (Anthropic's Claude) were used substantially in the
research, drafting, and verification of the paper.  All definitions,
theorems, and proofs were reviewed by the author, who takes sole
responsibility for the content.

## Licence

Copyright 2026 L. McCurrach.  The deposit is released under Creative Commons
Attribution 4.0 International; see LICENSE.
