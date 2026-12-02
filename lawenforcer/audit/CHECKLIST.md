# Checklist

Live to-do list, in order. Tick an item (`- [ ]` → `- [x]`) when it is done and add the date.

## Before posting the papers

- [ ] S1: find an arXiv endorser for gr-qc; post S1 first.
- [ ] Mint the Zenodo DOI for the research record and fill the `Record` bibitem in every paper.
- [ ] Fill the S1 arXiv number and the BIG bibitem ("in preparation") in SHORT, S3, S7, S8 and CN.
- [ ] BIG: the planned additions to Parts I, II and IV–VI and the appendices; three referee reads by part;
      bibitems for S3, S4 and S5.
- [ ] SHORT, S3: re-read the 14 November audit edits.
- [ ] S2: the Louko–Whiting paragraph; read X. Liu's thesis.
- [ ] S2b: a standalone referee read; decide whether the numerics of §3.3–3.4 stay.
- [ ] S5: the novelty pass (MathSciNet, Terng 1978 in full, Gilkey, the gauge-natural-bundle literature).
- [ ] S7: choose the title; referee the 18 November audit additions and the unrefereed rows of Table 6.
- [ ] S8: choose the title; re-read the last round's corrections.
- [ ] S8b, CN: choose the titles.
- [ ] S9: run and referee Test MF4 (Section 7); a referee read of the note; check the bibliography against INSPIRE.

## This repository

- [ ] The papers' record paths are translated to this layout by the build (`papers/PATHS_CHANGED.csv`), and BIG's
      Sources appendix states the new convention. Carry the same changes into the working sources before posting,
      and re-read BIG's Sources appendix.
- [ ] Mint the Zenodo DOI from a tagged release of this repository.
- [ ] Studies after the papers' last edits that no paper cites yet are not included; add them when a paper cites
      them.
- [ ] Rebuild after every change to the working record: `python publish/build_public_repo.py` in the working
      repository.
