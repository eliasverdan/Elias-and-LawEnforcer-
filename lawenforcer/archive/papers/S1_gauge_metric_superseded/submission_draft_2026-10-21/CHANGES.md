# Gauge-metric paper: submission draft, reviewed and applied (21 Oct 2026)

*The request: "draft the MUST fixes and key SHOULDs for my review (author line, arXiv abstract, Austermann notice,
choice counting, ancillary packaging), in a copy, without changing the committed paper yet."*

*Updated the same evening, after the independent referee read (`working/REFEREE_2026-10-21.txt`). The request was:
"apply the referee's MUST and SHOULD fixes and the cheap COULDs (C3, C4, C5, C10, C11, C12) to the draft copy, use the
referee's 1,902-character abstract, correct CHANGES.md, delete anc/__pycache__, rebuild and recount." §9 gives the
disposition of every referee finding.*

*Applied the same night. The request was: "Accept the bracketed defaults for D1-D7 in CHANGES.md §2. Then apply the
draft to gauge_metric_paper/ (paper, PDF and ancillary files), remove the AUTHOR TO DECIDE comments and commit locally.
No push." §10 describes the application.*

- **The draft is now the paper.** `gauge_metric_paper/gauge_metric.tex` and the files in `gauge_metric_paper/ancillary/`
  are identical to this folder's `gauge_metric.tex` and `anc/`. The fourth version is in
  `gauge_metric_paper/before_2026-10-21/`. The change was committed locally, not pushed (§10).
- **Where the items come from:** the readiness pass, `spectral_route_2026-09/notes/paper_readiness_2026-10-21/`
  (READINESS.md §2; `working/gauge_metric_readiness.txt` §5), and then the referee read.
- **Two sets of COULD numbers.** "Readiness C1–C8" and "referee C1–C13" are different lists, and are always named so
  below.
- **Line numbers** in §§1–10 are those of `gauge_metric.tex` as applied and committed on 21 Oct (1,617 lines); §11's
  are those of the 25 Oct version (1,623 lines), which adds two citations. This folder's `gauge_metric.tex` is the
  same file as the paper's.

## 1. Files

| file | content |
|---|---|
| `gauge_metric.tex` | the final text, identical to `gauge_metric_paper/gauge_metric.tex` |
| `gauge_metric.pdf` | built from it: 31 pages; the log has no warning or bad box |
| `anc/gauge_metric_checks.py`, `anc/gauge_metric_checks_output.txt` | the two ancillary files, as they would ship (nothing else is in `anc/`) |
| `ARXIV_ABSTRACT.txt` | arXiv metadata: title, author, comments, categories and the abstract (1,902 characters) |
| `working/REFEREE_2026-10-21.txt` | the independent referee report on the first version of this draft |
| `working/gauge_metric.tex.diff`, `working/gauge_metric.tex.wdiff` | line and word diffs against the fourth version |
| `working/gauge_metric_checks.py.diff` | the diff of the script against the fourth version's |
| `working/gauge_metric_checks_output_committed.txt` | the fourth version's log, for comparison |
| `working/tools/` | the helper scripts that made this draft (§6) |
| `gauge_metric.aux`, `.log`, `.out` | build by-products; the `.aux` supplied the label numbers for the check names |

The arXiv upload would be `gauge_metric.tex` plus `anc/`, and nothing else.

## 2. Decisions

On 21 Oct the author accepted the drafted choice for every decision; each is given in brackets.

- **D1 Author line** [L. McCurrach, Independent researcher, as in the restatement].
  - There is no contact address: a journal needs one, arXiv does not.
  - `\date{}` is empty.
- **D2 Statement on the use of language models** [as drafted at l.1419–1423, from the wording of the Cartan paper and
  Paper I].
  - Acknowledgements [none].
  - The two `% AUTHOR TO DECIDE` comments, which marked the contact address and the acknowledgements, were removed
    when the draft was applied, because arXiv serves the `.tex` source.
- **D3 Companion citation and posting order** [GM first, so [Restatement] is cited as "L. McCurrach, …, in
  preparation"]. The other option, removing the three citations, is drafted in §5B.
- **D4 Section 9** [not trimmed; only the Austermann notice and the graviweak citation were added]. A one-paragraph
  version is drafted in §5A. It keeps Remark 9.1 and its number, which the restatement pin-cites.
- **D5 Title** [unchanged]. Shorter options are in §5C.
- **D6 arXiv categories** [gr-qc, cross-listed to hep-th]. The referee notes that a first submission to gr-qc without
  an institutional affiliation usually needs an arXiv endorsement (general knowledge: check on arxiv.org).
- **D7 The two new checks** [added, so there are 136 checks].
  - They cover the new text of S1 and S2.
  - If you drop S1 or S2, drop its check (script section 22) and its Appendix A item, and the count goes back down.

## 3. What changed, by reviewer item

### MUST

- **M1 Author line.** `pdfauthor` (l.14); `\author` (l.43–44); `\date{}` (l.45).
- **M2 Abstract** (l.50–69). One paragraph; the arXiv text in `ARXIV_ABSTRACT.txt` is 1,902 characters, against a
  limit of 1,920.
  - It is the referee's version (report, finding S2). Compared with this draft's first abstract, it:
    - restores "without Lorentz covariance **of the symbol** assumed" (the v4 referee's S1; referee M1);
    - says that the LMS rule "can match thermodynamics only in the window" (the v4 referee's M4; referee S2);
    - names the ghost condition in the inventory sentence (referee M2(e));
    - drops "and from any open set of light-like directions" to fit. Lemma 3.1(ii), Theorem 3.2 and the conclusion
      keep it.
  - It covers, in order:
    - the problem and (P);
    - uniqueness among all bilinear forms in any indefinite signature, needing no gauge fixing, observer or field
      variables;
    - the minimal-ghost companion condition and the Euclidean (complex) version;
    - the harmonic gauge and the two-way closure with the Einstein–Hilbert symbol;
    - the conformal sign, with no contour selected;
    - the canonical supermetric and the LMS slice metric as one Schur complement, with the window and the isotropic
      point;
    - the volume Hessian and the one-loop measure;
    - the inventory ("Routes other than (P) and the ghost condition need further input …");
    - the on-shell invisibility, with the sign qualifier of the v4 referee's M3;
    - "characterised, not derived".
  - Dropped from the committed abstract:
    - the five-item list;
    - the Pati–Salam sentence (S6);
    - the names Hojman–Kuchař–Teitelboim;
    - the Knopki–Kuntz weight formula;
    - the ten-dimensional family of symbols;
    - the formula for ρ;
    - the open-set clause above;
    - the words "built from G_λ" after "contour and phase prescriptions". The sign qualifier itself stays; see referee
      C1 in §6.
- **M3 Companion citation.** The bibitem (l.1604) now has an author and "in preparation". The citing text is unchanged,
  except l.1266–1267: "A companion paper uses the observation…" (see D3).
- **M4 Austermann.**
  - l.1264–1266: "Its author has since withdrawn the claim that no gauge group is assumed, and found no covariant
    reduction of O(6,4) to the Pati–Salam group [Notice, NoGo]; the observation of the compact type is unaffected."
  - Two new bibitems (l.1600–1603).
  - The wording follows the restatement (RS l.276–279) and the title of the no-go record.
- **M5 Ancillary packaging** (`anc/`; diff in `working/gauge_metric_checks.py.diff`).
  - The docstring has no version history and no internal file name (`gm_extension_checks.py` is gone). It no longer
    says "a few minutes": the run time is now "under half an hour on a desktop computer" (see §8).
  - The version-history comments are gone.
  - The log ends with one summary line.
  - Check names use the paper's printed numbers: 15 labels in the script were mapped from the `.aux` file, 11 of
    them in the log; for example "Theorem 6.3(c)" for "Theorem thm:schur(c)".
  - "mu^n log r" replaces "Lambda^n log r", and "identity (\*)" replaces "identity (\*\*)".
  - No existing check's code changed. Section 22 (D7) is new and runs last, on its own random stream, so it cannot
    change the earlier output.
  - Appendix A (l.1429–1431) now says that the script and its log are ancillary files of the arXiv submission. It
    gives 136 checks, "in under half an hour on a desktop computer" (it said "about thirteen minutes").
  - A stray `anc/__pycache__/` (a 301 kB `.pyc` left by a compile step) has been deleted (referee S3).
- **M6 Choice counting.** "One choice" became "a choice" in every counting sentence, because the measure-flow row adds
  two conditions to those of the kinetic row.
  - Every counting sentence now names the exceptions: the ghost condition of Theorem 3.2(b), which needs no further
    input, and the self-dual co-metric, which adds only a choice and agrees only in four dimensions.
  - The first version of this draft fixed four places and missed four (referee M2). All eight are now consistent:
    - the abstract (l.65–66): "Routes other than (P) and the ghost condition need further input and, where they give
      a value, agree at the choice (P) singles out, except one outside four dimensions";
    - introduction, item 6 (l.130–134);
    - introduction, "What is assumed" (l.143): "reduce to it or add further input" (referee C10);
    - Remark 3.5 (l.360–361): "this one and condition (b) are the only ones that need no further input" (referee
      M2(c));
    - Section 8, first bullet (l.1215–1218);
    - Section 8, second bullet (l.1232–1233): "The other rows that yield −1/2 in every dimension can be read as … or as
      (P) plus a choice" (referee M2(b));
    - Section 10, "The premise" (l.1317–1318): "the known alternatives, apart from the ghost condition of Theorem
      3.2(b), each need further input" (referee M2(d));
    - the conclusion (l.1412–1415), which now names both exceptions before "every other known route" (referee M2(a)).
  - "How fixed, then" (l.1254–1257) and the table were already consistent and are unchanged.

### Key SHOULDs

- **S1 (P) presupposes all diffeomorphisms.** New paragraph in Remark 5.2 (l.690–704). It sits inside the remark, so
  no numbering changes.
  - The unimodular (TDiff) gauge planes {k⊙ξ : ⟨k,ξ⟩ = 0} are totally null for every G_λ when k is null, so the
    condition is vacuous on them.
  - The cross term G_λ(g, k⊙ξ) = 2(1+nλ)⟨k,ξ⟩ vanishes on those planes. So with the Weyl direction g added (WTDiff),
    only G_λ(g,g) constrains λ, and the DeWitt solutions are exactly λ = −1/n, the degenerate form (referee C3).
  - With all diffeomorphisms and g together there is none, "which is impossible for n ≥ 3" (referee C3).
  - −1/n is also the parameter of "the graviton block of the gauge-fixed operator" of Weyl-invariant unimodular gravity
    in the gauge of [Álvarez et al., eqs. (2.28), (3.8)]. That gauge is the de Donder condition with β = 1/n = −λ, the
    G_{−1/n}-orthogonal one (referee C4).
  - The closing sentence was reworded (referee S1): "So the value that (P) fixes, and the sign that Corollary 5.1
    derives from the dimension of the gauge planes, presuppose invariance under all diffeomorphisms; parts (i) and (ii)
    of the corollary are linear algebra and hold regardless."
  - Remark 7.5 (l.1121–1124) now points to it. On the volume-preserving planes "(P) fixes neither the value nor the
    sign". On the unimodular slices every G_λ restricts to the same form (Proposition 2.2), so λ is not visible there
    at all (referee C11).
  - An exact check (Appendix A, l.1463–1466).
- **S2 The volume mode on S^n.** Remark 6.5, the Λ > 0 bullet (new text l.963–970).
  - h = g is a physical direction: it is orthogonal to every gauge mode.
  - Its norm is n(1+nλ)Vol < 0 in the window.
  - Along the round spheres, d²I/da² at the saddle is a positive multiple of n(n−1)(n−2)a^{n−4}.
  - So LMS's rule gives the mode a negative eigenvalue throughout the window, and any extension to Λ > 0 "must treat
    the volume mode, as well as the conformal Killing directions, separately".
  - No unrefereed numerics are cited.
  - A symbolic check (Appendix A, l.1518–1520).
- **S3 "Operational content".** In "Where the sign is visible" (l.1381–1385), the sign of 1+nλ now "enters in two
  places, in each case through a prescription built from G_λ"; the volume mode is added.
- **S4 Credit for the upper end of the window** ("From the symbol to the spectrum", l.918–921).
  - The failure above −1/n is credited to LMS §4 and footnote 3, and the negative action to GHP.
  - After referee C5 it reads "who note that the conformal-factor problem behind it is local, so that it occurs for
    any boundary conditions", which is what their footnote says.
- **S5 New citations.**
  - Kontsevich–Segal and Witten at Remark 3.7 (l.398–400) and in related work (l.1340–1341). The sentence says only
    that their allowability condition restricts complex backgrounds and that (P) does not refer to it.
  - Schleich at Remark 5.3 (l.717–720) and in related work.
  - The Remark 5.3 sentence was rewritten after referee M3, because the first version attached the rotated conformal
    factors to the wrong integrals. It now reads: "For asymptotically flat spacetimes, Schleich used the
    positive-energy theorem to write physical amplitudes as convergent Euclidean integrals over the physical degrees of
    freedom and then, perturbatively about flat space, as integrals over all metric perturbations weighted by positive
    actions with rotated conformal factors."
- **S6 Pati–Salam** (partly done).
  - It is out of the abstract.
  - Remark 9.1 (l.1305–1306): "the obstruction met by graviweak proposals" now reads "the obstruction that graviweak
    proposals must address [Nesti–Percacci]". The first version of this file did not mention the rewording.
  - Section 9 is not trimmed (D4).
- **S8 References in order of first citation.** There are now 40; the committed paper has 33, not in order. A script
  checked, after the referee's fixes too, that every cited key has an entry, every entry is cited, and the order is
  right.
- **S9 Knopki–Kuntz.** Now cited as Eur. Phys. J. C 86 (2026) 474.
- **S10 Use of language models.** A "Use of large language models" section before the appendix (D2).
- **Also:** Appendix A (l.1507): "at at least n+3 values" became "at n+3 or more values" (readiness C7, referee C12).

## 4. Sources checked on 21 Oct

The referee re-checked every one of these independently (report, verification log).

- **LMS, arXiv:2310.08555, §4 opening and footnote 3** (arXiv HTML).
  - For α > −2/d the DeWitt metric is positive definite, so the rule rotates nothing. The conformal-factor problem then
    leaves modes with negative action, and they call the rule's failure "clear" for α ≥ −2/d.
  - Footnote 3: the problem "is local and so occurs for any choice of boundary conditions."
  - (The first version of this file said "α ≥ −2/d" for positive definiteness; at α = −2/d the metric is degenerate.)
- **Álvarez, González-Martín, Herrero-Valea, Martín, JHEP 08 (2015) 078, arXiv:1505.01995** (PDF).
  - Eq. 2.28: F_μ = ∇^ν h_{μν} − (1/n)∇_μ h, of which they say "the choice is almost unique".
  - Eq. 3.8, with ρ₁ = 1/2: the h–h part (1/4)h^{μν}□h_{μν} − (1/(4n))h□h, which is DeWitt parameter −1/n.
  - The full operator also mixes h with auxiliary fields and is non-minimal (their eqs. 3.9–3.12). Hence the draft's
    "graviton block".
- **Kontsevich–Segal:** Quart. J. Math. 72 (2021) 673–699 (INSPIRE).
- **Witten, arXiv:2111.06514:** v2 of February 2022. arXiv gives no journal reference (INSPIRE was not checked).
- **Schleich, Phys. Rev. D 36 (1987) 2342** (INSPIRE). Only the abstract was read; it says two things:
  - by the positive-energy theorem, physical amplitudes for asymptotically flat spacetimes are convergent Euclidean
    integrals over the physical degrees of freedom;
  - re-expressed perturbatively about flat space as integrals over all metric variables, they are weighted by positive
    actions with rotated conformal factors, resembling the GHP rotation.
- **Knopki–Kuntz:** Eur. Phys. J. C 86 (2026) 474, doi:10.1140/epjc/s10052-026-15733-w (INSPIRE).
- **Nesti–Percacci, "Graviweak unification", J. Phys. A 41 (2008) 075405, arXiv:0706.3307.** Only the abstract was
  read: it says the models "avoid conflict with the Coleman–Mandula theorem". (arXiv:0706.3304 is a different paper,
  Nesti's single-author "Standard Model and gravity from spinors".)
- **Austermann, Zenodo:**
  - 10.5281/zenodo.20447801: "The Lorentzian DeWitt Metric and the Pati-Salam Gauge Group". The record now reads
    v7. Its correction notice of 15 Sep 2026 confirms PLB 877 (2026) 140447, withdraws the derivation and reports the
    no-go.
  - 10.5281/zenodo.22779766: "No covariant reduction of O(6,4) to Pati-Salam: the pre-registered kill test (scripts
    and results)", 16 Sep 2026.

## 5. Ready-to-paste alternatives

### A. Section 9 in one paragraph (D4)

Replace the text from `For \(n=4\) the frame algebra` to the `\end{itemize}` before Remark 9.1 with the block below.
Keep Remark 9.1, so that the restatement's pin-cite "Rem. 9.1" still holds.

```latex
For \(n=4\) the frame algebra of \((V,G_{-1/2})\) is \(\so(6,4)\), with maximal compact subalgebra
\(\so(6)\oplus\so(4)\cong\su(4)\oplus\su(2)\oplus\su(2)\), the Lie algebra of the Pati--Salam model \cite{PatiSalam}.
This was noted in \cite{Austermann}; its author has since withdrawn the claim that no gauge group is assumed, and found
no covariant reduction of \(O(6,4)\) to the Pati--Salam group \cite{AustermannNotice,AustermannNoGo}. The type depends
only on the sign of \(1+4\lambda\), which Corollary~\ref{cor:sign} explains; the value fixed by
Theorem~\ref{thm:main} adds nothing to it. It is the type of an algebra acting on metric perturbations. Identifying its
\(\so(6)\) with a colour algebra would mix spacetime and internal symmetry, which the Coleman--Mandula theorem excludes
for symmetries of the S-matrix \cite{ColemanMandula}, and would give the graviton gauge charge. No such identification
is made here; a companion paper reads the type off the fibre for a separate gauge bundle \cite{Restatement}.
```

- This drops the third bullet: the types so(7)⊕so(3), so(10) and so(9).
- After it, [ColemanMandula] is cited before [Restatement]. Run `working/tools/reorder_bib.py gauge_metric.tex` to put
  the references back in order.
- The referee built it: 30 pages, numbering unchanged.

### B. Without the companion citations (D3)

- l.1266–1267: delete "A companion paper uses the observation as a selection rule for the internal symmetry type of
  one generation \cite{Restatement}."
- l.1275–1276: delete "In \cite{Restatement} the gauge bundle is a separate bundle, whose type is read off the fibre."
- l.1307: replace "consistent with \cite{Restatement}, where the internal gauge bundle is a separate bundle." with "so
  an internal gauge bundle has to be a separate bundle."
- Delete the `Restatement` bibitem.
- The referee built it: 30 pages, numbering and order unchanged.

**If you choose both A and B,** they overlap. B's first deletion targets text that A replaces, and A's block cites
[Restatement]. So end A's block at "No such identification is made here.", then make B's other two edits.

### C. Title (D5)

1. Keep it (178 characters).
2. "Which metric on the space of metrics? A gauge principle for the DeWitt parameter" (the readiness reviewer's
   suggestion).
3. "Which metric on the space of metrics? One gauge principle and what follows from it".
4. "A gauge principle for the DeWitt parameter".

If the title changes, `pdftitle` (l.13) and `ARXIV_ABSTRACT.txt` change with it.

## 6. Not applied

- **Readiness COULD items.**
  - C5 is done (M5), and C7 is done (referee C12).
  - Not applied:
    - C1 (the canonical ensemble);
    - C2 ("for pure gravity");
    - C3 (a two-derivative scope sentence);
    - C4 (the chain stated three times);
    - C6 (Donkin–Pawlowski, Morris–Preston);
    - C8 (a DOI archive of the code).
- **Referee COULD items not applied** (you approved C3, C4, C5, C10, C11 and C12):
  - **C1.** In the abstract, "the value of λ, whose sign …" binds "whose" to λ; the sign meant is that of 1+nλ. Also,
    "built from G_λ" was dropped. The committed abstract had the same ambiguity. The fix costs about 25 characters.
  - **C2.** In the abstract: "for a Euclidean one" reads as a property of the covector; n is not introduced; and
    Theorem 3.2(a) needs n ≥ 3.
  - **C6.** In Remark 6.5, write I = −c∫vol(R−2Λ) with c > 0, give the value 2cΩ_n n(n−1)(n−2)a^{n−4}, and
    optionally cite IMS §4.1 and App. D.2.
  - **C8.** The Austermann paraphrase: "withdrawn the claim to derive the gauge group" would follow his notice more
    closely. The current wording copies the restatement, so change both together.
  - **C9.** The language-model statement uses serial commas, which the paper otherwise avoids.
  - **C13.** The shipped log predates the docstring's last edit. That cannot change the output, but if you rerun for
    the timing (§8), ship the new log.
- **S7 (title):** see D5.
- **S11 (record hygiene):** this is a separate housekeeping commit.
- **S12 (an independent read):** done; see §9.
- **Bibliography order.** After any edit that adds or moves a citation, check it with
  `python working/tools/reorder_bib.py gauge_metric.tex --check`. Without `--check`, the script reorders the entries.
  The other scripts in `working/tools/` are the ones used to make this draft:
  - `edit_anc.py` (the script's packaging edits) and `new_check_section22.py.txt` (section 22);
  - `compare_logs.py` (the log comparison of §8) and `cmp_aux.py` (label numbers before and after an edit);
  - `apply_referee_abstract.py` (the referee's abstract, into the `.tex` and the metadata);
  - `anchors.py` (the line numbers in this file).

## 7. For the restatement (not changed here)

- **Its bibitem for this paper.** When GM is posted, RS's [GaugeMetric] bibitem (RS l.2713) needs the author, the final
  title and the arXiv number.
- **Its pin-cites still hold.** The eight are Prop 3.6, Rem 3.7, Thm 6.3, Cor 6.4, Rem 6.5, Sec 10, Prop 7.4 and Rem
  9.1. The draft adds no numbered environment, and all 48 labels have the same numbers as in the committed paper.
  Both the referee and the rebuild after the fixes checked this.
- **Its Austermann bibitems:**
  - AustermannNotice says "v6", but the Zenodo record now reads v7 under the same DOI;
  - the AustermannNoGo title lacks the record's "(scripts and results)".
- **Its `rem:sign`.** The first bullet now has a counterpart in GM's Remark 5.2. RS can cite it and add Álvarez et al.
  for −1/n, which is the WTDiff prior art that the RS readiness item M3 asks for.

## 8. The check run

The script in `anc/` was run on 21 Oct with Python 3.11.9, NumPy 2.3.3 and SymPy 1.14.0, the same versions as the
committed log. Its output is `anc/gauge_metric_checks_output.txt`. The referee's fixes changed only the paper's text,
so the run stands.

- **Result:** 136/136 checks pass, and no line reads FAIL.
- **The 134 old checks are unchanged.** With the renames applied to the committed log (labels to printed numbers,
  "identity (\*)", "mu^n"), its 134 check lines are identical, in order, to the first 134 lines of the new log. The
  referee confirmed this with its own script.
- **The two new checks** (section 22, Remarks 5.2 and 6.5) pass. Run on their own they take about 1 s.
  - Probes show the Remark 5.2 check is not vacuous. Mine: a null k gives zero on every pair of plane vectors, while
    a non-null k in (1,3) gives −6 and −9/2. The referee's: a non-null k, or the wrong annihilator, makes it fail in
    4 of 4 signatures.
- **The log is clean for shipping.** It has LF line endings, ends with one summary line, and contains no local path
  or user name; neither does the script.
- **Run time.** This run took 1,472 s, against 777 s for the committed run and 745 s for the readiness reviewer's
  rerun.
  - Two Python processes that are not part of this work, probably the other session's computation in
    `spectral_route_2026-09/notes/vacuum_su16_gw_race_2026-10/`, held the machine at about 73% CPU during the run.
  - So the paper and the docstring now say "under half an hour on a desktop computer", which covers both timings.
  - If you would rather keep "about thirteen minutes", rerun the script on an idle machine before uploading and ship
    that log. Its check lines will be identical; only the time changes.
- **After the run,** only the docstring's run-time sentence (rewrapped) changed. That sentence does not affect the
  output.

## 9. The referee read and what was done with it

The independent referee read the first version of this draft against the committed paper, this file, the readiness
report and the v4 referee report. It recomputed the new mathematics, rebuilt the paper, re-ran section 22, compared
the logs and fetched every new source. Report: `working/REFEREE_2026-10-21.txt`.

- **Its verdict on the first version:** close but not ready to post, with 3 MUST, 3 SHOULD and 13 COULD items, all
  of them wording or packaging. All the new mathematics was correct.
- **Disposition.** Every MUST and SHOULD is applied, and so are the approved COULDs:

| finding | what | done | where |
|---|---|---|---|
| M1 | abstract dropped "of the symbol" (v4 S1) | applied (referee's abstract) | l.50–69 |
| M2(a)–(e) | choice counting incomplete in five places | applied | §3 M6 |
| M3 | the Schleich sentence conflated his two results | applied | l.717–720 |
| S1 | "(P), and with it Corollary 5.1, presupposes …" was imprecise | applied | l.702–704 |
| S2 | abstract lost "agreement with thermodynamics" (v4 M4) | applied (referee's abstract) | l.50–69 |
| S3 | stray `anc/__pycache__` | deleted | `anc/` |
| C3 | the cross term vanishes on TDiff planes; n ≥ 3 | applied | l.694–699 |
| C4 | "graviton block"; cite eqs. (2.28), (3.8); the G_{−1/n}-orthogonal gauge | applied | l.699–702 |
| C5 | LMS footnote 3 is about the conformal-factor problem | applied | l.918–921 |
| C10 | "reduce to it or add further input" | applied | l.143 |
| C11 | Remark 7.5: "neither the value nor the sign"; λ invisible on V₀ | applied | l.1121–1124 |
| C12 | "at at least" | applied | l.1507 |
| C1, C2, C6, C8, C9, C13 | see §6 | not applied | — |
| C7 | the metadata's "1 table" (there are two tabulars) | recounted | `ARXIV_ABSTRACT.txt` |

- **After the fixes:**
  - the build is clean, at 31 pages;
  - all 48 labels keep their numbers;
  - the 40 references are complete and in first-citation order;
  - the arXiv abstract is 1,902 characters.
- **This file's own errors, which the referee found, are corrected above:**
  - the "throughout" and "named everywhere" claims under M6;
  - the incomplete list of what the abstract dropped;
  - LMS's α ≥ versus α >;
  - the overlap of alternatives A and B;
  - the undocumented Remark 9.1 rewording.

## 10. Applied to gauge_metric_paper/ (21 Oct)

- **Decisions.** D1–D7 were accepted as drafted (§2).
- **Comments removed.** The two `% AUTHOR TO DECIDE` comments were removed from the draft first, so the draft and the
  applied paper are the same file (1,617 lines). The paper has no comment lines now.
- **The fourth version** (c55f8f8) was saved in `gauge_metric_paper/before_2026-10-21/`, as the folder does for every
  version: `gauge_metric.tex`, `gauge_metric.pdf`, `gauge_metric_checks.py`, `gauge_metric_checks_output.txt` and
  `README.md`. Each was compared byte for byte with the committed file.
- **Copied in:**
  - `gauge_metric.tex` from this folder;
  - `ancillary/gauge_metric_checks.py` and `ancillary/gauge_metric_checks_output.txt` from `anc/`.
  - Each was compared byte for byte with its source.
- **The PDF** was rebuilt in place from the applied source, three pdflatex passes: 31 pages, 644,919 bytes. The log
  has no warning, bad box or undefined reference, and all 48 labels keep their numbers.
- **The folder keeps the name `ancillary/`,** because other files in the repository point to it. For the arXiv
  upload, take `gauge_metric.tex` and this folder's `anc/`; the files in `anc/` are identical to those in `ancillary/`.
- **README.** `gauge_metric_paper/README.md` has a new header, a "Submission version (21 Oct)" section and updated
  status lines.
- **Not changed:** START_HERE, PAPERS.md, the context packs and the restatement. Their GM entries still describe the
  fourth version; see READINESS.md §3 for the record items.

## 11. Two citations added (25 Oct)

*The request: "Apply the proposed citation change to gauge_metric_paper/gauge_metric.tex and the submission-draft
copy, rebuild the PDF, add CHANGES.md section 11, the README citation line and the audit NOTE correction, then show me
the diff before committing."*

- **Why.** Survey C of the 25 Oct idea search (`spectral_route_2026-09/notes/old_ideas_audit_2026-10-25/`, C §5)
  found that the sphere-phase remarks did not cite Maldacena's observer paper. The 15 Oct extension report had listed
  it as a source for the same point (`extension_2026-10-15/REPORT.md`, E5), but no version of the paper cited it.
- **What changed** (line numbers of the 25 Oct version, 1,623 lines):
  - l.962, Remark 6.5, the item on a positive cosmological constant: `Maldacena24` joins the citations for "These
    modes enter the phase of the sphere partition function".
  - l.1344–1346, Section 10, related work, the item "The conformal factor": one new sentence, "With an observer
    included the phase cancels up to an overall sign [Maldacena24], and in a two-dimensional model with a charged
    black hole as the observer the sign is positive [CSTY]."
  - Two bibitems, in first-citation order: `Maldacena24` between ADLS and IMS, and `CSTY` last.
  - No claim of the paper changes, and no theorem, proposition or remark is added or renumbered.
- **Sources checked on 25 Oct.**
  - Maldacena, arXiv:2412.14014: the arXiv abstract and version history (v2, 16 Apr 2025: "some conclusions changed,
    there is now an uncancelled minus sign"; v3, 4 Nov 2025: a reference added). The cited points (Secs. 2 and 4, the
    footnote on the change of prescription, references [8] and [9]) were checked in the arXiv HTML of v3 through a
    summarising fetch, not a full read. Journal record on INSPIRE and Crossref: Int. J. Mod. Phys. A 41 (2026)
    2647010, doi:10.1142/s0217751x2647010x, published title "Real observers solving some imaginary problems". The
    journal text was not opened.
  - Chen, Stanford, Tang, Yang, arXiv:2511.01400: abstract only. Journal record on INSPIRE: JHEP 05 (2026) 068.
  - INSPIRE lists Maldacena's paper among the references of Ivo–Maldacena–Sun (arXiv:2504.00920). Maldacena's v3
    calls his v1 continuation "prescription II" in their terms, and points to Chen–Stanford–Tang–Yang for a positive
    sign.
  - Survey C gives the journal reference as "JHEP 07 (2025) 123". That is wrong.
- **Not added:** Shi and Turiaci, *The phase of the gravitational path integral*, JHEP 07 (2025) 047 (journal record
  checked on INSPIRE), which the 15 Oct positive-Λ note (`lms_positive_lambda_2026-10-15/NOTE.md`) used for the phase.
  The author may add it.
- **The PDF** was rebuilt in place in both folders, three pdflatex passes each: 31 pages, 646,009 bytes. The log has
  no warning, bad box or undefined reference. All 48 labels keep their numbers, checked against a rebuild of the
  committed source. The bibliography has 42 entries; from IMS on, every citation number moves up by one ([28] becomes
  [29]).
- **Copies.** `gauge_metric_paper/gauge_metric.tex` and this folder's `gauge_metric.tex` are again the same file.
- **Not changed:** the arXiv abstract, the ancillary files, START_HERE, PAPERS.md and the context packs.
