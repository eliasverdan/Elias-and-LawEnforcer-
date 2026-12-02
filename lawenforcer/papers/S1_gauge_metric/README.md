# Which metric on the space of metrics?

*Submission version, 21 October 2026, with two citations added on 25 October. L. McCurrach. 31 pp; ancillary checks
136/136 (`ancillary/`). The fourth version is in `before_2026-10-21/`, the third in `before_2026-10-15/`, the second
in `before_2026-10-12/`.* *14 Nov (record update): on 12 Nov (d1bffc9) the companion bibitem `Restatement` was changed to the crux's title, "companion paper, November 2026" (gauge_metric.tex l.1608; recorded in crux_paper/README.md, 12 Nov); still 31 pp (gauge_metric.log). That title is now SHORT's.*

## Submission version (21 Oct)

Made from the fourth version for arXiv submission. The work is in `submission_draft_2026-10-21/`:

- **`CHANGES.md`** lists every change. In outline:
  - author line;
  - one-paragraph abstract of 1,902 characters, with Pati–Salam out of it;
  - Austermann's correction notice and no-go;
  - consistent choice counting;
  - Remark 5.2: (P) presupposes all diffeomorphisms (TDiff and WTDiff);
  - Remark 6.5: the volume mode on S^n;
  - credits to LMS footnote 3, Kontsevich–Segal, Witten, Schleich and Nesti–Percacci;
  - references in first-citation order;
  - a statement on the use of language models;
  - the ancillary script cleaned, with two new checks.
- **`working/REFEREE_2026-10-21.txt`** is an independent referee read of the first draft. Its fixes are applied.
- **`ARXIV_ABSTRACT.txt`** holds the arXiv metadata.
- **`anc/`** holds the two ancillary files in arXiv's layout. They are identical to those in `ancillary/`.
- **25 Oct: two citations added.** Remark 6.5 and the related-work item on the conformal factor now cite Maldacena's
  observer paper (Int. J. Mod. Phys. A 41 (2026) 2647010, arXiv:2412.14014) and its follow-up by Chen, Stanford, Tang
  and Yang (JHEP 05 (2026) 068, arXiv:2511.01400); `CHANGES.md` §11. Still 31 pp.

No theorem, proposition or remark was added or renumbered, so the restatement's pin-cites still hold.

## Fourth version (15 Oct): the reverse closure and the Euclidean window

Built from the extension study in `extension_2026-10-15/` (`REPORT.md`, 148/148 checks), following its five
recommendations for the next version. Section 9 (the compact type) is unchanged apart from one sentence (referee item
S6, changed at the author's request). Theorem numbers of the third version are unchanged; the new results are added
after them.

1. **Proposition 3.6 and Remark 3.7, complex null covectors** (REPORT C2/C3).
   - (P) read over complex null covectors gives exactly the multiples of G_{-1/2}, for any nondegenerate complex metric,
     so also in Euclidean signature.
   - The Wick rotation diag(1, i, ..., i) makes Lorentzian (P) and Euclidean complex (P) one polynomial identity.
   - It fixes the fibre metric and the conformal sign, not a contour. Corollary 5.1(iv) cites it; Remark 5.3 is softened
     accordingly.
2. **Section 4, the reverse closure** (REPORT A), beside Proposition 4.2.
   - The G_lam-orthogonal gauges are the de Donder conditions beta = -lam: F^lam_k = 2 (F^{-lam}_k)^sharp.
   - **Theorem 4.4.** Gauge invariance and minimality in the (P) gauge force S_k = 4b Q^FP_k, G = -2b G_{-1/2} and
     Omega_k = b g (Omega_k is the gauge-fixing weight). No Lorentz covariance of the symbol, locality, symmetry or
     k-dependence is assumed.
   - **Remark 4.5.**
     - What the theorem uses, and the metric-free form.
     - In n = 4 the symmetric gauge-invariant symbols form a ten-dimensional space spanned by FP(g'). It contains
       Lorentz-violating symbols, and its size is the s^(4) count of Kostelecky-Mewes. In n = 3 gauge invariance alone
       gives FP.
     - The light cone of g is an input on the slice. The theorem excludes the other nine directions and derives the
       weight and the fibre metric.
   - **Proposition 4.6** (REPORT A2, sharpened).
     - With the G_lam-orthogonal gauge and a constant weight there is no solution for lam != -1/2, lam = -1 included.
       lam = -1/n is checked for n = 3 and 4.
     - With k-dependent weights every lam != -1 closes, but non-locally: the solutions are c<k,k> times the Schur
       complement R_k, with weight -(c/2)[g - (1+2lam)/(2(1+lam)) kk/<k,k>]. That weight is constant only at -1/2.
     - So A2 needs the constant-weight hypothesis, which the REPORT's check used but did not state.
   - **Remark 4.7** (REPORT E2, E3, E6).
     - The closure holds for the full operator on Einstein backgrounds: (1/4) G_{-1/2}(h, (Delta_L - 2 kappa) h).
     - The O(Lambda) mass form is G_{(n-3)/2}.
     - (P) restricts curvature corrections of the field-space metric to conformal factors.
3. **Section 6, the Euclidean window** (REPORT B and E5).
   - **Proposition 6.1(v):** the reduction holds for every non-null k in every signature.
   - **Theorem 6.3:** the Schur complement over a gauge plane is the slice metric of Liu-Marolf-Santos (LMS). Its pencil
     with the Fierz-Pauli symbol has ratio rho = (2-n)(1+lam)/(1+n lam) on the k-transverse trace mode (the
     gauge-invariant conformal mode). rho > 0 iff -1 < lam < -1/n, and rho = 1 iff lam = -1/2.
   - **Corollary 6.4:** outside the window, the symbol of the LMS operator is negative on the trace mode of every wave
     covector.
     - The paragraph after it turns this into a spectral statement for lam > -1/n, by a min-max argument.
     - For lam < -1 the spectral statement rests on an unproved semiclassical assumption.
     - Either way, agreement with thermodynamics requires the window.
   - **Remark 6.5:**
     - the endpoints;
     - the window is rho > 0, i.e. 1 + n lam < 0 together with lam > -1;
     - inertia additivity, which is LMS's counting argument (their Sec. 4.2);
     - the converse rests on LMS's numerics;
     - for Lambda > 0, the conformal-Killing gauge modes on S^n have norm proportional to 1 + n lam, negative in the
       whole window.
   - The sentence "We note the coincidence; the mechanism is not analysed here" in Remark 6.2 is replaced.
4. **Section 8:** two inventory rows (closure in its own gauge; the Euclidean contour, which yields only the window) and
   the n-dimensional Knopki-Kuntz flow, beta = (1 + n lam) log r. The headline now reads "each route that yields a
   value", with the contour row and the self-dual co-metric (outside n = 4) named as exceptions.
5. **Section 10, sharpened** (REPORT F).
   - The value of lambda is invisible on shell. At one loop it enters only through local terms. In the
     Vilkovisky-DeWitt action, the correction is proportional to the equations of motion (GPS2020 Sec. 5).
   - The sign enters through contour and phase prescriptions.
   - The off-shell selections of -1/2 (Vilkovisky's prescription, Falls's BRST measure, the Knopki-Kuntz fixed point)
     are forms of the closure.

Not taken into this version (the REPORT assigns them to separate papers or drops them):
- D: Fronsdal, gravitino, frames, unimodular, Theorem D / BGKM;
- C5-C8: KSW allowability and contours;
- E4;
- D7: Horava.

**Citations.** Seven new references were checked on 15 Oct by one delegated agent; its report is
`CITATIONS_2026-10-15_v4.txt`.
- Opened in full text: Kostelecky-Mewes (Table 1: s^(4) has 10 components at mass dimension 4, including the
  Einstein-Hilbert direction), Falls (Secs. II.2, III.2), Ivo-Maldacena-Sun (App. D.2, arXiv v2 / JHEP 04 (2026) 118),
  LMS (section labels), GPS2020 (Secs. 4-5).
- Record or abstract only: van Nieuwenhuizen 1973, Polchinski 1989, Anninos-Denef-Law-Sun 2022.
- Christensen-Duff 1980 is bibliographic only: its full text was not reachable. It is cited for the one-loop treatment
  with a cosmological constant, not for the operator form, which the ancillary file checks directly.
- LMS is cited by section, not by equation number.

**Records.**
- Referee: `REFEREE_2026-10-15_v4.txt` (one independent agent; the full report and the disposition).
  - The mathematics was found correct.
  - Five must-fix items, all about what the new results are said to show, were applied, and so were the should-fix and
    minor items, except two.
  - S6 was applied later, at the author's request. Section 9's Euclidean sentence now says that condition (b), or (P)
    over complex covectors (Proposition 3.6), gives (9,1) and so(9). The clause "no clear physical reason to impose
    (b)" is dropped. This is the only change to Section 9.
  - The EPJC reference for Knopki-Kuntz is not added (m17), because it was not checked.
- Ancillary: 134/134 checks pass (87/87 in sections 1-14, identical to the third version's log; 47/47 in the new
  sections 15-21), in 777 s.

## Third version (12 Oct): one gauge principle and its chain

The paper is resequenced to derive as much of lambda = -1/2 as possible from one requirement, (P): the pure-gauge
perturbations of every light-like wave have zero length. The chain is:

1. **Theorem 3.2** fixes the value. (P) uses no gauge fixing, no observer and no field variables (Remark 3.5).
2. **Section 4, the gauge and the dynamics.**
   - (P) gives the harmonic gauge and the gravitons.
   - Prop 4.2: in the linear de Donder family the Fierz-Pauli symbol is <k,k> times a fibre metric only at
     (alpha, beta) = (1, 1/2), and that metric is -1/2 <k,k> G_{-1/2}.
3. **Section 5, the conformal sign.** This is the conformal-factor problem as a corollary.
4. **Section 6, Prop 6.1, the canonical reduction.**
   - The co-metric restricted to pi^{0mu} = 0 has parameter lam/(1+lam), for every observer and every n.
   - The ADM/HKT supermetric is reached iff lam = -1/2, and the reduced form is indefinite iff -1 < lam < -1/n.
   - Remark 6.2 notes that this is Liu-Marolf-Santos's window.
5. **Section 7, the cosmological term.**
   - Prop 7.4: the volume Hessian depends on the variables (g: -1/2; g^{-1}: +1/2; frames: -1; densitised: lam(r);
     invariant connection: rank one).
   - Remark 7.5: the affinity of the volume along the null gauge planes selects g_mu nu. The gradient lies along the
     conformal mode.
6. **Section 8, an inventory.** Each route adds a dynamics and one choice, and gives -1/2 at the choice (P) singles
   out. Knopki-Kuntz's measure flow is the kinetic row.

**Records.**
- Referee: `REFEREE_2026-10-12_v3.txt`, all items adopted.
- Ancillary: 87/87 checks.
- **Proposition 7.6 / Remark 7.7** (`prop:measure`, added 12 Oct, later). The measure.
  - G_lam^-1 G_{-1/2} = 1 + (r-1)P_T, with r = (1-n/2)/(1+n lam).
  - At one loop in the minimal gauge, lambda enters the measure only through the conformal direction.
  - With Knopki-Kuntz's cutoff its weight is log r; the weight is scheme-dependent.
  - At -1/2 the measure reduces to its normalisation, in any scheme (Fradkin-Vilkovisky).
  - Refereed: `../restatement_paper/checks/referee/REPORT_principle_2026-10-12.txt`, piece 1.
- Rem 7.5 and Section 10 were revised after an outside review: the affinity of the volume is a chart property, and
  lambda is invisible on shell.
- **Remark 9.1** (`rem:so4`, added 12 Oct):
  - The so(4) factor's space V_- receives the null diffeomorphism-gauge planes isomorphically, yet it carries no
    metric-generated connection.
  - Reasons: no equivariant soldering exists; no real homomorphism so(1,3) -> so(4) exists; averaging gives so(3) plus
    grad u; the self-dual reading violates Coleman–Mandula.
  - Source: `spectral_route_2026-09/notes/so4_soldering_2026-10-12/`.
- Supporting tests: `spectral_route_2026-09/RESULTS_2026-10-12_testDH_*.md` and `..._testVH_*.md`.

## Second version (10 Oct), retained below

*Null gauge modes, the conformal sign and the volume element. Standalone paper, DRAFT, 10 October 2026, second
version. Anonymous for this version (no author line). 11 pp.*

The second version restructures the paper around its gravity-side content, following an outside review (summarised
below). The first version, titled "A gauge characterisation of the DeWitt metric and its Pati–Salam type", put the
weight on the Pati–Salam reading. That reading depends only on the sign of 1 + 4λ, not on the value the theorem fixes.

## What it shows

- **Theorem 3.2 (a).**
  - Among all bilinear forms B on V = Sym²T*, the ones that vanish on the gauge planes N_k = {k⊙ξ} for every null k
    are exactly the multiples of the DeWitt metric G_{−1/2}.
  - B is not assumed symmetric or invariant.
  - The base metric enters only through its light cone, any indefinite signature works, and an open set of null
    directions suffices (n ≥ 3).
- **Theorem 3.2 (b).**
  - If B(k⊙ξ, k⊙η) = Φ(k)M(ξ, η), i.e. the ghost operator has a product symbol, then B = cG^M_{−1/2} and Φ = 2cM(k,k).
  - No base metric is used: the form is the DeWitt form of the metric in its own gauge symbol.
  - Within the DeWitt family this minimality was known (Giacchini–de Paula Netto–Shapiro 2020).
- **Corollary 4.1, the conformal sign.**
  - A form with null n-dimensional gauge planes needs n negative directions, and the traceless sector supplies only the
    n − 1 shifts. So the conformal mode has the sign of the shifts, and is negative when the gravitons are positive.
  - The dimension of the gauge planes fixes the sign of 1 + nλ; their position fixes the value −1/2.
  - Remark 4.3: the conformal-factor problem is placed in the gauge sector (cf. Mazur–Mottola 1990).
  - Remark 4.4: the Schur complement over the lapse maps −1/2 to −1 (Wheeler–DeWitt) and −1/4 to −1/3. This is derived
    explicitly.
- **Proposition 5.1 and Remark 5.2, the volume element.**
  - The volume element is affine along every null gauge plane: it is a density of weight one, and the Jacobian of a
    rank-one (plane-wave) shear is affine.
  - So by the theorem its Hessian is a multiple of G_{−1/2}: one mechanism, not a shared number.
  - In four dimensions only, the gothic map Γ is an involution, and the observer majorant Σh² follows.
- **Proposition 6.1.** The harmonic gauge is N_k^⊥, and N_k^⊥/N_k holds the graviton polarisations.
- **Section 7, a remark on the compact type.**
  - (6,4) has Pati–Salam compact type, but this depends only on the sign.
  - In the observer splitting the so(6) factor contains spatial rotations acting as 1 ⊕ 5, so no identification with
    colour is made (Coleman–Mandula, graviton charge).
- **Premise (Section 8).** The fibre metric is the graviton's field-space metric with null gauge modes. This trades λ
  for the minimal gauge, equally conventional off shell; it does not remove a choice.

## Files and build

- `gauge_metric.tex`: the source; `gauge_metric.pdf`: the build.
- Build: run `pdflatex gauge_metric.tex` (MiKTeX) twice. The log has no error, warning, overfull or underfull box.
- `ancillary/gauge_metric_checks.py`: the paper's own checks (Appendix A).
  - Self-contained: Python 3, NumPy, SymPy; no repository paths.
  - 134/134 PASS in about 13 min (fourth version; 87 before); log in `ancillary/gauge_metric_checks_output.txt`.
  - Sections 15-21 are new, ported from `extension_2026-10-15/gm_extension_checks.py` (its sections A, B, C, E, F).
    They use a second random stream, so the output of sections 1-14 is unchanged. `rank_mod_p` now reduces Fractions
    exactly (it truncated them before; the old checks passed only integers).
  - Uniqueness is exact: rank modulo 2^31 − 1 plus an exactly verified integer witness. Gaussian-integer systems are
    reduced modulo a prime p ≡ 1 (mod 4).
  - Run: `python ancillary/gauge_metric_checks.py`. In this repository, set `PYTHONPATH` to
    `spectral_route_2026-09/scripts/_deps` when using the Codex interpreter.
- The restatement's Section 2 (`../restatement_paper/`, checks A27–A31) carries the same results.
  - It has the general theorem, the conformal-sign corollary and the corrected Γ wording, revised on 10 Oct at the
    author's request; it was 39 pp then, and is 41 pp since 16 Oct.
  - Its row A28 cites this folder's ancillary script for the general form.

## The outside review (10 Oct) and what was done

| point | done |
|---|---|
| Recast around the gravity-side unification; PS only as a scoped remark | new title, abstract, introduction; Section 7 |
| 1. PS needs only the sign of 1 + 4λ | stated in the abstract, introduction and Section 7 |
| 2. "No invariance" needs care: g enters via the null cone in (a), via ⟨ξ,η⟩ in (b) | Remark 3.3; (b) now stated with an arbitrary M (metric-free) |
| 3. The premise trades λ for the minimal gauge | introduction and Section 8; "from a choice to a characterisation" removed |
| 4. PS is a type coincidence; so(6) contains spatial rotations (1 ⊕ 5) | Remark 5.3 and Section 7, checked (Casimir) |
| 5. Separate common causes from shared numbers; drop Kac–Moody | Kac–Moody list removed; Remark 5.2 gives the mechanism |
| Lemma holds for n = 2; n ≥ 3 is for nondegeneracy | Remark 3.3 |
| Promote the generalisations into the theorem | Theorem 3.2: arbitrary B, any indefinite signature, open set; proof extended (Step 0) |
| Γ is twice the differential, not the gradient | Proposition 5.1(iii) |
| Derive the λ/(1+λ) map or cut it | derived (Remark 4.4); the Giulini–Kiefer wording checked against their abstract |
| Companion drafts | the paper stands alone; one citation of the companion preprint remains, in Section 7 |
| Austermann citation | verified against the local copy; DOI added |
| Reproducibility | ancillary script with an exactness argument |
| Repetition | the old Section 7 ("Why this matters") is folded into a short introduction paragraph |

## Status

- Submission version (21 Oct): built to a clean log, 31 pp; ancillary 136/136; independent referee read
  (`submission_draft_2026-10-21/working/REFEREE_2026-10-21.txt`), fixes applied. Not yet posted.
- Fourth version (15 Oct): committed in c55f8f8 (16 Oct). Built to a clean log; ancillary 134/134; refereed
  (`REFEREE_2026-10-15_v4.txt`).
- Committed on 10 Oct together with the restatement's second Section 2 revision (see `git log`).
- Author line: L. McCurrach, from the submission version on; the earlier versions were anonymous.
- Literature:
  - Mazur–Mottola, Nucl. Phys. B 341 (1990) 187, was checked on INSPIRE.
  - Giulini–Kiefer: the arXiv abstract was checked. Their critical α = 1/3 is in the momentum-metric parameter, so the
    paper states the positive-definite criterion instead.
  - Giacchini–de Paula Netto–Shapiro 2020 equations were checked by the earlier referee.
  - Gupta, Nakanishi–Ojima, Landau–Lifshitz, Hořava, Coleman–Mandula and Hojman–Kuchař–Teitelboim are bibliographic only.
