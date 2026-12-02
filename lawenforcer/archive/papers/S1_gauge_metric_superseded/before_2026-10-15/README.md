# Which metric on the space of metrics?

*Third version, DRAFT, 12 October 2026. Anonymous. 20 pp. The second version is in `before_2026-10-12/`.*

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
  - 64/64 PASS in about 10 s; log in `ancillary/gauge_metric_checks_output.txt`.
  - Uniqueness is exact: rank modulo 2^31 − 1 plus an exactly verified integer witness.
  - Run: `python ancillary/gauge_metric_checks.py`. In this repository, set `PYTHONPATH` to
    `spectral_route_2026-09/scripts/_deps` when using the Codex interpreter.
- The restatement's Section 2 (`../restatement_paper/`, checks A27–A28) carries the same results.
  - It has the general theorem, the conformal-sign corollary and the corrected Γ wording, revised on 10 Oct at the
    author's request; it is 39 pp.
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

- Committed on 10 Oct together with the restatement's second Section 2 revision (see `git log`).
- Anonymous: `\author{}` and `pdfauthor={}` are empty.
- Literature:
  - Mazur–Mottola, Nucl. Phys. B 341 (1990) 187, was checked on INSPIRE.
  - Giulini–Kiefer: the arXiv abstract was checked. Their critical α = 1/3 is in the momentum-metric parameter, so the
    paper states the positive-definite criterion instead.
  - Giacchini–de Paula Netto–Shapiro 2020 equations were checked by the earlier referee.
  - Gupta, Nakanishi–Ojima, Landau–Lifshitz, Hořava, Coleman–Mandula and Hojman–Kuchař–Teitelboim are bibliographic only.
