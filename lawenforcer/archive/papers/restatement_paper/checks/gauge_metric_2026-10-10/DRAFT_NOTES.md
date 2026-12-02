# A gauge characterisation of the fibre metric (10 October 2026)

*Status: APPLIED to `restatement.tex` after a referee pass, and revised again after the outside review of the
standalone paper (see the last section). Written at the author's requests: "go ahead, referee it then draft it", then
"apply it to the restatement", then "fix section 2 and then commit". Source:
`spectral_route_2026-09/notes/lambda_from_geometry_2026-10-10/NOTE.md`. This supersedes the stand-alone
volume-principle draft in `../volume_principle_2026-10-10/`; the volume proposition is now the second characterisation.*

*The first version of these notes was titled "the fibre metric fixed by the diffeomorphism symmetry". It planned to
replace Main Theorem A's premise "λ < −1/4" by the gauge condition. The referee pass changed both (below).*

## Files

| file | purpose |
|---|---|
| `sec2_gauge_block.tex` | Definition `def:gaugeplane`; Lemma `lem:quadric`; Theorem `thm:gauge` (general form) with proof; Proposition `prop:gaugestructure` with proof; Corollaries `cor:conformalsign` and `cor:psgauge`; a new Remark `rem:lambda` (replaces the old one) |
| `sec2_volume_block.tex` | Proposition `prop:volume` with proof; Remark `rem:volume`, "A second characterisation" |
| `gauge_metric_checks.py` + `_run1_output.txt` | check (A28): 11 checks, exact where marked, all PASS |
| `../volume_principle_2026-10-10/volume_principle_checks.py` + output | check (A27): 21 checks, all PASS |
| `compile_test.tex` / `.pdf` | the restatement's preamble with stub labels; both blocks compile with no errors or warnings |
| `../gauge_metric_2026-10-10_apply.py` + `_manifest.json` | the twelve edits E1–E12 at exact anchors of the text of 72c3ee9 |
| `../restatement_delivery_2026-10-10_gauge.py` + `_manifest.json` | QA K1–K12 |
| `../gauge_metric_2026-10-10_bookkeeping.py`, `_bookkeeping_referee.py`, `_bookkeeping_v2.py`, `_bookkeeping_v3.py` | the record in README, PAPERS and START_HERE: first entry; referee verdict; the standalone paper's second version; the second revision of Section 2 |
| `../../../gauge_metric_paper/ancillary/gauge_metric_checks.py` + `_output.txt` | the standalone paper's checks, cited in row A28 for the general form: 64 checks, all PASS |

## Edits as applied

The apply script and its manifest are the source of truth. In brief:

- **E1** Section 1.4: (A1)–(A26) becomes (A1)–(A28).
- **E2** Abstract: up to scale, the DeWitt metric is the only metric on the fibre for which the pure-gauge directions of
  light-like gravitational waves have zero norm.
- **E3** Introduction: the same, with a reference to Theorem `thm:gauge`.
- **E4** Main Theorem A **keeps** "λ < −1/4, the sign of the conformal mode". It adds: "Within this range the value
  λ = −1/2 is characterised by a gauge condition: up to scale, G_{−1/2} is the only bilinear form on V that gives the
  pure-gauge directions of light-like waves zero norm."
- **E5** Main Theorem A's references gain Theorem `thm:gauge` and Corollary `cor:psgauge`.
- **E6** Section 2: the old Remark `rem:lambda` is replaced by the two blocks (contents as revised; see the last
  section).
- **E7** Section 3: the observer's polarisation is τ_u T_g, with majorant Σh² (Proposition `prop:volume`(v)).
- **E8** Section 9: the number of negative directions is the dimension of the gauge planes.
- **E9** Section 9, Kac–Moody paragraph: G_{−1/2} is "the metric characterised by Theorem `thm:gauge`".
- **E10** Conclusion: "within which the gauge condition of Theorem `thm:gauge` characterises λ = −1/2".
- **E11** Appendix B: rows A27 and A28, with paths relative to the repository root as the appendix states. A28 also
  cites the standalone paper's ancillary script.
- **E12** Bibliography: Gupta52, NakanishiOjima, LL, GPS2020, Vilkovisky84, MazurMottola.

**Result:**
- 33 → 38 pp after the referee pass, 39 pp after the second revision.
- The log has no error, warning or overfull box. Two mild underfull lines are in older text (Proposition
  `prop:holonomy` and a Section 6 proof).
- QA `restatement_delivery_2026-10-10_gauge.py`: 12/12.
  - K8 also reads the standalone paper's check log.
  - K9 checks the order def:gaugeplane, lem:quadric, thm:gauge, prop:gaugestructure, cor:conformalsign, cor:psgauge,
    rem:lambda, prop:volume, rem:volume, and the Γ wording.
- The README, PAPERS and START_HERE record follows each revision. QA K12 still passes.

## Bibliography

| key | status |
|---|---|
| `GPS2020` | B. L. Giacchini, T. de Paula Netto, I. L. Shapiro, PRD 102 (2020) 106006, arXiv:2006.04217. The referee checked eq. (32) (the field-space metric ½(δ + a gg)), §4 (Vilkovisky fixes a = −½) and eqs. (50)–(53) (the minimal ghost operator at a = −½) |
| `Vilkovisky84` | G. A. Vilkovisky, Nucl. Phys. B 234 (1984) 125. Cited through GPS 2020; not read here |
| `Gupta52` | S. N. Gupta, Proc. Phys. Soc. A 65 (1952) 161. Bibliographic only |
| `NakanishiOjima` | N. Nakanishi, I. Ojima, World Scientific 1990. Bibliographic only |
| `LL` | Landau–Lifshitz, *The Classical Theory of Fields*, 4th ed. Cited for the densitised inverse metric, without a section number |

## Referee findings and dispositions

The full table of thirteen findings is in `NOTE.md` §6. The verdict on the mathematics is that it is correct; the
framing needed correcting. Dispositions in the restatement blocks:

| finding | where it is handled |
|---|---|
| Characterised, not derived; Gate 588 exchange AX-LAMBDA ⇝ AX-GAUGE-ISO | theorem title "A gauge characterisation of the DeWitt metric"; `rem:lambda`, bullet "Characterised, not derived." |
| (b) within the DeWitt family is known (GPS 2020; Vilkovisky 1984) | the paragraph after the theorem; `rem:lambda`, bullet "What is new." (narrowed to: no invariance assumed, and the light-cone form) |
| "Gupta–Bleuler majorant" overclaim | not used. `rem:lambda`, bullet "The observer.", cites Reading A Prop. 2.1 for the stabiliser; Σh² is only the majorant in the observer's frame |
| Gauge modes are null in every gauge; (a) is the minimal-gauge property | bullet "Condition (a)" after the theorem |
| (b) is the Faddeev–Popov operator only in the background gauge | bullet "Condition (b)": "the ghost operator of the background gauge L*Bh = 0" |
| Lorentzian-only structure | Proposition `prop:gaugestructure` assumes g Lorentzian; the Euclidean case closes `rem:lambda` |
| Photon wording | the electromagnetism paragraph after the theorem says Lorentz invariance already fixes the photon's metric |
| Keep λ < −¼ as Main Theorem A's hypothesis | E4 and E10 |
| Earlier record (F2) | `rem:lambda`, bullet "Earlier record." (Reading A App. A, A.7) |
| Volume not "stronger" | `rem:volume` presents it as a second characterisation, with no ranking |

The standalone paper `gauge_metric_paper/gauge_metric.tex` carried the same dispositions in its first version. Its
second version (10 Oct, after an outside review) is recast around the gravity side and generalises the theorem;
see `gauge_metric_paper/README.md`.

## Second revision of Section 2 (10 October, later)

At the author's request ("fix section 2 and then commit"), the points of the outside review that apply to the
restatement were carried into the blocks. The blocks were then re-applied with the apply script.

| review point | Section 2 now |
|---|---|
| Γ is twice the differential of vol, not its gradient | `prop:volume` preamble: "twice the differential of vol: d vol_g(h) = ½Γ^{μν}h_{μν}"; part (ii) names the G_{−1/2}-gradient; `rem:volume` says "the map Γ" |
| State the theorem in full generality | Lemma `lem:quadric` (any indefinite signature; an open set of null directions for n ≥ 3); Theorem `thm:gauge` for arbitrary B, with (b) for any M; the proof gains Step 0 (the antisymmetric part vanishes) |
| "No invariance" needs care: g enters via the null cone, or via M | bullet "What the hypotheses use" after the theorem |
| Why n ≥ 3 | bullet "Why n ≥ 3": nondegeneracy of G_{−1/2} and the antisymmetric part, not the lemma |
| The conformal sign as a corollary | Corollary `cor:conformalsign`; `rem:lambda` opens with it. Every selection result uses only this sign, and the gauge condition forces it |
| The premise trades λ for the minimal gauge | `rem:lambda`, bullet "Characterised, not derived." |
| The volume Hessian agrees for a stated reason | `rem:volume`, bullet "Why the two constructions agree": weight one and the rank-one shears of Definition `def:gaugeplane` |
| The compact type depends only on the sign; so(6) contains spatial rotations | `rem:lambda`: "The compact type ... depends only on the sign"; bullet "The observer." gives the 1 ⊕ 5 content (Corollary `cor:separate` already gives the physical reasons for the separation) |
| (6,4) = (2+4,4) holds for any (6,4) form | the paragraph after `prop:gaugestructure` |
| Conformal-factor problem | `rem:lambda`, bullet "The conformal-factor problem." (GHP, Mazur–Mottola) |

Not carried over:
- the canonical (Schur) remark and the Kac–Moody list, which the restatement does not use in Section 2;
- the Coleman–Mandula remark, which `cor:separate` already covers.

Main Theorem A, and the other ten edits, are unchanged apart from rows A27–A28 and the new bibliography entry.
