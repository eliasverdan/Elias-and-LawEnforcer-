# S8 (proposed): why the space of metrics

Outline drafted 17 Nov 2026 at the author's request: "a paper on why the metric bundle is the internal space ... or
at least why it's special ... only the things that point to the metric bundle being what sets the gauge and particle
content". Nothing below is drafted as LaTeX yet. Not in PAPER_PLAN.md yet.

## 0. What already exists (overlap)

- **BIG §sec:why** (`big_paper/big.tex` l.861–1100) already holds the core: Lemma why:lem:net, Prop why:prop:fact,
  Prop why:prop:where, Rem why:rem:lookelsewhere, Prop why:prop:reflect, Thm why:thm:natural, Thm why:thm:positivity,
  Rem why:rem:N2. These are compressed: several proofs are "idea of proof" plus a pointer to the record.
- **SHORT** l.294–312 summarises it in one paragraph and puts the dynamics half beside it.
- **S5** owns the naturality theorem for gauge fields (no gauge field built from the metric). **S4** owns the Lorentzian
  real structure. **GM** owns λ = −½.

So S8 adds no new results. What it adds is a self-contained, positive paper: the case for the fibre, with BIG's
compressed proofs written out in full, and the dynamics half left out. The model is how S3, S4 and S5 were cut out
of BIG.

## 1. Framing (needs the author's decision)

The record's own rule (memory, 14 Oct) is that the papers do not say the metric bundle *is* how nature fixes the
Standard Model. The working title "why the metric bundle is the internal space physics happens in" says exactly that.
Proposed framing instead: a **characterisation**. Under stated premises, the only internal space that a Lorentzian
four-manifold supplies naturally and that carries one family with parity is the space of metrics. Candidate titles:

- *Why the space of metrics? A characterisation of the internal space of one Standard Model generation*
- *The space of Lorentzian metrics as the internal space of one generation: a characterisation*

## 2. Spine (section by section, with record sources)

| § | Content | Source (refereed status) |
|---|---|---|
| 1 | Introduction: question, the answer as a chain of premises ⟹ results, what is not claimed | new text |
| 2 | The fibre: DeWitt family G_λ, Schmidt inertia, condition (P) ⟹ λ = −½, graviton positivity ⟹ (6,4); Lorentzian-only table ((7,3), (9,1), so(10) only with both flips) | GM paper (refereed, submission version b636e76); BIG §sec:fibre; `notes/lambda_from_geometry_2026-10-10/` |
| 2b | Second route to λ = −½: Hamiltonian/ADM constraint surface gives λ/(1+λ) in every dimension | Test DH, `RESULTS_2026-10-12_testDH_dirac_hkt_lambda.md` (refereed; premise relocated to AX-KIN, not retired) |
| 3 | One fact: net-chirality lemma (N = 10 from tr Y⁵ = 5/9) and the one-fact proposition ((6,4), (4,6) or definite; Y = T₃R + ½(B−L)) | BIG why:lem:net, why:prop:fact; `notes/specialness_audit_2026-10-25/` (refereed 3/8/12, all applied) |
| 4 | Which natural objects have it: Sym², Λ¹⊕Λ² (so(1,4), so(2,3), iso(1,3)), Weyl (fails, (5,5)); look-elsewhere estimate stated plainly | BIG why:prop:where, why:rem:lookelsewhere; audit `working/look_elsewhere.py` (exploratory, not pre-registered) |
| 5 | Reflections: det Sym²A = (det A)⁵ ⟹ P and T compatible, P-type LR parity, PT trivial; on the competitors only PT (C-type) | BIG why:prop:reflect; audit (29 Oct corrected det rule; never "so(1,4) parity is C-type" in the old sense) |
| 6 | Characterisation by naturality: (N1)–(N3) ⟹ Sym²T* or Sym²T with density/orientation twists, λ(s) < −¼, (6,4), P-type | BIG why:thm:natural; audit §8 (`referee_naturality.txt`) |
| 7 | Positivity instead of irreducibility: (N0) + (N3a) + (N3b⁺) ⟹ the same, readings (i) and (ii); only exception Lorentz-trivial definite (= ordinary SO(10)) | BIG why:thm:positivity, why:lem:index, why:rem:N2; `notes/no_new_constants_2026-10-29/` (refereed three times, all applied) |
| 8 | What the signature then sets: compact part = Pati–Salam; only the compact part can be gauged (unitarity); 16 + 16 spinors, one family with ν_R and hypercharges; time reversal = P∘CPT, adds nothing | BIG sec:type (mt:type, prop:compact, prop:unitary, type:time); Test TT (refereed) |
| 9 | The vacuum's form and the global group: a pure spinor leaves exactly the SM group; finite geometry gives the CCvS PS algebra; only the CC module admits a quark Yukawa; fermion parity is a PS gauge element | BIG Part II (sec:finite – sec:global); Test MC (refereed); S4 for the Lorentzian datum (credit Besnard–Brouder 2021 and Bizi for (J₋, γ_F)) |
| 7b | Widening (Test WN, 17 Nov, refereed once, all applied): WN-HOLDS. Positivity alone admits six rank-10 spaces; with gauge planes = diffeomorphism symbols at the section built from g (flat point, any order), only Sym² survives, and λ = −½, (6,4) follow. (N1′) is replaced by this weaker premise, not removed | `notes/widened_naturality_2026-11-17/` NOTE + DISPOSITIONS_WN.txt |
| 10 | Scope: what the characterisation does not do. (N0)/(N1) not derived; λ characterised, not derived; gauge fields are not part of the metric (cite S5, one paragraph); family number not explained; vacuum and dynamics declared (cite BIG/SHORT, one paragraph) | BIG why:rem:natural; S5; counting route note |

Estimated length: 20–25 pp, math-ph / hep-th (24–28 pp with §11).

## 2a. §11: comparison with other frameworks (added 17 Nov, author's request)

Each framework is compared on the same four axes, in a table followed by one paragraph each:
(a) what the internal space is; (b) whether gravity or spacetime supplies it, or it is chosen;
(c) what it fixes kinematically (gauge group, one chiral family, hypercharges, parity); (d) what it takes as input.
The questions are what each one assumes that S8 does not, and where S8 assumes more.

| Framework | Internal space | Relation to S8 (record source) |
|---|---|---|
| Conventional GUTs (SO(10): Georgi; Fritzsch–Minkowski) | a declared definite R¹⁰ | exactly the rival that (N0) removes in the positivity theorem; one family = half-spinor of a 10-dim space is their observation (BIG why:sub:fact) |
| Kaluza–Klein and string compactification | extra dimensions, a chosen compact manifold | S8 has no extra dimensions: the fibre lies over 4D. Witten 1983 chirality obstruction; the record's KK and null-direction KK lines all failed (BIG l.209, 413) |
| Cartan geometry / MacDowell–Mansouri (so(1,4), so(2,3)) | de Sitter / anti-de Sitter algebra | sharpest technical comparison: same "one fact" for every form, but P and T are never compatible with one family (BIG why:prop:where, why:prop:reflect); Test WN stage A puts Λ¹⊕Λ² among the abstract survivors |
| GraviGUTs (Nesti–Percacci; Percacci 2008; Krasnov–Percacci review; Krasnov 2018; Maiezza–Nesti; Pavšič Cl(8,8); Lisi E8 with Distler–Garibaldi; Chamseddine–Mukhanov SO(1,13); Smolin's extended Plebanski action) | Lorentz and gauge groups placed together in a larger pseudo-orthogonal group | the internal signature is always chosen: (3,11) is picked as the only p+q = 14 choice with a real 64. E8 models are non-chiral, with a forced antifamily (Distler–Garibaldi 0905.2658); SO(1,13) doubles the fermions. A (6,4) or (4,6) factor beside Lorentz, by choice; none derives it from the metric's field space (BIG l.944–949; LITERATURE_WN B2) |
| Spectral noncommutative geometry (Chamseddine–Connes–van Suijlekom; Boyle–Farnsworth; Lorentzian versions: Barrett, Bizi, Besnard–Brouder) | a chosen finite algebra and module | S8 recovers the PS algebra from the fibre; only the CC module admits a quark Yukawa (Test MC); credit (J₋, γ_F) to BB2021/Bizi |
| Metric-bundle programmes (Austermann; Weinstein's Geometric Unity) | the same fibre: the (6,4) DeWitt space, with PS as the compact part of Spin(6,4) | same kinematics: credit priority in one line, not as a weakness (author, 6 Nov). Difference: S8 characterises the fibre among alternatives; GU builds on the 14-dim total space (GU audit, uncommitted) |
| Division-algebra / Clifford-algebra models (Furey; Furey–Hughes PLB 831 (2022) 137186; Dixon 1994; Gording–Schmidt-May AACA 30 (2020) 55; Trayling–Baylis; Todorov–Dubois-Violette; Stoica) | a postulated algebra (C⊗H⊗O, Cl(6), Cl(8)), plus a chosen complex structure, ideal or ladder operator | one family from algebra structure. The metric plays no role; Lorentz enters at most through the fermion representations. Only Furey–Hughes reach Spin(10) and Pati–Salam (LITERATURE_WN B1) |

Literature pass done 17 Nov (`spectral_route_2026-09/notes/widened_naturality_2026-11-17/working/LITERATURE_WN.txt`,
with verified citations). Novelty verdicts:
- Test WN stage A: NOT FOUND. Present it as a classification under stated premises; the ingredients are Gupta,
  Strocchi, Weinberg and the little group.
- Stage B: PARTLY KNOWN. λ = −½ is known (Giacchini et al., Vilkovisky, van Nieuwenhuizen 1973 ghost-freedom), and
  so is (6,4). The orbit-map step is not found.
- Naturality theorem: PARTLY KNOWN. Its first step is KMS 13.12–14.8 / Terng 1978; the chirality selection is not
  found (nearest analogue: Maraner 2004; Nesti–Percacci, at p+q = 14).
- Full texts not read: Eck 1981, Terng 1978, Fatibene–Francaviglia 2003, Dixon 1994.

Rules for §11: no ranking of frameworks; say what each assumes that S8 does not, and the reverse, with S8's own
premises (N0), (N2), naturality or diffeomorphism-only gauge planes, and positivity stated beside them. Before
drafting, do a literature pass (rows 4 and 7 especially), and run a novelty check of the characterisation theorems
against the gauge-natural-bundle literature (KMS 1993 ch. XII, Eck 1981, Fatibene–Francaviglia).

## 3. Rules the draft must keep

- State every result with its premises. Look-elsewhere (§4) goes in the main text, not a footnote: the "one fact" alone
  is no evidence for Sym² over so(1,4)/so(2,3); what separates them is parity (§5) and naturality/positivity (§6–7).
- Credit: Schmidt 1990 / Gil-Medrano–Michor–Neuwirther 1992 (inertia); Austermann and Weinstein (6,4) → PS; Georgi,
  Fritzsch–Minkowski (one family = half-spinor of a 10-dim space); Giacchini–de Paula Netto–Shapiro 2020 and
  Vilkovisky (λ = −½ within the DeWitt family); Besnard–Brouder 2021, Bizi 2018 ((J₋, γ_F)); Maiezza–Nesti (P-type
  parity). The GU overlap gets one line, not presented as a weakness.
- Before citing any refereed result, open its DISPOSITIONS / referee file (memory rule).
- No claim about reality; no predictions (the kinematics give none: memory, 12 Nov).
- Same AI-use disclosure as the other papers.

## 4. Proposed next steps

1. Author decides framing/title (§1) and whether S8 joins PAPER_PLAN.
2. Draft `S8.tex` from BIG §sec:fibre, §sec:why, §sec:type and Part II, expanding the "idea of proof" items from the
   record scripts and notes.
3. One referee read (separate instance), dispositions file, fixes; then PAPER_PLAN.md and PAPERS.md rows.
