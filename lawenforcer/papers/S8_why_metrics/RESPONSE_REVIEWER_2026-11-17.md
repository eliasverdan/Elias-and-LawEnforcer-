# S8: response to the external reviewer's assessment (17 Nov 2026)

The assessment ("Technical assessment of 'Why the space of metrics?'", recommendation: substantial revision) was
pasted by the author into the working session on 17 Nov; its text is not stored in this folder. Section and theorem
numbers below are the reviewer's (draft of 17 Nov, 26 pp). The revision is applied by
`tools/apply_reviewer_2026-11-17.py` (new text) and `tools/assemble.py` REF_FIX (changes inside BIG-verbatim text).
Pre-revision copies: `S8_pre_reviewer_2026-11-17.{tex,pdf}`, `tools/S8_src_pre_reviewer_2026-11-17.tex`.
Result: 32 pp, clean build.

| Reviewer's point | What was done |
|---|---|
| §7: organise around one question; make Theorem 4.5 the principal theorem | The introduction is rewritten around the question "what additional geometric principle distinguishes the space of metrics?". The premises are collected once as (A1)–(A5), and Theorem 4.5 is stated up front as Main Theorem A, with its scope (flat point, symbols, finite-dimensional, bosonic). |
| §2.5, §5 (first): state the assumptions together; uniqueness "under the stated premises" | Theorem 4.5 now lists its five assumptions inside the statement. The abstract and conclusion say "conditional uniqueness" and "under the premises". |
| §3.1: why should (P) be fundamental; keep four objects apart | New §2.3 "What (P) identifies, and what it assumes". It separates the field-space metric, the gauge planes, the covariant indefinite inner product and the physical state space. It states (P) as the identification of the first with the third in the one gauge where the third is momentum-independent, gives the reason to want an ultralocal form, and says it stays a premise. It also notes that only the sign is used and that the sign needs less than (P). BIG's "chain of consequences" remark (ADM supermetric, Hessian of the volume density) is restored as support. |
| §3.2: why diffeomorphisms only; terminology | New Remark "The diffeomorphism premise: its content and its status". It says what the premise asserts (redundancies that contribute gauge planes in T, not "no other gauge symmetry in the theory"), when it holds (internal field built from the metric alone), and what is open (a principle such as equivalence, consistency of the rivals, curved backgrounds and interactions). |
| §3.3: fibre symmetry is not a gauge theory | New §8.3 with the four steps; the paper takes the first two. |
| §3.4–3.5: the boson–fermion bridge | New §8.4 "From the bosonic geometry to the physical fermions": the three propositions (selection, compatibility, identification), and the reviewer's four routes A–D, each with what the record has and what is open. (A2) is flagged as assumed in the introduction. |
| §2.1: give the character expansion in detail | A worked paragraph follows Lemma 3.1: the product formula for the character difference, the sine expansion, and tr Y, tr Y³, tr Y⁵ computed term by term. |
| §2.3: emphasise that the negative directions count gauge directions | Stated in the introduction's summary of the fibre metric; BIG's own sentence after Prop. 2.5 is kept. |
| §2.4: algebraic admissibility vs physical realisability | Stated in the introduction, in Remark 4.6 and in the status table ("exploratory"). |
| §4.2: unitarity vs positive Yang–Mills energy; dependence on the inner product | A sentence after Prop. 5.5 separates the two requirements and says the conclusion does not depend on the polarisation. |
| §4.3: time reversal needs careful presentation | New Remark "How to read Proposition 5.8": the real structure, what "geometric" means, the antiunitary operation, what it exchanges, why it differs from the Standard Model's time reversal, and the assumption behind "parity times CPT". |
| §4.4: a pure vacuum is sufficient, not derived | A closing sentence in §6.1 and a row of the table in §8.1. |
| §4.5: Section 6.2 cannot be assessed from this paper | Option 2 taken: §6.2 is retitled "results of companion work", opens with a statement that it is a report of unpublished results and that nothing in Sections 2–5 uses it. |
| §5 (second): parity in the abstract vs Theorem 4.5 | The abstract now says "reflection of the metric acts as left–right parity" (a theorem on the space of metrics); the general statement stays conditional in Theorem 4.5. |
| §5 (third): natural-bundle classification | "bundles of symmetric two-tensors, up to density and orientation twists". |
| §5 (fourth): look-elsewhere estimate is not evidence | A sentence in Remark 3.4 and in §8.1. |
| §5 (sixth): record DOI; references in preparation | New §1.4 says the Main Theorem's proof is complete here given Theorem 2.4, names the three unpublished references, and says no step of the Main Theorem depends on them. The DOI is still a placeholder (open). |
| §5 (seventh): status labelling | New §1.4 "Status of the results": a table sorting every result into proved here / proved in outline / companion work / literature / numerical check / premise / exploratory. |
| §6: the established/open table and the two gaps | New §8.1 (the table, adapted) and the opening of §8 (the two kinds of gap). |

Not done, with reasons:
- The reviewer's suggestion to "strengthen the motivation" for (P) and (A5) beyond what the record supports. The
  paper now states the motivation it has and marks the rest as open. Deriving either premise is new research
  (proposed next: a viability test of the five rivals).
- Including the proofs of §6.2 in an appendix (the reviewer's option 1). It would add about ten pages of BIG.

## Addendum (17 Nov, later): the diffeomorphism premise

The reviewer's question in §3.2, "Are there consistency conditions that prevent the alternative gauge structures?",
was taken up as a pre-registered test (Test RV, `spectral_route_2026-09/notes/rival_viability_2026-11-17/`;
its `DISPOSITIONS_RV.txt` takes precedence). The answer, after an independent referee read, is in the paper as
§4.4 "A second form: gauge planes of a free gauge theory" (Main Theorem B in the introduction):

- Proved: the only rank-10 internal space that is the polarisation space of a free, massless, second-order gauge
  theory with an irreducible gauge symmetry, in a Feynman gauge with kinetic form B, is the space of metric
  variations, and the theory is linearised gravity. So premise (A5) can be replaced by (A5′), which does not
  mention the metric, and the diffeomorphisms become a conclusion.
- Not proved, and said so in the paper: nullness (A3) is not derived (it is equivalent to irreducibility), and the
  premise is not a consistency condition (Maxwell plus a two-form is a healthy theory on one of the rival spaces).

The new subsection's mathematics was refereed in the note; its text in S8 has not been re-read.
