
## 10. The three follow-ups of §9 (16 Nov, evening; unrefereed)

*Author: "lets do this now". Files: `PROTOCOL_PTZ.txt` (frozen; `working/FREEZE_WITNESS_PTZ.txt`), `working/ptz_run.py`,
`ptz_jobs.jsonl`, `ptz_solutions_output.txt`; `working/ptz_nextorder.py` and output; `working/LITERATURE.txt`.*

### 10.1 Other tuned solutions (Test PT-Z2, frozen): ALLOWED-SOLUTION-FOUND in both orderings

Ten more seeds of the tuned Hermitian form (Tr(F²[H, G′]) = 0 exactly; 18 parameters). All ten end GOOD or ACCEPTABLE.

| | Distinct solutions listed | ALLOWED |
|---|---|---|
| Normal ordering, eight seeds | 32 | 18 |
| Inverted ordering, two seeds | 4 | 1 |

ALLOWED means: leptonic phase inside NuFIT's 3σ range, lightest mass under the record's cosmological bound, a VEV
completion with every Yukawa coupling at most √(4π), and the invariant zero to rounding (it is, at every solution:
10⁻¹⁶ or below).

- **So the phase problem of §9 belonged to one solution, not to the form.** The 62° solution was found again (seed
  9505); the allowed normal-ordering solutions have phases from 135° to 360°.
- **The tuned form is not predictive** [C, indication]. Over the allowed normal-ordering solutions the lightest mass
  runs from 1.9 × 10⁻³ to 2.0 × 10⁻² eV, m_ββ from 5 × 10⁻⁶ to 1.8 × 10⁻² eV, and the leptonic phase over most of its
  allowed range. Several have a lightest heavy neutrino at 10⁵ to 10⁷ GeV. With as many parameters as observables one
  expects isolated solutions; there are many of them.
- Not all solutions are equally good fits: χ² runs from 10⁻²⁴ to 5. The exact ones that are ALLOWED are from seeds 9506
  (351°), 9508 (325°) and 9509 (303° and 232°).

### 10.2 The next order at the tuned point (order-of-magnitude estimate, no frozen word)

At the best fit of §9's tuned solution (all Yukawa couplings ≤ 0.39), each matrix was shifted by
(ln(Λ_b/m_R)/16π²) times the cubic terms of the general one-loop Yukawa beta function, with random weights of order
one in place of the group-theory factors (4000 draws), and the regeneration recomputed.

| | Regenerated couplings | θ̄ estimate |
|---|---|---|
| The same matrices untuned (sign of G′₀₁ flipped) | 6 × 10⁻⁷ to 1.4 × 10⁻⁶ | 2 × 10⁻³ |
| Tuned, leading log | 10⁻²² | 0 |
| Tuned, after the next-order shift | \|c₁₂\| 2 × 10⁻¹⁰, \|c₈₇\| 8 × 10⁻¹¹ (medians) | 1.2 to 4.6 × 10⁻⁷, median 3 × 10⁻⁷ |
| Bound | | 10⁻¹⁰ |

- The tuning gains about four orders of magnitude, and the next order leaves θ̄ about three orders above the bound.
- For comparison the aligned point of §9, which does not fit, gives 5 × 10⁻² at the next order: its couplings are large.
- Limits: random weights, not the model's beta function; the benchmark's response factors; one solution. Good to an
  order of magnitude at best.

### 10.3 Literature (one agent, web search; `working/LITERATURE.txt`)

Each reference there is marked by how it was read. "Full text" means through a summarising fetch tool; equations and
numbers need checking against the PDFs before citation. No citation-tree or INSPIRE search was done.

| Claim | Assessment | Nearest prior work |
|---|---|---|
| A. The Hermitian form: θ̄ = 0 at tree level, CKM phase free | KNOWN, in supersymmetric SO(10) | Grimus–Kühböck, EPJC 51 (2007) 721, hep-ph/0612132: real couplings, real 10 and 126 VEVs, imaginary 120 VEVs, spontaneous CP. Mohapatra–Severson 1805.05776 and Mimura–Mohapatra–Severson 1903.07506: arg det(M_u M_d) = 0 at tree level, attributed to parity. Dutta–Mimura–Mohapatra hep-ph/0406262. |
| B. The no-go for one symmetry type and the π/2 exception | ingredients KNOWN; the statement NOT FOUND | Parity gives Hermitian couplings and θ̄ = 0 for real VEVs: standard since 1978. The evenness of det(S + tA) is elementary. |
| C. A 19-parameter fit without supersymmetry, type I and II | KNOWN IN SUBSTANCE; this version NOT FOUND | Grimus–Kühböck fit the Hermitian form with 18 parameters, type I, supersymmetric inputs. Non-supersymmetric fits with a 120: Babu–Bajc–Saad 1612.04329 (complex couplings); Babu–Fong–Saad 2508.14969 (CP-invariant couplings, a CP-odd 54, 19 parameters). |
| D. One-loop regeneration and its reduction to one invariant | mechanism KNOWN; the reduction NOT FOUND | Kuchimanchi 1408.6382; Senjanović–Tello 2004.04036. No paper found applying it to a 126 or (15,2,2) Higgs sector. |

Two flags from the agent, neither followed up:
- Mohapatra–Severson remark that the solution does not seem to work without supersymmetry. Their reason was not read.
- A search snippet attributes to Maiezza–Nemevšek the statement that there is no one-loop contribution of this kind
  when α₂ is real at tree level, against Kuchimanchi. Not opened.

### 10.4 Where the strong-CP result stands after §7–§10 [I]

- **Tree level:** parity and CP at the start, with the vacuum at the symmetric phase point, give Hermitian mass
  matrices and θ̄ = 0. Known in the supersymmetric literature. It fits the data here without supersymmetry (§7).
- **One loop:** generic fits regenerate θ̄ at order 0.1 to 1 (§8). The regeneration is controlled by one invariant.
- **Structural cure:** commuting symmetric matrices. Fails the data (§9).
- **Tuned cure:** the invariant set to zero. Many perturbative solutions exist that are allowed by the neutrino data
  (§10.1); they predict nothing; and the next order brings θ̄ back at about 3 × 10⁻⁷ (§10.2).
- **So θ̄ stays a declared input.** In this form "declared" means: one invariant of the Yukawa matrices tuned to about
  10⁻⁷ of its natural size, order by order.
- **What could be written up:** a paragraph for BIG's strong-CP discussion and a row in S7's screens, not a paper.
  The possibly new items are small (the single-invariant form of the regeneration in this Higgs sector; the failure of
  the commuting form; the next-order size), and the literature search was not thorough enough to call them new.

### 10.5 Before any of this is cited

1. A referee read of §1–§10.
2. Read Mohapatra–Severson's reason for "not without supersymmetry", and the Maiezza–Nemevšek statement.
3. An INSPIRE citation search on hep-ph/0612132 and 1408.6382.
4. The real one-loop Yukawa beta function for this content, in place of §10.2's random weights.
