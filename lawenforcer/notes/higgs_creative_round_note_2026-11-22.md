# Creative round HC: what could tie the light Higgs to the vacuum's scale field? (22 November 2026)

*Author, 21 Nov, quoting my summary ("a mechanism that ties the doublet to the vacuum's scale field within this
content's charges, and the record has none"): "this is where to be creative in that case. we need to think in an
abstract/oblique way". Then: "Run the creative round".*

*Refereed once (`working/referee_hc/REFEREE_HC.txt`: MINOR REVISION, no label changes). `DISPOSITIONS_HC.txt` takes
precedence over this note and over the screen. Not re-read by the referee after the dispositions.*

- **Files.**
  - `BRIEF_HC.txt` (frozen 00:41Z; the problem as stated to the generator) and `SEEDS_HC.txt` (frozen with it; my four
    seeds, the process and predictions P1–P5); witness `working/FREEZE_WITNESS_HC.txt`.
  - `working/L/L_LEDGER.txt`: the ledger agent's map of what any tie must pass, with kill criteria A1–A14, mechanism
    verdicts B1–B23 and the seeds' status.
  - `working/G/G_CANDIDATES.txt`: the record-blind generator's 16 candidates.
  - `working/S/SCREEN_HC.txt` and `qc_hc.py`: the screen and its quick checks.
  - `working/K/`: kill test K-S1, with a frozen protocol (01:38:36Z), deviation D1 and its outputs.
  - `working/referee_hc/`: the referee's report and checks.
- **Tags.** [R] record, [A] short argument, [I] inference.

## 0. Short answer

- **Nothing in the round makes the tie, and nothing lowers the count.** Twenty ideas were screened: my four seeds plus
  the generator's sixteen. The generator's sixteen:
  - twelve died to quick kills (three of them to engine checks);
  - two were already closed in the record;
  - two only move an input.
  Of the seeds, S2 and S4 were already closed, S3 moves an input, and S1 went to a kill test.
- **S1, the Higgs as a modulus of a degenerate vacuum, is a fit, not a premise (COUNT-RAISING; no input is moved).**
  The idea: at the vacuum's scale the plane of D5 and the light doublet is flat, so the Higgs keeps only loop-sized
  couplings.
  - With nothing else going flat first, that forces 14 independent linear conditions on the 83 quartic couplings.
    This holds at every one of the record's 46 light-Higgs solutions, and a random doublet direction also needs 14.
  - The symmetric directions need fewer but cannot fit the fermion masses: pure φ_d 4, pure φ_u 6, pure σ_u 8, the
    identity direction of Φ 9.
  - A potential meeting the 14 conditions exists at all three solutions tested, 1.3–2.1 % away from the B1 couplings.
  - The flat plane also puts the lowest up-type and down-type doublets exactly together. After the doublet tuning
    there are two massless doublets, so S1 needs a declared up/down split as well as the tuning (v).
  - Which direction wins on the flat plane depends on how (v) is tuned, a point the referee added. Tuned at one loop,
    as the record's referee prescribes (GLW l.188-193), D5 is the global minimum on the plane at all three solutions.
    With the tree tuning, the Higgs end is 3.3–4.5 times deeper.
  - No Higgs mass is claimed. A loop-sized λ is S1's premise, not an output, and the single-doublet matching does not
    apply with two massless doublets.
- **The generator's best new idea fails by a factor of 3–4.** C1 tunes the doublet massless through its portal instead
  of a mass term, so that the scalon feels it only through the portal's running.
  - At C1's own condition that slope is exactly β_K/2 = 0.008 at one loop. The window needs 0.025–0.030, so the result
    is the known overshoot, at 144.5 GeV.
  - The variant C2, which decouples the doublet at the flat point, passes on the leading-log slope (0.025). The full
    one-loop slope is 0.0015, which gives 145.8 GeV.

## 1. What the round adds [A, I; refereed]

1. **The fitted Higgs is generic.** The direction the fermion masses need (a Σ share for b–τ, tan β for t–b) is not a
   symmetric direction of the scalar content. A tie that works through the potential pays for that genericity in
   conditions: 14 here.
2. **A degenerate vacuum–Higgs plane forces a second light doublet.** That raises the count further.
3. **On a degenerate plane, the vacuum question reduces to how input (v) is tuned.** No new physics enters either way.
4. **Portal tuning cannot supply the tie.** A doublet tuned by its portal feels the scalon with a slope of 0.0015–0.008,
   3–20 times below what the window needs.

Together with the 21 Nov screens, this narrows the light-Higgs problem. The tie K² ≈ 4BΛ_h has now been sought through:
- premises (26, none);
- boundary conditions (the record's GL-HR inverse map);
- a degenerate vacuum (S1);
- the form of the tuning (C1, C2, C14);
- the PQ mixing (C4, S3).

Each either fails or reduces to a declared item.

## 2. What was done

1. Brief and seeds frozen before anything ran. The generator saw only the brief.
2. Two agents in parallel:
   - the ledger agent, read-only on the record;
   - the generator. Its first attempt hit an output limit and wrote nothing; it was resumed with an instruction to
     write in parts.
3. Screen (main session): each candidate against the ledger. Engine quick checks QC1 (C1, C2) and QC6 (C6), each with
   the expected outcome written in the script header.
4. Kill test K-S1 for the one survivor, frozen before any computation:
   - Stage 1 counts conditions.
   - Stage 2 is an LP with cutting planes for ORDER.
   - Stage 3 runs the one-loop competition on the plane and gives a matching indication.
   - Deviation D1: the first run's stop rule did not implement the protocol's FEASIBLE criterion. It was fixed and two
     solutions were rerun; the run-1 outputs are kept.
5. Referee (one agent, given the files): MINOR REVISION.
   - Four MUST-FIX items, all accepted: the (v)-tuning sign in the CONE-LOST caveat; a withdrawn composition reading;
     no Higgs mass from K-S1; a representative K = 0 point for QC1.
   - Ten SHOULD-FIX items, all accepted (DISPOSITIONS_HC).

## 3. Results

| item | label | one line |
|---|---|---|
| S1 degenerate-vacuum modulus | COUNT-RAISING; no input moved (K-S1) | 14 conditions; second massless doublet; D5 wins with (v) at one loop |
| S2 tuning rides with the vacuum field | CLOSED-BY-RECORD | a portal shift: K → 0 overshoot, or a declared ratio |
| S3 no up/down preference | RELOCATES | the record's E at about four times its cap; nothing in B1–B3 sets E |
| S4 scale field = conformal factor | CLOSED-BY-RECORD | ghost sign, Planck gap, universal form, Trap 3 |
| C1 portal tuning | KILLED-QUICK | exact one-loop slope 0.008 vs 0.025–0.030; 144.5 GeV |
| C2 decoupled at the flat point | KILLED-QUICK | full one-loop slope 0.0015 (leading log would pass); 145.8 GeV |
| C3 rank-one vacuum (det Q = 0) | RELOCATES at best | covered by H11 (unrefereed), MISAIMED |
| C4 PQ angle to all orders | RELOCATES | GL-HE already exact in E; E's running is the record's open control |
| C5 radiative E | KILLED-QUICK | the record's Yukawas are PQ-exact |
| C6 Majorana lever | KILLED-QUICK | f moves K ≤ 2 % and lowers B |
| C7 portal fixed line | CLOSED-BY-RECORD | K → 0 overshoot; β_K(K = 0) ≠ 0 anyway |
| C8 norm-only higher terms | KILLED-QUICK | stiff radial mode floors at 4λ_ang (GL-T's structure) |
| C9–C11, C13 | KILLED-QUICK | gravity coupling, scheme, relaxion, composite (hand checks) |
| C12 metastable selection | CLOSED-BY-RECORD | no input scans λ |
| C14 tuning power p = 1 | KILLED-QUICK | no in-content source (no singlet trilinear) |
| C15 a-function selection | KILLED-QUICK [A] | E = 0 is stationary for any PQ-even rule |
| C16 parity type | KILLED-QUICK / CLOSED-BY-RECORD | inert under B1 with PQ-exact Yukawas (GL l.1087-1100) |

## 4. Predictions (scored as written; `working/S/SCREEN_HC.txt` s.5)

- **Seeds, P1–P5:**
  - P1 failed under its own list of closed lines (3–4 of 16; 10 of 16 only under a broad reading).
  - P2, P3 and P5 held.
  - P4: S1 survived the screen. D5 won the frozen plane comparison at 1 of 3 solutions; with (v) at one loop it wins
    at 3 of 3. The λ(m_R) clause is not scorable.
- **K-S1, Q1–Q5:**
  - Q1 failed: I expected 6–12 conditions and ≤ 3 for symmetric directions; the counts were 14 and 4–9.
  - Q3 failed in the frozen comparison.
  - Q2 and Q4 held. Q5 is not scorable.

## 5. Limits

- K-S1 is a necessary-condition test at the record's compositions. The deformation is imposed at the vacuum's scale.
  At the strong limit B1 is an unstable ray, so S1 can only be a condition at μ*, not a boundary (L_LEDGER A10).
- The (v)-tuned plane comparison is the referee's and is restricted to the plane. No 248-field one-loop minimisation
  with the declared mass was done, and the partner doublet's curvature was not computed.
- K-S1's ORDER omits the record's clause "Λ_h > 0 at 40 scales". The multistart is heuristic, as in the record.
- Only one ORDER-respecting K = 0 deformation was used for C1/C2. C1 would need a slope three times larger.
- C15 and C16 rest on short arguments. G's literature recollections were not checked; no web was used.
- A record-level question surfaced, outside this round: whether the record's own f = 1e-5 solutions, whose up/down
  levels are degenerate to 1e-9..1e-6, also lose a near-degenerate partner doublet to the engine's 1e-6 heavy-state
  cut.

DO NOT RE-OFFER: S1–S4 and C1–C16 as stated.

## 6. Record lines applied

- `../higgs_premise_screen_2026-11-21/NOTE.md`: dated rider pointing here.
- `../premise_inventory_2026-11-16/NOTE.md`: Rider 4.
- Memory.

## Rider, 22 Nov 2026 (audit HA; appended, the lines above are unchanged)

- The round's framing (the tie K^2 ~ 4B Lam_h, failing by a factor 2-4) rested on one-loop B at mu_m.
- `../higgs_matching_audit_2026-11-22/` (refereed once; `DISPOSITIONS_HA.txt` takes precedence) finds the one-loop light
  quartic scale-unstable by 0.12-0.15 over [mu_m, 4 mu_m] at the record's B1 points. The failure the round tried to
  repair is not established at one loop.
- The round's own results stand as computed: the 14 conditions, the second doublet and the portal-tuning slopes.

## Rider, 22 Nov 2026 (computation CB; appended, the lines above are unchanged)

- `../scalon_stiffness_two_loop_2026-11-22/` (refereed once, MAJOR REVISION; `DISPOSITIONS_CB.txt` takes precedence)
  computed B at two loops: B-UNCONTROLLED.
  - At mu_m, V2 lowers B by 6-16 %. That widens the factor-2-4 gap the round tried to close.
  - Away from mu_m the fixed-order expansion fails: no D5 vacuum at 4 mu_m.
- The round's framing stays open rather than refuted.
