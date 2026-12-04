

## 11. Referee read and corrections (16 Nov, night)

*One independent referee, own code: `working/REFEREE.txt`, `working/referee/`. Verdict: MAJOR REVISION. Dispositions:
`DISPOSITIONS.txt`, which takes precedence over §0–§10. The referee's new numbers below are single-source and
unrefereed; I checked its output files, not its fits.*

### 11.1 What stands

- Every stored χ² reproduces; all hashes match; parameter counts 19, 16, 18 are right; the frozen words are used.
- §1 PT-M, §2 PT-CP, §3: stand. PT-M's scope is "the declared form with the record's scale windows".
- §7 algebra: stands, and the exception is exact (det(S + zA) = det S + z²q). One more coupling-independent case,
  arg r = π/3, changes nothing. The potential was not examined: the symmetric phase point is a stationary point by
  symmetry, no more.
- §8 structure: stands. Every trace is a multiple of Tr(F²[H, G′]), for any completion; c₉₂ = 0. LOOP-TENSION stands.

### 11.2 What is withdrawn or corrected

1. **The aligned form does not "fail the data" (§9, §10.4). Withdrawn.**
   - The engine takes the entries of H positive. With H, F real and G imaginary the signature of H, (+,+,+) or
     (+,+,−), is physical. PT-H, PT-A, PT-Z, PT-Z2 and PT-CP searched (+,+,+) only. My error.
   - In (+,+,−) the referee found a fit of the aligned form in normal ordering:

     | | |
     |---|---|
     | χ², record's scale windows | 5.93 (largest pull 1.58): ACCEPTABLE |
     | χ², windows released | 5.49 |
     | Parameters / observables | 16 / 18 |
     | Largest Yukawa couplings | 0.38 (Dirac), 0.28 (Majorana) |
     | θ̄ at tree level; leading-log regeneration | 0; identically 0 |
     | Leptonic phase; lightest mass; m_ββ | 344°; 3.6 × 10⁻³ eV; 4.8 × 10⁻⁴ eV |
     | Heavy neutrino masses | 1.1 × 10¹¹, 2.8 × 10¹², 3.4 × 10¹³ GeV |

   - Limits: one basin, found by one seed of four; p ≈ 0.05; not under a frozen protocol; unrefereed. With NuFIT 6.1's
     smaller error on sin²θ₁₂ the point would sit near the χ² = 9 line. Inverted ordering stays POOR.
   - The (+,+,+) minimum, χ² 49.46, is real but sits on two of the record's scale windows; released, it is 19.2.
   - By `PROTOCOL_PTA.txt`'s own words a perturbative PT-A fit is "a result worth a referee, a literature check and a
     two-loop estimate". It needs a frozen rerun first (Test PT-A2, owed).
2. **The leptonic phase is not a problem for any solution (§9, §10.1). Withdrawn.** Reversing the signs of t_e and
   t_D conjugates the lepton sector alone, so each solution has a partner at 360° − δ. In normal ordering the allowed
   range and its mirror cover the circle. Up to the mirror the tuned form has six isolated exact solutions in ten
   seeds, in one sign class.
3. **The loop numbers were too large (§8, §10.2). Corrected.** My conversion from mass matrices to Yukawa matrices was
   not a point of the one-bidoublet model whose identities I used. Corrected by the referee (`referee/ref3_output.txt`);
   `ptl_loop.py` and `ptz_nextorder.py` are superseded for the numbers and kept as run.

   | θ̄ estimate | §8 / §10.2 | Corrected |
   |---|---|---|
   | Generic fits, normal ordering, median | 1.4 | 0.06 |
   | Generic fits, inverted ordering, median | 0.2 | 0.05 |
   | Tuned point, untuned comparison | 1.9 × 10⁻³ | 5.8 × 10⁻⁵ |
   | Tuned point, after the shift | 2.9 × 10⁻⁷ | 5.8 × 10⁻⁹ |
   | Aligned (+,+,−) point, after the shift | | 2 × 10⁻¹⁰ |
   | Bound | 10⁻¹⁰ | 10⁻¹⁰ |

   All of these use the benchmark's response factors, which were not computed for these vacuum values. Order of
   magnitude at best.
4. **"Next order" was the wrong name (§10.2).** The quantity is the second-order leading logarithm of the same
   one-loop running. It can be absorbed by re-tuning and is overcounted by about 2. Quote 10⁻⁹ to 10⁻⁷ for the tuned
   point. True two-loop terms and thresholds have not been estimated.
5. **Literature (§10.3).** Mimura–Mohapatra–Severson protect the zero at one and two loops by supersymmetry plus an
   extra discrete symmetry. Mohapatra–Severson give no reason for "not without supersymmetry". Maiezza–Nemevšek did
   not compute the term; that is not a dissent. All read through a summarising tool; nothing is quotable.
6. Smaller corrections (ranges, wording, "frozen before the run") are in `DISPOSITIONS.txt`, S1–S13.

### 11.3 Where the strong-CP question stands now [I]

- **Tree level:** as §10.4. Known in the supersymmetric literature.
- **One loop, generic fits:** θ̄ of order 0.05. Too large by eight or nine orders.
- **Aligned form (H and F commute):** no leading-log regeneration, fewer parameters than observables, and an
  unrefereed ACCEPTABLE fit in normal ordering. **Open.** Nothing protects [H, F] = 0 that anyone has identified, so
  even a confirmed fit is a declared alignment until a symmetry is found for it.
- **Tuned form:** exact solutions exist; one condition that nothing protects.
- **θ̄ stays a declared input in the record.** The unforced route is no longer closed.

### 11.4 Owed

1. Test PT-A2: the aligned form in both sign classes, frozen protocol, more seeds, primary budget, with and without
   the scale windows, NuFIT 6.0 and 6.1; then a referee.
2. The (+,+,−) class for PT-H, PT-Z and PT-CP.
3. If PT-A2 passes: what symmetry could make H and F commute; the second-order leading log and two-loop size at the
   aligned point with response factors computed there; an INSPIRE search and the PDFs.
