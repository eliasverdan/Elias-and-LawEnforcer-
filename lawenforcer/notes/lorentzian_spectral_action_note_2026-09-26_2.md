# Lorentzian spectral action: scoping review (26 September 2026)

*A scoping review before any new protocol. Nothing here is pre-registered or computed to a verdict. It collects three
read-only reviews and one exploratory check, and states what a new attempt could decide.*

## Files

| file | what it is |
|---|---|
| `working/A_history_phase1_2.txt` | phases I–II: every Lorentzian/Krein spectral-action attempt (fifteen, with gate references), its verdict and its obstruction |
| `working/B_phase4_records.txt` | phase IV: the Lorentzian/Krein treatments of the finite sector, the lock theorem's hypotheses, and the untried formulations U0–U9 |
| `working/C_literature.txt` | the literature, in three groups: Dang–Wrochna, Dang–Vasy–Wrochna and Zeitoun (rigorous Lorentzian spectral actions); Barrett, van den Dungen, Bochniak–Sitarz, Besnard–Brouder and the twisted-triple papers (Lorentzian NCG); D'Andrea–Kurkov–Lizzi (the Wick rotation of the potential) |
| `working/lsa_finite_signs_check.py` and `_run1_output.txt` | exploratory check: how the reading-A finite blocks behave under the Krein form χ₋ |

## What the review finds

1. **The history (A).**
   - Phases I–II aimed the Lorentzian machinery at the absolute trace of the 14-dimensional (7,7) Dirac operator on the
     metric bundle. That object has no canonical definition.
   - Wherever a restricted object was built, it was the Euclidean answer times a phase, e.g. ζ_F = i ζ_E and a
     Feynman determinant with the Euclidean modulus.
   - No attempt reached the finite sector. The Higgs and Majorana signs were only ever computed with Euclidean positive
     traces, and the one Krein-graded finite supertrace vanishes identically.
2. **The finite Krein structure (check; B).**
   - In reading A every Majorana block commutes with χ₋ and every Dirac block anticommutes with it.
   - Hence D_L² = D_Maj² − D_Dir² + [D_Maj, D_Dir], whereas the Euclidean D_E² = D_Maj² + D_Dir² + {D_Maj, D_Dir}.
     Numerically, D_E² = −D_L² on each Dirac block and D_E² = +D_L² on the Majorana block, and the mixed spectrum
     differs.
3. **Consequences for the vacuum (B, C).**
   - Any physically healthy Lorentzian action puts the finite part in as ordinary Klein–Gordon masses. This covers the
     Feynman-induced action, Barrett's encoding with Hermitian D_F and γ_M² = −1, and the majorant. It then gives, order
     by order, the Euclidean local polynomial times one complex constant: Dang–Wrochna, arXiv:2012.00712, Thm 8.4, and
     D'Andrea–Kurkov–Lizzi, arXiv:1605.03231.
   - Ratios inside an order, such as η/α, cannot change. The Majorana orientation lock is therefore signature-blind.
   - The literal "Krein square" Tr F(D_L²) changes only the χ₋-odd (Dirac–Majorana) couplings. It would flip the
     portal, so the up-type doublet comes out lighter, but it leaves η/α = −4. It is also not a physical functional: it
     has complex eigenvalues, a Σ ghost, tachyonic PS → SM vectors and tachyonic ν_R poles.
   - Van den Dungen's Majorana Krein encoding (arXiv:1505.01939) is the only published analogue, and it has the same
     tachyonic defect.
4. **The literature (C).**
   - Rigorous Lorentzian spectral actions exist only for the wave or Klein–Gordon operator with a constant mass
     (Dang–Wrochna), for the squared Dirac operator without a zeroth-order term (Dang–Vasy–Wrochna, arXiv:2412.12714),
     and on de Sitter (Zeitoun, arXiv:2511.17359).
   - None includes a finite part.
   - Every NCG author who addresses the Lorentzian bosonic spectral action calls it open.
   - The only computed Lorentzian finite potential is Besnard–Brouder's Connes–Lott action (arXiv:2010.04960), which is
     not a spectral action.

## What a new attempt could decide (proposal; not yet a protocol)

- **U0, reading A's Lorentzian mass shell (hours).** Is the ν_R on a tachyonic shell in the literal Lorentzian product
  with the adopted fermion action? The records flagged this and never ran it (B §4). It is a consistency check of the
  construction's Lorentzian claim, independent of any bosonic action.
- **L1, the Lorentzian lock (a few days).** Take Dang–Wrochna's constant-mass theorem block by block in a healthy
  encoding. Show that, at each order, the finite potential is the Euclidean one times one complex constant, so η/α and
  the lock hold for the admissible (half-line) Lorentzian cutoff class. This closes the last open corner of the lock
  theorem ("the Lorentzian/Krein setting").
- **Expected outcome (all three reviews):** η/α = −4 survives. The Lorentzian route closes the orientation question
  rather than opening it. The one signature-dependent effect, the flipped Dirac–Majorana portal (the doublet type),
  appears only in an unphysical functional.

## Outcome (26 September 2026)

Both proposals were run under the frozen protocol `../../RESULTS_2026-09-26_lorentzian_spectral_action.md` (prefix
sha256 `2dd5b8b0…713c`). The results are appended there.

- **Job 1 (U0): TACHYONIC-ν.**
  - All controls pass.
  - In the literal product D = D_M ⊗ 1 + χ_M ⊗ D_L, with the adopted Grassmann J-bilinear, every quark and
    charged-lepton shell is physical, with exactly the Euclidean masses.
  - Every neutrino shell is non-real at all six points: tachyonic for M_R > 2m_D, light and heavy alike, and a complex
    pair below that.
  - The four alternative encodings each give up an axiom or the Majorana term (R1-1).
  - The Tr D⁴ Dirac–Majorana cross term has the opposite sign to the Euclidean one (R1-2).
- **Job 2 (L1): INCONCLUSIVE under the frozen rules.**
  - The cause is one sub-check of N1 (finite-difference F″ = f to 10⁻⁶), whose tolerance was unreachable with the
    quadrature's noise. A recorded diagnostic shows the tested property holds to 1.9 × 10⁻⁸.
  - Every other check passes, and the scan found 0 counterexamples in 90 000 rank-one-preferred cases.
  - The loophole (N3) lives only in the literal Krein square. There it is empty at the physical hierarchy and appears
    once m_R ≳ Λ/10.
- **So:**
  - The Lorentzian spectral action does not supply the vacuum orientation.
  - Reading A's Lorentzian product needs a repair, a product rule or real structure that keeps the Majorana term
    physical. That is a consistency problem in its own right.
  - The Euclidean results are unaffected.

## The repair (26 September 2026, frozen protocol `../../RESULTS_2026-09-26_reading_A_lorentzian_repair.md`)

- **Q1: UNIQUE REPAIR.**
  - Eight finite data were tested (J_F ∈ {J₊, J₋} × β_F ∈ {1, γ_F, χ₊, χ₋}), composed by the paper's own product rule.
  - Only (J₋, γ_F) has all four properties:
    - every menu element has physical shells;
    - the ν_R Majorana line is in the menu;
    - the particle kinetic metric is definite;
    - the Grassmann J-bilinear keeps its terms.
  - In reading A's menu, the tachyonic (Hermitian) part is exactly its 144-dimensional Majorana-type part.
- **Q2: REPAIR HEALTHY.**
  - The repaired operator is D_F = χ₊D_L, equivalent to Barrett's iD_E.
  - All checks A–H pass at Job 1's six points:
    - all 64 shells are real, equal to the Euclidean masses (the Euclidean seesaw);
    - the total signs are (+1, +1, −1, −1), (m,n) = (2,0);
    - there are Majorana–Weyl spinors (J² = +1);
    - the kinetic metric is definite on all of H₊;
    - the equalizers (24, 13, 40) and the fluctuation space (24) are unchanged.
- **What it costs.**
  - The total Krein form β_M ⊗ 1 is not uniform over Cl(7,7).
  - D_F's bidoublet is χ₊Γ(v), which acts on particles as Γ(v).
- **Recorded.**
  - With the adopted J and β, every Lorentz-invariant Majorana-type mass term is tachyonic (no-go).
  - The Grassmann reconstruction of thm:fermionic(b) keeps every term in the repaired datum (s_tot = −1). In the
    adopted datum it cancels the kinetic and Dirac terms (s_tot = +1).
- **Papers.** Reading A and the restatement were revised the same day to carry the repair.

## The lock rerun (26 September 2026, frozen protocol `../../RESULTS_2026-09-26_lorentzian_lock_rerun.md`)

- **What changed.** Job 2 was rerun with its finite-difference second-derivative sub-check replaced by an analytic
  one, and with a fresh seed for every verdict-bearing sample.
- **Controls.** They reproduce Job 2's recorded numbers bit for bit.
- **Verdict: LOCK HOLDS (Lorentzian).**
  - The two routes to F agree to 4.4 × 10⁻⁹.
  - The analytic second derivative agrees to 3.0 × 10⁻⁸.
  - The fresh scan finds 0 counterexamples in 90 000 rank-one-preferred cases.
  - The lock identity holds to 1.9 × 10⁻¹⁴.
- **Recorded.** The reflected-arena gap is 8 333 cases, again empty at the physical scale.
- **Consequence.** The "formally inconclusive" qualifier in both papers can be removed (a separate edit).
