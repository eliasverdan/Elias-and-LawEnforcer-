# A2: the parity→Hermitian M_d check — the transpose fork dissolves, and the reactor strain is convention-load (v94)

**Gate 385 - 2026-07-30**
**Certificate:** `scripts/385_parity_hermitian_md_check.py` (16/16)
**Addresses:** audit avenue **A2** (`PROGRAMME_AUDIT_2026-07-30.md`); the transpose/M_d-symmetric assumption of `rem:cabibbo-status` (G375's find); the Cabibbo↔Resolution-2 fork
**Paper edits:** resolution bracket in `rem:cabibbo-status`; scenario continuation in the reactor status bracket before `prop:cabibbo-reactor`

---

## The question

G375 exposed that `prop:cabibbo-reactor` needs θ_ℓ^{12} = θ_d^{12} (LEFT), while
M_ℓ = M_d^T delivers U_ℓ = V_dR\* (RIGHT) — reconciled only if M_d is
*symmetric*, i.e. the family-symmetric 16·16·H structure that Resolution 2
does not take. A2 asked whether the committed **parity** (the θ̄ = 0
machinery) supplies the alignment instead.

## Findings

**1. Above the Wilson-breaking scale: yes, exactly — via Hermiticity, not
symmetry.** The committed geometric parity σ (`thm:theta-phys`; script-138
core independently recomputed here: r = diag(−1,−1,−1,+1) anticommutes with
the Hodge star, swapping su(2)_L ↔ su(2)_R) sends Y ↦ Y† with Hermitian
fixed set. Hermitian M gives V_L = V_R up to column phases, so
θ_ℓ^{12} = θ_d^{12} follows **exactly** from M_ℓ = M_d^T (B1, 300 draws at
1e-10). The unstated "M_d symmetric" weakens to the **committed tree-level
"M_d Hermitian"** — no 16·16·H needed, hence **no conflict with the
brane-separated Resolution 2**. The fork, as recorded, dissolves at this
level.

**2. In the broken phase: the alignment is *derived*, not assumed.** A
masked generalised-permutation texture cannot stay Hermitian (that forces a
degenerate pair against m_s/m_d ≈ 20 — the Wilson line breaks σ in flavour
at O(1), exactly matching the committed "parity breaking by the Wilson line
at M_R"; and σ is antiunitary, so it Galois-conjugates the deck characters —
the Wilson line is σ-odd *structurally*). But the zero-(1,1)/GST block obeys
the **exact texture identity**

    tan θ_L · tan θ_R = m_d / m_s        (every L/R asymmetry A/B; 500 draws;
                                          survives 3×3 embedding to <2%)

so θ_ℓ = θ_d^R is **derived** from the transpose with no symmetry input, and
because the observed Cabibbo angle sits at the GST point (tan²θ_C ≈ m_d/m_s),
the L/R split is percent-level numerically.

**3. Strong CP is safe throughout.** Reality alone keeps arg det M ∈ {0, π}
on the masked texture (B3); the committed radiative bound (9×10⁻²²) covers
the complex feed. The feared Resolution-2 → strong-CP tension does **not**
materialise.

**4. The reactor strain is convention-load, not a robust 4.7σ.** Scenarios
at m_s/m_d = 20 (observed sin²θ₁₃ = 0.0220 ± 0.0007):

| evaluation | sin²θ₁₃ | strain |
|---|---|---|
| S1 committed left convention (θ_d^L = θ_C) | 0.0253 | **+4.7σ** |
| S2 derived right convention (θ_d^L = θ_C) | 0.0224 | **+0.6σ** |
| S3 GST-exact point, convention-free: ½·(m_d/m_s)/(1+m_d/m_s) | 0.0238 | +2.6σ |

S3 inverts on the observed θ₁₃ to **m_s/m_d = 21.7** — lattice-compatible
and consistent with the committed m_s/m_d = e^{S_eff}/9 anchor. Across
committed-compatible conventions and the lattice band m_s/m_d ∈ [17, 22] the
strain ranges +12σ to −5σ and vanishes inside it. Caveats recorded: the
result is sharply m_s/m_d-sensitive (the relation becomes an m_s/m_d
*measurement*), and `rem:CKM-split`'s 12.1° down-split is a decomposition
obtained by inverting θ₁₃ — it must not be double-counted as independent
evidence.

## Status changes

- `rem:cabibbo-status`: resolution bracket added — the transpose assumption
  is discharged (Hermitian above breaking; derived-R + GST-point at texture
  level); the Cabibbo ↔ Resolution-2 fork is **closed**.
- Reactor status bracket: scenario table added; the 4.7σ figure requalified
  as the left-convention evaluation; **promotion of the right-convention
  evaluation to the committed statement of `prop:cabibbo-reactor` is an
  author decision, recorded as pending** — it would convert the reactor
  relation into a sharp m_s/m_d cross-check.
- The A2 avenue of the 2026-07-30 audit is **executed**. The audit's warning
  scenario (parity broken ⟹ strong-CP conditionality) is refuted (finding 3).
