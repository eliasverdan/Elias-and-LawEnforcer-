# The Cabibbo–reactor relation promoted to the right convention: strain → 0.05% concordance (v94)

**Gate 386 - 2026-07-30**
**Certificate:** `scripts/386_cabibbo_reactor_promotion_verify.py` (13/13)
**Decision:** author (2026-07-30) — promote the right-convention evaluation of gate 385 into `prop:cabibbo-reactor`
**Follows:** gate 385 (`PARITY_HERMITIAN_MD_GATE_v94.md`)

---

## What was promoted

`prop:cabibbo-reactor` is restated in **right-convention form**:

- **Relation** (`eq:theta13-formula`):
  sin²θ₁₃ = ½ sin²θ_ℓ^{12}, with **tan θ_ℓ^{12} = (m_d/m_s)/tan θ_d^{12}** —
  θ_ℓ = θ_d^R derived from M_ℓ = M_d^T via the exact zero-(1,1) texture
  identity tan θ_L·tan θ_R = m_d/m_s (gate 385). No symmetry assumption.
- **Evaluation** (`eq:theta13-Cabibbo`): at the GST point the relation takes
  the convention-free form **sin²θ₁₃ = 1/(2(1+m_s/m_d)) = 0.0219895** at the
  *derived* r_ds = 180·e^{1/12}/9 = **21.7381** (the committed A₄-threshold
  value, `eq:a4-threshold-factor`), against the observed 0.0220 ± 0.0007.
- **Inversion:** the observed angle requires m_s/m_d = **21.7273** — a
  **0.05% concordance** with the derived value. The reactor relation now
  functions as a sharp m_s/m_d cross-check.

## Why this is a harmonisation, not a new claim

The monolith's own Schur/A₄ chain had already committed exactly these
numbers: `eq:gst-angle-schur` carries sin²θ₁₃ = 1/(2(1+m_s/m_d)); the
A₄-threshold proposition derives η_{A₄} = e^{1/12} sending 9·m_s/m_d = 180
to 195.64 and **predicts sin²θ₁₃ = 0.0219895**; and the determinant-placement
results table lists r_ds prediction 21.7381 vs target 21.7273 and
sin²θ₁₃ = 0.0219895 vs 0.0220. Only `prop:cabibbo-reactor`'s own statement
(½V_us² = 0.0255) and its satellites still carried the left-convention
figure — the source of the "16% overshoot / 4.7σ strain" narrative that
G375 measured. The promotion aligns the proposition with its companion
chain; the strain is resolved as **convention load**.

## Propagation (all sites verified by the certificate)

| site | change |
|---|---|
| `prop:cabibbo-reactor` | restated; superseded left-convention evaluation retained in a bracketed note |
| proof, Step 2 | now derives U_ℓ = V_dR\* from the transpose and carries the texture identity; recovery line matches |
| Numerical evaluation | promoted numbers + cross-check reading; the down/up split of θ_C is now fixed forward by the A₄/GST chain (θ_d = 12.105°, θ_d/θ_C = 0.928), and θ₁₃ no longer determines it |
| `rem:CKM-split` | promotion note: at the GST point θ_d^R = θ_d^L = 12.1°, so the 93%/7% split conclusion is unchanged — its input is now the forward θ_d |
| reactor status bracket | former "4.7σ strain" requalified; decision recorded |
| early summary (§ overview) | promoted figure (0.0220 matching observed; 0.025 superseded) |
| global | no live left-convention evaluation remains (V9: both residual "0.0255" occurrences sit in supersession contexts) |

## Net effect on the claim surface

- The reactor sector moves from *quantified strain* (+4.7σ, escapes closed)
  to *forward agreement* (+0.0σ at the derived r_ds) **plus** a new sharp
  falsifiable: the m_s/m_d cross-check (0.05% concordance today; a lattice
  determination of m_s/m_d outside ~21.7 ± the θ₁₃-error band would break
  it).
- The θ_ℓ anchor's role changes: the relation's inputs are now
  (θ_d^{12} forward from the A₄/GST chain; m_s/m_d derived), not the
  |V_us| import.
- Sensitivity caveat retained from gate 385: the evaluation is sharply
  m_s/m_d-dependent — that is what makes the cross-check sharp.

Monolith rebuilt after the promotion (see build log; page count in the
audit postscript). The Y14 clean-room suite completed **twice** today at
**412/412 PASS** on the rebuilt package (sha `1d013c48…31a9af`).
