# Joint question 7: twisted-hilltop start for a left–right-odd, low-scale inflaton (3 Dec 2026)

**Status: FAIL** (the frozen label of the protocol). Not yet refereed. Protocol, scripts, logs and the one deviation (D1) are in
`shared/code/q7_twisted_hilltop_2026-12-03/`; the full results are appended to its `PROTOCOL.md`.

## In short

- **Question.** LawEnforcer's K1 history needs a small-field hilltop inflaton (m_φ = 1.35×10¹⁰ GeV, H_inf ≤ 3.15×10⁹ GeV for
  his light Higgs). On elliptic de Sitter a left–right-odd scalar is twisted (reply §4.1), so it starts at the top
  (IHC paper 3, Prop. 1), which removes the hilltop's initial-condition problem. Does such a field meet K1 and the CMB?
- **Answer: no, because of the spectral index.** Every shape in the frozen family gives n_s ≤ 0.945 (N* = 42–50 at these
  scales), below both P-ACT-LB (2σ edge 0.9675) and Planck 2018 (0.9565). With K1's inflaton mass imposed exactly,
  n_s ≤ 0.934 (ξ = 0) or ≤ 0.668 (ξ = 1/6, LawEnforcer's convention). K1's Higgs bound itself is met with room.
- **The reason is structural.** The twisted start puts the start of the roll at φ = 0, so the curvature there is zero or
  negative, and a negative curvature only reddens a small-field hilltop. A positive curvature at φ = 0, which would blue
  it, makes φ = 0 a minimum the field never leaves (Hawking–Moss exponent ≥ 3×10⁸). The conformal coupling ξ = 1/6
  adds +2H² at the top and makes things worse.
- **Beyond the family** (estimate): flatter tops or a Starobinsky-type plateau reach at most about 1 − 2/N* ≈ 0.957 at
  these N*, at Planck's 2σ edge and more than 5σ below P-ACT-LB.

## What it means for each side

- **LawEnforcer:** the twisted start does not supply K1's small-field inflaton. K1's other rescues (DISPOSITIONS_VC F1,
  Check IH: a different ξ for the doublets or for D5, or a larger matched Higgs quartic) are untouched by this test.
- **IHC:** nothing changes for paper 3, whose inflaton runs at H ≈ 1.6×10¹³ GeV with N* ≈ 50. The same plateau at
  K1's scale would give n_s ≈ 0.957.

## Not tested

- Setting II: IHC's inflaton and the left–right-odd field both present. CMB scales would leave during the high-scale
  stage, and K1's Higgs bound would then have to be rechecked at H ≈ 1.6×10¹³ GeV. This connects to joint question 1.
- Exact Mukhanov–Sasaki spectra (first-order slow roll here); the identity of the left–right-odd field in the
  Pati–Salam content; domain walls.
