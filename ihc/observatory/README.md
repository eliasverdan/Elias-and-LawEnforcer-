# IHC Observatory (v2)

Mathematical observatory for **Gauged Scale-Invariant Gravity on Elliptic de Sitter Space**,
grounded in the five IHC papers by Peacock & Hall (2026). Live at
https://eliasverdan.github.io/IHC-Inverted-Hypersphere-Cosmology-/

This is a clean rebuild of the observatory — no legacy φ-shell or BAO-atlas content from earlier
IHC framework versions. Every panel, equation and number is anchored to a theorem, proposition
or table in the current papers, or to a test log in this repository.

## Papers

| # | Title | Version | DOI (all versions) | Key results in the observatory |
|---|-------|---------|--------------------|-------------------------------|
| 1 | Elliptic de Sitter Space as the Dominant Non-Orientable No-Boundary Geometry | revised (November 2026), journal submission pending | 10.5281/zenodo.22962616 | RP4 = S4/Z₂ topology; no-boundary saddle |
| 2 | Gauged Scale Invariance and the Induced Planck Mass on Elliptic de Sitter Space | v2, 11 Oct 2026 | 10.5281/zenodo.23119541 | Lemma 1 (sectors); Theorem 1 (Λ/M²_Pl = 1/16β); Prop. 3 (actions, selection); Prop. 4 (spectrum); Table 3 (ζ(0)) |
| 3 | Inflation from the Twisted Sector of Gauged Scale-Invariant Gravity on Elliptic de Sitter Space | v2, 11 Oct 2026 | 10.5281/zenodo.23196318 | Props. 1, 3–5 (potential, start, plateau); Table 1 (spectra); Prop. 6 and §6 (reheating); Prop. 7 (dark matter); Table 2 (data) |
| 4 | Fermions and CP on Elliptic de Sitter Space | v1, 11 Oct 2026 | 10.5281/zenodo.23300856 | Props. 1–2 (Pin⁺, spectrum, η); Props. 3–5 (weight with SM fermions); Props. 6–8 (identification, CP, when CP breaks); §5 (Higgs); §8 (baryogenesis) |
| 5 | The Vacuum Energy of Elliptic de Sitter Space and the Framework Against Cosmological Data | v1, 11 Oct 2026 | 10.5281/zenodo.23300994 | Props. 1–3 (constant of integration, flat prior, patch measure); Tables 1–11 (prediction, fits, n_s anatomy, predictions) |

## Eight tabs

| Tab | Content | Paper reference |
|--------|---------|----------------|
| **RP4 Geometry** | S4 → RP4 antipodal quotient; H₊/H₋ sector split; 3D visualisation | Paper 1; Paper 2 Lemma 1 |
| **No-Boundary Selection** | I[S4] vs I[RP4] (e^−I alone favours S4); Principle O; Theorem 1 | Paper 1 §5–6; Paper 2 Prop. 3 |
| **Weyl Gauge Lab** | Scale-invariant action; Λ/M²_Pl; m_ω(Φ) and m_ω/H at horizon exit; K(Φ); spectrum and ζ(0) | Paper 2 Thm 1, Prop. 4; Paper 3 Prop. 1 |
| **Inflaton & CMB** | U(φ) with φ*, φ_end, φ_v; live slow-roll n_s, r; Table 1; CMB comparison (benchmark and alternative); reheating through N₁; ξ_H explorer | Paper 3 v2 Props. 1–6, Tables 1–2 |
| **Dark Matter** | Stability and its condition; non-thermal production; Ω h² vs q/√η and T_rh; inputs | Paper 3 v2 Prop. 7, Table 3 |
| **Matter & CP** | Pin⁺ structures s± in the scene; Dirac spectrum and η = ∓¼; weight explorer cos(π(ν−2K)/16) over ℓ and K; θ ∈ {0, π}; v_CP window with λ and η; baryogenesis at the conformal coupling | Paper 4 Props. 1–8, §8, Table 1 |
| **Vacuum & Data** | w = −1 from a constant of integration; flat prior; ρ_Λ prediction by delay (scene) and the t_obs² scaling; N* explorer; joint fits, late universe, thawing, n_s anatomy, the two Higgs couplings, the N* the data want; predictions and falsification | Paper 5 Props. 1–3, Tables 1–11 |
| **Derivation Chain** | all 41 links from Principle O to the data, filterable by status, each with its paper reference, script and a link to the tab that shows it; what enters from outside; open links and queued corrections. Generated from `audit/derivation_chain.md` by `scripts/build_chain.py` | Papers 1–5 |

## Predictions at a glance

Benchmark: Higgs at the conformal coupling ξ_H = −1/6 (an adopted input), reheating through N₁. Alternative in
brackets: the Higgs window ξ_H ≈ −0.3 to −0.5 (paper 3 v1's point).

```
n_s  = 0.9615 (0.9624)   Planck PR4 0.0σ; P-ACT 2.6σ; P-ACT + DESI 4.1σ (fresh run, 11 Oct)
r    = 4.3×10⁻³ (4.1×10⁻³)
α_s  = −7×10⁻⁴
N*   ≃ 50.0, 49.8–50.3 (51.2)   fixed by reheating, not a free parameter
m_ω  ≈ 7×10¹³ GeV, 6.7–7.5 (9.3×10¹³)   Weyl-vector dark matter, stable if (Φ/√F)·W·B is absent
w    = −1 exactly;  log10 ρ_Λ/M_P⁴ = −121.2 (+1.1, −1.4) given Λ > 0
GW background suppressed above 2–8 Hz (110–270 Hz)
q/√η ≈ 5.8×10⁻⁵ (from Ω_DM, ∝ T_rh),  β ≈ 4.6×10⁸ (from A_s),  M₁ ≈ 0.7–2.4×10¹² GeV (from the baryon asymmetry)
```

## Install & run

```bash
npm install
npm run dev        # http://localhost:5173
```

## Build (static)

```bash
npm run build      # → dist/
```

For GitHub Pages deployment:
```bash
VITE_BASE_PATH=/ihc-inverted-hypersphere-cosmology-/observatory/ npm run build
```

## Tech stack

- React 18 + Vite + TypeScript
- Three.js via @react-three/fiber + @react-three/drei (3D RP4 scene)
- Zustand (state)
- Tailwind CSS v3 (styling)
- KaTeX (equations)
- No backend, no secrets, no database — static GitHub Pages compatible

## 3D scenes (10 Oct 2026)

Each tab has its own scene (`src/visual/scenes/`):

| Tab | Scene |
|---|---|
| RP⁴ | RP² = S²/ℤ₂ (one dimension down): x and −x on a diameter, twisted harmonic f(−x) = −f(x), a frame walked from x to −x arrives mirrored (non-orientability), fundamental-domain toggle |
| Saddle | S⁴ (orientable, excluded by Principle O) beside RP⁴ (half the volume); actions at the current β |
| Weyl | untwisted standing massive mode as tangent arrows; colour m_ω(q, φ), wavelength and pace m_ω/H = √(72β)·q |
| Inflaton & CMB | U(φ) in 3D, two balls rolling to ±φ_v (Φ(−t) = −Φ(t)), φ*, end, vacuum, observable window |
| Dark Matter | relic particles in a comoving box (count ∝ Ω h²) and a log gauge against 0.120 |
| Vacuum & Data | predicted distribution of log ρ_Λ (flat prior × patch measure, given Λ > 0) against the observed −120.2, with the t_obs² scaling marker |
| Derivation Chain | the links as beads on a thread from principles to data, coloured by status; click to select |
| Matter & CP | phasor wheel: Z± = |Z|e^(∓iθ) and their average, the weight; Möbius band for the orientation bundle |

### Refreshing the derivation chain

After editing `audit/derivation_chain.md`, run `python3 scripts/build_chain.py` from this folder; it rewrites
`src/data/derivationChain.ts`. Links map to tabs through the `TAB` table at the top of the script.

### ξ_H explorer

The reheating panel on the Inflaton tab has a ξ_H slider. The conformal value −1/6 is adopted (11 Oct) as an input;
the framework derives only ξ_H < 0 (`code/twisted_inflaton_tests/xi_H_derivation_test.log`). Away from −1/6 it uses
T_rh ∝ |1+6ξ_H| and N* = 51.2 + (1/6) ln(1+6ξ_H)², with Higgs-safety verdicts from the robustness tests and the
window (−0.3 to −0.5) as the alternative (`notes/conformal_higgs_note_2026-10-09.md`).
