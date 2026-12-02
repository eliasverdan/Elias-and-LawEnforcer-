/**
 * Paper 4 (Zenodo v1, 11 Oct 2026, doi:10.5281/zenodo.23300856): "Fermions and CP on Elliptic de Sitter Space" (Peacock & Hall).
 * Numbering as in papers/4_fermions_cp/fermions_cp.tex:
 *   Prop. 1 Pin structures; Prop. 2 Dirac spectrum and η; Prop. 3 the sum is required;
 *   Prop. 4 phases and the weight; Prop. 5 RP⁴ with SM fermions; Prop. 6 identification on dS;
 *   Prop. 7 Principle O requires CP; Prop. 8 when CP breaks; Table 1 inputs.
 * Every number below is reproduced by the observatory (checked 10 Oct) or quoted from the paper.
 */

import { M_PL_GEV, U0_OVER_MPL4 } from "./constants";

/** Weyl fermions of the SM without ν_R (3 generations × 15). Prop. 5: ν = 45 + ℓ. */
export const SM_WEYL = 45;

/** Dirac multiplicity on S⁴ for eigenvalue ±(k+2): d_k = ⅔(k+1)(k+2)(k+3) (Camporesi–Higuchi). */
export function diracMultiplicity(k: number): number {
  return (2 * (k + 1) * (k + 2) * (k + 3)) / 3;
}

/**
 * Prop. 5: gauge-invariant weight of RP⁴ with SM content, ½(Z₊+Z₋) = X cos(π(ν−2K)/16), ν = 45 + ℓ.
 * Returns the cosine factor.
 */
export function pinWeight(ell: number, K: number): number {
  return Math.cos((Math.PI * (SM_WEYL + ell - 2 * K)) / 16);
}

/** Prop. 5(i): for ℓ even, |cos| ≥ cos(7π/16) ≈ 0.195. */
export const PIN_WEIGHT_FLOOR = Math.cos((7 * Math.PI) / 16);

/** Prop. 8(iv): lower edge of v_CP (walls outside our horizon), GeV, by η. */
export const VCP_LOWER_TABLE = [
  { eta: 1e-5, v: 4.9e14 },
  { eta: 1e-4, v: 4.9e14 },
  { eta: 1e-3, v: 5.5e14 },
  { eta: 2e-3, v: 6.5e14 },
] as const;

/** Log–log interpolation of the lower edge; clamped outside the scanned range. */
export function vcpLower(eta: number): number {
  const T = VCP_LOWER_TABLE;
  if (eta <= T[0].eta) return T[0].v;
  if (eta >= T[T.length - 1].eta) return T[T.length - 1].v;
  for (let i = 0; i < T.length - 1; i++) {
    const a = T[i], b = T[i + 1];
    if (eta <= b.eta) {
      const t = (Math.log(eta) - Math.log(a.eta)) / (Math.log(b.eta) - Math.log(a.eta));
      return Math.exp(Math.log(a.v) + t * (Math.log(b.v) - Math.log(a.v)));
    }
  }
  return T[T.length - 1].v;
}

/** Prop. 8(v): the plateau survives only if v_CP ≪ (4U₀/λ)^¼, U₀ = M⁴/16β. GeV. */
export function vcpUpper(lambda: number): number {
  return Math.pow((4 * U0_OVER_MPL4) / lambda, 0.25) * M_PL_GEV;
}

/** v_CP = (|κ|/λ)^½ Φ_v with Φ_v = M/√η, so |κ|/λ = (v_CP √η / M)². */
export function kappaOverLambda(vcp: number, eta: number): number {
  const r = (vcp * Math.sqrt(eta)) / M_PL_GEV;
  return r * r;
}

/** Strong-CP bounds from |θ̄| ≲ 10⁻¹⁰ (neutron EDM): c_σ ≲ 10⁻¹⁰ M/v_CP, c_Φ ≲ 10⁻¹⁰ √η. */
export const THETA_BAR_BOUND = 1e-10;
export const cSigmaBound = (vcp: number) => (THETA_BAR_BOUND * M_PL_GEV) / vcp;
export const cPhiBound = (eta: number) => THETA_BAR_BOUND * Math.sqrt(eta);

/** Scales quoted in the paper (GeV). */
export const T_MAX_GEV = 5e11;          // peak plasma temperature at the conformal benchmark (≲ 5×10¹¹; 2×10¹² at minimal coupling)
export const SEESAW_MN_GEV = 6e14;      // heaviest M_N for an O(1) Dirac Yukawa (atmospheric mass)
export const J_MEASURED = 3.1e-5;       // Jarlskog invariant (PDG 2024)

/**
 * §8 baryogenesis at the adopted conformal Higgs coupling: reheating and leptogenesis are one process (φ → N₁N₁,
 * N₁ → ℓH), and the observed asymmetry fixes M₁, the width, T_rh and N*. Paper 4 v1, §8.
 */
export const CONFORMAL_LEPTO = [
  { case: "maximal CP asymmetry", M1: "7×10¹¹", Trh: "8×10⁷", Nstar: "49.8" },
  { case: "asymmetry ten times smaller", M1: "2.2×10¹²", Trh: "2.4×10⁸", Nstar: "50.2" },
  { case: "with a trace-anomaly channel (BR 0.3–0.7)", M1: "0.9–2.4×10¹²", Trh: "—", Nstar: "49.8–50.3" },
] as const;

/** §8: hierarchical thermal leptogenesis margins away from the conformal value (v1's ξ_H = 0 and the Higgs window). */
export const LEPTOGENESIS_TABLE = [
  { xiH: "0 (paper 3 v1)", Trh: "5×10⁹", margin: 1.1,  note: "M₁ ≈ (0.6–1)×10¹⁰ GeV only; Higgs unsafe" },
  { xiH: "−0.06",        Trh: "—",       margin: 0.72, note: "flavour effects raise it only to 0.76" },
  { xiH: "−0.3",         Trh: "4×10⁹",   margin: 0.9,  note: "Higgs window (alternative)" },
  { xiH: "−0.4",         Trh: "7×10⁹",   margin: 1.6,  note: "Higgs window (alternative)" },
  { xiH: "−0.5",         Trh: "1.0×10¹⁰", margin: 2.2, note: "Higgs window (alternative)" },
] as const;

/** Table 1 of the paper, condensed. */
export const PAPER4_INPUTS = [
  { status: "Derived here", item: "Pin⁺ with two structures related by the twist; spectrum and η = ∓¼; the sum over structures; the weight; the SM weight up to counterterms; the Lorentzian identification; a CP-invariant action; the conditions on CP breaking" },
  { status: "Content", item: "Fermion content, number ℓ of light ν_R, the Pin⁺ counterterm K" },
  { status: "Assumed", item: "Reflection-positive counterterms; no global anomaly from gauging CP (Yonekura, via SU(5) or Spin(10)); the 17σ Higgs-safety criterion; maximal CP asymmetry in leptogenesis; the conformal ξ_H = −1/6, safe for m_t ≤ 172.4 GeV (window −0.3 to −0.5 the alternative); N₁'s mass from Φ_v for reheating" },
  { status: "Departures", item: "Portal κ < 0 and the size of |κ|/λ; the bounds on c_σ and c_Φ" },
  { status: "Measured", item: "J; the bound on θ̄; the neutrino mass scale; m_t, m_h, α_s through the running Higgs quartic" },
  { status: "Out of scope", item: "Full Nelson–Barr model and loop corrections to θ̄; the global vacuum; the baryon density beyond feasibility; instanton sectors" },
] as const;
