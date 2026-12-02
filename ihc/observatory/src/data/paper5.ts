/**
 * Paper 5 (Zenodo v1, 11 Oct 2026, doi:10.5281/zenodo.23300994): "The Vacuum Energy of Elliptic de Sitter Space and the Framework Against
 * Cosmological Data" (Peacock & Hall). Numbering as in papers/5_vacuum_energy_data/vacuum_energy_data.tex:
 *   Prop. 1 Weyl-invariant unimodular term; Prop. 2 flat prior; Prop. 3 only observer-local measures;
 *   Table 1 prediction; Table 2 other routes; Table 3 inputs; Table 4 CMB; Table 5 late universe;
 *   Table 6 joint fits; Table 7 thawing; Table 8 n_s cost with w0wa; Table 9 likelihood split;
 *   Table 10 levers on n_s; Table 11 predictions.
 * Formulas below were re-run against the paper (10–11 Oct): −121.3 at 10 Gyr; n_s(N*) rows.
 */

import { M_PL_GEV } from "./constants";

/** Table 1: predicted log10 ρ_Λ/M_P⁴ given Λ > 0 (median, 68% range), by delay from star formation to observers. */
export const RHO_PREDICTION = [
  { delay: "0 (entropy production)", x: "0.32–0.39", median: -120.6, lo: -122.2, hi: -119.5, quantile: "0.63–0.65" },
  { delay: "2 Gyr",                  x: "0.12–0.15", median: -121.0, lo: -122.4, hi: -119.9, quantile: "0.78–0.79" },
  { delay: "5 Gyr",                  x: "0.05–0.07", median: -121.3, lo: -122.7, hi: -120.3, quantile: "0.88–0.89" },
  { delay: "8 Gyr",                  x: "0.03–0.04", median: -121.6, lo: -122.9, hi: -120.5, quantile: "0.93–0.94" },
  { delay: "log-normal (5 Gyr, 0.5 dex)", x: "0.07–0.09", median: -121.2, lo: -122.6, hi: -120.1, quantile: "0.82–0.84" },
] as const;
export const RHO_BEST_ROW = 4;            // the paper's best single estimate: −121.2 (+1.1, −1.4)
export const RHO_OBSERVED_LOG = -120.2;

/** Eq. (scaling): ρ_Λ/M_P⁴ = 3h²(t_P/t_obs)², h = H_Λ t_obs = 0.148, t_P = 1/M_P (reduced). */
export const H_SCALING = 0.148;
const HBAR_GEV_S = 6.582e-25;
const GYR_S = 3.156e16;
export function rhoScalingLog(tObsGyr: number): number {
  const tP = HBAR_GEV_S / M_PL_GEV;
  return Math.log10(3 * H_SCALING * H_SCALING * Math.pow(tP / (tObsGyr * GYR_S), 2));
}

/** Eq. (spectra): calibrated on the exact MS spectra at N* = 51.2 (η → 0), evaluated at the benchmark N* = 50.0. */
export const nsOfN = (N: number) => 1 - 2 / (N + 1.95);
export const rOfN = (N: number) => 12 / Math.pow(N + 3.15, 2);
export const asOfN = (N: number) => -2 / Math.pow(N + 1.95, 2);

/** N* markers (Paper 3 Prop. 6 table; Paper 5 Table 10). */
export const NSTAR_MARKS = [
  { N: 42.0, label: "BBN limit", color: "#94a3b8" },
  { N: 50.0, label: "benchmark 50.0", color: "#f472b6" },
  { N: 51.2, label: "window 51.2", color: "#c084fc" },
  { N: 55.6, label: "instant reheating (cap)", color: "#f59e0b" },
] as const;

/** n_s bands from the ΛCDM profiles (Tables 4 and 6). */
export const NS_BANDS = [
  { label: "PR4",            ns: 0.9635, sigma: 0.0037, color: "#10b981" },
  { label: "P-ACT",          ns: 0.9709, sigma: 0.0037, color: "#f97316" },
  { label: "P-ACT + DESI",   ns: 0.9753, sigma: 0.0034, color: "#f87171" },
] as const;

/** Table 5: late universe from the CMB with no free parameter — pulls, framework / ΛCDM (fresh run). */
export const LATE_TABLE = [
  { data: "DESI DR2 BAO (13)",    PR4: ["2.7", "2.2"], PR4L: ["2.8", "2.4"], PACT: ["3.6", "2.0"] },
  { data: "SDSS/eBOSS BAO (15)",  PR4: ["0.8", "0.8"], PR4L: ["0.8", "0.8"], PACT: ["1.2", "0.6"] },
  { data: "Pantheon+ (1590)",     PR4: ["0.9", "0.9"], PR4L: ["0.9", "0.8"], PACT: ["0.6", "1.1"] },
  { data: "Union3 (22)",          PR4: ["1.5", "1.5"], PR4L: ["1.5", "1.5"], PACT: ["1.3", "1.6"] },
  { data: "DES-Y5 (1829)",        PR4: ["2.1", "2.1"], PR4L: ["2.1", "2.0"], PACT: ["1.8", "2.3"] },
  { data: "DES-Dovekie (1820)",   PR4: ["0.9", "1.0"], PR4L: ["0.9", "0.9"], PACT: ["0.7", "1.2"] },
] as const;

/** Table 6: joint fits, framework (n_s fixed, w = −1) vs ΛCDM; alt = the alternative's pull; last: vs w0waCDM. */
export const JOINT_TABLE = [
  { data: "PR4 + DESI",               ns: "0.9674 ± 0.0034", dchi2: "+2.9",  pull: "1.7σ", alt: "1.5σ", w0wa: "2.9σ" },
  { data: "PR4 + ACT lensing + DESI", ns: "0.9681 ± 0.0034", dchi2: "+4.0",  pull: "2.0σ", alt: "1.8σ", w0wa: "3.1σ" },
  { data: "PR4 + DESI + Pantheon+",   ns: "0.967",           dchi2: "+3.2",  pull: "1.8σ", alt: "1.4σ", w0wa: "2.8σ" },
  { data: "PR4 + DESI + Union3",      ns: "0.966",           dchi2: "+2.4",  pull: "1.6σ", alt: "1.3σ", w0wa: "3.7σ" },
  { data: "PR4 + DESI + DES-Y5",      ns: "0.966",           dchi2: "+2.4",  pull: "1.6σ", alt: "1.1σ", w0wa: "4.1σ" },
  { data: "PR4 + DESI + DES-Dovekie", ns: "0.965",           dchi2: "+1.3",  pull: "1.1σ", alt: "0.4σ", w0wa: "3.3σ" },
  { data: "P-ACT + DESI",             ns: "0.9753 ± 0.0034", dchi2: "+17.1", pull: "4.1σ", alt: "3.9σ", w0wa: "4.4σ" },
  { data: "P-ACT-LB (ACT lensing)",   ns: "0.9753 ± 0.0033", dchi2: "+17.4", pull: "4.2σ", alt: "3.9σ", w0wa: "4.5σ" },
  { data: "P-ACT + DESI + DES-Y5",    ns: "0.9745",          dchi2: "+15.1", pull: "3.9σ", alt: "3.6σ", w0wa: "5.2σ" },
] as const;

/** Table 7: thawing quintessence (w ≥ −1). */
export const THAW_TABLE = [
  { data: "PR4 + DESI",               thaw: "0.0σ", w0: "−1.00", w0wa: "2.9σ", fvt: "1.4σ" },
  { data: "PR4 + ACT lensing + DESI", thaw: "0.2σ", w0: "−1.00", w0wa: "2.8σ", fvt: "1.7σ" },
  { data: "PR4 + DESI + Pantheon+",   thaw: "1.1σ", w0: "−0.96", w0wa: "2.7σ", fvt: "1.8σ" },
  { data: "PR4 + DESI + Union3",      thaw: "1.5σ", w0: "−0.93", w0wa: "3.7σ", fvt: "1.8σ" },
  { data: "PR4 + DESI + DES-Y5",      thaw: "2.8σ", w0: "−0.91", w0wa: "4.1σ", fvt: "2.9σ" },
  { data: "PR4 + DESI + DES-Dovekie", thaw: "1.5σ", w0: "−0.95", w0wa: "3.4σ", fvt: "1.5σ" },
  { data: "P-ACT + DESI",             thaw: "0.1σ", w0: "−1.00", w0wa: "2.4σ", fvt: "3.9σ" },
  { data: "P-ACT + DESI + DES-Y5",    thaw: "2.9σ", w0: "−0.90", w0wa: "4.0σ", fvt: "4.6σ" },
] as const;

/** Table 8: the framework's n_s cost with w = −1 and with w0, wa free. */
export const NS_COST_TABLE = [
  { data: "PR4 + DESI",            fixed: "+2.9 (1.7σ)",  free: "+0.5 (0.7σ)",  ns: "0.967 / 0.964" },
  { data: "PR4 + DESI + DES-Y5",   fixed: "+2.4 (1.6σ)",  free: "+0.4 (0.6σ)",  ns: "0.966 / 0.964" },
  { data: "P-ACT + DESI",          fixed: "+17.1 (4.1σ)", free: "+9.9 (3.2σ)",  ns: "0.975 / 0.972" },
  { data: "P-ACT + DESI + DES-Y5", fixed: "+15.1 (3.9σ)", free: "+11.1 (3.3σ)", ns: "0.9745 / 0.973" },
] as const;

/** Table 9: Δχ² by likelihood (against the direct ΛCDM fits). */
export const SPLIT_TABLE = [
  { lik: "ACT DR6",                     pact: "+2.84", p4act: "+4.43", pr4: "—" },
  { lik: "Planck low-ℓ TT (ℓ < 30)",    pact: "+1.85", p4act: "+2.33", pr4: "+0.03" },
  { lik: "Planck high-ℓ (cut / full)",  pact: "+1.37", p4act: "+1.14", pr4: "−0.39" },
  { lik: "Lensing",                     pact: "+0.49", p4act: "−0.25", pr4: "−0.06" },
  { lik: "Low-ℓ EE",                    pact: "−0.13", p4act: "−0.64", pr4: "+0.15" },
  { lik: "Gaussian priors",             pact: "+0.20", p4act: "+1.14", pr4: "−0.02" },
  { lik: "Total",                       pact: "+6.6",  p4act: "+8.2",  pr4: "−0.3" },
] as const;

/** N* the data would prefer with any reheating history (fresh-run note, 11 Oct). */
export const NSTAR_PREFERRED = [
  { data: "Planck PR4", N: 51.6 }, { data: "PR4 + DESI", N: 59.7 },
  { data: "P-ACT", N: 66.5 }, { data: "P-ACT + DESI", N: 77.9 },
] as const;

/** §8.3: the two Higgs couplings — where the conformal point's extra cost reaches the data (fresh-run note). */
export const HIGGS_ROUTES = [
  { route: "Low-ℓ TT (ℓ < 30), the large-scale deficit", eff: "+0.15 to +0.3 in every combination, Planck alone included: a redder tilt adds power where Planck sees a deficit" },
  { route: "DESI, through the matter density", eff: "+0.4 to +0.6 when DESI is included (slightly higher ω_c), falling to +0.1–0.3 with w₀, w_a free" },
  { route: "The damping tail (high ℓ)", eff: "Planck CamSpec alone favours the benchmark (−0.9); ACT and Planck's cut high-ℓ part favour the alternative (+0.3 to +1.0)" },
] as const;

/** Table 10: elements of the framework and their effect on n_s. */
export const LEVERS = [
  { el: "Reheating (N*)", eff: "dN*/dlnΓ = 1/6; through N₁ at the conformal coupling N* = 49.8–50.3, the window 51.1–51.4; instantaneous reheating caps N* at 55.6, n_s = 0.9652 (3.0σ for P-ACT + DESI)" },
  { el: "Departure η", eff: "η > 0 lowers n_s" },
  { el: "Plateau shape", eff: "α = 1 fixed by the Weyl-vector mass; n_s at fixed N* nearly α-independent" },
  { el: "CP-odd scalar (paper 4)", eff: "its quartic shifts n_s by ≤ +0.0009 even far outside its allowed range" },
  { el: "The twist", eff: "ζ = HδΦ/Φ̇ is untwisted; at least 1,200 e-folds separate the hilltop from the observable ones" },
  { el: "Parity-odd fRR̃", eff: "vanishes on FRW; acts on tensors only" },
] as const;

/** Table 2: other routes to the vacuum energy. */
export const ROUTES = [
  { route: "Self-adjusting scalar", out: "Closed: Weinberg's no-go; the would-be dilaton is the longitudinal Weyl vector" },
  { route: "Degravitation, massive gravity", out: "Closed by Principle S: each needs a dimensionful IR scale" },
  { route: "Sequestering", out: "Closed: under Weyl invariance the trace vanishes on shell; the global variable is pure gauge" },
  { route: "Four-form flux", out: "Only a twisted four-form carries flux on RP⁴; spacing needs a charge ≲ 10⁻⁸⁹, or 60–230 fluxes" },
] as const;

/** Table 11: predictions and what tests them. */
export const PREDICTIONS = [
  { q: "n_s", p: "0.9615 (0.9614–0.9617; alternative 0.9624)", t: "Simons Observatory σ(n_s) ≈ 0.002: a central 0.971 would exclude both at ≳ 4σ" },
  { q: "r", p: "4.3×10⁻³ (alternative 4.1×10⁻³)", t: "below BICEP/Keck; SO σ(r) = 1.4–2.4×10⁻³; LiteBIRD δr < 10⁻³" },
  { q: "α_s", p: "−7×10⁻⁴", t: "below foreseeable sensitivity" },
  { q: "w", p: "−1 exactly", t: "DESI final BAO with recalibrated supernovae" },
  { q: "Ω_K, topology", p: "0 (closed, |Ω_K| < e⁻²³⁰⁰); no topology signal", t: "|Ω_K| ~ 10⁻³ or a topology signal would exclude" },
  { q: "Gravitational waves", p: "plateau Ω_GW ~ 10⁻¹⁷, suppressed above 2–8 Hz (alternative 110–270 Hz)", t: "a DECIGO/BBO-class mission (0.1–10 Hz) would see the plateau and, for the benchmark, the break" },
  { q: "Tensor chirality", p: "Θ ≲ 2.3×10⁻¹¹ ζ_P", t: "unobservable; a detected primordial chirality would exclude" },
  { q: "Dark matter", p: "Weyl vector, 7×10¹³ GeV (9×10¹³ alternative), gravitational only if (Φ/√F)·W·B is absent (≲ 10⁻²⁸)", t: "any non-gravitational detection would exclude" },
  { q: "ρ_Λ", p: "log₁₀ ρ_Λ/M_P⁴ = −121.2 (+1.1, −1.4) given Λ > 0", t: "observed −120.2" },
] as const;
