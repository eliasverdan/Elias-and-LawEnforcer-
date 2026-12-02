/**
 * IHC Observatory – Physical constants grounded in Papers 1–3.
 *
 * Paper 1: "Elliptic de Sitter space" (Peacock & Hall 2026) — Principle O, Theorem 1 (selection of RP4)
 * Paper 2: "Gauged Scale Invariance and the Induced Planck Mass on Elliptic de Sitter Space"
 * Paper 3: "Inflation from the Twisted Sector of Gauged Scale-Invariant Gravity on Elliptic de Sitter Space"
 *          (Zenodo v2, 11 Oct 2026, doi:10.5281/zenodo.23196318 all versions)
 * Paper 4: "Fermions and CP on Elliptic de Sitter Space" (Zenodo v1, doi:10.5281/zenodo.23300856)
 * Paper 5: "The Vacuum Energy of Elliptic de Sitter Space and the Framework Against Cosmological Data"
 *          (Zenodo v1, doi:10.5281/zenodo.23300994)
 *
 * Numbering used below (checked against the .tex sources):
 *   Paper 2: Lemma 1 sector decomposition; Theorem 1 induced Planck mass; Prop. 3 saddles & selection;
 *            Prop. 4 spectrum; Prop. 7 one loop; Prop. 10 the departure η; Table 3 ζ(0).
 *   Paper 3: Prop. 1 Einstein-gauge K, U; Prop. 2 twist; Prop. 3 start; Prop. 4 equal energy;
 *            Prop. 5 Starobinsky plateau; Prop. 6 reheating; Prop. 7 Weyl-vector dark matter;
 *            Table 1 Mukhanov–Sasaki spectra; Table 2 CMB/BAO comparison; Table 3 inputs.
 */

/** The series (status board, 11 Oct 2026). All-versions DOIs, as the papers cite them. */
export const PAPERS = [
  { n: 1, short: "Elliptic de Sitter space", version: "submitted (Foundations of Physics)", doi: "10.5281/zenodo.22962616" },
  { n: 2, short: "Gauged scale invariance and the induced Planck mass", version: "v2, 11 Oct", doi: "10.5281/zenodo.23119541" },
  { n: 3, short: "Inflation from the twisted sector", version: "v2, 11 Oct", doi: "10.5281/zenodo.23196318" },
  { n: 4, short: "Fermions and CP", version: "v1, 11 Oct", doi: "10.5281/zenodo.23300856" },
  { n: 5, short: "The vacuum energy and the framework against data", version: "v1, 11 Oct", doi: "10.5281/zenodo.23300994" },
] as const;
export const doiUrl = (doi: string) => `https://doi.org/${doi}`;

/** Reduced Planck mass in GeV (M_P = (8πG)^(-1/2)) */
export const M_PL_GEV = 2.435e18;

// ─── Topology ────────────────────────────────────────────────────────────────

/** RP4 = S4 / {±I}, selected under Principle O (Paper 1, §5–6, Theorem 1). */
export const TOPOLOGY = "RP4 = S4 / Z2" as const;

// ─── de Sitter saddle actions (Paper 2, Theorem 1(ii) = Prop. 3) ─────────────

/** I[S4] = −384π²β   (Paper 2, Prop. 3, eq. Iweyl) */
export const ACTION_S4_COEFF = -384 * Math.PI ** 2;

/** I[RP4] = −192π²β = ½ I[S4]   (Paper 2, Prop. 3) */
export const ACTION_RP4_COEFF = -192 * Math.PI ** 2;

// ─── Couplings ───────────────────────────────────────────────────────────────

/**
 * β: coefficient of −βR̃². Fixed by A_s = 2.1×10⁻⁹ at the derived N* ≃ 50.0
 * (Paper 3 v2, §5, eq. norm): β ≃ 4.6×10⁸ (4.8×10⁸ at the alternative N* = 51.2).
 */
export const BETA = 4.6e8;

/**
 * Λ/M_Pl² = 1/(16β) for the de Sitter saddle (Paper 2, Theorem 1(i)).
 * In Paper 3 this saddle is the INFLATIONARY one (the CMB measures it);
 * today's Λ is an observed input, not this number.
 */
export const LAMBDA_OVER_MPL2 = 1 / (16 * BETA);

/**
 * q/√η fixed by Ω_DM h² = 0.12 (Paper 3 v2, Prop. 7). The abundance ∝ T_rh, so at the conformal benchmark
 * (T_rh ≈ 0.8–3×10⁸ GeV) it is 5.5–6.1×10⁻⁵; 5.8×10⁻⁵ is the benchmark value (dm_kinetic_mixing_bound.log).
 * The alternative / v1 point (T_rh ≈ 5×10⁹) has 7.64×10⁻⁵. At η = 10⁻⁴: q = 5.8×10⁻⁷.
 */
export const Q_OVER_SQRT_ETA = 5.8e-5;
export const Q_OVER_SQRT_ETA_ALT = 7.64e-5;

/**
 * η: tree-level non-minimal coupling. Its size is a parameter that does not affect
 * n_s, r, α_s (Paper 3, Table 3). Data window η ≲ 2×10⁻³; stability needs η < 1/3
 * (Paper 3, Prop. 3). 10⁻⁴ is the reference value used in Paper 3's tables.
 */
export const ETA_FIDUCIAL = 1e-4;
export const ETA_DATA_BOUND = 2e-3;

/** q at the reference η: 5.8×10⁻⁷ */
export const Q_FIDUCIAL = Q_OVER_SQRT_ETA * Math.sqrt(ETA_FIDUCIAL);

/** Loop bound on q: keeping η_loop ≲ 2×10⁻³ needs q ≲ 2×10⁻³ (Paper 3, §4). */
export const Q_LOOP_BOUND = 2e-3;

// ─── Weyl vector mass (Paper 3, §2 and §6) ───────────────────────────────────

/**
 * m_ω²(Φ) = q²(3M²/2 + Φ²/4)   (Paper 3, §2; Paper 2, Theorem 1(i) at Φ = 0).
 * @param q    gauge coupling
 * @param PhiOverM  non-canonical field Φ/M
 * @returns m_ω / M_P
 */
export function weylMassOverMP(q: number, PhiOverM: number): number {
  return q * Math.sqrt(1.5 + 0.25 * PhiOverM * PhiOverM);
}

/**
 * On the vacuum Φ_v = M/√η: m_ω = qM_P√(3/2 + 1/(4η)) ≃ qM_P/(2√η)  (Paper 3, §6).
 * At q/√η = 7.64×10⁻⁵ this is 9.3×10¹³ GeV = 2.9 m_φ.
 */
export function weylVacuumMassGeV(q: number, eta: number): number {
  return weylMassOverMP(q, 1 / Math.sqrt(eta)) * M_PL_GEV;
}

export const M_OMEGA_GEV = 7.0e13;   // conformal benchmark, 6.7–7.5×10¹³ (Paper 3 v2 §6; 9.3×10¹³ at the alternative)

// ─── Inflation (Paper 3) ─────────────────────────────────────────────────────

/** U₀ = M⁴/(16β) ≃ 1.35×10⁻¹⁰ M_P⁴ (Paper 3 v2, eq. norm) */
export const U0_OVER_MPL4 = 1 / (16 * BETA);

export const K_PIVOT_MPC = 0.05;

/**
 * The benchmark (Paper 3 v2, Papers 4–5): Higgs at the conformal coupling ξ_H = −1/6 — an adopted input
 * ("Standard Model matter is blind to the Weyl connection"; only ξ_H < 0 is derived, xi_H_derivation_test).
 * The Higgs channel closes and the inflaton reheats through N₁: N* = 49.8–50.3, quoted 50.0.
 */
export const CMB_PREDICTIONS = {
  ns: 0.9615,
  r: 4.3e-3,
  alpha_s: -7e-4,
  Nstar: 50.0,
} as const;

/** The alternative: the Higgs window ξ_H ≈ −0.3 to −0.5 (= Paper 3 v1's point). */
export const CMB_ALTERNATIVE = {
  ns: 0.9624,
  r: 4.1e-3,
  alpha_s: -7e-4,
  Nstar: 51.2,
} as const;

/** Inflationary scales at N* = 50.0 (Paper 3 v2, eq. norm) */
export const H_INF_GEV = 1.6e13;
export const M_INFLATON_GEV = 3.3e13;

/**
 * Reheating at the benchmark (Paper 3 v2 §6; Paper 4 §8): φ → N₁N₁ with N₁'s mass from Φ_v.
 * The baryon asymmetry fixes M₁ ≈ 0.7–2.4×10¹² GeV; Γ ≈ 8×10⁻³ GeV at the maximal CP asymmetry;
 * T_rh ≈ (0.8–3)×10⁸ GeV. (Higgs channel at ξ_H = 0: Γ ≈ 37 GeV, T_rh ≈ 5×10⁹ GeV.)
 */
export const GAMMA_REHEAT_GEV = 8e-3;
export const T_REHEAT_RANGE = "(0.8–3)×10⁸";
export const M1_RANGE = "0.7–2.4×10¹²";

/** N* sensitivity table (Paper 3 v2, §6, table after Prop. 6) */
export const REHEAT_TABLE = [
  { case: "conformal ξ_H = −1/6, N₁ (benchmark)", Trh: "(0.8–3)×10⁸",  Nstar: "49.8–50.3", ns: "0.9614–0.9617", r: "4.3", bench: true },
  { case: "Higgs window −0.3 to −0.5 (alternative)", Trh: "(0.4–1)×10¹⁰", Nstar: "51.1–51.4", ns: "0.9623–0.9625", r: "4.1", bench: false },
  { case: "ξ_H = 0 (v1; Higgs unsafe)",       Trh: "5×10⁹",        Nstar: "51.2",      ns: "0.9624",        r: "4.1", bench: false },
  { case: "instantaneous",                    Trh: "—",            Nstar: "55.6",      ns: "0.9652",        r: "3.5", bench: false },
  { case: "BBN limit",                        Trh: "4×10⁻³",       Nstar: "42.0",      ns: "0.9545",        r: "5.9", bench: false },
] as const;

// ─── Dark matter (Paper 3, Prop. 7(ii) table) ────────────────────────────────

/** Ω_ω h² vs q/√η at T_rh = 5×10⁹ GeV. Abundance scales roughly as (q/√η)^−14. */
export const RELIC_TABLE = [
  { qsqrteta: 5.0e-5,  mOmega: 6.1e13, mOverH: 1.14, omegaH2: 22 },
  { qsqrteta: 6.0e-5,  mOmega: 7.3e13, mOverH: 1.37, omegaH2: 2.9 },
  { qsqrteta: 7.0e-5,  mOmega: 8.5e13, mOverH: 1.60, omegaH2: 0.41 },
  { qsqrteta: 7.64e-5, mOmega: 9.3e13, mOverH: 1.75, omegaH2: 0.12 },
  { qsqrteta: 8.0e-5,  mOmega: 9.7e13, mOverH: 1.83, omegaH2: 0.060 },
  { qsqrteta: 1.0e-4,  mOmega: 1.2e14, mOverH: 2.28, omegaH2: 0.0015 },
] as const;

export const OMEGA_DM_H2_PREDICTION = 0.12;

/** The table's reheating temperature (Paper 3, Prop. 7(ii); conformal_dm_mass.log: 5.06×10⁹ GeV). */
export const T_RH_TABLE = 5.06e9;
/**
 * Benchmark T_rh for the observatory's default: 1.44×10⁸ GeV puts Ω h² = 0.12 at q/√η = 5.8×10⁻⁵
 * (inside the conformal band 0.8–3×10⁸). The bands below are Paper 3 v2's.
 */
export const T_RH_BENCH = 1.44e8;
export const T_RH_BANDS = [
  { label: "conformal (N₁)", lo: 7.7e7, hi: 3.1e8, color: "#34d399" },
  { label: "window", lo: 4.1e9, hi: 1.03e10, color: "#c084fc" },
] as const;

/**
 * Relic abundance at a given q/√η and T_rh: log–log interpolation of the Paper 3 table (at T_RH_TABLE),
 * extrapolated with the quoted (q/√η)^−14 scaling outside it, times T_rh / T_RH_TABLE (the abundance is fixed
 * before reheating ends and diluted during the matter-like phase, so Ω ∝ T_rh — Paper 3 v2, Prop. 7(ii)).
 * Checked against conformal_dm_mass.log: T_rh = 7.7e7, 1.9e8, 2.4e8, 3.1e8 → m_ω = 6.68, 7.24, 7.40, 7.53×10¹³.
 */
export function relicOmegaH2(qsqrteta: number, tRh: number = T_RH_BENCH): { value: number; extrapolated: boolean } {
  const T = RELIC_TABLE;
  const k = tRh / T_RH_TABLE;
  const lx = Math.log(qsqrteta);
  if (qsqrteta < T[0].qsqrteta) {
    return { value: k * T[0].omegaH2 * Math.pow(qsqrteta / T[0].qsqrteta, -14), extrapolated: true };
  }
  const last = T[T.length - 1];
  if (qsqrteta > last.qsqrteta) {
    return { value: k * last.omegaH2 * Math.pow(qsqrteta / last.qsqrteta, -14), extrapolated: true };
  }
  for (let i = 0; i < T.length - 1; i++) {
    const a = T[i], b = T[i + 1];
    if (qsqrteta <= b.qsqrteta) {
      const t = (lx - Math.log(a.qsqrteta)) / (Math.log(b.qsqrteta) - Math.log(a.qsqrteta));
      return { value: k * Math.exp(Math.log(a.omegaH2) + t * (Math.log(b.omegaH2) - Math.log(a.omegaH2))), extrapolated: false };
    }
  }
  return { value: k * last.omegaH2, extrapolated: false };
}

/** The q/√η at which ω is all of the dark matter (Ω h² = 0.12) for a given T_rh (bisection). */
export function qsqrtetaForAllDM(tRh: number): number {
  let lo = 3e-5, hi = 2e-4;
  for (let i = 0; i < 60; i++) {
    const mid = Math.sqrt(lo * hi);
    if (relicOmegaH2(mid, tRh).value > 0.12) lo = mid; else hi = mid;
  }
  return Math.sqrt(lo * hi);
}

// ─── Observations (fresh run, 11 Oct 2026: Paper 5 Tables 4 and 6; Paper 3 v2 Table 2) ─────────
// ΛCDM profile-likelihood n_s; framework at the conformal benchmark (n_s = 0.9615) and the alternative (0.9624).

export const OBS = {
  ns_planck_pr4:   { value: 0.9635, sigma: 0.0037, label: "Planck PR4" },
  ns_pact_desi:    { value: 0.9753, sigma: 0.0034, label: "P-ACT + DESI DR2" },
  omega_dm_planck: { value: 0.120,  sigma: 0.001,  label: "Planck 2018" },
} as const;

/** Framework (n_s fixed, w = −1) against ΛCDM with n_s free. Negative pull: prediction below data. alt = alternative's pull. */
export const CMB_TENSION_TABLE = [
  { dataset: "Planck PR4",          ns: "0.9635 ± 0.0037", pull_sigma: 0.0,  dchi2: "−0.1",  alt: "0.8σ", status: "consistent" },
  { dataset: "ACT DR6 alone",       ns: "0.9677 ± 0.0075", pull_sigma: -0.9, dchi2: "+0.9",  alt: "0.8σ", status: "consistent" },
  { dataset: "PR4 + DESI DR2",      ns: "0.9674 ± 0.0034", pull_sigma: -1.7, dchi2: "+2.9",  alt: "1.5σ", status: "mild"       },
  { dataset: "P-ACT",               ns: "0.9709 ± 0.0037", pull_sigma: -2.6, dchi2: "+6.6",  alt: "2.3σ", status: "moderate"   },
  { dataset: "PR4 CamSpec + ACT",   ns: "0.9708 ± 0.0032", pull_sigma: -2.9, dchi2: "+8.7",  alt: "2.7σ", status: "moderate"   },
  { dataset: "P-ACT + DESI DR2",    ns: "0.9753 ± 0.0034", pull_sigma: -4.1, dchi2: "+17.1", alt: "3.9σ", status: "tension"    },
] as const;

// ─── One-loop ζ(0) (Paper 2, Table 3 and eq. zetaproca) ──────────────────────

/** Scalar ζ(0), spectral sum = heat kernel (Paper 2, Table 3) */
export const ZETA_SCALAR_TABLE = [
  { op: "massless, S⁴, zero mode removed",            value: "−61/90" },
  { op: "massless, RP⁴ (even l), zero mode removed",  value: "−151/180" },
  { op: "m₀² = R/6, S⁴",                              value: "−1/90" },
  { op: "m₀² = R/6, RP⁴ untwisted (even l)",          value: "−1/180" },
  { op: "m₀² = R/6, RP⁴ twisted (odd l)",             value: "−1/180" },
] as const;

/** Weyl vector: ζ_ω(0)|S⁴ = −11/30 + x + x²/4, halved on RP⁴, with x = m_ω²/H² = 72βq². */
export function zetaWeylRP4(beta: number, q: number): number {
  const x = 72 * beta * q * q;
  return 0.5 * (-11 / 30 + x + x * x / 4);
}

// ─── Sectors (Paper 2, Lemma 1) ──────────────────────────────────────────────

export const UNTWISTED_SECTOR = {
  label: "H₊ (untwisted)",
  parity: "+1",
  harmonicParity: "even",
  contents: ["metric g_μν and graviton", "Weyl vector ω_μ (keeps all ten Killing vectors at l = 1)"],
  color: "#22d3ee",
} as const;

export const TWISTED_SECTOR = {
  label: "H₋ (twisted)",
  parity: "−1",
  harmonicParity: "odd",
  contents: [
    "inflaton Φ — twisted, given that the universe did not begin in its late vacuum (Paper 2, Prop. 9; Paper 3, Prop. 2)",
  ],
  color: "#ec4899",
} as const;
