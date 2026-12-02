/**
 * Module 5 – Weyl Vector Dark Matter
 *
 * Mathematical basis: Paper 3 v2, Proposition 7 and §6
 * - Stability: the only term linear in ω is ¼ ω·d(Φ² + |H|²), which gives ε·p = 0 on shell; fermions do not
 *   couple, gauge fields are conformal, a constant W·B mixing is reflection-odd. The reflection-even
 *   c(Φ/√F)W·B is allowed and must be absent (|c| ≲ 10⁻²³ for the age of the universe, ≲ 10⁻²⁸ for the
 *   decaying-DM bounds: dm_kinetic_mixing_bound). Stability is conditional on it.
 * - Production: non-thermal at the end of inflation; Ω ∝ T_rh × f(q/√η), f ∝ (q/√η)^−14.
 * - Conformal benchmark: q/√η ≈ 5.5–6.1×10⁻⁵, m_ω ≈ 6.7–7.5×10¹³ GeV ≈ 2.0–2.3 m_φ (window: 9.2–9.8×10¹³).
 */

import { useStore } from "../../store/useStore";
import { Panel, Badge } from "../shared/Panel";
import { Equation } from "../shared/Equation";
import {
  RELIC_TABLE, OBS, relicOmegaH2, weylVacuumMassGeV, M_INFLATON_GEV, T_RH_BANDS, T_RH_TABLE,
  qsqrtetaForAllDM,
} from "../../data/constants";

export function DarkMatterModule() {
  const qExp = useStore((s) => s.qExp);
  const setQExp = useStore((s) => s.setQExp);
  const etaExp = useStore((s) => s.etaExp);
  const tRhExp = useStore((s) => s.tRhExp);
  const setTRhExp = useStore((s) => s.setTRhExp);
  const tRh = Math.pow(10, tRhExp);
  const xAll = qsqrtetaForAllDM(tRh);

  const eta = Math.pow(10, etaExp);
  const q = Math.pow(10, qExp);
  const qsqrteta = q / Math.sqrt(eta);
  const mOmegaGeV = weylVacuumMassGeV(q, eta);
  const { value: omegaH2, extrapolated } = relicOmegaH2(qsqrteta, tRh);

  const obsVal = OBS.omega_dm_planck.value;
  const overcloses = omegaH2 > obsVal * 1.05;
  const subdominant = omegaH2 < obsVal * 0.95;

  return (
    <div className="flex flex-col h-full gap-4 overflow-auto p-4">
      <div>
        <h2 className="text-lg font-semibold text-gray-100">Weyl Vector Dark Matter</h2>
        <p className="text-xs text-gray-500 mt-1">Paper 3 v2, Proposition 7 — stability, production, abundance and mass (conformal Higgs benchmark)</p>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="Why the Weyl Vector is Stable — and the Condition" subtitle="Paper 3 v2, Prop. 7(i)" accent="#22d3ee">
          <div className="space-y-3 text-xs text-gray-300">
            <p>
              In the Einstein gauge the Weyl vector ω_μ is a massive Proca field that has absorbed the
              would-be dilaton. Its mass is always present; it does not come from a symmetry-breaking
              vacuum expectation value. It decouples exactly from the inflaton (Paper 2, Lemma 3).
            </p>
            <p>No coupling fixed so far lets it decay:</p>
            <ul className="list-disc pl-4 space-y-1 text-gray-400">
              <li>the only term linear in ω is <Equation tex="\tfrac14\,\omega\cdot d(\Phi^2+|H|^2)" />, which gives ε·p_ω = 0 on shell at any order;</li>
              <li>fermions do not couple to ω, and gauge fields are conformal;</li>
              <li>ω → φφ is kinematically open (m_ω ≈ 2.0–2.3 m_φ), but its amplitude is ∝ ε·p_ω, which vanishes on shell;</li>
              <li>a constant kinetic mixing W_μν B^μν is odd under the gauged reflection, which acts on the Standard Model as CP (Paper 4), and is forbidden.</li>
            </ul>
            <div className="rounded bg-amber-900/20 border border-amber-800 p-2 text-[11px] text-amber-200">
              <Badge label="Condition" variant="tension" />
              <span className="ml-2">The reflection-even coupling <Equation tex="c\,(\Phi/\sqrt F)\,W_{\mu\nu}B^{\mu\nu}" /> is allowed by
                the same rule as the fRR̃ coupling that twists Φ. In the vacuum it gives a mixing ε ≈ 2c q/√η ≈ 1.2×10⁻⁴ c, and
                the decays to SM pairs then need |c| ≲ 10⁻²³ for stability over the age of the universe and |c| ≲ 10⁻²⁸ for the
                lifetime bounds on decaying superheavy dark matter. Nothing sets c to zero: a quality condition, like the
                inflaton's gluon coupling (≲ 10⁻¹²) but far stronger. "Gravitational only" holds if this coupling is absent.
                Loops do not generate it. (An earlier claim that Principle S excludes it was withdrawn on 11 Oct.)</span>
            </div>
          </div>
        </Panel>

        <Panel title="Relic Density Explorer" subtitle="Ω_ω h² vs q/√η and T_rh (Paper 3 v2, Prop. 7(ii))" accent="#6366f1">
          <div className="space-y-4">
            <div>
              <div className="flex justify-between text-xs mb-1">
                <span className="text-gray-400">q/√η</span>
                <span className="font-mono text-cyan-300">{qsqrteta.toExponential(3)}</span>
              </div>
              <input type="range" min={Math.log10(4.5e-5)} max={Math.log10(1.2e-4)} step={0.002}
                value={Math.log10(qsqrteta)}
                onChange={(e) => setQExp(Math.log10(Math.pow(10, parseFloat(e.target.value)) * Math.sqrt(eta)))}
                className="w-full" />
              <p className="text-[10px] text-gray-500 mt-1">
                Moves q at the current η = {eta.toExponential(1)} (q = {q.toExponential(2)}). At fixed T_rh the abundance
                depends only on the ratio; η = 10⁻⁴ and 10⁻³ agree to 10%.
              </p>
            </div>

            <div>
              <div className="flex justify-between text-xs mb-1">
                <span className="text-gray-400">T_rh (reheating temperature)</span>
                <span className="font-mono text-cyan-300">{tRh.toExponential(2)} GeV</span>
              </div>
              <input type="range" min={7.7} max={10.1} step={0.01} value={tRhExp}
                onChange={(e) => setTRhExp(parseFloat(e.target.value))} className="w-full" />
              <div className="flex flex-wrap gap-1 mt-1">
                {[
                  { l: "conformal benchmark", v: 1.44e8 },
                  { l: "window", v: 6.5e9 },
                  { l: "v1 (ξ_H = 0)", v: T_RH_TABLE },
                ].map((b) => (
                  <button key={b.l} onClick={() => setTRhExp(Math.log10(b.v))}
                    className={`px-2 py-0.5 rounded border text-[10px] ${Math.abs(tRhExp - Math.log10(b.v)) < 0.01 ? "border-cyan-400 text-cyan-300" : "border-gray-700 text-gray-400"}`}>{b.l}</button>
                ))}
              </div>
              <p className="text-[10px] text-gray-500 mt-1">
                Bands: {T_RH_BANDS.map((b) => `${b.label} ${b.lo.toExponential(1)}–${b.hi.toExponential(1)}`).join(" · ")} GeV.
                The relic is fixed before reheating ends and diluted during the matter-like phase, so Ω ∝ T_rh. All of
                the dark matter at this T_rh needs q/√η = {xAll.toExponential(2)} (m_ω ≈ {(xAll * 2.435e18 / 2).toExponential(1)} GeV).
              </p>
            </div>

            <div className="space-y-2 text-xs font-mono">
              <div className="flex justify-between">
                <span className="text-gray-400">m_ω on the vacuum</span>
                <span className="text-cyan-300">{mOmegaGeV.toExponential(2)} GeV ({(mOmegaGeV / M_INFLATON_GEV).toFixed(1)} m_φ)</span>
              </div>
              <div className="flex justify-between">
                <span className="text-gray-400">Ω_ω h²</span>
                <span className={overcloses ? "text-red-400" : subdominant ? "text-amber-300" : "text-emerald-300"}>
                  {omegaH2 < 0.01 ? omegaH2.toExponential(2) : omegaH2.toFixed(3)}{extrapolated ? " (extrapolated ∝ x⁻¹⁴)" : ""}
                </span>
              </div>
              <div className="flex justify-between">
                <span className="text-gray-400">Ω_DM h² (Planck 2018)</span>
                <span className="text-gray-300">{obsVal} ± {OBS.omega_dm_planck.sigma}</span>
              </div>
              <div className="flex justify-between">
                <span className="text-gray-400">status</span>
                <span className={overcloses ? "text-red-400" : subdominant ? "text-amber-300" : "text-emerald-300"}>
                  {overcloses ? "overcloses — excluded" : subdominant ? "allowed, a fraction of the DM" : "all of the dark matter"}
                </span>
              </div>
            </div>

            <div>
              <div className="flex justify-between text-[10px] text-gray-500 mb-1">
                <span>log Ω h²: −3</span><span className="text-emerald-400">0.12</span><span>+1</span>
              </div>
              <div className="h-4 bg-gray-800 rounded overflow-hidden relative">
                <div className="absolute h-full bg-emerald-900/60"
                  style={{ left: `${((Math.log10(0.115) + 3) / 4) * 100}%`, width: `${((Math.log10(0.125) - Math.log10(0.115)) / 4) * 100}%` }} />
                <div className="absolute h-full w-1 rounded"
                  style={{ left: `${Math.max(0, Math.min(0.99, (Math.log10(omegaH2) + 3) / 4)) * 100}%`, backgroundColor: overcloses ? "#f87171" : "#22d3ee" }} />
              </div>
            </div>

            <p className="text-[11px] text-gray-500">
              Not overclosing needs q/√η ≥ {xAll.toExponential(2)} at this T_rh, with equality if ω is all the dark
              matter. The steep (q/√η)⁻¹⁴ scaling means a factor 2 in Ω moves m_ω by only 5%. At the conformal benchmark
              m_ω ≈ 6.7–7.5×10¹³ GeV ≈ 2.0–2.3 m_φ; in the window 9.2–9.8×10¹³ GeV.
            </p>
          </div>
        </Panel>
      </div>

      <Panel title="Relic Abundance Table" subtitle="Paper 3 v2, Prop. 7(ii) — computed at T_rh = 5×10⁹ GeV; Ω scales ∝ T_rh" accent="#f59e0b">
        <div className="overflow-x-auto">
          <table className="w-full text-xs font-mono">
            <thead>
              <tr className="border-b border-gray-700 text-gray-500 text-left">
                <th className="py-2 pr-4">q/√η</th><th className="py-2 pr-4">m_ω (GeV)</th>
                <th className="py-2 pr-4">m_ω/H, 6.8 e-folds before the end</th><th className="py-2 pr-4">Ω_ω h² (5×10⁹)</th><th className="py-2 pr-4">Ω_ω h² at this T_rh</th><th className="py-2">status</th>
              </tr>
            </thead>
            <tbody>
              {RELIC_TABLE.map((row) => {
                const om = row.omegaH2 * tRh / T_RH_TABLE;
                const fid = Math.abs(om - 0.12) / 0.12 < 0.15;
                return (
                  <tr key={row.qsqrteta} className={`border-b border-gray-800 ${fid ? "bg-indigo-900/20" : ""}`}>
                    <td className="py-2 pr-4 text-cyan-300">{row.qsqrteta.toExponential(2)}</td>
                    <td className="py-2 pr-4 text-gray-200">{row.mOmega.toExponential(1)}</td>
                    <td className="py-2 pr-4 text-gray-300">{row.mOverH}</td>
                    <td className="py-2 pr-4 text-gray-400">{row.omegaH2}</td>
                    <td className="py-2 pr-4 text-gray-200">{om < 0.01 ? om.toExponential(1) : om.toPrecision(2)}</td>
                    <td className="py-2">
                      <Badge label={fid ? "≈ all of DM" : om > 0.12 ? "overcloses" : "fraction"}
                        variant={fid ? "measured" : om > 0.12 ? "tension" : "claim"} />
                    </td>
                  </tr>
                );
              })}
            </tbody>
          </table>
        </div>
        <p className="text-[11px] text-gray-500 mt-2">
          Production is non-thermal, at the end of inflation: gravitational, and from the oscillation of
          the Φ-dependent mass. Thermal production from the plasma (T_max ≲ 5×10¹¹ GeV at the benchmark) gives
          Ω h² ≲ 10⁻⁵⁵. The vector is lighter than H when the CMB scales leave the horizon (m_ω/H ≈ 0.55–0.6 at the
          benchmark, 0.76 at the alternative) and heavier than 3H/2 only in the last e-folds, yet adds no
          isocurvature: it is a free field (Paper 2, Lemma 3), so its large-scale density is a white-noise convolution
          of short modes and its longitudinal power falls as k² below k ~ a m_ω (Graham, Mardon &amp; Rajendran 2016).
          It is the superheavy gravitationally produced dark matter of Chung–Kolb–Riotto, with its mass fixed by the
          inflationary scale. Any non-gravitational detection of dark matter would exclude it.
        </p>
      </Panel>

      <Panel title="Inputs and What They Fix" subtitle="Paper 3, Table 3" accent="#10b981">
        <div className="overflow-x-auto">
          <table className="w-full text-xs">
            <thead>
              <tr className="border-b border-gray-700 text-gray-500 text-left">
                <th className="py-2 pr-4">Quantity</th><th className="py-2 pr-4">Value</th>
                <th className="py-2 pr-4">Status</th><th className="py-2">Source</th>
              </tr>
            </thead>
            <tbody className="text-gray-300">
              {[
                ["β", "≈ 4.6×10⁸", "measured: fixed by A_s", "Paper 3, §5"],
                ["q/√η", "≈ 5.8×10⁻⁵ (5.5–6.1)", "measured: fixed by Ω_DM at the benchmark T_rh (7.6×10⁻⁵ at the alternative)", "Paper 3 v2, Prop. 7"],
                ["η", "> 0, ≲ 2×10⁻³", "departure: existence from the loop, sign from today's vacuum energy, size irrelevant to the spectra", "Paper 3, §4; Paper 2, Prop. 10"],
                ["ξ_H", "−1/6", "adopted: matter blind to the Weyl connection (window −0.3 to −0.5 the alternative); only ξ_H < 0 is derived", "Paper 3 v2 §6; Paper 4 §5"],
                ["N*", "≃ 50.0 (49.8–50.3)", "derived from reheating through N₁ at the conformal Higgs coupling", "Paper 3 v2, §6"],
                ["n_s, r, α_s", "0.9615, 4.3×10⁻³, −7×10⁻⁴", "derived (alternative: 0.9624, 4.1×10⁻³)", "Paper 3 v2, §5"],
                ["Λ/M²_Pl (inflationary saddle)", "1/(16β)", "derived", "Paper 2, Theorem 1"],
                ["today's Λ", "observed", "input (cosmological-constant problem)", "Paper 3, §6"],
              ].map(([p, v, st, src]) => (
                <tr key={p} className="border-b border-gray-800">
                  <td className="py-2 pr-4 font-mono text-indigo-300">{p}</td>
                  <td className="py-2 pr-4 font-mono text-amber-300">{v}</td>
                  <td className="py-2 pr-4 text-gray-400">{st}</td>
                  <td className="py-2 text-gray-500 text-[11px]">{src}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <p className="text-[11px] text-gray-500 mt-3">
          Measured inputs fix β (A_s), q/√η (Ω_DM) and M₁ (the baryon asymmetry). Given the conformal Higgs coupling
          there is no free primordial parameter: n_s, r and α_s are a single point.
        </p>
      </Panel>
    </div>
  );
}
