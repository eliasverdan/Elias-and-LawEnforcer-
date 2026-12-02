/**
 * Module 4 – Inflaton & CMB Predictions
 *
 * Mathematical basis: Paper 3
 * - Prop. 1: Einstein-gauge K(Φ), U(Φ); canonical U(φ) = U₀(1 − 6η sinh²(φ/√6))²
 * - Prop. 3: hilltop start (twisted field vanishes on the throat)
 * - Prop. 4: perfect square, zero-energy vacuum at ηΦ² = M²
 * - Prop. 5: Starobinsky plateau (α = 1) in the distance from the vacuum
 * - Prop. 6 and §6 (v2): Higgs at the conformal coupling (adopted) → reheating through N₁ → N* ≃ 50.0;
 *   the Higgs window (−0.3 to −0.5) is the alternative, N* = 51.2
 * - Table 1: exact Mukhanov–Sasaki spectra. Table 2 and Paper 5 Tables 4, 6: the fresh run of 11 Oct
 */

import { useEffect, useMemo, useState } from "react";
import { XiHExplorer } from "./XiHExplorer";
import { Panel, Badge } from "../shared/Panel";
import { Equation } from "../shared/Equation";
import { useStore } from "../../store/useStore";
import { potentialCurve, slowRollAtN, CMB_TABLE } from "../../math/potential";
import {
  CMB_TENSION_TABLE, CMB_PREDICTIONS, CMB_ALTERNATIVE, OBS, T_REHEAT_RANGE, M1_RANGE,
  REHEAT_TABLE, ETA_DATA_BOUND,
} from "../../data/constants";

function PotentialPlot({ eta, phiMark }: { eta: number; phiMark: number }) {
  const sr = useMemo(() => slowRollAtN(CMB_PREDICTIONS.Nstar, eta), [eta]);
  const phiMax = sr.phiV * 1.12;
  const pts = useMemo(() => potentialCurve(0, phiMax, 300, eta), [eta, phiMax]);

  const width = 500, height = 240, padX = 44, padY = 22;
  const chartW = width - padX * 2, chartH = height - padY * 2;
  const yMin = -0.05, yMax = 1.15;
  const toX = (phi: number) => padX + (phi / phiMax) * chartW;
  const toY = (u: number) => padY + ((yMax - u) / (yMax - yMin)) * chartH;

  const pathD = pts
    .map((p, i) => `${i === 0 ? "M" : "L"} ${toX(p.phi).toFixed(1)},${toY(Math.min(yMax, p.Unorm)).toFixed(1)}`)
    .join(" ");

  const vline = (phi: number, color: string, label: string, dy: number) => (
    <g>
      <line x1={toX(phi)} y1={padY} x2={toX(phi)} y2={height - padY} stroke={color} strokeWidth={1} strokeDasharray="4,3" />
      <text x={toX(phi) + 3} y={padY + dy} fill={color} fontSize={10}>{label}</text>
    </g>
  );

  const ticks = Array.from({ length: Math.floor(phiMax / 2) + 1 }, (_, i) => i * 2);

  return (
    <svg viewBox={`0 0 ${width} ${height}`} className="w-full">
      <rect width={width} height={height} fill="#111827" rx="6" />
      {[0, 0.25, 0.5, 0.75, 1].map((u) => (
        <g key={u}>
          <line x1={padX} y1={toY(u)} x2={width - padX} y2={toY(u)} stroke="#1f2937" />
          <text x={padX - 4} y={toY(u) + 4} textAnchor="end" fill="#6b7280" fontSize={10}>{u.toFixed(2)}</text>
        </g>
      ))}
      {/* observable window: φ* to φ_end */}
      <rect x={toX(sr.phiStar)} y={padY} width={toX(sr.phiEnd) - toX(sr.phiStar)} height={chartH} fill="#10b98118" />
      {vline(0.02, "#ec4899", "hilltop (start)", 12)}
      {vline(sr.phiStar, "#10b981", `φ* (N=${CMB_PREDICTIONS.Nstar.toFixed(1)})`, 26)}
      {vline(sr.phiEnd, "#f59e0b", "end (ε=1)", 40)}
      {vline(sr.phiV, "#a78bfa", "vacuum U=0", 54)}
      {phiMark > 0 && phiMark < phiMax && (
        <circle cx={toX(phiMark)} cy={toY(Math.min(yMax, pts[Math.round((phiMark / phiMax) * 299)].Unorm))} r={4} fill="#fbbf24" />
      )}
      <path d={pathD} fill="none" stroke="#6366f1" strokeWidth={2.5} />
      <line x1={padX} y1={toY(0)} x2={width - padX} y2={toY(0)} stroke="#374151" />
      <text x={width / 2} y={height - 1} textAnchor="middle" fill="#6b7280" fontSize={10}>φ / M_P (canonical; U is even in φ)</text>
      <text x={11} y={height / 2} textAnchor="middle" fill="#6b7280" fontSize={10} transform={`rotate(-90, 11, ${height / 2})`}>U / U₀</text>
      {ticks.map((v) => (
        <text key={v} x={toX(v)} y={height - padY + 13} textAnchor="middle" fill="#6b7280" fontSize={10}>{v}</text>
      ))}
    </svg>
  );
}

function TensionBar({ pull, dataset, status }: { pull: number; dataset: string; status: string }) {
  const frac = Math.min(1, Math.abs(pull) / 4);
  const color = status === "consistent" ? "#10b981" : status === "mild" ? "#f59e0b" : status === "moderate" ? "#f97316" : "#f87171";
  return (
    <div className="flex items-center gap-3 text-xs">
      <span className="text-gray-400 w-32 shrink-0">{dataset}</span>
      <div className="flex-1 h-3 bg-gray-800 rounded overflow-hidden">
        <div className="h-full rounded transition-all" style={{ width: `${frac * 100}%`, backgroundColor: color }} />
      </div>
      <span className="font-mono w-12 text-right" style={{ color }}>{pull.toFixed(1)}σ</span>
    </div>
  );
}

export function InflatonModule() {
  const etaExp = useStore((s) => s.etaExp);
  const setEtaExp = useStore((s) => s.setEtaExp);
  const phiOverM = useStore((s) => s.phiOverM);
  const setPhiOverM = useStore((s) => s.setPhiOverM);
  const eta = Math.pow(10, etaExp);
  const sr = useMemo(() => slowRollAtN(CMB_PREDICTIONS.Nstar, eta), [eta]);

  // Roll: animate φ from the hilltop to the vacuum (uniform in φ, ~9 s) so the scene and the plot
  // marker move together. Schematic pacing — the real roll is not uniform in φ.
  const [rolling, setRolling] = useState(false);
  useEffect(() => {
    if (!rolling) return;
    let raf = 0, last = performance.now();
    const step = (now: number) => {
      const dt = (now - last) / 1000; last = now;
      const cur = useStore.getState().phiOverM;
      const next = Math.min(sr.phiV, cur + dt * (sr.phiV / 9));
      setPhiOverM(next);
      if (next >= sr.phiV) { setRolling(false); return; }
      raf = requestAnimationFrame(step);
    };
    if (useStore.getState().phiOverM >= sr.phiV) setPhiOverM(0);
    raf = requestAnimationFrame(step);
    return () => cancelAnimationFrame(raf);
  }, [rolling, sr.phiV, setPhiOverM]);

  return (
    <div className="flex flex-col h-full gap-4 overflow-auto p-4">
      <div>
        <h2 className="text-lg font-semibold text-gray-100">Twisted Inflaton & CMB Predictions</h2>
        <p className="text-xs text-gray-500 mt-1">Paper 3 — Propositions 1, 3–6, Tables 1–2</p>
      </div>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        <Panel title="Inflaton Potential U(φ)" subtitle="Paper 3, Props. 1, 4, 5" accent="#6366f1">
          <div className="space-y-3">
            <Equation tex="U(\varphi) = U_0\!\left(1 - 6\eta\sinh^2\!\frac{\varphi}{\sqrt{6}M}\right)^{\!2}" display />
            <Equation tex="U_0=\frac{M^4}{16\beta},\qquad \varphi_{\rm v}=\sqrt6M\,\mathrm{arsinh}\frac{1}{\sqrt{6\eta}}" display />
            <div className="flex gap-4 text-xs flex-wrap">
              <div>
                <div className="flex items-center gap-2 mb-1">
                  <span className="text-gray-400">log₁₀ η</span>
                  <span className="font-mono text-pink-300">{eta.toExponential(1)}</span>
                </div>
                <input type="range" min={-6} max={-2} step={0.05} value={etaExp}
                  onChange={(e) => setEtaExp(parseFloat(e.target.value))} className="w-36" />
              </div>
              <div>
                <div className="flex items-center gap-2 mb-1">
                  <span className="text-gray-400">φ / M_P</span>
                  <span className="font-mono text-amber-300">{phiOverM.toFixed(1)} (Φ/Φ_v = {Math.min(1, Math.sinh(phiOverM / Math.sqrt(6)) / Math.sinh(sr.phiV / Math.sqrt(6))).toFixed(2)})</span>
                </div>
                <input type="range" min={0} max={12} step={0.1} value={phiOverM}
                  onChange={(e) => { setRolling(false); setPhiOverM(parseFloat(e.target.value)); }} className="w-36" />
              </div>
              <div className="flex items-end">
                <button
                  onClick={() => setRolling((r) => !r)}
                  className="px-3 py-1 rounded border border-pink-500/60 text-pink-300 hover:bg-pink-500/10"
                >
                  {rolling ? "■ Stop" : "▶ Roll to vacuum"}
                </button>
              </div>
            </div>
            <PotentialPlot eta={eta} phiMark={phiOverM} />
            <p className="text-[11px] text-gray-500">
              The field starts at the top (φ = 0) and rolls toward the vacuum at
              φ_v = √6 arsinh(1/√(6η)) = {sr.phiV.toFixed(2)}, where U = 0 exactly. Near the vacuum
              the shape is Starobinsky's in the distance φ_v − φ. U₀ (set by β) only rescales the
              vertical axis. Shaded band: the last {CMB_PREDICTIONS.Nstar.toFixed(1)} e-folds.
            </p>
            <div className="rounded bg-gray-800 p-2 text-xs font-mono grid grid-cols-2 gap-1">
              <span className="text-gray-400">slow-roll n_s at N* = {CMB_PREDICTIONS.Nstar.toFixed(1)}</span>
              <span className="text-emerald-300 text-right">{sr.ns.toFixed(4)}</span>
              <span className="text-gray-400">slow-roll r</span>
              <span className="text-emerald-300 text-right">{sr.r.toExponential(2)}</span>
            </div>
            <p className="text-[10px] text-gray-600">
              Live slow-roll estimate. At η = 10⁻⁴ it gives 0.9616 and 4.2×10⁻³; the paper's exact
              Mukhanov–Sasaki values are 0.9615 and 4.3×10⁻³ (alternative, N* = 51.2: 0.9624 and 4.1×10⁻³). Larger η lowers n_s; the Planck 1σ window
              needs η ≲ 2×10⁻³.{eta > ETA_DATA_BOUND && <span className="text-red-400"> η is outside that window.</span>}
            </p>
          </div>
        </Panel>

        <Panel title="Exact Mukhanov–Sasaki Predictions" subtitle="Paper 3, Table 1 — k* = 0.05 Mpc⁻¹" accent="#10b981">
          <div className="overflow-x-auto">
            <table className="w-full text-xs font-mono">
              <thead>
                <tr className="border-b border-gray-700 text-gray-500 text-left">
                  <th className="py-1.5 pr-3">η</th><th className="py-1.5 pr-3">N*</th>
                  <th className="py-1.5 pr-3 text-emerald-400">n_s</th><th className="py-1.5 pr-3">r</th><th className="py-1.5">α_s</th>
                </tr>
              </thead>
              <tbody>
                {CMB_TABLE.map((row) => (
                  <tr key={`${row.eta}-${row.Nstar}`} className="border-b border-gray-800">
                    <td className="py-1.5 pr-3 text-pink-300">{row.eta.toExponential(0)}</td>
                    <td className="py-1.5 pr-3 text-gray-300">{row.Nstar}</td>
                    <td className="py-1.5 pr-3 text-emerald-300">{row.ns.toFixed(4)}</td>
                    <td className="py-1.5 pr-3 text-gray-300">{row.r.toExponential(2)}</td>
                    <td className="py-1.5 text-gray-400">{row.alpha_s ? row.alpha_s.toExponential(1) : "—"}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <div className="mt-3 rounded bg-indigo-900/20 border border-indigo-800 p-2 text-[11px] text-indigo-300">
            Prediction at the derived N* ≃ {CMB_PREDICTIONS.Nstar.toFixed(1)}: n_s = {CMB_PREDICTIONS.ns}, r = {CMB_PREDICTIONS.r.toExponential(1)},
            α_s = {CMB_PREDICTIONS.alpha_s.toExponential(0)}, independent of the size of η. Alternative (Higgs window,
            N* = {CMB_ALTERNATIVE.Nstar}): n_s = {CMB_ALTERNATIVE.ns}, r = {CMB_ALTERNATIVE.r.toExponential(1)}.
          </div>
          <div className="mt-3 space-y-1 text-xs text-gray-400">
            <div className="flex justify-between"><span>n_s ({OBS.ns_planck_pr4.label})</span>
              <span className="font-mono text-gray-300">{OBS.ns_planck_pr4.value} ± {OBS.ns_planck_pr4.sigma}</span></div>
            <div className="flex justify-between"><span>n_s ({OBS.ns_pact_desi.label})</span>
              <span className="font-mono text-gray-300">{OBS.ns_pact_desi.value} ± {OBS.ns_pact_desi.sigma}</span></div>
          </div>
        </Panel>
      </div>

      <Panel title="CMB and BAO Comparison" subtitle="Paper 3 v2 Table 2; Paper 5 Tables 4 and 6 — the fresh run of 11 Oct" accent="#f59e0b">
        <div className="space-y-3">
          <p className="text-xs text-gray-500">
            Pull of n_s = {CMB_PREDICTIONS.ns} (benchmark) against the ΛCDM profile-likelihood n_s; Δχ² relative to ΛCDM with
            n_s free (the model has one parameter fewer, so ΔAIC = Δχ² − 2). "Alt." is the pull for n_s = {CMB_ALTERNATIVE.ns}.
          </p>
          <div className="space-y-2">
            {CMB_TENSION_TABLE.map((row) => (
              <TensionBar key={row.dataset} dataset={row.dataset} pull={row.pull_sigma} status={row.status} />
            ))}
          </div>
          <div className="grid grid-cols-2 md:grid-cols-3 gap-2 mt-2">
            {CMB_TENSION_TABLE.map((row) => (
              <div key={row.dataset} className="rounded bg-gray-800 p-2 text-[11px]">
                <p className="text-gray-400">{row.dataset}</p>
                <p className="font-mono text-gray-300">n_s = {row.ns}</p>
                <p className="font-mono text-gray-200">Δχ² = {row.dchi2} · alt. {row.alt}</p>
                <Badge label={row.status} variant={row.status === "consistent" ? "consistent" : row.status === "tension" ? "tension" : "claim"} />
              </div>
            ))}
          </div>
          <p className="text-[11px] text-gray-500">
            ⚠ The pull comes from ACT. Planck alone is consistent (0.5σ from 0.9615) and ACT alone sits at 0.9σ;
            combined, they prefer n_s ≈ 0.971 (2.6–2.9σ, the same with either Planck release). DESI adds the
            CMB–DESI matter-density difference: with w₀, w_a free the P-ACT + DESI cost falls from Δχ² 17.1 to 9.9
            (4.1σ → 3.2σ), and with Planck + DESI to 0.7σ. The data would want N* ≈ 66 (P-ACT) to 78 (P-ACT + DESI),
            beyond instantaneous reheating (55.6, where P-ACT + DESI is still 3.0σ). The Simons Observatory
            (σ(n_s) ≈ 0.002) decides: n_s ≈ 0.971 would exclude both points at ≳ 4σ. On w = −1: w₀w_a beats ΛCDM by
            2.9σ (PR4 + DESI), 4.1σ with DES-Y5, but that rests on w crossing −1; thawing models (w ≥ −1) gain 0σ
            without supernovae, 1.1–2.9σ with them.
          </p>
        </div>
      </Panel>

      <Panel title="Reheating" subtitle="Paper 3 v2, Proposition 6 and §6; Paper 4 §8" accent="#22d3ee">
        <div className="grid grid-cols-1 md:grid-cols-3 gap-4 text-xs">
          <div className="rounded bg-gray-800 p-3">
            <p className="text-gray-500 mb-1">The Higgs channel (Prop. 6)</p>
            <p className="text-gray-300">
              The Higgs has Weyl weight −1, so |DH|² couples it to ω; integrating out ω gives φ → hh with
            </p>
            <Equation tex="\Gamma_h=\frac{4(1+6\xi_H)^2 m_\varphi^3}{192\pi M_P^2(1+6\eta)}" display />
            <p className="text-gray-500">37 GeV at ξ_H = 0 (v1), but then the Higgs is not safe after inflation. At the conformal
              value ξ_H = −1/6 the two contributions cancel and this channel closes.</p>
          </div>
          <div className="rounded bg-gray-800 p-3">
            <p className="text-gray-500 mb-1">The benchmark channel: φ → N₁N₁</p>
            <p className="text-gray-300">The inflaton is reflection-odd, so −½yΦN̄iγ⁵N is allowed; with M₁ = yΦ_v the coupling to the
              canonical inflaton is fixed, g = M₁/√6M_P:</p>
            <Equation tex="\Gamma(\varphi\to N_1N_1)\simeq\frac{g^2m_\varphi}{16\pi}" display />
            <p className="font-mono text-cyan-300">Γ ≈ 8×10⁻³ GeV (maximal CP asymmetry)</p>
          </div>
          <div className="rounded bg-gray-800 p-3">
            <p className="text-gray-500 mb-1">Reheating = leptogenesis</p>
            <p className="text-gray-300">N₁ → ℓH makes the baryon asymmetry, which fixes M₁ ≈ {M1_RANGE} GeV.</p>
            <p className="font-mono text-cyan-300 mt-1">T_rh ≈ {T_REHEAT_RANGE} GeV</p>
            <p className="font-mono text-cyan-300">⇒ N* = 49.8–50.3, quoted {CMB_PREDICTIONS.Nstar.toFixed(1)}</p>
            <p className="text-gray-500 mt-1">A regulator-dependent trace-anomaly decay would raise M₁ to at most 2.4×10¹² GeV.</p>
          </div>
        </div>
        <div className="overflow-x-auto mt-3">
          <table className="w-full text-xs font-mono">
            <thead>
              <tr className="border-b border-gray-700 text-gray-500 text-left">
                <th className="py-1.5 pr-3">case</th><th className="py-1.5 pr-3">T_rh [GeV]</th>
                <th className="py-1.5 pr-3">N*</th><th className="py-1.5 pr-3">n_s</th><th className="py-1.5">r [10⁻³]</th>
              </tr>
            </thead>
            <tbody>
              {REHEAT_TABLE.map((r) => (
                <tr key={r.case} className={`border-b border-gray-800 ${r.bench ? "bg-indigo-900/20" : ""}`}>
                  <td className="py-1.5 pr-3 text-gray-300 font-sans">{r.case}</td>
                  <td className="py-1.5 pr-3 text-gray-400">{r.Trh}</td>
                  <td className="py-1.5 pr-3 text-gray-300">{r.Nstar}</td>
                  <td className="py-1.5 pr-3 text-emerald-300">{r.ns}</td>
                  <td className="py-1.5 text-gray-300">{r.r}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
        <p className="text-[11px] text-gray-500 mt-3">
          N* is fixed by reheating, not a free parameter. A factor of ten in Γ moves it by 0.4 (dN*/dlnΓ = 1/6), and
          η ≤ 2×10⁻³ by less than 0.01. Version 1 of paper 3 took ξ_H = 0, which is not safe for the Higgs; version 2
          adopts the conformal value and keeps the window as the alternative.
        </p>
        <div className="mt-4 border-t border-gray-800 pt-3">
          <p className="text-gray-300 text-xs font-semibold mb-2">Higgs curvature coupling ξ_H</p>
          <XiHExplorer />
        </div>
      </Panel>
    </div>
  );
}
