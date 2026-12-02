/**
 * Module 3 – Weyl Gauge Lab
 *
 * Mathematical basis: Paper 2 (Theorem 1, Prop. 4, eq. zetaproca), Paper 3 (Prop. 1, §6)
 * - Weyl quadratic gravity action (no dimensionful constant)
 * - Einstein gauge: F = 4βχ + ηΦ² = M²
 * - Λ/M²_Pl = 1/(16β) for the de Sitter (inflationary) saddle
 * - m²_ω(Φ) = q²(3M²/2 + Φ²/4); slider is the canonical φ, Φ = √6 sinh(φ/√6)
 */

import { Panel, Badge } from "../shared/Panel";
import { Equation } from "../shared/Equation";
import { useStore } from "../../store/useStore";
import { CMB_PREDICTIONS, M_PL_GEV, weylMassOverMP, weylVacuumMassGeV, zetaWeylRP4, ETA_DATA_BOUND, Q_LOOP_BOUND } from "../../data/constants";
import { PhiFromphi, kineticK, phiVacuum, potential, slowRollAtN } from "../../math/potential";
import { useMemo } from "react";

export function WeylModule() {
  const betaExp    = useStore((s) => s.betaExp);
  const setBetaExp = useStore((s) => s.setBetaExp);
  const qExp       = useStore((s) => s.qExp);
  const setQExp    = useStore((s) => s.setQExp);
  const etaExp     = useStore((s) => s.etaExp);
  const setEtaExp  = useStore((s) => s.setEtaExp);
  const phiOverM   = useStore((s) => s.phiOverM);
  const setPhiOverM = useStore((s) => s.setPhiOverM);

  const beta = Math.pow(10, betaExp);
  const q    = Math.pow(10, qExp);
  const eta  = Math.pow(10, etaExp);

  // Cosmological constant Λ/M²_Pl = 1/(16β)
  const lambdaFrac = 1 / (16 * beta);

  // Slider is the canonical field φ/M; convert to the non-canonical Φ/M
  const PhiOverM = PhiFromphi(phiOverM);
  const phiV = phiVacuum(eta);

  // m²_ω(Φ) = q²(3M²/2 + Φ²/4)
  const mOmegaOverMPl = weylMassOverMP(q, PhiOverM);
  const mOmegaGeV = mOmegaOverMPl * M_PL_GEV;
  const mOmegaHilltopGeV = weylMassOverMP(q, 0) * M_PL_GEV;
  const mOmegaVacGeV = weylVacuumMassGeV(q, eta);

  // m_ω/H during inflation, H² = U(φ)/3M_P². At horizon exit of the CMB pivot (φ*, N* = benchmark)
  // and at the end of inflation (ε = 1). Paper 3 pending correction, 8 Oct; collider_signal_test.log.
  const sr = useMemo(() => slowRollAtN(CMB_PREDICTIONS.Nstar, eta), [eta]);
  const mOverH = (phi: number) =>
    weylMassOverMP(q, PhiFromphi(phi)) / Math.sqrt(potential(phi, eta, beta) / 3);
  const mOverHStar = mOverH(sr.phiStar);
  const mOverHEnd = mOverH(sr.phiEnd);

  // K(Φ) = 6M²/(6M²+Φ²)
  const KPhi = kineticK(PhiOverM);

  // One-loop: x = m_ω²/H² = 72βq², ζ_ω(0)|RP4 = ½(−11/30 + x + x²/4)
  const xMass = 72 * beta * q * q;
  const zetaW = zetaWeylRP4(beta, q);

  // Potential height U₀ = M⁴/(16β) = Λ/M²_Pl (in M_Pl=1 units)
  const U0 = lambdaFrac;

  return (
    <div className="flex flex-col h-full gap-4 overflow-auto p-4">
      <div>
        <h2 className="text-lg font-semibold text-gray-100">Weyl Gauge Laboratory</h2>
        <p className="text-xs text-gray-500 mt-1">
          Paper 2, §4 — Scale-Invariant Action and Einstein Gauge
        </p>
      </div>

      {/* Action */}
      <Panel title="Weyl Quadratic Gravity Action" subtitle="Paper 2, §4 — no M_Pl in the action" accent="#f59e0b">
        <Equation
          tex="S_E = \int\!\sqrt{g}\left[-\beta\,\tilde{R}^2 + \frac{1}{4q^2}W_{\mu\nu}W^{\mu\nu}\right]"
          display
        />
        <div className="mt-3 grid grid-cols-2 md:grid-cols-4 gap-3 text-xs">
          {[
            ["β", "overall scale of R² term"],
            ["R̃", "Weyl-covariant Ricci scalar"],
            ["q", "Weyl vector gauge coupling"],
            ["W_μν", "Weyl vector field strength"],
          ].map(([sym, desc]) => (
            <div key={sym} className="rounded bg-gray-800 p-2">
              <Equation tex={sym} />
              <p className="text-gray-500 mt-1">{desc}</p>
            </div>
          ))}
        </div>
      </Panel>

      <div className="grid grid-cols-1 lg:grid-cols-2 gap-4">
        {/* Parameter sliders */}
        <Panel title="Parameter Lab" subtitle="Slide to explore predictions" accent="#6366f1">
          <div className="space-y-5">
            {/* β */}
            <div>
              <div className="flex justify-between text-xs mb-1">
                <span className="text-gray-400">log₁₀ β  (CMB amplitude fixes β)</span>
                <span className="font-mono text-indigo-300">{beta.toExponential(2)}</span>
              </div>
              <input type="range" min={7} max={10} step={0.05}
                value={betaExp} onChange={(e) => setBetaExp(parseFloat(e.target.value))}
                className="w-full"
              />
                <p className="text-[10px] text-gray-500 mt-1">
                In the scene β sets the wavelength and pace of the mode through m_ω/H = √(72β)·q = {Math.sqrt(xMass).toFixed(3)}.
                Fiducial: β ≈ 4.6×10⁸ from A_s = 2.1×10⁻⁹ at N* ≈ 50.0 (Paper 3 v2, §5; 4.8×10⁸ at the alternative N* = 51.2)
              </p>
            </div>

            {/* q */}
            <div>
              <div className="flex justify-between text-xs mb-1">
                <span className="text-gray-400">log₁₀ q  (Weyl coupling)</span>
                <span className="font-mono text-cyan-300">{q.toExponential(2)}</span>
              </div>
              <input type="range" min={-8} max={-2} step={0.05}
                value={qExp} onChange={(e) => setQExp(parseFloat(e.target.value))}
                className="w-full"
              />
              <p className="text-[10px] text-gray-500 mt-1">
                Dark matter fixes q/√η ≈ 5.8×10⁻⁵ at the conformal benchmark (Paper 3 v2, Prop. 7) → q = 5.8×10⁻⁷ at η = 10⁻⁴ (7.64×10⁻⁵ at the alternative).
                Loop bound q ≲ {Q_LOOP_BOUND.toExponential(0)}. {q > Q_LOOP_BOUND && <span className="text-red-400">Above loop bound.</span>}
              </p>
            </div>

            {/* η */}
            <div>
              <div className="flex justify-between text-xs mb-1">
                <span className="text-gray-400">log₁₀ η  (inflaton coupling)</span>
                <span className="font-mono text-pink-300">{eta.toExponential(2)}</span>
              </div>
              <input type="range" min={-6} max={-2} step={0.05}
                value={etaExp} onChange={(e) => setEtaExp(parseFloat(e.target.value))}
                className="w-full"
              />
              <p className="text-[10px] text-gray-500 mt-1">
                Tree-level, η &gt; 0 (sign from today's vacuum energy). Its size does not change
                n_s or r below ≈ 2×10⁻³ (data window); it sets where the vacuum sits, φ_v = {phiV.toFixed(2)}.
                {eta > ETA_DATA_BOUND && <span className="text-red-400"> Outside the data window.</span>}
              </p>
            </div>

            {/* φ/M */}
            <div>
              <div className="flex justify-between text-xs mb-1">
                <span className="text-gray-400">φ / M_Pl  (canonical inflaton)</span>
                <span className="font-mono text-amber-300">{phiOverM.toFixed(2)}  ⇒ Φ/M = {PhiOverM.toFixed(2)}</span>
              </div>
              <input type="range" min={0} max={12} step={0.1}
                value={phiOverM} onChange={(e) => setPhiOverM(parseFloat(e.target.value))}
                className="w-full"
              />
            </div>
          </div>
        </Panel>

        {/* Derived quantities */}
        <Panel title="Derived Quantities" subtitle="From current parameter values" accent="#10b981">
          <div className="space-y-3 text-xs">
            <div className="rounded bg-gray-800 p-3 space-y-2">
              <p className="text-gray-500 text-[11px] uppercase tracking-wider">
                de Sitter saddle (Paper 2, Theorem 1(i))
              </p>
              <Equation tex="\frac{\Lambda}{M_{\mathrm{Pl}}^2} = \frac{1}{16\beta}" display />
              <div className="flex justify-between">
                <span className="text-gray-400">Λ / M²_Pl</span>
                <span className="font-mono text-emerald-300">{lambdaFrac.toExponential(3)}</span>
              </div>
              <div className="flex justify-between">
                <span className="text-gray-400">Potential height U₀ / M_Pl⁴</span>
                <span className="font-mono text-emerald-300">{U0.toExponential(3)}</span>
              </div>
              <p className="text-[10px] text-gray-600">
                This is the inflationary saddle's Λ, which the CMB measures. Today's Λ is an observed input.
              </p>
              <Badge label="Paper 2 result" variant="derived" />
            </div>

            <div className="rounded bg-gray-800 p-3 space-y-2">
              <p className="text-gray-500 text-[11px] uppercase tracking-wider">
                Weyl vector mass (Paper 3, §2)
              </p>
              <Equation tex="m_\omega^2 = q^2\left(\tfrac{3}{2}M^2 + \tfrac{1}{4}\Phi^2\right)" display />
              <div className="flex justify-between">
                <span className="text-gray-400">at this φ</span>
                <span className="font-mono text-cyan-300">{mOmegaGeV.toExponential(3)} GeV</span>
              </div>
              <div className="flex justify-between">
                <span className="text-gray-400">hilltop Φ = 0 (= q√(3/2) M)</span>
                <span className="font-mono text-cyan-300">{mOmegaHilltopGeV.toExponential(3)} GeV</span>
              </div>
              <div className="flex justify-between">
                <span className="text-gray-400">vacuum Φ = M/√η (≈ qM/2√η)</span>
                <span className="font-mono text-cyan-300">{mOmegaVacGeV.toExponential(3)} GeV</span>
              </div>
              <p className="text-[10px] text-gray-600">
                The vacuum value is the dark-matter mass: ≈ 7×10¹³ GeV at q/√η = 5.8×10⁻⁵ (6.7–7.5×10¹³ over the benchmark band; 9.3×10¹³ at the alternative).
              </p>
              <div className="flex justify-between pt-1 border-t border-gray-700">
                <span className="text-gray-400">m_ω/H at CMB horizon exit (φ* = {sr.phiStar.toFixed(2)})</span>
                <span className={`font-mono ${mOverHStar < 1.5 ? "text-amber-300" : "text-cyan-300"}`}>{mOverHStar.toFixed(2)}</span>
              </div>
              <div className="flex justify-between">
                <span className="text-gray-400">m_ω/H at the end of inflation (ε = 1)</span>
                <span className="font-mono text-cyan-300">{mOverHEnd.toFixed(2)}</span>
              </div>
              <p className="text-[10px] text-gray-600">
                At the dark-matter value the vector is lighter than H when the CMB scales leave the horizon —
                0.55–0.6 at the conformal benchmark, 0.76 at the alternative, for any η (exact background; this
                slow-roll readout runs about 10% low) — and heavier than 3H/2 only in the last e-folds. It still adds
                no isocurvature: it is a free field, so its large-scale density is white noise from short modes and
                its longitudinal power falls as k² below k ~ a m_ω (Paper 3 v2, §5).
              </p>
            </div>

            <div className="rounded bg-gray-800 p-3 space-y-2">
              <p className="text-gray-500 text-[11px] uppercase tracking-wider">
                Kinetic coefficient K(φ) — Starobinsky plateau
              </p>
              <Equation tex="K(\Phi) = \frac{6M^2}{6M^2 + \Phi^2}" display />
              <div className="flex justify-between">
                <span className="text-gray-400">K(Φ = {PhiOverM.toFixed(2)} M)</span>
                <span className="font-mono text-amber-300">{KPhi.toFixed(4)}</span>
              </div>
              <div className="w-full h-2 bg-gray-700 rounded overflow-hidden">
                <div
                  className="h-full bg-amber-400 rounded transition-all"
                  style={{ width: `${KPhi * 100}%` }}
                />
              </div>
              <p className="text-[10px] text-gray-600">
                K = 1 at the hilltop and falls as Φ grows. It comes from integrating out the
                Weyl vector, whose mass term 3M²/2 fixes the coefficient √(2/3) and so the
                Starobinsky plateau with α = 1 (Paper 3, Props. 1 and 5).
              </p>
            </div>
          </div>
        </Panel>
      </div>

      {/* Spectrum content */}
      <Panel title="Spectrum around the RP4 Saddle" subtitle="Paper 2, Proposition 4 and eq. (zetaproca)" accent="#f59e0b">
        <div className="overflow-x-auto">
          <table className="w-full text-xs font-mono">
            <thead>
              <tr className="border-b border-gray-700 text-gray-500 text-left">
                <th className="py-2 pr-4">Field</th>
                <th className="py-2 pr-4">Spin</th>
                <th className="py-2 pr-4">Sector</th>
                <th className="py-2 pr-4">ζ(0) on RP⁴</th>
                <th className="py-2">Note</th>
              </tr>
            </thead>
            <tbody className="text-gray-300">
              {[
                ["Twisted scalar Φ", "0", "twisted H₋", `29/180 + 2η + 6η² = ${(29 / 180 + 2 * eta + 6 * eta * eta).toFixed(4)} (m₀² = −12η)`, "starts at the hilltop"],
                ["Weyl vector ω_μ", "1 (Proca, 3 pol.)", "untwisted H₊", `½(−11/30 + x + x²/4) = ${zetaW.toExponential(2)}`, `absorbs the dilaton; x = 72βq² = ${xMass.toExponential(2)}`],
                ["Graviton h_μν", "2", "untwisted H₊", "not tabulated in Paper 2", "massless"],
              ].map(([f, s, sec, z, n]) => (
                <tr key={f as string} className="border-b border-gray-800">
                  <td className="py-2 pr-4 text-gray-200">{f}</td>
                  <td className="py-2 pr-4">{s}</td>
                  <td className="py-2 pr-4"
                    style={{ color: (sec as string).startsWith("twisted") ? "#ec4899" : "#22d3ee" }}>
                    {sec}
                  </td>
                  <td className="py-2 pr-4 text-amber-300">{z}</td>
                  <td className="py-2 text-gray-500 font-sans">{n}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </Panel>
    </div>
  );
}
