/**
 * ξ_H explorer — the Higgs curvature coupling. Decided 11 Oct: the conformal value −1/6, an ADOPTED input
 * (matter blind to the Weyl connection); only ξ_H < 0 is derived (xi_H_derivation_test). Window = alternative.
 *
 * Scaling (Higgs channel dominant): Γ ∝ (1+6ξ_H)², T_rh ∝ |1+6ξ_H| (5×10⁹ GeV at ξ_H = 0),
 * N* = 51.2 + (1/6) ln[(1+6ξ_H)²] (dN_star/dlnΓ = 1/6, Paper 5 Table 10). Reproduces Paper 3's table
 * (ξ_H = 1, 10: 51.8, 52.6) and the window N* = 51.1–51.4 (Paper 4, §5).
 * Higgs safety and benchmarks: Paper 4 §5; notes/higgs_after_inflation_note_2026-10-07.md;
 * notes/conformal_higgs_note_2026-10-09.md. GW break: f_rh = 2.65×10⁻⁸ Hz × T_rh/GeV.
 */

import { useState } from "react";
import { nsOfN, rOfN } from "../../data/paper5";

type Tone = "ok" | "warn" | "bad";

function higgsStatus(xi: number): { text: string; tone: Tone } {
  if (Math.abs(xi + 1 / 6) <= 0.02) return { text: "adopted benchmark: safe for m_t ≤ 172.4 GeV (0.4σ below 172.57 ± 0.29); the only value fixed under running", tone: "ok" };
  if (xi > 0.005) return { text: "fails during inflation: the light Higgs probes the region where the SM quartic is negative", tone: "bad" };
  if (xi > -0.03) return { text: "v1's minimal coupling: safe only for m_t ≤ 170.9 GeV — disfavoured at 2–3σ by the top mass", tone: "bad" };
  if (xi > -0.1) return { text: "safe during inflation (ξ_H ≲ −0.06), but after it only for m_t ≤ 171.1 GeV at −0.06 — disfavoured at 2–3σ", tone: "bad" };
  if (xi > -0.3) return { text: "between the benchmarks: not established", tone: "warn" };
  if (xi >= -0.5) return { text: "Higgs window (the alternative): safe for m_t ≤ 172.3 GeV (0.5σ)", tone: "ok" };
  if (xi >= -0.7) return { text: "beyond the window studied", tone: "warn" };
  return { text: "excluded: the oscillating Higgs mass drives a tachyonic resonance after inflation", tone: "bad" };
}

function leptogenesis(xi: number): string {
  if (Math.abs(xi + 1 / 6) <= 0.02) return "non-thermal, built into reheating (φ → N₁N₁); the observed asymmetry fixes M₁";
  const pts: [number, number][] = [[0, 1.1], [-0.06, 0.72], [-0.3, 0.9], [-0.4, 1.6], [-0.5, 2.2]];
  const near = pts.reduce((a, b) => (Math.abs(b[0] - xi) < Math.abs(a[0] - xi) ? b : a));
  const thermal = Math.abs(near[0] - xi) < 0.03 ? `thermal margin ${near[1]} at ξ_H = ${near[0]}` : "thermal margin tabulated at 0, −0.06, −0.3, −0.4, −0.5";
  return `${thermal}; thermal needs ξ_H ≲ −0.32; non-thermal N₁ works for M₁ ≳ 3×10¹² GeV from 0 to −0.5`;
}

const TONE: Record<Tone, string> = {
  ok: "bg-emerald-900/20 border-emerald-800 text-emerald-300",
  warn: "bg-amber-900/20 border-amber-800 text-amber-300",
  bad: "bg-red-900/20 border-red-800 text-red-300",
};

export function XiHExplorer() {
  const [xi, setXi] = useState(-1 / 6);
  const a = Math.abs(1 + 6 * xi);
  const conformal = Math.abs(xi + 1 / 6) <= 0.02;
  const scalingValid = a >= 0.25;
  const N = 51.2 + Math.log(a) / 3; // dN*/dlnΓ = 1/6, Γ ∝ a²
  const Trh = 5e9 * a;
  const status = higgsStatus(xi);

  const W = 480, px = 20;
  const x0 = -0.8, x1 = 1.0;
  const X = (v: number) => px + ((v - x0) / (x1 - x0)) * (W - 2 * px);
  const bands: [number, number, string][] = [
    [-0.8, -0.7, "#f8717140"], [-0.7, -0.5, "#fbbf2430"], [-0.5, -0.3, "#34d39950"],
    [-0.3, -0.06, "#fbbf2430"], [-0.06, 1.0, "#f8717140"],
  ];

  return (
    <div className="space-y-3 text-xs">
      <div className="flex flex-wrap items-center gap-2">
        <span className="text-gray-400">Benchmarks:</span>
        {[
          { v: -1 / 6, l: "conformal −1/6 (adopted)" },
          { v: -0.4, l: "window −0.4 (alternative)" },
          { v: 0, l: "v1: 0" },
        ].map((b) => (
          <button key={b.l} onClick={() => setXi(b.v)}
            className={`px-2 py-0.5 rounded border text-[11px] ${Math.abs(xi - b.v) < 0.005 ? "border-cyan-400 text-cyan-300 bg-cyan-500/10" : "border-gray-700 text-gray-400 hover:border-gray-500"}`}>
            {b.l}
          </button>
        ))}
        <span className="ml-auto rounded border border-emerald-700 bg-emerald-900/30 px-2 py-0.5 text-[10px] uppercase tracking-wider text-emerald-300">adopted 11 Oct · an input</span>
      </div>

      <svg viewBox={`0 0 ${W} 46`} className="w-full">
        {bands.map(([a0, a1, c], i) => <rect key={i} x={X(a0)} y={6} width={X(a1) - X(a0)} height={18} fill={c} />)}
        <line x1={X(-1 / 6)} x2={X(-1 / 6)} y1={2} y2={28} stroke="#34d399" strokeWidth={2} />
        <circle cx={X(xi)} cy={15} r={6} fill="#22d3ee" stroke="#111827" strokeWidth={2} />
        {[-0.8, -0.5, -0.3, 0, 0.5, 1].map((v) => <text key={v} x={X(v)} y={40} textAnchor="middle" fill="#6b7280" fontSize={10}>{v}</text>)}
      </svg>
      <div>
        <div className="flex justify-between text-gray-400 mb-1"><span>ξ_H (Higgs curvature coupling; conformal value −1/6)</span><span className="font-mono text-cyan-300">{xi.toFixed(3)}</span></div>
        <input type="range" min={-0.8} max={1} step={0.005} value={xi} onChange={(e) => setXi(parseFloat(e.target.value))} className="w-full" />
      </div>

      {conformal ? (
        <div className="grid grid-cols-2 md:grid-cols-5 gap-2 font-mono">
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">channel</p><p className="text-gray-200">φ → N₁N₁</p></div>
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">T_rh (GeV)</p><p className="text-gray-200">0.8–3.1×10⁸</p></div>
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">N*</p><p className="text-gray-200">49.8–50.3</p></div>
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">n_s</p><p className="text-gray-200">0.9614–0.9617</p></div>
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">GW break</p><p className="text-gray-200">2–8 Hz</p></div>
        </div>
      ) : scalingValid ? (
        <div className="grid grid-cols-2 md:grid-cols-5 gap-2 font-mono">
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">Γ / Γ(0)</p><p className="text-gray-200">{(a * a).toFixed(2)}</p></div>
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">T_rh (GeV)</p><p className="text-gray-200">{Trh.toExponential(1)}</p></div>
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">N*</p><p className="text-gray-200">{N.toFixed(2)}</p></div>
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">n_s, r</p><p className="text-gray-200">{nsOfN(N).toFixed(4)}, {(rOfN(N) * 1e3).toFixed(2)}e-3</p></div>
          <div className="rounded bg-gray-800 p-2"><p className="text-gray-500">GW break</p><p className="text-gray-200">{(2.65e-8 * Trh).toPrecision(2)} Hz</p></div>
        </div>
      ) : (
        <div className="rounded bg-gray-800 p-2 text-gray-400">
          Near the conformal value the Higgs channel ∝ (1+6ξ_H)² is suppressed and the N₁ and anomaly channels compete;
          not modelled here. At exactly −1/6 the conformal benchmark applies.
        </div>
      )}

      <div className={`rounded border p-2 text-[11px] ${TONE[status.tone]}`}>Higgs: {status.text}</div>
      <div className="rounded bg-gray-800/80 p-2 text-[11px] text-gray-400">Leptogenesis: {leptogenesis(xi)}</div>
      <p className="text-[10px] text-gray-500">
        Away from −1/6 the numbers use the Higgs-channel scaling T_rh ∝ |1+6ξ_H|, N* = 51.2 + (1/6) ln(1+6ξ_H)², which
        reproduces paper 3's table and the window's N* = 51.1–51.4. Why −1/6: it is the fixed point of the running, and at
        it the Higgs, like every Standard Model field, needs no Weyl connection to be Weyl invariant. The framework derives
        only ξ_H &lt; 0 (no Higgs zero mode on the saddle), so the conformal value is adopted as one rule: matter is blind to
        the Weyl connection. The data lean to the window by Δχ² = 0.7–2.1 where they prefer a high n_s (0.1–0.4σ); the
        GW background breaks at 2–8 Hz (conformal) or 110–270 Hz (window), which a DECIGO/BBO-class mission could tell apart.
      </p>
    </div>
  );
}
