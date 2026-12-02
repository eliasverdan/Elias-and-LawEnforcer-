/**
 * UnifiedScene — one Three.js canvas shared by the observatory tabs; each tab has its own scene.
 *
 *  rp4        — RP² = S²/ℤ₂ (the construction one dimension down): x and −x on a diameter, the twisted
 *               harmonic, a frame walk showing non-orientability, the fundamental domain
 *  selection  — S⁴ (orientable, excluded by Principle O) beside RP⁴ (half the volume); live actions
 *  weyl       — the Weyl vector as an untwisted standing massive mode; colour m_ω(q, φ), wavelength m_ω/H
 *  inflaton   — U(φ) in 3D with two balls rolling off the hilltop in opposite directions
 *  darkmatter — relic particles in a comoving box and a gauge of Ω h² against 0.120
 *  chain      — the 41 links of the derivation chain as beads, coloured by status
 *  vacuum     — the predicted distribution of log ρ_Λ against the observed value (paper 5)
 *  matter     — phasor wheel for Z± and the weight; Möbius band for the orientation bundle (paper 4)
 */

import type { ReactNode } from "react";
import { Canvas } from "@react-three/fiber";
import { OrbitControls } from "@react-three/drei";
import { useStore, type Module } from "../store/useStore";
import { RP4Scene } from "./scenes/RP4Scene";
import { SaddleScene } from "./scenes/SaddleScene";
import { WeylScene } from "./scenes/WeylScene";
import { InflatonScene } from "./scenes/InflatonScene";
import { DarkMatterScene } from "./scenes/DarkMatterScene";
import { MatterScene } from "./scenes/MatterScene";
import { VacuumScene } from "./scenes/VacuumScene";
import { ChainScene } from "./scenes/ChainScene";

const SCENES: Record<Module, ReactNode> = {
  rp4: <RP4Scene />,
  selection: <SaddleScene />,
  weyl: <WeylScene />,
  inflaton: <InflatonScene />,
  darkmatter: <DarkMatterScene />,
  matter: <MatterScene />,
  vacuum: <VacuumScene />,
  chain: <ChainScene />,
};

// ─── Mode label overlay ───────────────────────────────────────────────────────

const MODE_LABELS: Record<Module, { title: string; sub: string }> = {
  rp4:        { title: "RP⁴ = S⁴/ℤ₂, drawn one dimension down as RP² = S²/ℤ₂", sub: "x and −x are one point · colour: twisted harmonic, f(−x) = −f(x) · a frame walked from x to −x arrives with its green arrow reversed" },
  selection:  { title: "No-Boundary Saddles (drawn one dimension down)", sub: "S⁴ has the least action but is orientable · Principle O leaves RP⁴, half the volume, as the dominant saddle" },
  weyl:       { title: "Weyl Vector Field ω (drawn on S²)", sub: "arrows: a standing massive mode, even under x ↦ −x · colour: m_ω(q, φ) · wavelength and pace: m_ω/H = √(72β)·q" },
  inflaton:   { title: "Twisted inflaton: U(φ) = U₀(1 − 6η sinh²(φ/√6))²", sub: "starts on the hilltop, rolls to ±φ_v with opposite signs on the two sides · green: the observable window" },
  matter:     { title: "Fermions on RP⁴: the two Pin⁺ structures", sub: "Z₊ (amber) and Z₋ (teal) are conjugate phases; their average (green) is the weight · Möbius band: the twist relating s₊ and s₋" },
  chain:      { title: "The derivation chain, papers 1–5", sub: "one bead per link, principles at the top, data at the bottom · colour: status · click a bead to open it" },
  vacuum:     { title: "The predicted vacuum energy (paper 5)", sub: "flat prior × observations per causal patch, given Λ > 0 · white: observed · blue: the t_obs² scaling" },
  darkmatter: { title: "Weyl-vector dark matter", sub: "particles ∝ Ω_ω h² · gauge against the observed 0.120 · cyan: all of the DM · amber: a fraction · red: overcloses" },
};

// ─── Export ───────────────────────────────────────────────────────────────────

export function UnifiedScene() {
  const mode = useStore((s) => s.activeModule);
  const label = MODE_LABELS[mode];

  return (
    <div className="relative w-full h-full">
      <Canvas
        camera={{ position: [4.6, 2.3, 4.6], fov: 50 }}
        style={{ background: "#1e293b" }}
        gl={{ antialias: true, alpha: false }}
        onCreated={({ gl }) => gl.setClearColor(0x1e293b, 1)}
      >
        <ambientLight intensity={0.75} />
        <directionalLight position={[5, 5, 5]} intensity={1.1} />
        <pointLight position={[-4, -4, -4]} intensity={0.2} color="#6366f1" />
        {SCENES[mode]}
        <OrbitControls enablePan={false} enableZoom minDistance={2} maxDistance={14} />
      </Canvas>

      {/* Overlay label */}
      <div className="absolute bottom-4 left-4 pointer-events-none">
        <p className="text-xs font-semibold text-white/70 tracking-wide">{label.title}</p>
        <p className="hidden md:block text-[10px] text-white/40">{label.sub}</p>
      </div>
    </div>
  );
}
