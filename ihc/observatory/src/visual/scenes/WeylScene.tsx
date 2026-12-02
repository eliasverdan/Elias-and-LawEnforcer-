/**
 * Weyl tab scene — the Weyl vector ω as a tangent vector field on the saddle (drawn on S²).
 *
 *  - ω is untwisted (Paper 2, Lemma 1): ω(−x) = dA·ω(x). The arrows show a standing massive mode
 *    ω = A cos(kπy) cos(Ωt) e_φ. Since e_φ(−x) = −e_φ(x) = dA e_φ(x) and cos(kπy) is even, the pattern is
 *    exactly even under the identification, as an untwisted field must be.
 *  - Arrow colour: m_ω/M_P at the current q and φ, m_ω² = q²(3M²/2 + Φ²/4) (amber → white as it grows).
 *  - Angular wavelength and frequency: m_ω/H = √(72β)·q — a vector heavy compared with the horizon
 *    oscillates over shorter scales. Schematic mapping; the numbers in the labels are exact.
 */

import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import * as THREE from "three";
import { useStore } from "../../store/useStore";
import { weylMassOverMP, weylVacuumMassGeV, M_PL_GEV } from "../../data/constants";
import { PhiFromphi } from "../../math/potential";
import { ArrowMesh, aim, Label } from "./common";

const R = 1.45;
const N = 170;

const PTS = (() => {
  const out: THREE.Vector3[] = [];
  for (let i = 0; i < N; i++) {
    const y = 1 - (2 * (i + 0.5)) / N;
    if (Math.abs(y) > 0.93) continue;
    const r = Math.sqrt(1 - y * y);
    const a = i * 2.39996;
    out.push(new THREE.Vector3(r * Math.cos(a), y, r * Math.sin(a)));
  }
  return out;
})();
const EPHI = PTS.map((p) => new THREE.Vector3(-p.z, 0, p.x).normalize());

function fmtSci(x: number) {
  const e = Math.floor(Math.log10(Math.abs(x)));
  return `${(x / Math.pow(10, e)).toFixed(2)}×10^${e}`;
}

export function WeylScene() {
  const beta = useStore((s) => s.beta);
  const q = useStore((s) => s.q);
  const eta = useStore((s) => s.eta);
  const phi = useStore((s) => s.phiOverM);

  const m = weylMassOverMP(q, PhiFromphi(phi));
  const mNorm = Math.max(0, Math.min(1, (Math.log10(m) + 8) / 6));
  const mOverH = Math.sqrt(72 * beta) * q;               // on the saddle: √x, x = 72βq²
  const xNorm = Math.max(0, Math.min(1, (Math.log10(mOverH * mOverH) + 3) / 6));
  const k = 1 + 6 * xNorm;
  const omega = 0.6 + 2.6 * xNorm;

  const colour = useMemo(() => new THREE.Color("#f59e0b").lerp(new THREE.Color("#fef3c7"), 0.75 * mNorm), [mNorm]);
  const hex = "#" + colour.getHexString();

  const arrows = useRef<(THREE.Group | null)[]>([]);
  const spin = useRef<THREE.Group>(null);
  useFrame(({ clock }, d) => {
    const t = clock.getElapsedTime();
    if (spin.current) spin.current.rotation.y += d * 0.06;
    const c = Math.cos(omega * t);
    const ct = Math.sign(c) * (0.4 + 0.6 * Math.abs(c)); // reverses each half-period, never fully vanishes
    PTS.forEach((p, i) => {
      const f = Math.cos(k * Math.PI * p.y) * ct;
      const dir = EPHI[i].clone().multiplyScalar(f >= 0 ? 1 : -1);
      aim(arrows.current[i], p.clone().multiplyScalar(R * 1.01), dir, 0.07 + 0.3 * Math.abs(f));
    });
  });

  return (
    <group>
      <group ref={spin}>
        <mesh>
          <sphereGeometry args={[R, 64, 32]} />
          <meshStandardMaterial color="#1e3a5f" transparent opacity={0.55} roughness={0.7} depthWrite={false} />
        </mesh>
        <mesh>
          <sphereGeometry args={[R * 1.002, 32, 16]} />
          <meshBasicMaterial color="#475569" wireframe transparent opacity={0.15} />
        </mesh>
        {PTS.map((_, i) => (
          <group key={i} ref={(el) => { arrows.current[i] = el; }}><ArrowMesh color={hex} /></group>
        ))}
      </group>

      <Label text="Weyl vector ω: untwisted, ω(−x) = dA·ω(x)" position={[0, R + 0.35, 0]} color="#fde68a" />
      <Label text={`m_ω at this φ = ${fmtSci(m * M_PL_GEV)} GeV`} position={[0, -R - 0.3, 0]} color={hex} height={0.036} anchor={[0.5, 1]} />
      <Label text={`m_ω/H on the saddle = √(72β)·q = ${mOverH < 0.01 ? mOverH.toExponential(2) : mOverH.toFixed(3)}`} position={[0, -R - 0.58, 0]} color="#e2e8f0" height={0.034} anchor={[0.5, 1]} />
      <Label text={`vacuum (dark-matter) mass = ${fmtSci(weylVacuumMassGeV(q, eta))} GeV`} position={[0, -R - 0.84, 0]} color="#94a3b8" height={0.032} anchor={[0.5, 1]} />
    </group>
  );
}
