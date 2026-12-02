/**
 * Saddle tab scene — the no-boundary selection (Paper 1 Thm 1; Paper 2 Prop. 3), drawn one dimension down.
 *
 *  - Left: the round sphere S⁴ (as S²). Orientable: a consistent outward normal exists (arrows). Least action
 *    overall, I = −384π²β, but excluded by Principle O.
 *  - Right: RP⁴ (as RP²) — one hemisphere whose rim is glued antipodally (colour-matched rim points are one
 *    point). Half the volume, I = −192π²β: the dominant non-orientable saddle.
 *  - Behind it: other non-orientable saddles, schematic, all with Vol < ½ Vol(S⁴) (Paper 1, Thm 1).
 *  - The labels show the actions at the current β. Both scale linearly in β, so moving β changes the numbers
 *    and nothing else: the selection is β-independent.
 */

import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import * as THREE from "three";
import { useStore } from "../../store/useStore";
import { ACTION_S4_COEFF, ACTION_RP4_COEFF } from "../../data/constants";
import { ArrowMesh, aim, Label } from "./common";

const R = 0.78;
const RIGHT = new THREE.Vector3(1, 0, -1).normalize(); // screen-right for the default camera
const P_S4 = RIGHT.clone().multiplyScalar(-0.75).add(new THREE.Vector3(0, 1.05, 0));
const P_RP4 = RIGHT.clone().multiplyScalar(-0.75).add(new THREE.Vector3(0, -0.85, 0));
const side = (p: THREE.Vector3, dy: number): [number, number, number] => {
  const q = p.clone().add(RIGHT.clone().multiplyScalar(R + 0.2)).add(new THREE.Vector3(0, dy, 0));
  return [q.x, q.y, q.z];
};

const RIM_HUES = ["#f87171", "#fb923c", "#facc15", "#4ade80", "#22d3ee", "#818cf8"];

function fmtSci(x: number) {
  const e = Math.floor(Math.log10(Math.abs(x)));
  return `${(x / Math.pow(10, e)).toFixed(2)}×10^${e}`;
}

/** Outward-normal arrows on the orientable sphere: a consistent choice exists everywhere. */
const NORMALS = (() => {
  const out: THREE.Vector3[] = [];
  const n = 14;
  for (let i = 0; i < n; i++) {
    const y = 1 - (2 * (i + 0.5)) / n;
    const r = Math.sqrt(1 - y * y);
    const a = i * 2.39996;
    out.push(new THREE.Vector3(r * Math.cos(a), y, r * Math.sin(a)));
  }
  return out;
})();

function OrientableSphere() {
  const g = useRef<THREE.Group>(null);
  const arrows = useRef<(THREE.Group | null)[]>([]);
  useFrame((_, d) => {
    if (g.current) g.current.rotation.y += d * 0.15;
    NORMALS.forEach((n, i) => aim(arrows.current[i], n.clone().multiplyScalar(R), n, 0.24));
  });
  return (
    <group ref={g}>
      <mesh>
        <sphereGeometry args={[R, 64, 32]} />
        <meshStandardMaterial color="#6366f1" transparent opacity={0.28} roughness={0.6} depthWrite={false} />
      </mesh>
      <mesh>
        <sphereGeometry args={[R * 1.002, 24, 12]} />
        <meshBasicMaterial color="#a5b4fc" wireframe transparent opacity={0.18} />
      </mesh>
      {NORMALS.map((_, i) => (
        <group key={i} ref={(el) => { arrows.current[i] = el; }}><ArrowMesh color="#a5b4fc" opacity={0.75} /></group>
      ))}
    </group>
  );
}

function Hemisphere({ scale = 1, squash = 1, color = "#10b981", rim = true, opacity = 0.75 }: {
  scale?: number; squash?: number; color?: string; rim?: boolean; opacity?: number;
}) {
  const g = useRef<THREE.Group>(null);
  useFrame((_, d) => { if (g.current) g.current.rotation.y += d * 0.15; });
  const dots = useMemo(() => {
    const out: { p: [number, number, number]; c: string }[] = [];
    RIM_HUES.forEach((c, i) => {
      const a = (i / RIM_HUES.length) * Math.PI;
      out.push({ p: [R * Math.cos(a), 0, R * Math.sin(a)], c }, { p: [-R * Math.cos(a), 0, -R * Math.sin(a)], c });
    });
    return out;
  }, []);
  return (
    <group ref={g} scale={[scale, scale * squash, scale]}>
      <mesh>
        <sphereGeometry args={[R, 64, 32, 0, Math.PI * 2, 0, Math.PI / 2]} />
        <meshStandardMaterial color={color} emissive={color} emissiveIntensity={0.25} transparent opacity={opacity}
          side={THREE.DoubleSide} roughness={0.5} depthWrite={false} />
      </mesh>
      <mesh rotation={[Math.PI / 2, 0, 0]}>
        <torusGeometry args={[R, 0.016, 8, 120]} />
        <meshBasicMaterial color="#ffffff" />
      </mesh>
      {rim && dots.map((d, i) => (
        <mesh key={i} position={d.p}>
          <sphereGeometry args={[0.06, 14, 10]} />
          <meshBasicMaterial color={d.c} />
        </mesh>
      ))}
      {rim && (
        <lineSegments>
          <bufferGeometry>
            <bufferAttribute attach="attributes-position" args={[new Float32Array(dots.flatMap((d) => d.p)), 3]} />
          </bufferGeometry>
          <lineBasicMaterial color="#e2e8f0" transparent opacity={0.3} />
        </lineSegments>
      )}
    </group>
  );
}

export function SaddleScene() {
  const beta = useStore((s) => s.beta);
  const IS4 = ACTION_S4_COEFF * beta;
  const IRP4 = ACTION_RP4_COEFF * beta;
  const xMark = useRef<THREE.Group>(null);
  useFrame(({ clock }) => {
    if (xMark.current) xMark.current.scale.setScalar(1 + 0.06 * Math.sin(clock.getElapsedTime() * 2));
  });

  const back = P_RP4.clone().add(RIGHT.clone().multiplyScalar(1.75)).add(new THREE.Vector3(0, -0.5, 0));
  const back2 = P_RP4.clone().add(RIGHT.clone().multiplyScalar(2.45)).add(new THREE.Vector3(0, -0.5, 0));
  const L = { anchor: [0, 0.5] as [number, number] };

  return (
    <group>
      <group position={P_S4}><OrientableSphere /></group>
      <group position={P_RP4}><Hemisphere /></group>
      <group position={back}><Hemisphere scale={0.42} squash={0.6} color="#64748b" rim={false} opacity={0.5} /></group>
      <group position={back2}><Hemisphere scale={0.36} squash={1.5} color="#64748b" rim={false} opacity={0.5} /></group>

      <group ref={xMark} position={P_S4}>
        <Label text="✕ excluded by Principle O" position={[0, R + 0.18, 0]} color="#fca5a5" border="rgba(248,113,113,0.7)" />
      </group>
      <Label text="S⁴ (orientable)" position={side(P_S4, 0.2)} color="#c7d2fe" {...L} />
      <Label text="Vol = Vol(S⁴)" position={side(P_S4, 0.0)} color="#c7d2fe" height={0.034} {...L} />
      <Label text={`I = −384π²β = ${fmtSci(IS4).replace("-", "−")}`} position={side(P_S4, -0.2)} color="#c7d2fe" height={0.034} {...L} />

      <Label text="✓ dominant non-orientable saddle" position={[P_RP4.x, P_RP4.y + R + 0.12, P_RP4.z]} color="#6ee7b7" border="rgba(52,211,153,0.7)" />
      <Label text="RP⁴ (non-orientable)" position={side(P_RP4, 0.66)} color="#a7f3d0" {...L} />
      <Label text="Vol = ½ Vol(S⁴)" position={side(P_RP4, 0.43)} color="#a7f3d0" height={0.034} {...L} />
      <Label text={`I = −192π²β = ${fmtSci(IRP4).replace("-", "−")}`} position={side(P_RP4, 0.2)} color="#a7f3d0" height={0.034} {...L} />
      <Label text="others: Vol < ½ Vol(S⁴)" position={[back.x + RIGHT.x * 0.35, back.y - 0.12, back.z + RIGHT.z * 0.35]} color="#94a3b8" height={0.032} />

      <Label text="e^(−I) alone would pick S⁴; Principle O removes it" position={[0, -1.95, 0]} color="#e2e8f0" height={0.034} anchor={[0.5, 0.5]} />
      <Label text={`β = ${fmtSci(beta)} rescales both actions: the choice stays`} position={[0, -2.2, 0]} color="#94a3b8" height={0.032} anchor={[0.5, 0.5]} />
    </group>
  );
}
