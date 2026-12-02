/**
 * Dark Matter tab scene — Weyl-vector relics in a comoving box, and a gauge of Ω_ω h² against the observed 0.12.
 *
 *  - Particle count ∝ Ω_ω h² / 0.12 (capped at 4× for display): fewer than the "observed" count means the
 *    relic is a fraction of the dark matter; more means it overcloses (Paper 3, Prop. 7).
 *  - The particles only drift: the relic interacts gravitationally only.
 *  - Gauge: log scale 10⁻³–10; the line is Planck's 0.120; the bar is the abundance at the current q/√η and T_rh,
 *    from the paper's table (∝ (q/√η)^−14 outside it), scaled ∝ T_rh (Paper 3 v2, Prop. 7(ii)).
 */

import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import * as THREE from "three";
import { useStore } from "../../store/useStore";
import { relicOmegaH2, weylVacuumMassGeV, OBS } from "../../data/constants";
import { Label } from "./common";

const RIGHT = new THREE.Vector3(1, 0, -1).normalize();
const BOX = 2.1;
const N_OBS = 260;   // particles drawn at Ω h² = 0.12
const N_MAX = 4 * N_OBS;
const C_BOX = RIGHT.clone().multiplyScalar(-0.55).add(new THREE.Vector3(0, 0.35, 0));
const C_GAUGE = RIGHT.clone().multiplyScalar(1.25).add(new THREE.Vector3(0, -1.2, 0));
const GH = 2.9; // gauge height

const gaugeY = (om: number) => Math.max(0, Math.min(1, (Math.log10(om) + 3) / 4)) * GH;

function fmt(x: number) {
  return x < 0.01 || x >= 100 ? x.toExponential(2) : x.toFixed(3);
}

export function DarkMatterScene() {
  const q = useStore((s) => s.q);
  const eta = useStore((s) => s.eta);
  const x = q / Math.sqrt(eta);
  const tRh = Math.pow(10, useStore((s) => s.tRhExp));
  const { value: om, extrapolated } = relicOmegaH2(x, tRh);
  const ratio = om / OBS.omega_dm_planck.value;
  const n = Math.round(Math.min(N_MAX, N_OBS * ratio));
  const status = ratio > 1.05 ? "over" : ratio < 0.95 ? "fraction" : "all";
  const col = status === "over" ? "#f87171" : status === "fraction" ? "#fbbf24" : "#22d3ee";

  const seeds = useMemo(() => {
    let s = 12345;
    const rnd = () => ((s = (s * 16807) % 2147483647) / 2147483647);
    return Array.from({ length: N_MAX }, () => ({
      p: new THREE.Vector3(rnd() - 0.5, rnd() - 0.5, rnd() - 0.5).multiplyScalar(BOX),
      v: new THREE.Vector3(rnd() - 0.5, rnd() - 0.5, rnd() - 0.5).multiplyScalar(0.12),
    }));
  }, []);

  const mesh = useRef<THREE.InstancedMesh>(null);
  const bar = useRef<THREE.Mesh>(null);
  const dummy = useMemo(() => new THREE.Object3D(), []);
  const colour = useMemo(() => new THREE.Color(col), [col]);

  useFrame((_, d) => {
    if (mesh.current) {
      for (let i = 0; i < n; i++) {
        const s = seeds[i];
        s.p.addScaledVector(s.v, d);
        for (const k of ["x", "y", "z"] as const) {
          if (s.p[k] > BOX / 2) s.p[k] -= BOX;
          if (s.p[k] < -BOX / 2) s.p[k] += BOX;
        }
        dummy.position.copy(s.p).add(C_BOX);
        dummy.updateMatrix();
        mesh.current.setMatrixAt(i, dummy.matrix);
        mesh.current.setColorAt(i, colour);
      }
      mesh.current.count = n;
      mesh.current.instanceMatrix.needsUpdate = true;
      if (mesh.current.instanceColor) mesh.current.instanceColor.needsUpdate = true;
    }
    if (bar.current) {
      const target = Math.max(0.001, gaugeY(om));
      bar.current.scale.y += (target - bar.current.scale.y) * Math.min(1, d * 6);
      bar.current.position.y = C_GAUGE.y + bar.current.scale.y / 2;
    }
  });

  const tick = (v: number, label: string, strong = false) => (
    <group key={label}>
      <mesh position={[C_GAUGE.x, C_GAUGE.y + gaugeY(v), C_GAUGE.z]}>
        <boxGeometry args={[strong ? 0.62 : 0.32, strong ? 0.025 : 0.012, strong ? 0.62 : 0.32]} />
        <meshBasicMaterial color={strong ? "#ffffff" : "#64748b"} />
      </mesh>
      <Label text={label} position={[C_GAUGE.x + RIGHT.x * 0.36, C_GAUGE.y + gaugeY(v), C_GAUGE.z + RIGHT.z * 0.36]}
        color={strong ? "#ffffff" : "#94a3b8"} height={strong ? 0.03 : 0.026} anchor={[0, 0.5]} />
    </group>
  );

  return (
    <group>
      {/* Comoving box */}
      <mesh position={C_BOX}>
        <boxGeometry args={[BOX, BOX, BOX]} />
        <meshBasicMaterial color="#334155" transparent opacity={0.08} depthWrite={false} />
      </mesh>
      <lineSegments position={C_BOX}>
        <edgesGeometry args={[new THREE.BoxGeometry(BOX, BOX, BOX)]} />
        <lineBasicMaterial color="#64748b" />
      </lineSegments>
      <instancedMesh ref={mesh} args={[undefined, undefined, N_MAX]}>
        <sphereGeometry args={[0.035, 8, 6]} />
        <meshBasicMaterial color="#ffffff" />
      </instancedMesh>
      <Label text="comoving volume: Weyl-vector relics" position={[C_BOX.x, C_BOX.y + BOX / 2 + 0.15, C_BOX.z]} color="#a5f3fc" height={0.032} />
      <Label text={`${n} drawn${N_OBS * ratio > N_MAX ? ` (capped; ${ratio.toFixed(1)}× needed)` : ""} · ${N_OBS} = all of the dark matter`} position={[C_BOX.x, C_BOX.y - BOX / 2 - 0.12, C_BOX.z]} color="#94a3b8" height={0.028} anchor={[0.5, 1]} />

      {/* Gauge */}
      <mesh position={[C_GAUGE.x, C_GAUGE.y + GH / 2, C_GAUGE.z]}>
        <boxGeometry args={[0.3, GH, 0.3]} />
        <meshBasicMaterial color="#1e293b" transparent opacity={0.6} />
      </mesh>
      <lineSegments position={[C_GAUGE.x, C_GAUGE.y + GH / 2, C_GAUGE.z]}>
        <edgesGeometry args={[new THREE.BoxGeometry(0.3, GH, 0.3)]} />
        <lineBasicMaterial color="#475569" />
      </lineSegments>
      <mesh ref={bar} position={[C_GAUGE.x, C_GAUGE.y, C_GAUGE.z]}>
        <boxGeometry args={[0.22, 1, 0.22]} />
        <meshStandardMaterial color={col} emissive={col} emissiveIntensity={0.5} />
      </mesh>
      {tick(0.001, "10⁻³")}{tick(0.01, "10⁻²")}{tick(1, "1")}{tick(10, "10")}
      {tick(OBS.omega_dm_planck.value, "0.120 obs.", true)}
      <Label text={`Ω_ω h² = ${fmt(om)}${extrapolated ? " (∝ x⁻¹⁴)" : ""}`} position={[C_GAUGE.x, C_GAUGE.y + GH + 0.12, C_GAUGE.z]} color={col} height={0.032} />

      <Label text={status === "over" ? "overcloses: excluded" : status === "fraction" ? "allowed: a fraction of the dark matter" : "all of the dark matter"}
        position={[0, -1.75, 0]} color={col} height={0.036} anchor={[0.5, 0.5]} />
      <Label text={`q/√η = ${x.toExponential(2)}   T_rh = ${tRh.toExponential(1)} GeV   m_ω = ${weylVacuumMassGeV(q, eta).toExponential(2)} GeV`} position={[0, -2.02, 0]} color="#e2e8f0" height={0.03} anchor={[0.5, 0.5]} />
      <Label text="gravitational only if (Φ/√F)·W·B is absent: the particles just drift" position={[0, -2.26, 0]} color="#94a3b8" height={0.028} anchor={[0.5, 0.5]} />
    </group>
  );
}
