/**
 * Vacuum & Data tab scene (Paper 5) — the predicted distribution of log₁₀ ρ_Λ/M_P⁴.
 *
 *  - Flat prior (Prop. 2) × observations per causal patch (Prop. 3) → the ridge. Drawn as a split normal
 *    through the paper's median and 68% range for the selected delay (Table 1); the bright part is the 68%.
 *  - White beam: the observed −120.2, with its quantile.
 *  - Diamond under the axis: the scaling 3h²(t_P/t_obs)² at the chosen observer epoch (eq. scaling).
 *  - Left: Hawking's peak at Λ → 0⁺ sits at −∞ on this axis; the twist removes it.
 */

import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import * as THREE from "three";
import { useStore } from "../../store/useStore";
import { RHO_PREDICTION, RHO_OBSERVED_LOG, rhoScalingLog } from "../../data/paper5";
import { Label } from "./common";

const L0 = -124.5, L1 = -117.5, W = 2.15, HPEAK = 1.7, Y0 = -0.55, DEPTH = 0.3;
const X = (l: number) => ((l - (L0 + L1) / 2) / ((L1 - L0) / 2)) * W;

function splitNormal(l: number, m: number, lo: number, hi: number) {
  const s = l < m ? m - lo : hi - m;
  return Math.exp(-0.5 * ((l - m) / s) ** 2);
}

function ridgeShape(m: number, lo: number, hi: number, a: number, b: number) {
  const sh = new THREE.Shape();
  sh.moveTo(X(a), 0);
  const n = 120;
  for (let i = 0; i <= n; i++) {
    const l = a + ((b - a) * i) / n;
    sh.lineTo(X(l), splitNormal(l, m, lo, hi) * HPEAK);
  }
  sh.lineTo(X(b), 0);
  sh.lineTo(X(a), 0);
  return sh;
}

export function VacuumScene() {
  const row = useStore((s) => s.vacDelay);
  const tObs = useStore((s) => s.tObs);
  const P = RHO_PREDICTION[row];
  const scal = rhoScalingLog(tObs);

  const { full, core } = useMemo(() => {
    const opts = { depth: DEPTH, bevelEnabled: false, curveSegments: 1 };
    const full = new THREE.ExtrudeGeometry(ridgeShape(P.median, P.lo, P.hi, L0, L1), opts);
    const core = new THREE.ExtrudeGeometry(ridgeShape(P.median, P.lo, P.hi, P.lo, P.hi), { ...opts, depth: DEPTH + 0.02 });
    full.translate(0, 0, -DEPTH / 2); core.translate(0, 0, -(DEPTH + 0.02) / 2);
    return { full, core };
  }, [P]);

  const diamond = useRef<THREE.Mesh>(null);
  const beam = useRef<THREE.Mesh>(null);
  useFrame(({ clock }, d) => {
    const t = clock.getElapsedTime();
    if (diamond.current) {
      diamond.current.rotation.y += d * 1.5;
      const tx = X(Math.max(L0, Math.min(L1, scal)));
      diamond.current.position.x += (tx - diamond.current.position.x) * Math.min(1, d * 8);
    }
    if (beam.current) (beam.current.material as THREE.MeshBasicMaterial).opacity = 0.55 + 0.25 * Math.sin(t * 2.4);
  });

  const obsY = splitNormal(RHO_OBSERVED_LOG, P.median, P.lo, P.hi) * HPEAK;

  return (
    <group rotation={[0, Math.PI / 4, 0]} position={[0, Y0, 0]}>
      {/* flat prior plate */}
      <mesh position={[0, -0.03, 0]}>
        <boxGeometry args={[2 * W, 0.04, DEPTH + 0.25]} />
        <meshStandardMaterial color="#334155" emissive="#1e293b" />
      </mesh>
      <Label text="flat prior (the twist removes Hawking's peak)" position={[0, -0.12, DEPTH]} color="#94a3b8" height={0.026} anchor={[0.5, 1]} />

      {/* ridge */}
      <mesh geometry={full}><meshStandardMaterial color="#92400e" emissive="#78350f" emissiveIntensity={0.4} transparent opacity={0.6} /></mesh>
      <mesh geometry={core}><meshStandardMaterial color="#fbbf24" emissive="#f59e0b" emissiveIntensity={0.45} /></mesh>
      <Label text={`median ${P.median.toFixed(1)}  ·  68% [${P.lo}, ${P.hi}]`} position={[X(P.median), HPEAK + 0.15, 0]} color="#fcd34d" height={0.032} />
      <Label text={`delay: ${P.delay}`} position={[X(P.median), HPEAK + 0.42, 0]} color="#94a3b8" height={0.027} />

      {/* observed */}
      <mesh ref={beam} position={[X(RHO_OBSERVED_LOG), 1.1, 0]}>
        <cylinderGeometry args={[0.025, 0.025, 2.2, 12]} />
        <meshBasicMaterial color="#ffffff" transparent opacity={0.7} />
      </mesh>
      <mesh position={[X(RHO_OBSERVED_LOG), obsY, 0]}>
        <sphereGeometry args={[0.07, 16, 12]} /><meshBasicMaterial color="#ffffff" />
      </mesh>
      <Label text={`observed −120.2 · quantile ${P.quantile}`} position={[X(RHO_OBSERVED_LOG) + 0.05, 2.25, 0]} color="#ffffff" height={0.03} anchor={[0, 0]} />

      {/* axis ticks */}
      {Array.from({ length: 7 }, (_, i) => -124 + i).map((l) => (
        <group key={l}>
          <mesh position={[X(l), -0.06, DEPTH / 2 + 0.13]}><boxGeometry args={[0.012, 0.08, 0.012]} /><meshBasicMaterial color="#64748b" /></mesh>
          <Label text={`${l}`} position={[X(l), -0.33, DEPTH / 2 + 0.13]} color="#94a3b8" height={0.024} anchor={[0.5, 1]} />
        </group>
      ))}
      <Label text="log₁₀ ρ_Λ / M_P⁴" position={[X(L1), 0.12, DEPTH / 2 + 0.13]} color="#cbd5e1" height={0.028} anchor={[1, 0]} />

      {/* scaling marker */}
      <mesh ref={diamond} position={[X(scal), -0.78, 0]}>
        <octahedronGeometry args={[0.1, 0]} />
        <meshStandardMaterial color="#38bdf8" emissive="#0ea5e9" emissiveIntensity={0.6} />
      </mesh>
      <Label text={`3h²(t_P/t_obs)² at t_obs = ${tObs.toFixed(1)} Gyr → ${scal.toFixed(2)}`} position={[0, -1.0, 0]} color="#7dd3fc" height={0.03} anchor={[0.5, 1]} />

      {/* Hawking's peak and the sign */}
      <Label text="← Hawking's peak at Λ → 0⁺ (−∞ here)" position={[X(L0), 0.55, 0]} color="#64748b" height={0.026} anchor={[0, 0.5]} />
      <Label text="given Λ > 0 · the sign is not derived (94% of observers would see Λ < 0)" position={[0, -1.3, 0]} color="#94a3b8" height={0.026} anchor={[0.5, 1]} />
    </group>
  );
}
