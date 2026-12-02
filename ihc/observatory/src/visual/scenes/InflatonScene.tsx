/**
 * Inflaton tab scene — the potential U(φ) = U₀(1 − 6η sinh²(φ/√6))² (Paper 3, Prop. 1) as a 3D curve.
 *
 *  - U is even in φ: the hilltop at φ = 0 is where the twisted field starts (it vanishes on the throat,
 *    Paper 3, Prop. 3), and the two vacua ±φ_v (U = 0 exactly, Prop. 4) lie either side.
 *  - Two balls at ±φ: the twisted field rolls off the hilltop with opposite signs on the two sides of the
 *    seam, Φ(−t) = −Φ(t). They follow the φ slider and the "Roll to vacuum" button.
 *  - Marked: φ* (CMB pivot, N* ≃ 50.0), the end of inflation (ε = 1), the vacuum; the shaded band is the
 *    observable window. The curve and the marks follow η.
 */

import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import * as THREE from "three";
import { useStore } from "../../store/useStore";
import { potential, slowRollAtN } from "../../math/potential";
import { CMB_PREDICTIONS } from "../../data/constants";
import { Label } from "./common";

const RIGHT = new THREE.Vector3(1, 0, -1).normalize();
const UP = new THREE.Vector3(0, 1, 0);
const XS = 2.0;   // half-width of the drawn range (world units) for φ = ±1.1 φ_v
const YS = 2.1;   // height of U = U₀
const Y0 = -1.0;  // world y of U = 0

export function InflatonScene() {
  const eta = useStore((s) => s.eta);
  const phi = useStore((s) => s.phiOverM);

  const sr = useMemo(() => slowRollAtN(CMB_PREDICTIONS.Nstar, eta), [eta]);
  const phiMax = sr.phiV * 1.1;
  const U = (p: number) => potential(Math.abs(p), eta, 1) * 16; // U/U₀ (U₀ = 1/16β with β = 1)
  const at = (p: number, lift = 0) => {
    const x = (Math.max(-phiMax, Math.min(phiMax, p)) / phiMax) * XS;
    const y = Y0 + Math.min(1.15, U(p)) * YS + lift;
    return RIGHT.clone().multiplyScalar(x).add(UP.clone().multiplyScalar(y));
  };

  const { tube, fill, window } = useMemo(() => {
    const pts: THREE.Vector3[] = [];
    const n = 400;
    for (let i = 0; i <= n; i++) pts.push(at(-phiMax + (2 * phiMax * i) / n));
    const tube = new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 600, 0.028, 8, false);
    // translucent fill under the curve
    const pos: number[] = [];
    for (let i = 0; i < n; i++) {
      const a = pts[i], b = pts[i + 1];
      const a0 = a.clone().setY(Y0), b0 = b.clone().setY(Y0);
      pos.push(a0.x, a0.y, a0.z, a.x, a.y, a.z, b.x, b.y, b.z, a0.x, a0.y, a0.z, b.x, b.y, b.z, b0.x, b0.y, b0.z);
    }
    const fill = new THREE.BufferGeometry();
    fill.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3));
    // observable window φ* → φ_end, both sides
    const wpos: number[] = [];
    for (const sgn of [1, -1]) {
      const m = 60;
      for (let i = 0; i < m; i++) {
        const p1 = sgn * (sr.phiStar + ((sr.phiEnd - sr.phiStar) * i) / m);
        const p2 = sgn * (sr.phiStar + ((sr.phiEnd - sr.phiStar) * (i + 1)) / m);
        const a = at(p1), b = at(p2);
        const a0 = a.clone().setY(Y0), b0 = b.clone().setY(Y0);
        wpos.push(a0.x, a0.y, a0.z, a.x, a.y, a.z, b.x, b.y, b.z, a0.x, a0.y, a0.z, b.x, b.y, b.z, b0.x, b0.y, b0.z);
      }
    }
    const window = new THREE.BufferGeometry();
    window.setAttribute("position", new THREE.Float32BufferAttribute(wpos, 3));
    return { tube, fill, window };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [eta, sr]);

  const ballP = useRef<THREE.Mesh>(null);
  const ballN = useRef<THREE.Mesh>(null);
  const haloP = useRef<THREE.Mesh>(null);
  const haloN = useRef<THREE.Mesh>(null);
  useFrame(({ clock }) => {
    const t = clock.getElapsedTime();
    const pp = at(phi, 0.11), pn = at(-phi, 0.11);
    ballP.current?.position.copy(pp);
    ballN.current?.position.copy(pn);
    haloP.current?.position.copy(pp);
    haloN.current?.position.copy(pn);
    const k = 1 + 0.15 * Math.sin(t * 3);
    haloP.current?.scale.setScalar(k);
    haloN.current?.scale.setScalar(k);
  });

  const vline = (p: number, color: string) => {
    const a = at(p), b = a.clone().setY(Y0);
    const g = new THREE.BufferGeometry().setFromPoints([a.clone().add(UP.clone().multiplyScalar(0.25)), b]);
    return <primitive key={`${p}${color}`} object={new THREE.Line(g, new THREE.LineDashedMaterial({ color, dashSize: 0.06, gapSize: 0.05 }))} onUpdate={(l: THREE.Line) => l.computeLineDistances()} />;
  };
  const lbl = (p: number, dy: number): [number, number, number] => { const v = at(p, dy); return [v.x, v.y, v.z]; };

  const Uphi = U(phi);
  const PhiRatio = Math.min(1, Math.sinh(phi / Math.sqrt(6)) / Math.sinh(sr.phiV / Math.sqrt(6)));
  const stage = phi < 0.05 ? "hilltop: Φ = 0, the twist's start" : phi < sr.phiStar ? "early plateau (before the CMB scales)"
    : phi < sr.phiEnd ? "observable window: the CMB scales leave the horizon" : phi < sr.phiV - 0.02 ? "after inflation: falling to the vacuum" : "vacuum U = 0: reheating through the Weyl vector";

  return (
    <group>
      {/* axis */}
      <primitive object={new THREE.Line(new THREE.BufferGeometry().setFromPoints([at(-phiMax).setY(Y0), at(phiMax).setY(Y0)]), new THREE.LineBasicMaterial({ color: "#475569" }))} />
      <mesh geometry={fill}><meshBasicMaterial color="#6366f1" transparent opacity={0.1} side={THREE.DoubleSide} depthWrite={false} /></mesh>
      <mesh geometry={window}><meshBasicMaterial color="#10b981" transparent opacity={0.28} side={THREE.DoubleSide} depthWrite={false} /></mesh>
      <mesh geometry={tube}><meshStandardMaterial color="#a5b4fc" emissive="#6366f1" emissiveIntensity={0.5} roughness={0.4} /></mesh>

      {vline(sr.phiStar, "#10b981")}{vline(-sr.phiStar, "#10b981")}
      {vline(sr.phiEnd, "#f59e0b")}{vline(-sr.phiEnd, "#f59e0b")}
      {vline(sr.phiV, "#a78bfa")}{vline(-sr.phiV, "#a78bfa")}

      <mesh ref={ballP}><sphereGeometry args={[0.11, 24, 16]} /><meshStandardMaterial color="#f472b6" emissive="#f472b6" emissiveIntensity={0.6} /></mesh>
      <mesh ref={ballN}><sphereGeometry args={[0.11, 24, 16]} /><meshStandardMaterial color="#a78bfa" emissive="#a78bfa" emissiveIntensity={0.6} /></mesh>
      <mesh ref={haloP}><sphereGeometry args={[0.18, 20, 14]} /><meshBasicMaterial color="#f472b6" transparent opacity={0.2} /></mesh>
      <mesh ref={haloN}><sphereGeometry args={[0.18, 20, 14]} /><meshBasicMaterial color="#a78bfa" transparent opacity={0.2} /></mesh>

      <Label text="hilltop: start" position={lbl(0, 0.42)} color="#f9a8d4" height={0.034} />
      <Label text={`φ* (N* = ${CMB_PREDICTIONS.Nstar.toFixed(1)})`} position={lbl(sr.phiStar, 0.42)} color="#6ee7b7" height={0.032} anchor={[0, 0]} />
      <Label text="end, ε = 1" position={lbl(sr.phiEnd, 0.3)} color="#fcd34d" height={0.032} anchor={[0, 0]} />
      <Label text="vacuum U = 0" position={[at(sr.phiV).x, Y0 - 0.12, at(sr.phiV).z]} color="#c4b5fd" height={0.032} anchor={[0.5, 1]} />
      {phi > 0.4 && <Label text="Φ < 0" position={lbl(-phi, -0.16)} color="#c4b5fd" height={0.03} anchor={[0.5, 1]} />}
      {phi > 0.4 && <Label text="Φ > 0" position={lbl(phi, -0.16)} color="#f9a8d4" height={0.03} anchor={[0.5, 1]} />}

      <Label text={`φ = ${phi.toFixed(2)}   U/U₀ = ${Uphi.toFixed(3)}   Φ/Φ_v = ${PhiRatio.toFixed(2)}`} position={[0, Y0 - 0.65, 0]} color="#e2e8f0" height={0.036} anchor={[0.5, 0.5]} />
      <Label text={stage} position={[0, Y0 - 0.95, 0]} color="#94a3b8" height={0.032} anchor={[0.5, 0.5]} />
      <Label text={`η = ${eta.toExponential(1)}: φ_v = ${sr.phiV.toFixed(2)}, n_s ≈ ${sr.ns.toFixed(4)}`} position={[0, Y0 - 1.22, 0]} color="#94a3b8" height={0.03} anchor={[0.5, 0.5]} />
    </group>
  );
}
