/**
 * Matter & CP tab scene (Paper 4).
 *
 * Top — phasor wheel. The partition functions on the two Pin⁺ structures are complex conjugates,
 *   Z₊ = |Z| e^(−iθ), Z₋ = |Z| e^(+iθ), θ = π(ν − 2K)/16 (Props. 4–5). The circle carries the 32 allowed
 *   phases (multiples of π/16). The weight is ½(Z₊ + Z₋) = |Z| cos θ: the green arrow on the real axis.
 *   When θ ≡ π/2 (mod π) the two arrows point straight up and down and the weight vanishes.
 * Bottom — the orientation line bundle over the non-contractible loop of RP⁴: a Möbius band. A direction
 *   carried once round comes back reversed. The two Pin⁺ structures differ by tensoring with this bundle
 *   (Prop. 1), the same twist that splits the scalar sectors.
 */

import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import * as THREE from "three";
import { useStore } from "../../store/useStore";
import { pinWeight, SM_WEYL } from "../../data/paper4";
import { ArrowMesh, aim, Label } from "./common";

const RIGHT = new THREE.Vector3(1, 0, -1).normalize();
const UP = new THREE.Vector3(0, 1, 0);
const OUT = new THREE.Vector3().crossVectors(RIGHT, UP).normalize(); // towards the camera side
const C_WHEEL = UP.clone().multiplyScalar(1.05);
const RW = 1.05;
const C_BAND = UP.clone().multiplyScalar(-1.55);
const RB = 0.72, WB = 0.26;

const inPlane = (re: number, im: number) => RIGHT.clone().multiplyScalar(re).add(UP.clone().multiplyScalar(im));

function mobiusGeometry() {
  const nu = 160, nv = 8;
  const pos: number[] = [], idx: number[] = [];
  for (let i = 0; i <= nu; i++) {
    const u = (i / nu) * Math.PI * 2;
    for (let j = 0; j <= nv; j++) {
      const v = -WB + (2 * WB * j) / nv;
      pos.push((RB + v * Math.cos(u / 2)) * Math.cos(u), v * Math.sin(u / 2), (RB + v * Math.cos(u / 2)) * Math.sin(u));
    }
  }
  for (let i = 0; i < nu; i++) for (let j = 0; j < nv; j++) {
    const a = i * (nv + 1) + j, b = a + nv + 1;
    idx.push(a, b, a + 1, b, b + 1, a + 1);
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3));
  g.setIndex(idx);
  g.computeVertexNormals();
  return g;
}

export function MatterScene() {
  const ell = useStore((s) => s.pinEll);
  const K = useStore((s) => s.pinK);
  const view = useStore((s) => s.pinView);
  const nu = SM_WEYL + ell;
  const theta = (Math.PI * (nu - 2 * K)) / 16;
  const w = pinWeight(ell, K);
  const vanishes = Math.abs(w) < 1e-9;

  const ticks = useMemo(() => Array.from({ length: 32 }, (_, m) => {
    const a = (m * Math.PI) / 16;
    return inPlane(RW * Math.cos(a), RW * Math.sin(a)).add(C_WHEEL);
  }), []);
  const circle = useMemo(() => {
    const pts = Array.from({ length: 129 }, (_, i) => {
      const a = (i / 128) * Math.PI * 2;
      return inPlane(RW * Math.cos(a), RW * Math.sin(a)).add(C_WHEEL);
    });
    return new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), new THREE.LineBasicMaterial({ color: "#475569" }));
  }, []);
  const axes = useMemo(() => {
    const g = new THREE.BufferGeometry().setFromPoints([
      inPlane(-RW * 1.2, 0).add(C_WHEEL), inPlane(RW * 1.2, 0).add(C_WHEEL),
      inPlane(0, -RW * 1.2).add(C_WHEEL), inPlane(0, RW * 1.2).add(C_WHEEL),
    ]);
    return new THREE.LineSegments(g, new THREE.LineBasicMaterial({ color: "#334155" }));
  }, []);
  const band = useMemo(() => mobiusGeometry(), []);
  // The band has a single edge: v = +WB traced over u ∈ [0, 4π] covers both "sides"
  const edge = useMemo(() => {
    const pts = Array.from({ length: 401 }, (_, i) => {
      const u = (i / 400) * Math.PI * 4;
      const v = WB;
      return new THREE.Vector3((RB + v * Math.cos(u / 2)) * Math.cos(u), v * Math.sin(u / 2), (RB + v * Math.cos(u / 2)) * Math.sin(u));
    });
    return new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts, true), 600, 0.014, 6, true);
  }, []);

  // animated angle (eases towards θ when ℓ or K change)
  const cur = useRef(theta);
  const zp = useRef<THREE.Group>(null), zm = useRef<THREE.Group>(null), res = useRef<THREE.Group>(null);
  const bandArrow = useRef<THREE.Group>(null), bandGroup = useRef<THREE.Group>(null);
  const tickMats = useRef<(THREE.MeshBasicMaterial | null)[]>([]);

  useFrame(({ clock }, d) => {
    const t = clock.getElapsedTime();
    cur.current += (theta - cur.current) * Math.min(1, d * 5);
    const c = Math.cos(cur.current), s = Math.sin(cur.current);
    const showP = view !== "s-", showM = view !== "s+";
    if (zp.current) { zp.current.visible = showP; aim(zp.current, C_WHEEL, inPlane(c, -s), RW); }
    if (zm.current) { zm.current.visible = showM; aim(zm.current, C_WHEEL, inPlane(c, s), RW); }
    if (res.current) {
      res.current.visible = view === "sum" && Math.abs(c) > 0.02;
      aim(res.current, C_WHEEL.clone().add(OUT.clone().multiplyScalar(0.02)), inPlane(Math.sign(c) || 1, 0), Math.max(0.001, Math.abs(c) * RW));
    }
    // highlight the two current phase ticks
    const m1 = (((Math.round((-theta * 16) / Math.PI) % 32) + 32) % 32);
    const m2 = (((Math.round((theta * 16) / Math.PI) % 32) + 32) % 32);
    tickMats.current.forEach((mat, m) => { if (mat) mat.color.set(m === m1 || m === m2 ? "#ffffff" : "#64748b"); });

    // Möbius band: a direction carried round the loop returns reversed after one turn
    if (bandGroup.current) bandGroup.current.rotation.y += d * 0.1;
    const u = (t * 0.45) % (Math.PI * 4); // two turns to come back to itself
    const base = new THREE.Vector3(RB * Math.cos(u), 0, RB * Math.sin(u));
    const dir = new THREE.Vector3(Math.cos(u / 2) * Math.cos(u), Math.sin(u / 2), Math.cos(u / 2) * Math.sin(u));
    aim(bandArrow.current, base, dir, 0.5);
  });

  const lbl = (re: number, im: number): [number, number, number] => { const v = inPlane(re, im).add(C_WHEEL); return [v.x, v.y, v.z]; };

  return (
    <group>
      {/* Phasor wheel */}
      <primitive object={axes} />
      <primitive object={circle} />
      {ticks.map((p, m) => (
        <mesh key={m} position={p}>
          <sphereGeometry args={[m % 2 === 0 ? 0.035 : 0.022, 10, 8]} />
          <meshBasicMaterial ref={(el) => { tickMats.current[m] = el; }} color="#64748b" />
        </mesh>
      ))}
      <group ref={zp}><ArrowMesh color="#fbbf24" /></group>
      <group ref={zm}><ArrowMesh color="#2dd4bf" /></group>
      <group ref={res}><ArrowMesh color="#a3e635" /></group>
      <mesh position={C_WHEEL}><sphereGeometry args={[0.05, 12, 10]} /><meshBasicMaterial color={vanishes ? "#f87171" : "#a3e635"} /></mesh>
      <Label text="Re" position={lbl(RW * 1.25, -0.05)} color="#64748b" height={0.026} anchor={[0, 0.5]} />
      <Label text="Im" position={lbl(0.05, RW * 1.22)} color="#64748b" height={0.026} anchor={[0, 0]} />
      <Label text={`Z₊ = |Z| e^(−iθ)`} position={lbl(-RW * 1.05, RW * 1.05)} color="#fcd34d" height={0.03} anchor={[0, 0]} />
      <Label text={`Z₋ = |Z| e^(+iθ)`} position={lbl(-RW * 1.05, RW * 1.05 - 0.2)} color="#5eead4" height={0.03} anchor={[0, 0]} />
      <Label text={`θ = π(${nu} − 2·${K})/16 = ${nu - 2 * K}π/16`} position={lbl(0, -RW - 0.2)} color="#e2e8f0" height={0.032} anchor={[0.5, 1]} />
      <Label text={vanishes ? "½(Z₊ + Z₋) = 0: RP⁴ drops out" : `½(Z₊ + Z₋) = |Z| cos θ = ${w.toFixed(3)} |Z|`}
        position={lbl(0, -RW - 0.45)} color={vanishes ? "#fca5a5" : "#bef264"} height={0.032} anchor={[0.5, 1]} border={vanishes ? "rgba(248,113,113,0.7)" : undefined} />

      {/* Möbius band: the orientation bundle */}
      <group position={C_BAND}>
        <group ref={bandGroup} rotation={[0.55, 0, 0]}>
          <mesh geometry={band}>
            <meshStandardMaterial color="#94a3b8" emissive="#475569" emissiveIntensity={0.6} side={THREE.DoubleSide} roughness={0.6} transparent opacity={0.55} depthWrite={false} />
          </mesh>
          <mesh geometry={edge}><meshBasicMaterial color="#e2e8f0" /></mesh>
          <group ref={bandArrow}><ArrowMesh color="#f472b6" /></group>
        </group>
      </group>
      <Label text="orientation bundle: one turn reverses the arrow" position={[C_BAND.x, C_BAND.y - 0.62, C_BAND.z]} color="#f9a8d4" height={0.03} anchor={[0.5, 1]} />
      <Label text="s₋ = s₊ ⊗ this bundle (Paper 4, Prop. 1)" position={[C_BAND.x, C_BAND.y - 0.84, C_BAND.z]} color="#94a3b8" height={0.028} anchor={[0.5, 1]} />
    </group>
  );
}
