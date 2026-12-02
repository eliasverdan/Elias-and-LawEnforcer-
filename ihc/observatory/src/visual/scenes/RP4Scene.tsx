/**
 * RP⁴ tab scene — the construction shown one dimension down, RP² = S²/ℤ₂, where the antipodal map is
 * an honest diameter in 3D (RP⁴ itself cannot be drawn; S⁴ → 3D projections break antipodes).
 *
 * What it shows:
 *  - the sphere coloured by the lowest twisted harmonic (here y/R, the analogue of x₅/R):
 *    opposite signs on the two sides, zero on the seam (Paper 2, Lemma 1);
 *  - a point x travelling over the sphere with its partner −x, joined by the diameter through the centre;
 *    the two carry opposite field values, f(−x) = −f(x);
 *  - a tangent frame (t red, b green) at x is walked along the loop to −x by parallel transport. There it
 *    is compared with the frame the identification assigns, dA(t, b) = (−t, −b): t agrees, b is reversed.
 *    The walk x → −x is a closed loop in RP², so a frame carried round it comes back mirrored —
 *    the quotient is non-orientable (the antipodal map has degree −1);
 *  - "Fundamental domain": the lower half fades, leaving one hemisphere whose rim is glued to itself
 *    antipodally (chords show which rim points are the same point).
 */

import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import * as THREE from "three";
import { useStore } from "../../store/useStore";
import { ArrowMesh, aim, makeLabel } from "./common";

const R = 1.75;
const C_POS = new THREE.Color("#f472b6");
const C_NEG = new THREE.Color("#38bdf8");
const C_SEAM = new THREE.Color("#ffffff");
const C_PLAIN = new THREE.Color("#64748b");

/** Diverging colour for the twisted harmonic s = y/R ∈ [−1, 1]. */
function harmonicColour(s: number, plain: boolean): THREE.Color {
  if (plain) return C_PLAIN.clone();
  const t = Math.pow(Math.min(1, Math.abs(s) * 1.25), 0.8);
  return C_SEAM.clone().lerp(s >= 0 ? C_POS : C_NEG, t);
}

/** Sphere (or a band of it) with vertex colours from the twisted harmonic. */
function makeSphere(thetaStart: number, thetaLength: number, plain: boolean) {
  const g = new THREE.SphereGeometry(R, 128, 64, 0, Math.PI * 2, thetaStart, thetaLength);
  const pos = g.attributes.position;
  const cols = new Float32Array(pos.count * 3);
  for (let i = 0; i < pos.count; i++) {
    const c = harmonicColour(pos.getY(i) / R, plain);
    cols[i * 3] = c.r; cols[i * 3 + 1] = c.g; cols[i * 3 + 2] = c.b;
  }
  g.setAttribute("color", new THREE.BufferAttribute(cols, 3));
  return g;
}

/** Rim chords: pairs of antipodal rim points (same point of RP²), shown in fundamental-domain view. */
const RIM_PAIRS = 8;

/** The loop x travels on (a tilted great circle, so it visits both signs of the harmonic). */
const ORBIT_U = new THREE.Vector3(1, 0, 0);
const ORBIT_V = new THREE.Vector3(0, Math.cos(0.55), Math.sin(0.55));

export function RP4Scene() {
  const fundamental = useStore((s) => s.showAntipodal);
  const showHarmonic = useStore((s) => s.showSectors);

  const upperGeo = useMemo(() => makeSphere(0, Math.PI / 2, !showHarmonic), [showHarmonic]);
  const lowerGeo = useMemo(() => makeSphere(Math.PI / 2, Math.PI / 2, !showHarmonic), [showHarmonic]);

  const lowerMat = useRef<THREE.MeshStandardMaterial>(null);
  const spin = useRef<THREE.Group>(null);
  const pA = useRef<THREE.Group>(null);
  const pB = useRef<THREE.Group>(null);
  // Frames: at x (t red, b green), the traveller walking x → −x, and the identified frame at −x
  const fxT = useRef<THREE.Group>(null), fxB = useRef<THREE.Group>(null);
  const trT = useRef<THREE.Group>(null), trB = useRef<THREE.Group>(null);
  const idT = useRef<THREE.Group>(null), idB = useRef<THREE.Group>(null);
  const markA = useRef<THREE.MeshBasicMaterial>(null);
  const markB = useRef<THREE.MeshBasicMaterial>(null);
  const labA = useMemo(() => makeLabel(0, 0, 0.042), []);
  const labB = useMemo(() => makeLabel(0, 0, 0.042), []);

  // Diameter through the centre joining x and −x
  const diam = useMemo(() => {
    const g = new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(), new THREE.Vector3()]);
    const l = new THREE.Line(g, new THREE.LineDashedMaterial({ color: "#fbbf24", dashSize: 0.12, gapSize: 0.08, depthTest: false, transparent: true }));
    return l;
  }, []);

  // Rim chords
  const rim = useMemo(() => {
    const pts: number[] = [];
    for (let i = 0; i < RIM_PAIRS; i++) {
      const a = (i / RIM_PAIRS) * Math.PI;
      const x = R * Math.cos(a), z = R * Math.sin(a);
      pts.push(x, 0, z, -x, 0, -z);
    }
    const g = new THREE.BufferGeometry();
    g.setAttribute("position", new THREE.Float32BufferAttribute(pts, 3));
    return g;
  }, []);
  const rimDots = useMemo(() => {
    const out: { p: [number, number, number]; c: string }[] = [];
    const hues = ["#f87171", "#fb923c", "#facc15", "#4ade80", "#22d3ee", "#818cf8", "#c084fc", "#f472b6"];
    for (let i = 0; i < RIM_PAIRS; i++) {
      const a = (i / RIM_PAIRS) * Math.PI;
      const x = R * Math.cos(a), z = R * Math.sin(a);
      out.push({ p: [x, 0, z], c: hues[i] }, { p: [-x, 0, -z], c: hues[i] });
    }
    return out;
  }, []);

  const arrived = useRef(false);
  const orbitGeo = useMemo(() => {
    const pts: THREE.Vector3[] = [];
    for (let i = 0; i <= 200; i++) {
      const a = (i / 200) * Math.PI * 2;
      pts.push(ORBIT_U.clone().multiplyScalar(Math.cos(a)).add(ORBIT_V.clone().multiplyScalar(Math.sin(a))).multiplyScalar(R * 1.004));
    }
    return new THREE.BufferGeometry().setFromPoints(pts);
  }, []);

  useFrame(({ clock }, delta) => {
    const t = clock.getElapsedTime();
    if (spin.current) spin.current.rotation.y += delta * 0.05;

    // x moves slowly along a tilted great circle (the loop drawn faintly); it crosses the seam
    const a = t * 0.1;
    const n0 = ORBIT_U.clone().multiplyScalar(Math.cos(a)).add(ORBIT_V.clone().multiplyScalar(Math.sin(a)));
    const tx = ORBIT_U.clone().multiplyScalar(-Math.sin(a)).add(ORBIT_V.clone().multiplyScalar(Math.cos(a)));
    const bx = new THREE.Vector3().crossVectors(n0, tx);
    const p = n0.clone().multiplyScalar(R);
    const s = p.y / R;

    pA.current?.position.copy(p).multiplyScalar(1.01);
    pB.current?.position.copy(p).multiplyScalar(-1.01);
    labA.sprite.position.copy(p).multiplyScalar(1.12).add(new THREE.Vector3(0, 0.22, 0));
    labB.sprite.position.copy(p).multiplyScalar(-1.12).add(new THREE.Vector3(0, 0.22, 0));

    // Frame at x
    const L = 0.62;
    aim(fxT.current, p.clone().multiplyScalar(1.01), tx, L);
    aim(fxB.current, p.clone().multiplyScalar(1.01), bx, L);
    // Identified frame at −x: dA(t, b) = (−t, −b)
    aim(idT.current, p.clone().multiplyScalar(-1.01), tx.clone().negate(), L);
    aim(idB.current, p.clone().multiplyScalar(-1.01), bx.clone().negate(), L);
    // Traveller: parallel transport along the great circle from x (σ = 0) to −x (σ = π), then a pause
    const cyc = 7.5, walk = 5.5;
    const ph = t % cyc;
    const sig = Math.min(1, ph / walk) * Math.PI;
    const ps = n0.clone().multiplyScalar(Math.cos(sig)).add(tx.clone().multiplyScalar(Math.sin(sig)));
    const ts = n0.clone().multiplyScalar(-Math.sin(sig)).add(tx.clone().multiplyScalar(Math.cos(sig)));
    aim(trT.current, ps.clone().multiplyScalar(R * 1.01), ts, L * 1.1);
    aim(trB.current, ps.clone().multiplyScalar(R * 1.01), bx, L * 1.1);
    arrived.current = ph > walk;
    if (arrived.current) {
      const k = 1 + 0.3 * Math.abs(Math.sin((ph - walk) * 6));
      trB.current?.scale.multiplyScalar(k);
      idB.current?.scale.multiplyScalar(k);
    }

    const posAttr = diam.geometry.attributes.position as THREE.BufferAttribute;
    posAttr.setXYZ(0, p.x, p.y, p.z);
    posAttr.setXYZ(1, -p.x, -p.y, -p.z);
    posAttr.needsUpdate = true;
    diam.computeLineDistances();

    markA.current?.color.copy(harmonicColour(s, !showHarmonic));
    markB.current?.color.copy(harmonicColour(-s, !showHarmonic));
    const fmt = (v: number) => `${v >= 0 ? "+" : "−"}${Math.abs(v).toFixed(2)}`;
    labA.draw(` x   f = ${fmt(s)}`, "#fde68a");
    if (arrived.current) labB.draw("−x   green reversed", "#86efac");
    else labB.draw(`−x   f = ${fmt(-s)}`, "#fde68a");

    if (lowerMat.current) {
      const target = fundamental ? 0.08 : 0.82;
      lowerMat.current.opacity += (target - lowerMat.current.opacity) * Math.min(1, delta * 4);
    }
  });

  return (
    <group ref={spin}>
      <mesh geometry={upperGeo}>
        <meshStandardMaterial vertexColors roughness={0.55} metalness={0.05} side={THREE.DoubleSide} transparent opacity={0.82} depthWrite={false} />
      </mesh>
      <mesh geometry={lowerGeo}>
        <meshStandardMaterial ref={lowerMat} vertexColors roughness={0.55} metalness={0.05} side={THREE.DoubleSide} transparent opacity={0.82} depthWrite={false} />
      </mesh>

      {/* Seam: the twisted harmonic's zero set; on the Lorentzian section, the identification throat */}
      <mesh rotation={[Math.PI / 2, 0, 0]}>
        <torusGeometry args={[R * 1.003, 0.018, 8, 160]} />
        <meshBasicMaterial color="#ffffff" />
      </mesh>

      {/* Fundamental domain: rim points glued antipodally */}
      {fundamental && (
        <group>
          <lineSegments geometry={rim}>
            <lineBasicMaterial color="#e2e8f0" transparent opacity={0.35} />
          </lineSegments>
          {rimDots.map((d, i) => (
            <mesh key={i} position={d.p}>
              <sphereGeometry args={[0.065, 16, 12]} />
              <meshBasicMaterial color={d.c} />
            </mesh>
          ))}
        </group>
      )}

      {/* x and −x */}
      <primitive object={diam} renderOrder={9} />
      <primitive object={labA.sprite} />
      <primitive object={labB.sprite} />
      <group ref={pA}>
        <mesh renderOrder={10}><sphereGeometry args={[0.1, 20, 16]} /><meshBasicMaterial ref={markA} depthTest={false} transparent /></mesh>
        <mesh><sphereGeometry args={[0.15, 20, 16]} /><meshBasicMaterial color="#fbbf24" wireframe transparent opacity={0.6} depthTest={false} /></mesh>
        
      </group>
      <group ref={pB}>
        <mesh renderOrder={10}><sphereGeometry args={[0.1, 20, 16]} /><meshBasicMaterial ref={markB} depthTest={false} transparent /></mesh>
        <mesh><sphereGeometry args={[0.15, 20, 16]} /><meshBasicMaterial color="#fbbf24" wireframe transparent opacity={0.6} depthTest={false} /></mesh>
        
      </group>
      {/* The loop, and the frames: t (red) and b (green) at x, the walker, and the identified frame at −x */}
      <line>
        <primitive object={orbitGeo} attach="geometry" />
        <lineBasicMaterial color="#fde68a" transparent opacity={0.35} />
      </line>
      <group ref={fxT}><ArrowMesh color="#f87171" /></group>
      <group ref={fxB}><ArrowMesh color="#4ade80" /></group>
      <group ref={trT}><ArrowMesh color="#f87171" opacity={0.9} /></group>
      <group ref={trB}><ArrowMesh color="#4ade80" opacity={0.9} /></group>
      <group ref={idT}><ArrowMesh color="#f87171" opacity={0.45} /></group>
      <group ref={idB}><ArrowMesh color="#4ade80" opacity={0.6} /></group>

      {/* Centre of ℝ³: every identified pair lies on a line through it */}
      <mesh><sphereGeometry args={[0.05, 16, 12]} /><meshBasicMaterial color="#fbbf24" /></mesh>
    </group>
  );
}
