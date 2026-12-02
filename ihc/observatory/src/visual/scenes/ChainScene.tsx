/**
 * Derivation-chain scene — the 41 links as beads on a thread descending from the principles (top) to the
 * data (bottom). Colour = status; a gap and a label mark each paper. Click a bead to select the link (the
 * panel scrolls to it); the status filter dims the others.
 */

import { useMemo, useRef } from "react";
import { useFrame } from "@react-three/fiber";
import * as THREE from "three";
import { useStore } from "../../store/useStore";
import { CHAIN } from "../../data/derivationChain";
import { STATUS_COLOUR } from "../../data/chainStatus";
import { Label } from "./common";

const R = 0.85, TOP = 2.15, BOTTOM = -2.15, TURNS = 2.6, GAP = 1.6;
const LEFT = new THREE.Vector3(-1, 0, 1).normalize(); // screen-left for the default camera // GAP: extra spacing between sections (in bead units)

export function ChainScene() {
  const sel = useStore((s) => s.chainSel);
  const setSel = useStore((s) => s.setChainSel);
  const filter = useStore((s) => s.chainFilter);

  const pos = useMemo(() => {
    // parameter along the thread with gaps between sections
    const u: number[] = [];
    let acc = 0;
    CHAIN.links.forEach((l, i) => {
      if (i > 0 && l.section !== CHAIN.links[i - 1].section) acc += GAP;
      u.push(acc);
      acc += 1;
    });
    const total = acc - 1;
    return u.map((v) => {
      const f = v / total;
      const a = f * TURNS * Math.PI * 2;
      return new THREE.Vector3(R * Math.cos(a), TOP + (BOTTOM - TOP) * f, R * Math.sin(a));
    });
  }, []);

  const thread = useMemo(() => {
    const pts: THREE.Vector3[] = [];
    const n = 400;
    for (let i = 0; i <= n; i++) {
      const f = i / n, a = f * TURNS * Math.PI * 2;
      pts.push(new THREE.Vector3(R * Math.cos(a), TOP + (BOTTOM - TOP) * f, R * Math.sin(a)));
    }
    return new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 500, 0.012, 6, false);
  }, []);

  const spin = useRef<THREE.Group>(null);
  const halo = useRef<THREE.Mesh>(null);
  useFrame(({ clock }, d) => {
    if (spin.current && sel == null) spin.current.rotation.y += d * 0.12;
    if (halo.current) halo.current.scale.setScalar(1 + 0.15 * Math.sin(clock.getElapsedTime() * 3));
  });

  const selIdx = sel == null ? -1 : CHAIN.links.findIndex((l) => l.n === sel);
  const sectionY = CHAIN.sections.map((_, si) => {
    const ys = CHAIN.links.map((l, i) => (l.section === si ? pos[i].y : null)).filter((y): y is number => y != null);
    return ys.length ? (Math.max(...ys) + Math.min(...ys)) / 2 : 0;
  });

  return (
    <group>
    {/* paper labels: a fixed column at each section's height (outside the spinning helix) */}
    {CHAIN.sections.map((sec, si) => {
      const p = LEFT.clone().multiplyScalar(1.3).add(new THREE.Vector3(0, sectionY[si], 0));
      return <Label key={si} text={sec.title.replace("Start: ", "").replace("Vacuum energy and data", "Vacuum & data").replace("Matter and CP", "Matter & CP")} position={[p.x, p.y, p.z]} color="#cbd5e1" height={0.027} anchor={[1, 0.5]} />;
    })}
    <group ref={spin}>
      <mesh geometry={thread}><meshBasicMaterial color="#475569" /></mesh>
      {CHAIN.links.map((l, i) => {
        const dim = filter != null && l.status !== filter;
        const c = STATUS_COLOUR[l.status] ?? "#ffffff";
        return (
          <mesh key={l.n} position={pos[i]} scale={i === selIdx ? 1.7 : 1}
            onClick={(e) => { e.stopPropagation(); setSel(sel === l.n ? null : l.n); }}
            onPointerOver={(e) => { e.stopPropagation(); document.body.style.cursor = "pointer"; }}
            onPointerOut={() => { document.body.style.cursor = "auto"; }}>
            <sphereGeometry args={[0.075, 18, 14]} />
            <meshStandardMaterial color={c} emissive={c} emissiveIntensity={dim ? 0.05 : 0.5} transparent opacity={dim ? 0.18 : 1} />
          </mesh>
        );
      })}
      {selIdx >= 0 && (
        <>
          <mesh ref={halo} position={pos[selIdx]}>
            <sphereGeometry args={[0.2, 18, 14]} />
            <meshBasicMaterial color={STATUS_COLOUR[CHAIN.links[selIdx].status]} transparent opacity={0.25} />
          </mesh>
          <Label text={`${CHAIN.links[selIdx].n}. ${CHAIN.links[selIdx].title}`}
            position={[pos[selIdx].x, pos[selIdx].y + 0.22, pos[selIdx].z]} color={STATUS_COLOUR[CHAIN.links[selIdx].status]} height={0.032} />
        </>
      )}
      <Label text="principles" position={[0, TOP + 0.35, 0]} color="#94a3b8" height={0.028} />
      <Label text="data" position={[0, BOTTOM - 0.3, 0]} color="#94a3b8" height={0.028} anchor={[0.5, 1]} />
    </group>
    </group>
  );
}
