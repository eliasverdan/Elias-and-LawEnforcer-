/** Shared helpers for the per-tab scenes: arrows, sprite labels. */
import { useEffect, useMemo } from "react";
import * as THREE from "three";

/** A solid arrow (shaft + head) along local +y, length 1; scaled/oriented per frame by its parent. */
export function ArrowMesh({ color, opacity = 1 }: { color: string; opacity?: number }) {
  return (
    <group>
      <mesh position={[0, 0.36, 0]} renderOrder={11}>
        <cylinderGeometry args={[0.035, 0.035, 0.72, 10]} />
        <meshBasicMaterial color={color} depthTest={false} transparent opacity={opacity} />
      </mesh>
      <mesh position={[0, 0.86, 0]} renderOrder={11}>
        <coneGeometry args={[0.09, 0.28, 14]} />
        <meshBasicMaterial color={color} depthTest={false} transparent opacity={opacity} />
      </mesh>
    </group>
  );
}

const Y = new THREE.Vector3(0, 1, 0);
export function aim(g: THREE.Object3D | null, at: THREE.Vector3, dir: THREE.Vector3, len: number) {
  if (!g) return;
  g.position.copy(at);
  g.quaternion.setFromUnitVectors(Y, dir.clone().normalize());
  g.scale.setScalar(len);
}

/**
 * Text label as a sprite (canvas texture); faces the camera, constant screen size, drawn on top.
 * `height` is the on-screen height (sizeAttenuation off); the width follows the text.
 */
export function makeLabel(_legacyWidth = 460, legacyScale = 0.27, height?: number) {
  const h = height ?? legacyScale * 72 / 460 * 1.0;
  const H = 72;
  const sprite = new THREE.Sprite(new THREE.SpriteMaterial({ depthTest: false, transparent: true, sizeAttenuation: false }));
  sprite.center.set(0.5, 0);
  sprite.renderOrder = 12;
  // Constant-size sprites scale with the canvas height; on short canvases (phones) enlarge them so the
  // text stays readable (factor 1 at ≥ 700 px tall, up to 1.3).
  let baseW = 0, baseH = h;
  sprite.onBeforeRender = (renderer) => {
    const ch = renderer.domElement.clientHeight || 700;
    const k = Math.max(1, Math.min(1.3, 700 / ch));
    sprite.scale.set(baseW * k, baseH * k, 1);
  };
  let last = "";
  const draw = (text: string, accent: string, border = "rgba(251,191,36,0.6)") => {
    const key = text + accent + border;
    if (key === last) return;
    last = key;
    const font = "600 32px ui-monospace, Menlo, monospace";
    const probe = document.createElement("canvas").getContext("2d")!;
    probe.font = font;
    const w = Math.ceil(probe.measureText(text).width) + 36;
    const canvas = document.createElement("canvas");
    canvas.width = w; canvas.height = H;
    const g = canvas.getContext("2d")!;
    g.fillStyle = "rgba(15,23,42,0.85)";
    g.strokeStyle = border;
    g.lineWidth = 3;
    g.beginPath(); g.roundRect(3, 3, w - 6, H - 6, 12); g.fill(); g.stroke();
    g.font = font;
    g.fillStyle = accent;
    g.textBaseline = "middle";
    g.fillText(text, 18, H / 2 + 2);
    const tex = new THREE.CanvasTexture(canvas);
    tex.colorSpace = THREE.SRGBColorSpace;
    const old = sprite.material.map;
    sprite.material.map = tex;
    sprite.material.needsUpdate = true;
    old?.dispose();
    baseW = h * w / H; baseH = h;
    sprite.scale.set(baseW, baseH, 1);
  };
  return { sprite, draw };
}

/** Static label at a position. */
export function Label({ text, position, color = "#fde68a", height = 0.042, anchor = [0.5, 0], border }: {
  text: string; position: [number, number, number]; color?: string; height?: number; anchor?: [number, number]; border?: string;
}) {
  const lab = useMemo(() => makeLabel(0, 0, height), [height]);
  useEffect(() => { lab.draw(text, color, border); }, [lab, text, color, border]);
  lab.sprite.center.set(anchor[0], anchor[1]);
  return <primitive object={lab.sprite} position={position} />;
}
