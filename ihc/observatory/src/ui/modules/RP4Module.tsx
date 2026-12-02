/**
 * Module 1 – RP4 Geometry (panels only — 3D scene is in the shared UnifiedScene)
 *
 * Mathematical basis: Paper 1 (§5–6, Theorem 1) and Paper 2 (Lemma 1, Prop. 3)
 */

import { Equation } from "../shared/Equation";
import { Panel, Badge } from "../shared/Panel";
import { useStore } from "../../store/useStore";
import { TWISTED_SECTOR, UNTWISTED_SECTOR } from "../../data/constants";

export function RP4Module() {
  const showAntipodal = useStore((s) => s.showAntipodal);
  const toggleAntipodal = useStore((s) => s.toggleAntipodal);
  const showSectors = useStore((s) => s.showSectors);
  const toggleSectors = useStore((s) => s.toggleSectors);

  return (
    <div className="flex flex-col gap-4 p-4">
      {/* Header */}
      <div className="flex items-start justify-between flex-wrap gap-2">
        <div>
          <h2 className="text-lg font-semibold text-gray-100">RP4 Geometry</h2>
          <p className="text-xs text-gray-500 mt-1">
            Paper 1 — elliptic de Sitter space · Paper 2, Lemma 1 — the twisted/untwisted decomposition
          </p>
        </div>
        {/* Scene controls */}
        <div className="flex gap-2 text-xs">
          <button
            onClick={toggleAntipodal}
            className={`px-2 py-1 rounded text-[11px] transition ${
              showAntipodal ? "bg-indigo-700 text-white" : "bg-gray-800 text-gray-400"
            }`}
          >
            Fundamental domain
          </button>
          <button
            onClick={toggleSectors}
            className={`px-2 py-1 rounded text-[11px] transition ${
              showSectors ? "bg-pink-700 text-white" : "bg-gray-800 text-gray-400"
            }`}
          >
            Twisted harmonic
          </button>
        </div>
      </div>

      {/* Legend for the shared scene */}
      <div className="flex gap-4 text-[11px] text-gray-400 px-1 flex-wrap">
        <span className="flex items-center gap-1.5"><span className="inline-block w-2 h-2 rounded-full bg-pink-400" />f &gt; 0</span>
        <span className="flex items-center gap-1.5"><span className="inline-block w-2 h-2 rounded-full bg-sky-400" />f &lt; 0</span>
        <span className="flex items-center gap-1.5"><span className="inline-block w-2 h-2 rounded-full bg-white" />seam f = 0</span>
        <span className="flex items-center gap-1.5"><span className="inline-block w-2 h-2 rounded-full bg-amber-400" />x, −x and the diameter joining them</span>
        <span className="flex items-center gap-1.5"><span className="inline-block w-3 h-1 bg-red-400" /><span className="inline-block w-3 h-1 bg-green-400" />tangent frame (t, b)</span>
      </div>
      <p className="text-[11px] text-gray-500 px-1 -mt-2">
        RP⁴ cannot be drawn, so the scene shows the same construction one dimension down, RP² = S²/ℤ₂, where a
        point and its antipode really are joined by a diameter. Colour is the lowest twisted harmonic (the analogue
        of x₅/R): odd under x ↦ −x, zero on the seam, so f(−x) = −f(x). A frame carried from x to −x along the loop
        meets the frame the identification assigns there with its green arrow reversed: the loop x → −x is closed in
        RP², and going round it mirrors you, so RP² (like RP⁴) is non-orientable. "Fundamental domain" keeps one
        hemisphere; colour-matched rim points are the same point. H₊ and H₋ are spaces of fields, not regions.
      </p>

      {/* Definition */}
      <Panel title="Definition" subtitle="Paper 1; Paper 2, §2" accent="#6366f1">
        <div className="space-y-3 text-sm">
          <div>
            <p className="text-xs text-gray-500 mb-1">Four-sphere</p>
            <Equation tex="S^4 = \{x \in \mathbb{R}^5 : \|x\| = R\}" display />
          </div>
          <div>
            <p className="text-xs text-gray-500 mb-1">Antipodal identification</p>
            <Equation tex="\hat{A}: x \mapsto -x, \quad [x] = \{x, -x\}" display />
          </div>
          <div>
            <p className="text-xs text-gray-500 mb-1">Elliptic de Sitter space (RP4)</p>
            <Equation tex="\mathrm{RP}^4 = S^4 / \mathbb{Z}_2 = S^4/\{x \sim -x\}" display />
          </div>
        </div>
      </Panel>

      {/* Principle O */}
      <Panel title="Principle O — No Orientation" subtitle="Paper 1, §5 (adopted, not derived)" accent="#6366f1">
        <p className="text-xs text-gray-300 leading-relaxed">
          The no-boundary ground state carries no orientation: the geometries summed over
          are non-orientable. An orientable manifold has exactly two orientations and nothing
          in a closed geometry chooses between them; the principle says the ground state
          leaves no such choice unmade. Within that class, Theorem 1 of Paper 1 shows the
          round RP⁴ = S⁴/Z₂ has the largest volume, and so dominates. Without Principle O,
          global de Sitter (S⁴) would remain dominant.
        </p>
        <div className="mt-2">
          <Badge label="Principle O" variant="claim" />
        </div>
      </Panel>

      {/* Sector decomposition */}
      <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
        <Panel title="Untwisted Sector H₊" subtitle="Even harmonics — Lemma 1, Paper 2" accent={UNTWISTED_SECTOR.color}>
          <div className="space-y-2 text-xs text-gray-300">
            <p>
              Fields satisfying <Equation tex="\hat{A}\,\psi = +\psi" /> (parity +1).
              Spherical harmonics of even degree <Equation tex="l \in 2\mathbb{Z}" />.
            </p>
            <p className="text-gray-500">Contains:</p>
            <ul className="list-disc pl-4 space-y-1 text-gray-400">
              {UNTWISTED_SECTOR.contents.map((c) => <li key={c}>{c}</li>)}
            </ul>
          </div>
        </Panel>

        <Panel title="Twisted Sector H₋" subtitle="Odd harmonics — Lemma 1, Paper 2" accent={TWISTED_SECTOR.color}>
          <div className="space-y-2 text-xs text-gray-300">
            <p>
              Fields satisfying <Equation tex="\hat{A}\,\psi = -\psi" /> (parity −1).
              Odd harmonics, e.g. x₅/R, which vanishes on the equator x₅ = 0. On the Lorentzian
              section the homogeneous part of a twisted field obeys Φ(−t) = −Φ(t), so it
              vanishes on the throat: the hilltop start (Paper 3, Prop. 3).
            </p>
            <ul className="list-disc pl-4 space-y-1 text-gray-400 mt-1">
              {TWISTED_SECTOR.contents.map((c) => <li key={c}>{c}</li>)}
            </ul>
          </div>
        </Panel>
      </div>

      {/* Volume ratio */}
      <Panel title="Volume Ratio" subtitle="Paper 2, Theorem 1(ii) / Prop. 3" accent="#f59e0b">
        <div className="flex items-center gap-8 flex-wrap">
          <div>
            <p className="text-xs text-gray-500 mb-1">Fundamental domain</p>
            <Equation tex="\mathrm{Vol}(\mathrm{RP}^4) = \tfrac{1}{2}\,\mathrm{Vol}(S^4)" display />
          </div>
          <div>
            <p className="text-xs text-gray-500 mb-1">Euclidean actions (Paper 2, Prop. 3)</p>
            <Equation tex="I[\mathrm{RP}^4] = \tfrac{1}{2}\,I[S^4] = -192\pi^2\beta" display />
          </div>
          <Badge label="Paper result" variant="derived" />
        </div>
        <p className="text-xs text-gray-500 mt-3">
          RP⁴ has half the volume of S⁴, so its action is half as negative. The weight e^(−I)
          therefore favours S⁴ by e^(192π²β). RP⁴ is selected because Principle O removes
          orientable saddles; among non-orientable ones I ≥ −192π²β, with equality only for
          the round RP⁴.
        </p>
      </Panel>
    </div>
  );
}
